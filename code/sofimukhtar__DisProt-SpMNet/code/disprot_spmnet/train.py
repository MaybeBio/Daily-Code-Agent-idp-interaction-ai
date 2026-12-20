"""Training loop and per-residue prediction."""
import copy
import json
import os
import random
import time
from collections import defaultdict

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

from .data.dataset import make_loader
from .losses import multitask_loss
from .models.network import TASK_OUTPUTS, MultiTaskNet, count_parameters


def seed_everything(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)


def build_model(cfg, spec, in_dim):
    m = cfg["model"]
    tasks = spec.get("tasks")
    return MultiTaskNet(
        in_dim=in_dim, arch=spec.get("arch", "cnn_bilstm"), block=spec.get("block"),
        block_positions=tuple(spec.get("block_positions", m["spm"]["positions"])),
        hidden=spec.get("hidden", m["hidden"]), cnn_kernel=m["cnn_kernel"],
        lstm_hidden=spec.get("lstm_hidden", m["lstm_hidden"]), lstm_layers=m["lstm_layers"],
        head_dims=tuple(m["head_dims"]), dropout=m["dropout"], spm_reduction=m["spm"]["reduction"],
        spm_kernel=m["spm"]["kernel"], spm_init_alpha=m["spm"]["init_alpha"],
        tasks={t: TASK_OUTPUTS[t] for t in tasks} if tasks else None)


def _to(batch, device):
    return {k: v.to(device, non_blocking=True) for k, v in batch.items()}


@torch.no_grad()
def predict(model, loader, data, device, amp=True, collect_aux=False):
    """Per-residue predictions for every real residue, in loader order."""
    model.eval()
    rec = defaultdict(list)
    use_amp = amp and device.type == "cuda"
    for b in loader:
        b = _to(b, device)
        with torch.autocast(device.type, enabled=use_amp):
            out = model(b["x"], b["mask"], return_aux=collect_aux)
        y, aux = out if collect_aux else (out, None)
        prob = F.softmax(y["ss8"].float(), -1) if "ss8" in y else None
        for j in range(b["mask"].shape[0]):
            n, i = int(b["mask"][j].sum()), int(b["i"][j])
            rec["sample"].append(np.full(n, i))
            rec["pos"].append(np.arange(n))
            if prob is not None:
                rec["prob"].append(prob[j, :n].cpu().numpy())
            if "rsa" in y:
                rec["rsa"].append(y["rsa"][j, :n].float().cpu().numpy())
            for t in ("phi", "psi"):
                if t in y:
                    v = y[t][j, :n].float().cpu().numpy()
                    rec[t].append(np.rad2deg(np.arctan2(v[:, 0], v[:, 1])))
            if collect_aux:
                for stage, a in aux.items():
                    if "uncertainty" in a:
                        rec[f"uncertainty_{stage}"].append(a["uncertainty"][j, 0, :n].float().cpu().numpy())
    P = {k: np.concatenate(v) for k, v in rec.items()}
    s, p = P["sample"], P["pos"]
    P.update(struct=data.struct[s, p], angle=data.angle[s, p], y_ss8=data.ss8[s, p], y_rsa=data.rsa[s, p],
             y_phi=data.phi[s, p], y_psi=data.psi[s, p])
    if "prob" in P:
        P["pred8"] = P["prob"].argmax(1)
    return P


def validation_q8(model, loader, data, device, amp=True):
    P = predict(model, loader, data, device, amp)
    st = P["struct"]
    return float((P["pred8"][st] == P["y_ss8"][st]).mean()) if st.any() else 0.0


def train_model(cfg, spec, data, x, split, seed, ckpt_path=None, device=None, log=print):
    """Train one model with one seed; returns (model, history). The best validation-Q8
    checkpoint is restored before returning."""
    t = cfg["train"]
    device = device or torch.device("cuda" if torch.cuda.is_available() else "cpu")
    seed_everything(seed)
    tr, va, _ = split
    train_loader = make_loader(data, x, tr, t["batch_size"], shuffle=True, num_workers=t["num_workers"], seed=seed)
    val_loader = make_loader(data, x, va, t["batch_size"], num_workers=t["num_workers"])

    model = build_model(cfg, spec, x.shape[-1]).to(device)
    weights = spec.get("loss_weights", cfg["loss"]["weights"])
    opt = torch.optim.Adam(model.parameters(), lr=t["lr"], weight_decay=t["weight_decay"])
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(opt, mode="max", factor=t["lr_factor"],
                                                       patience=t["lr_patience"])
    use_amp = t["amp"] and device.type == "cuda"
    scaler = torch.amp.GradScaler("cuda", enabled=use_amp)

    hist = defaultdict(list)
    best, best_state, bad, t0 = -1.0, None, 0, time.time()
    hist["params"] = count_parameters(model)
    for ep in range(1, t["max_epochs"] + 1):
        model.train()
        agg, nb = defaultdict(float), 0
        for b in train_loader:
            b = _to(b, device)
            opt.zero_grad(set_to_none=True)
            with torch.autocast(device.type, enabled=use_amp):
                out = model(b["x"], b["mask"])
            loss, parts = multitask_loss(out, b, weights)
            scaler.scale(loss).backward()
            scaler.unscale_(opt)
            nn.utils.clip_grad_norm_(model.parameters(), t["grad_clip"])
            scaler.step(opt)
            scaler.update()
            agg["loss"] += float(loss.detach())
            nb += 1
            for k, v in parts.items():
                agg[k] += v

        vq8 = validation_q8(model, val_loader, data, device, t["amp"])
        for k, v in agg.items():
            hist[f"train_{k}"].append(v / nb)
        hist["val_q8"].append(vq8)
        hist["lr"].append(opt.param_groups[0]["lr"])
        sched.step(vq8)
        if vq8 > best:
            best, bad, best_state = vq8, 0, copy.deepcopy(model.state_dict())
            hist["best_epoch"] = ep
        else:
            bad += 1
        if ep == 1 or ep % 5 == 0:
            log(f"  epoch {ep:3d}  train loss {agg['loss'] / nb:.4f}  val Q8 {vq8:.4f}  lr {opt.param_groups[0]['lr']:.1e}")
        if bad >= t["early_stopping_patience"]:
            break

    model.load_state_dict(best_state)
    hist["best_val_q8"] = best
    hist["epochs_run"] = ep
    hist["train_seconds"] = time.time() - t0
    if ckpt_path:
        os.makedirs(os.path.dirname(ckpt_path), exist_ok=True)
        torch.save({"state_dict": model.state_dict(), "spec": spec, "in_dim": x.shape[-1], "seed": seed}, ckpt_path)
        with open(ckpt_path.replace(".pt", "_history.json"), "w") as f:
            json.dump(dict(hist), f)
    log(f"  best val Q8 {best:.4f} at epoch {hist['best_epoch']} ({hist['train_seconds'] / 60:.1f} min)")
    return model, dict(hist)


def load_checkpoint(cfg, path, device=None):
    device = device or torch.device("cuda" if torch.cuda.is_available() else "cpu")
    ck = torch.load(path, map_location=device, weights_only=False)
    model = build_model(cfg, ck["spec"], ck["in_dim"]).to(device)
    model.load_state_dict(ck["state_dict"])
    model.eval()
    return model, ck
