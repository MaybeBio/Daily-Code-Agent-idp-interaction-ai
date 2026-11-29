"""One persistent model per assigned GPU (or four ranks for Fold-CP)."""
from __future__ import annotations

import argparse
import contextlib
import gc
import json
import os
import time
import traceback
from collections import OrderedDict
from datetime import timedelta
from pathlib import Path

from .core import save_json


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--control-dir", type=Path, required=True)
    parser.add_argument("--worker", type=int, default=0)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    args.job_dir = Path(json.loads((args.control_dir / "command.json").read_text())["job_dir"])
    request = json.loads((args.job_dir / "request.json").read_text(encoding="utf-8"))
    settings = request["settings"]
    cp = request["mode"] == "cp4"
    rank = int(os.environ.get("LOCAL_RANK", "0")) if cp else 0
    import torch
    from esm.models.esmfold2 import EsmFold2Model

    if not torch.cuda.is_available():
        raise RuntimeError("CUDA 不可用")
    device = torch.device(f"cuda:{rank}")
    torch.cuda.set_device(device)
    torch.set_num_threads(4)
    torch.cuda.set_per_process_memory_fraction(settings["memory_fraction"], device)
    manager = None
    if cp:
        from esm.models.esmfold2.distributed import DistributedManager, wrap_model_with_cp
        DistributedManager.initialize(OrderedDict([("dp", 1), ("cp", (2, 2))]),
                                      timeout=timedelta(minutes=10))
        manager = DistributedManager()
    # This checkpoint stores ESMC in FP32. The native loader casts on CPU first.
    model = EsmFold2Model.from_pretrained(settings["model"], device="cpu", dtype=torch.float32,
                                        esmc_precision="bf16", local_files_only=True).eval()
    if cp:
        # Shard on CPU before GPU transfer, avoiding replicated full FP32 peaks.
        # TP is disabled: it adds communication to every ESMC MLP layer.
        wrap_model_with_cp(model, manager, bf16=True, offload_esmc=True, tp_esmc=False)
    model = model.to(device)
    model.set_chunk_size(settings["chunk_size"])
    current = None
    while True:
        command = json.loads((args.control_dir / "command.json").read_text(encoding="utf-8"))
        command_key = (command["job_dir"], command.get("run_id", ""))
        if command_key == current:
            time.sleep(0.5)
            continue
        current = command_key
        args.job_dir = Path(command["job_dir"])
        request = json.loads((args.job_dir / "request.json").read_text(encoding="utf-8"))
        with (args.job_dir / f"worker-{args.worker}-rank-{rank}.log").open("a", buffering=1) as log:
            with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
                try:
                    run_batch(args, request, model, device, cp, rank)
                except Exception:
                    traceback.print_exc()
                    raise


def run_batch(args, request, model, device, cp, rank):
    import torch
    settings = request["settings"]
    progress_path = args.job_dir / f"progress-{args.worker}.json"
    progress = {"worker": args.worker, "message": "正在加载模型", "results": []}

    def update(message):
        progress["message"] = message
        if rank == 0:
            save_json(progress_path, progress)

    # Long single-GPU folds free the encoder weights after feature extraction.
    records = request.get("pending_records", request["records"])[args.worker::args.workers]
    if not cp and max(r["length"] for r in records) > 512:
        model._offload_esmc = True
    for record in records:
        started = time.monotonic()
        item = {k: v for k, v in record.items() if k != "sequence"}
        output = None
        chunks = list(dict.fromkeys([settings["chunk_size"], min(32, settings["chunk_size"]), 16]))
        for attempt, chunk in enumerate(chunks):
            update(f"正在预测 {record['header'][:80]}（{record['length']} aa，chunk={chunk}）")
            model.set_chunk_size(chunk)
            torch.cuda.reset_peak_memory_stats(device)
            # Identical seeds and inputs on all CP ranks are required.
            torch.manual_seed(record["index"])
            torch.cuda.manual_seed_all(record["index"])
            try:
                with torch.inference_mode():
                    output = model.infer_protein(record["sequence"], num_loops=settings["num_loops"],
                                                 num_sampling_steps=settings["sampling_steps"], num_diffusion_samples=1)
                if not torch.isfinite(output["sample_atom_coords"]).all() or not torch.isfinite(output["plddt"]).all():
                    raise ValueError("模型产生非有限坐标或置信度")
                if rank == 0:
                    pdb = model.output_to_pdb(output)
                    if "ATOM" not in pdb:
                        raise ValueError("输出 PDB 中没有原子坐标")
                    path = args.job_dir / "pdb" / record["file"]
                    temporary = path.with_suffix(".tmp")
                    temporary.write_text(pdb, encoding="utf-8")
                    os.replace(temporary, path)
                item.pop("error", None)
                item.pop("error_type", None)
                item.update(status="completed", plddt=float(output["plddt"].float().mean()),
                            ptm=float(output["ptm"].float().mean()), chunk_size=chunk)
                break
            except torch.cuda.OutOfMemoryError:
                if cp:
                    # A rank-local retry would deadlock collective communication.
                    raise
                item.update(status="failed", error="显存不足：已缩小分块并启用 CPU 卸载，请尝试四卡 Fold-CP 模式", error_type="oom")
                output = None
                gc.collect()
                torch.cuda.empty_cache()
                model._offload_esmc = True
                if attempt == len(chunks) - 1:
                    traceback.print_exc()
            except Exception as exc:
                if cp:
                    raise
                traceback.print_exc()
                item.update(status="failed", error=str(exc)[:1200], error_type=type(exc).__name__)
                break
            finally:
                item["peak_allocated_mib"] = round(torch.cuda.max_memory_allocated(device) / 2**20, 1)
                item["peak_reserved_mib"] = round(torch.cuda.max_memory_reserved(device) / 2**20, 1)
                output = None
                gc.collect()
                torch.cuda.empty_cache()
        item["seconds"] = round(time.monotonic() - started, 2)
        if cp:
            peaks = torch.tensor([item["peak_allocated_mib"], item["peak_reserved_mib"]], device=device)
            torch.distributed.all_reduce(peaks, op=torch.distributed.ReduceOp.MAX)
            item["peak_allocated_mib"], item["peak_reserved_mib"] = [round(v, 1) for v in peaks.tolist()]
        progress["results"].append(item)
        update(f"已处理 {len(progress['results'])}/{len(records)} 条序列")
    update("预测进程完成")
    if cp:
        torch.distributed.barrier()
    if rank == 0:
        save_json(args.job_dir / f"done-{args.worker}.json", {"done": True})


if __name__ == "__main__":
    main()
