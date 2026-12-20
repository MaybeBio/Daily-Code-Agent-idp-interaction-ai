"""ProtT5-XL-U50 per-residue embeddings in full-protein context.

Every sample is located in its UniProt sequence. The whole protein is embedded once, or a
1,500-residue window centred on the sample when the protein is longer, and the sample's
residues are sliced out. The encoder is frozen and run in half precision.
"""
import os
import time
import urllib.request

import numpy as np
import torch

PROTT5 = "Rostlab/prot_t5_xl_half_uniref50-enc"
CONTEXT = 1500


class ProtT5:
    def __init__(self, model_name=PROTT5, device=None):
        from transformers import T5EncoderModel, T5Tokenizer

        self.device = device or torch.device("cuda" if torch.cuda.is_available() else "cpu")
        dtype = torch.float16 if self.device.type == "cuda" else torch.float32
        self.tok = T5Tokenizer.from_pretrained(model_name, do_lower_case=False)
        self.enc = T5EncoderModel.from_pretrained(model_name, torch_dtype=dtype).to(self.device).eval()

    @torch.no_grad()
    def __call__(self, seq):
        seq = seq.upper().translate(str.maketrans("UZOB", "XXXX"))
        t = self.tok(" ".join(seq), add_special_tokens=True, return_tensors="pt").to(self.device)
        h = self.enc(input_ids=t["input_ids"], attention_mask=t["attention_mask"]).last_hidden_state
        return h[0, :len(seq)].float().cpu().numpy().astype(np.float16)     # drop the </s> token


def fetch_uniprot(acc, folder):
    """Full UniProt sequence, cached as FASTA; falls back to the canonical accession for isoforms."""
    os.makedirs(folder, exist_ok=True)
    for a in (acc, acc.split("-")[0]):
        path = os.path.join(folder, f"{a}.fasta")
        if not os.path.exists(path):
            try:
                req = urllib.request.Request(f"https://rest.uniprot.org/uniprotkb/{a}.fasta",
                                             headers={"User-Agent": "disprot-spmnet"})
                with urllib.request.urlopen(req, timeout=60) as r:
                    open(path, "wb").write(r.read())
            except Exception:  # noqa: BLE001
                continue
        seq = "".join(line.strip() for line in open(path) if not line.startswith(">"))
        if seq:
            return seq
    return None


def _same(full_piece, sample):
    # an X in the region sequence matches any residue of the UniProt sequence
    return len(full_piece) == len(sample) and all(a == b or b == "X" for a, b in zip(full_piece, sample))


def context_window(length, start, n, max_len=CONTEXT):
    """1-based [a, b] to embed for a sample at 1-based position `start` with n residues."""
    if length <= max_len:
        return 1, length
    a = max(1, start + n // 2 - max_len // 2)
    b = min(length, a + max_len - 1)
    return max(1, b - max_len + 1), b


def embed_dataset(data, sequences, uniprot_dir, embed_fn, max_len=CONTEXT, emb_dim=1024, log=print):
    """(N, L, 1024) float16 embeddings and a count of how each sample was placed."""
    idx = data.index
    out = np.zeros((data.n, data.max_len, emb_dim), np.float16)
    how = {"whole protein": 0, "centred window": 0, "sample sequence only": 0}
    cache = {}
    order = sorted(range(data.n), key=lambda i: idx["uniprot_acc"].iat[i])
    t0 = time.time()
    for c, i in enumerate(order):
        n, seq = int(data.lengths[i]), sequences[i]
        acc = idx["uniprot_acc"].iat[i]
        full = fetch_uniprot(acc, uniprot_dir)
        placed = False
        if full:
            u0 = int(idx["region_start"].iat[i]) + int(str(idx["positions_in_region"].iat[i]).split("-")[0]) - 1
            if not _same(full[u0 - 1:u0 - 1 + n], seq):
                hits = [k + 1 for k in range(len(full) - n + 1) if _same(full[k:k + n], seq)]
                u0 = hits[0] if hits else None
            if u0:
                a, b = context_window(len(full), u0, n, max_len)
                key = (acc, a, b)
                if key not in cache:
                    if len(cache) > 20:
                        cache.clear()
                    cache[key] = embed_fn(full[a - 1:b])
                out[i, :n] = cache[key][u0 - a:u0 - a + n]
                how["whole protein" if (a, b) == (1, len(full)) else "centred window"] += 1
                placed = True
        if not placed:
            out[i, :n] = embed_fn(seq)
            how["sample sequence only"] += 1
        if (c + 1) % 200 == 0:
            log(f"  {c + 1}/{data.n} samples ({(time.time() - t0) / 60:.1f} min)")
    return out, how
