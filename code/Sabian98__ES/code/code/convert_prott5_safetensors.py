"""
convert_prott5_safetensors.py

Save the ProtT5-XL encoder as a local safetensors checkpoint. The Hugging Face repo only
ships pytorch_model.bin, and transformers refuses to torch.load .bin files with torch < 2.6;
safetensors files are exempt. Keeping only the encoder also cuts the file from 11.3 GB to
about 4.8 GB, which is all T5EncoderModel uses.

Run once on a compute node (loading the full checkpoint needs ~20 GB RAM); it reads the
existing Hugging Face cache and needs no internet:

    srun --mem=48G --time=00:30:00 env HF_HUB_OFFLINE=1 \
        python convert_prott5_safetensors.py --out prott5_xl_encoder

finetune_arms.py uses ./prott5_xl_encoder automatically when it exists next to it.
"""

import argparse
import os

import torch
from huggingface_hub import hf_hub_download
from transformers import T5Config, T5EncoderModel, T5Tokenizer


def convert(repo, out):
    config = T5Config.from_pretrained(repo)
    weights = (os.path.join(repo, "pytorch_model.bin") if os.path.isdir(repo)
               else hf_hub_download(repo, "pytorch_model.bin"))
    state   = torch.load(weights, map_location="cpu", weights_only=True)

    model = T5EncoderModel(config)
    result = model.load_state_dict(state, strict=False)
    missing = [k for k in result.missing_keys if k in dict(model.named_parameters())]
    if missing:
        raise RuntimeError(f"encoder weights missing from checkpoint: {missing[:5]}")
    n_dropped = len(result.unexpected_keys)   # decoder and lm_head weights

    model.save_pretrained(out, safe_serialization=True)
    T5Tokenizer.from_pretrained(repo, do_lower_case=False).save_pretrained(out)
    n = sum(p.numel() for p in model.parameters())
    print(f"Saved ProtT5 encoder ({n:,} parameters) to {out}; "
          f"dropped {n_dropped} decoder/lm_head tensors")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    p.add_argument("--repo", default="Rostlab/prot_t5_xl_uniref50")
    p.add_argument("--out",  default="prott5_xl_encoder")
    a = p.parse_args()
    convert(a.repo, a.out)
