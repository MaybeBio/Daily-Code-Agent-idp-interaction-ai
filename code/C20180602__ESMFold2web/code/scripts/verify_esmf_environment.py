import argparse
import importlib.metadata
import json
from pathlib import Path

import torch
import torch.nn.functional as functional


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=Path)
    arguments = parser.parse_args()

    versions = {
        name: importlib.metadata.version(name)
        for name in ("torch", "triton", "esm", "transformers", "accelerate")
    }
    print(json.dumps(versions, indent=2), flush=True)
    assert torch.cuda.is_available(), "CUDA is unavailable"
    print(f"CUDA runtime: {torch.version.cuda}", flush=True)
    print(f"GPU: {torch.cuda.get_device_name(0)}", flush=True)

    from esm.models.esmfold2 import EsmFold2Model
    from esm.models.esmfold2.kernels.fused_ln_residual import fused_ln_transpose
    from transformers.models.esmfold2.modeling_esmfold2 import (
        EsmFold2Model as TransformersEsmFold2Model,
    )

    print(
        f"Model imports: {EsmFold2Model.__name__}, {TransformersEsmFold2Model.__name__}",
        flush=True,
    )
    torch.manual_seed(0)
    with torch.inference_mode():
        matrix = torch.randn(128, 128, device="cuda", dtype=torch.bfloat16)
        product = matrix @ matrix.T
        torch.testing.assert_close(
            product.float().cpu(),
            matrix.float().cpu() @ matrix.float().cpu().T,
            atol=0.5,
            rtol=0.02,
        )
        query = torch.randn(1, 4, 32, 64, device="cuda", dtype=torch.bfloat16)
        attention = functional.scaled_dot_product_attention(query, query, query)
        assert torch.isfinite(attention).all()
        inputs = torch.randn(1, 16, 16, 128, device="cuda", dtype=torch.bfloat16)
        weight = torch.ones(128, device="cuda")
        bias = torch.zeros(128, device="cuda")
        actual = fused_ln_transpose(inputs, weight, bias, eps=1e-5, layout="bijd->bijd")
        expected = functional.layer_norm(inputs.float(), (128,), weight, bias, 1e-5)
        torch.testing.assert_close(actual.float(), expected, atol=0.02, rtol=0.02)
        compiled = torch.compile(lambda tensor: tensor.sin() + tensor.cos())
        torch.testing.assert_close(
            compiled(matrix), matrix.sin() + matrix.cos(), atol=0.02, rtol=0.02
        )
        torch.cuda.synchronize()
    print(
        "PASS: BF16 matmul, attention, ESMFold2 Triton LayerNorm, torch.compile",
        flush=True,
    )

    if arguments.model is not None:
        print(f"Loading local checkpoint: {arguments.model}", flush=True)
        model = EsmFold2Model.from_pretrained(
            str(arguments.model.resolve()),
            device="cuda",
            dtype=torch.float32,
            esmc_precision="bf16",
            local_files_only=True,
        ).eval()
        with torch.inference_mode():
            output = model.infer_protein(
                "GAVLSTKDE", num_loops=1, num_sampling_steps=2, num_diffusion_samples=1
            )
        for name in ("plddt", "ptm"):
            assert torch.isfinite(output[name]).all(), f"Non-finite {name}"
            print(f"{name} mean: {output[name].float().mean().item():.5f}", flush=True)
        torch.cuda.synchronize()
        print(
            "PASS: local checkpoint inference "
            "(short smoke test, not an accuracy benchmark)",
            flush=True,
        )


if __name__ == "__main__":
    main()
