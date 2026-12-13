"""Serve the original normalized Qwen3VL encoding used by the PhaSeArticle indexes."""
import argparse
from contextlib import asynccontextmanager
import importlib
from pathlib import Path
import sys
from threading import Lock

MODEL_NAME = "Qwen3-VL-Embedding-2B"
ADAPTER = "qwen3vl-normalized-v1"


def load_model(model_path):
    import torch

    if not torch.cuda.is_available():
        raise RuntimeError("Qwen embedding service requires an available CUDA device")
    sys.path.insert(0, str(Path(model_path).resolve() / "scripts"))
    module = importlib.import_module("qwen3_vl_embedding")
    return module.Qwen3VLEmbedder(model_name_or_path=str(model_path), dtype=torch.float16)


def create_app(model_path, loader=load_model):
    from fastapi import FastAPI, HTTPException
    from pydantic import BaseModel, ConfigDict

    class Request(BaseModel):
        model_config = ConfigDict(strict=True, extra="forbid")
        model: str
        input: str | list[str]
        encoding_format: str = "float"
        dimensions: int = 2048

    @asynccontextmanager
    async def lifespan(app):
        app.state.embedder = loader(model_path)
        yield
        app.state.embedder = None

    app = FastAPI(lifespan=lifespan)
    lock = Lock()

    @app.get("/health")
    def health():
        return {"status": "ready", "adapter": ADAPTER}

    @app.get("/v1/models")
    def models():
        return {"object": "list", "data": [{"id": MODEL_NAME, "object": "model", "owned_by": "local", "adapter": ADAPTER}]}

    @app.post("/v1/embeddings")
    def embeddings(body: Request):
        if body.model != MODEL_NAME or body.encoding_format != "float" or body.dimensions != 2048:
            raise HTTPException(400, "Use Qwen3-VL-Embedding-2B, float encoding and all 2048 dimensions")
        texts = [body.input] if isinstance(body.input, str) else body.input
        if not texts or len(texts) > 64 or any(not text.strip() for text in texts):
            raise HTTPException(400, "Expected 1..64 non-empty text inputs")
        with lock:
            vectors = []
            for start in range(0, len(texts), 16):
                batch = [{"text": text} for text in texts[start:start + 16]]
                vectors.extend(app.state.embedder.process(batch, normalize=True).cpu().float().tolist())
        return {"object": "list", "model": MODEL_NAME,
                "data": [{"object": "embedding", "index": index, "embedding": vector} for index, vector in enumerate(vectors)]}

    return app


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--port", type=int, default=8102)
    args = parser.parse_args()
    import uvicorn

    uvicorn.run(create_app(args.model.resolve()), host="127.0.0.1", port=args.port)


if __name__ == "__main__":
    main()
