import modal
from pydantic import BaseModel

app = modal.App("protein-embed-endpoint")

image = (
    modal.Image.debian_slim()
    .pip_install(
        "fastapi[standard]",
        "numpy",
        "torch",
        "transformers",
    )
)

MODEL_NAME = "facebook/esm2_t33_650M_UR50D"  # same architecture as NVIDIA's retired esm2-650m


class SequenceRequest(BaseModel):
    sequence: str


def clean_sequence(sequence: str) -> str:
    import re

    cleaned = re.sub(r"\s+", "", str(sequence).upper()).rstrip("*")

    if not cleaned:
        raise ValueError("The query sequence is empty.")
    if len(cleaned) > 1024:
        raise ValueError("Sequences must be 1024 residues or fewer.")

    allowed = set("ARNDCQEGHILKMFPSTWYVXBOU")
    invalid = sorted(set(cleaned) - allowed)
    if invalid:
        raise ValueError(f"Unsupported residues: {', '.join(invalid)}")

    return cleaned


# Module-level cache: Modal reuses warm containers across requests, so a
# container that already loaded the model skips reloading it on later calls.
_model = None
_tokenizer = None
_device = None


def _get_model():
    global _model, _tokenizer, _device
    if _model is None:
        import torch
        from transformers import AutoTokenizer, AutoModel

        _tokenizer = AutoTokenizer.from_pretrained(MODEL_NAME)
        _model = AutoModel.from_pretrained(MODEL_NAME)
        _model.eval()

        _device = "cuda" if torch.cuda.is_available() else "cpu"
        _model = _model.to(_device)

    return _model, _tokenizer, _device


@app.function(
    image=image,
    gpu="T4",
    timeout=300,
)
@modal.fastapi_endpoint(method="POST")
def embed(request: SequenceRequest):
    import numpy as np
    import torch
    from fastapi import HTTPException

    try:
        cleaned = clean_sequence(request.sequence)
    except ValueError as error:
        raise HTTPException(status_code=400, detail=str(error))

    try:
        model, tokenizer, device = _get_model()

        inputs = tokenizer(cleaned, return_tensors="pt").to(device)

        with torch.no_grad():
            outputs = model(**inputs)

        hidden_states = outputs.last_hidden_state[0]  # (seq_len, 1280)
        attention_mask = inputs["attention_mask"][0]

        # Mean-pool over real residue tokens only, excluding BOS/EOS
        real_token_mask = attention_mask.clone()
        real_token_mask[0] = 0  # BOS
        real_token_mask[attention_mask.sum() - 1] = 0  # EOS

        mask = real_token_mask.unsqueeze(-1).float()
        pooled = (hidden_states * mask).sum(dim=0) / mask.sum()

        vector = pooled.cpu().numpy().astype(np.float32)

        if vector.shape != (1280,):
            raise RuntimeError(f"Unexpected embedding shape: {vector.shape}")

        norm = float(np.linalg.norm(vector))
        if not np.isfinite(norm) or norm == 0:
            raise RuntimeError("Invalid embedding norm.")

        vector = vector / norm

        return {
            "embedding": [float(v) for v in vector],
            "sequence_length": len(cleaned),
        }

    except Exception as error:
        raise HTTPException(
            status_code=502,
            detail=f"Self-hosted ESM2 embedding failed: {error}",
        )
