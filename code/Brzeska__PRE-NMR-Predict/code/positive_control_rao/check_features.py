"""Check 1: do the saved features in Data/Features reproduce ESM-2's own contact head?
ESM's ContactPredictionHead = sigmoid(w . apc(symmetrize(attn without BOS/EOS)) + b), w: 660.
If esm_features.py is right, applying the shipped w,b to the saved float16 features must
reproduce model.predict_contacts()."""
import pathlib, sys
import numpy as np, torch, esm
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from esm_features import read_fasta, apc

model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
model.eval()
W = model.contact_head.regression.weight.detach().numpy()[0].astype(np.float64)   # (660,)
b = float(model.contact_head.regression.bias.detach())
print("contact head weights", W.shape, "bias", b, "nonzero", (np.abs(W) > 1e-8).sum())
conv = alphabet.get_batch_converter()
for name, seq in read_fasta(ROOT / "Data" / "sequences.fasta").items():
    _, _, toks = conv([(name, seq)])
    with torch.no_grad():
        ref = model.predict_contacts(toks)[0].numpy().astype(np.float64)     # (L, L)
        out = model(toks, need_head_weights=True)
    L = len(seq)
    att16 = np.load(ROOT / "Data/Features/esm2_650M" / f"{name}_attn_apc.npy").astype(np.float64)
    # recompute in float32 with the same code, to separate float16 storage from logic errors
    a = out["attentions"][0, :, :, 1:L + 1, 1:L + 1]
    a32 = apc(a + a.transpose(-1, -2)).reshape(-1, L, L).numpy().astype(np.float64)
    p16 = 1 / (1 + np.exp(-(np.tensordot(W, att16, 1) + b)))
    p32 = 1 / (1 + np.exp(-(np.tensordot(W, a32, 1) + b)))
    iu = np.triu_indices(L, 6)
    print(f"{name:5} L={L:3} max|p32-ref|={np.abs(p32-ref).max():.2e}  max|p16-ref|={np.abs(p16-ref).max():.2e}  "
          f"max feature err f16 vs f32={np.abs(att16-a32).max():.2e}  "
          f"mean P(contact) sep>=6 = {ref[iu].mean():.3f}, max={ref[iu].max():.2f}")
