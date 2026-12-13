"""Minimal offline probe for the bio-scrna official environment pool."""

import numpy as np
import anndata as ad
import scanpy as sc
import harmonypy  # noqa: F401
import scirpy  # noqa: F401
import gseapy  # noqa: F401
import celltypist  # noqa: F401
import decoupler  # noqa: F401
import liana  # noqa: F401
import bbknn  # noqa: F401
import scanorama  # noqa: F401
import anthropic  # noqa: F401
import mygene  # noqa: F401
import openai  # noqa: F401
import CASSIA

assert callable(CASSIA.runCASSIA) and callable(CASSIA.runCASSIA_pipeline)

adata = ad.AnnData(X=np.ones((4, 3), dtype=np.float32))
sc.pp.normalize_total(adata, target_sum=100.0)
assert adata.shape == (4, 3)
print("bio-scrna probe OK")
