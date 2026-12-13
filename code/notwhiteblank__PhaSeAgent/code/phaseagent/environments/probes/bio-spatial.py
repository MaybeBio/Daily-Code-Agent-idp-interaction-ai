"""Minimal offline probe for the bio-spatial official environment pool."""

from pathlib import Path
import tempfile

import anndata as ad
import cellrank  # noqa: F401
import mudata
import muon  # noqa: F401
import numpy as np
import palantir  # noqa: F401
import scanpy as sc
from scipy import sparse
import scvelo  # noqa: F401
import spatialdata
from spatialdata.models import TableModel
import spatialdata_io  # noqa: F401
import squidpy as sq
from mofapy2.run.entry_point import entry_point

rng = np.random.default_rng(42)
rna = ad.AnnData(sparse.csr_matrix(rng.poisson(2, (40, 30)).astype(np.float32)))
rna.obs_names = [f"cell-{i}" for i in range(40)]
rna.var_names = [f"GENE{i}" for i in range(30)]
rna.obsm["spatial"] = rng.uniform(0, 10, (40, 2))
sc.pp.normalize_total(rna, target_sum=10000)
sc.pp.log1p(rna)
sc.pp.pca(rna, n_comps=5)
sc.pp.neighbors(rna, n_neighbors=5, n_pcs=5)
sc.tl.leiden(rna, flavor="igraph", directed=False, n_iterations=2)
sq.gr.spatial_neighbors(rna, coord_type="generic", n_neighs=4)
sq.gr.spatial_autocorr(rna, mode="moran", genes=list(rna.var_names[:3]), n_perms=10, n_jobs=1)
assert len(rna.uns["moranI"]) == 3 and np.isfinite(rna.uns["moranI"]["I"]).all()

with tempfile.TemporaryDirectory(prefix="pa-spatial-probe-") as tmpdir:
    root = Path(tmpdir)
    mdata = mudata.MuData({"rna": rna.copy()})
    mdata.write_h5mu(root / "toy.h5mu")
    assert mudata.read_h5mu(root / "toy.h5mu").mod["rna"].shape == (40, 30)

    sdata = spatialdata.SpatialData(tables={"rna": TableModel.parse(rna.copy())})
    sdata.write(root / "toy.zarr")
    assert spatialdata.read_zarr(root / "toy.zarr").tables["rna"].shape == (40, 30)

latent = rng.normal(size=(24, 2))
views = [[latent @ rng.normal(size=(2, n)) + 0.1 * rng.normal(size=(24, n))] for n in (10, 8)]
ep = entry_point()
ep.set_data_options(scale_views=True)
ep.set_data_matrix(views, likelihoods=["gaussian", "gaussian"], views_names=["rna", "prot"], groups_names=["g1"])
ep.set_model_options(factors=2)
ep.set_train_options(iter=10, convergence_mode="fast", seed=42, verbose=False, gpu_mode=False)
ep.build()
ep.run()
print("bio-spatial probe OK")
