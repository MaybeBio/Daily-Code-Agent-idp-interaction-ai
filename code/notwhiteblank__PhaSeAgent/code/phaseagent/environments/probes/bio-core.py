"""Minimal offline probe for the bio-core official environment pool."""

import numpy as np
import pandas as pd
import scipy.stats as stats
import statsmodels.api as sm  # noqa: F401
import lifelines  # noqa: F401
import sksurv  # noqa: F401
import xgboost  # noqa: F401
import lightgbm  # noqa: F401
import optuna  # noqa: F401
import skimage  # noqa: F401
import tifffile  # noqa: F401
import PIL  # noqa: F401
import cv2  # noqa: F401
import bs4  # noqa: F401
import lxml  # noqa: F401
import mygene  # noqa: F401
import requests  # noqa: F401
import httpx  # noqa: F401
import duckdb

res = stats.ttest_ind([1.0, 2.0, 3.0], [2.0, 3.0, 4.0])
assert np.isfinite(res.pvalue)
con = duckdb.connect(":memory:")
assert con.execute("SELECT 42").fetchone()[0] == 42
assert pd.DataFrame({"x": [1]}).shape == (1, 1)
print("bio-core probe OK")
