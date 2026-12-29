# Writes a fixture whose counts sit in raw.X with more genes than X, and an obs
# column beyond the 32-bit integer range.
# uv run --python 3.12 --with anndata==0.13.4 --with scipy \
#   python data-raw/anndata_raw_slot_h5ad.py
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

n, p = 40, 5
counts = (np.arange(n * p).reshape(n, p) % 7).astype(np.float32)
obs = pd.DataFrame(
    {"big_id": 2**40 + np.arange(n)}, index=[f"cell{i}" for i in range(n)]
)
var = pd.DataFrame(
    {"symbol": [f"SYM{i}" for i in range(p)]}, index=[f"gene{i}" for i in range(p)]
)
raw = ad.AnnData(sp.csr_matrix(counts), obs=obs, var=var)
keep = [1, 3]
x = ad.AnnData(sp.csc_matrix(np.log1p(counts[:, keep])), obs=obs, var=var.iloc[keep])
x.raw = raw
x.write_h5ad("inst/tinytest/synthetic_data/anndata_raw_slot.h5ad")
