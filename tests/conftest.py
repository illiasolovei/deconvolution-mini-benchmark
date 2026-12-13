import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

# Helper file for tests drafted by Claude. 
 
def make_adata(counts_per_type=None, n_genes=20, seed=0):
    counts_per_type = counts_per_type or {"A": 40, "B": 25, "C": 3}
    rng = np.random.default_rng(seed)
    labels = np.concatenate([[t] * n for t, n in counts_per_type.items()])
    X = sp.csr_matrix(rng.poisson(1.0, size=(len(labels), n_genes)).astype(np.float32))
    obs = pd.DataFrame(
        {"cell_type": pd.Categorical(labels)},
        index=[f"cell{i}" for i in range(len(labels))],
    )
    var = pd.DataFrame(index=[f"g{i}" for i in range(n_genes)])
    return ad.AnnData(X=X, obs=obs, var=var)
 
 
@pytest.fixture
def adata():
    return make_adata()
 