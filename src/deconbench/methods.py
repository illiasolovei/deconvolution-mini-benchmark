"""Three classical estimators of cell-type proportions for y = X c + noise.

Every method takes Y and X and returns C_hat clipped at 0 and rescaled so
each column sums to 1, forming a colunm-stochastic matrix.
"""

from __future__ import annotations

from typing import Callable

import numpy as np
import pandas as pd
from scipy.optimize import nnls


def _to_proportions(C: np.ndarray) -> np.ndarray:
    C = np.clip(C, 0, None)
    totals = C.sum(axis=0, keepdims=True)
    uniform = np.full_like(C, 1.0 / C.shape[0])
    return np.where(totals > 0, C / np.where(totals > 0, totals, 1), uniform)


def ols_clip(Y: np.ndarray, X: np.ndarray) -> np.ndarray:
    C, *_ = np.linalg.lstsq(X, Y, rcond=None)
    return C


def nnls_fit(Y: np.ndarray, X: np.ndarray) -> np.ndarray:
    return np.column_stack([nnls(X, Y[:, j])[0] for j in range(Y.shape[1])])


def wnnls(Y: np.ndarray, X: np.ndarray, eps: float = 0.1) -> np.ndarray:
    w = 1.0 / (X.mean(axis=1) + eps)
    s = np.sqrt(w)[:, None]
    return nnls_fit(Y * s, X * s)


METHODS: dict[str, Callable[[np.ndarray, np.ndarray], np.ndarray]] = {
    "ols_clip": ols_clip,
    "nnls": nnls_fit,
    "wnnls": wnnls,
}


def estimate(Y: pd.DataFrame, X: pd.DataFrame, method: str) -> pd.DataFrame:
    if not Y.index.equals(X.index):
        raise ValueError("Y and X must have the same genes in the same order")
    C = _to_proportions(METHODS[method](Y.to_numpy(), X.to_numpy()))
    return pd.DataFrame(C, index=X.columns, columns=Y.columns)
