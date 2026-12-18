from __future__ import annotations

import numpy as np
import pandas as pd


def per_type_metrics(C_hat: pd.DataFrame, C: pd.DataFrame) -> pd.DataFrame:
    """Per cell type: Pearson r, RMSE and mean bias (C_hat - C) across mixtures.

    r and bias must be read together: r can be 0.99 while every estimate is
    10 points too high.
    """
    C = C.loc[C_hat.index]
    err = C_hat - C
    r = [np.corrcoef(C_hat.loc[t], C.loc[t])[0, 1] for t in C_hat.index]
    return pd.DataFrame(
        {
            "pearson_r": r,
            "rmse": np.sqrt((err**2).mean(axis=1)),
            "bias": err.mean(axis=1),
        },
        index=C_hat.index,
    )


def error_correlation(C_hat: pd.DataFrame, C: pd.DataFrame, a: str, b: str) -> float:
    """Correlation of the estimation errors of types a and b across mixtures."""
    err = C_hat - C.loc[C_hat.index]
    return float(np.corrcoef(err.loc[a], err.loc[b])[0, 1])


def relative_residual(Y: pd.DataFrame, X: pd.DataFrame, C_hat: pd.DataFrame) -> float:
    """Mean over mixtures of ||y - X c_hat|| / ||y||."""
    R = Y.to_numpy() - X.to_numpy() @ C_hat.loc[X.columns].to_numpy()
    return float(
        np.mean(np.linalg.norm(R, axis=0) / np.linalg.norm(Y.to_numpy(), axis=0))
    )
