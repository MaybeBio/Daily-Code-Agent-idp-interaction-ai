from __future__ import annotations

from typing import Dict

import numpy as np
from sklearn.metrics import (
    accuracy_score,
    f1_score,
    matthews_corrcoef,
    mean_absolute_error,
    mean_squared_error,
    r2_score,
)


def _finite(
    x,
    name: str,
) -> np.ndarray:

    arr = np.asarray(
        x
    )

    if arr.ndim != 1:

        raise ValueError(
            f"{name} must be 1-D; got {arr.shape}."
        )

    if not np.isfinite(
        arr.astype(
            np.float64
        )
    ).all():

        raise ValueError(
            f"{name} contains non-finite values."
        )

    return arr


def regression_metrics(
    y_true,
    y_pred,
) -> Dict[str, float]:

    y_true = _finite(
        y_true,
        "y_true",
    ).astype(
        np.float64
    )

    y_pred = _finite(
        y_pred,
        "y_pred",
    ).astype(
        np.float64
    )

    if y_true.shape != y_pred.shape:

        raise ValueError(
            "Regression target/prediction shape mismatch."
        )

    return {
        "r2":
            float(
                r2_score(
                    y_true,
                    y_pred,
                )
            ),

        "rmse":
            float(
                np.sqrt(
                    mean_squared_error(
                        y_true,
                        y_pred,
                    )
                )
            ),

        "mae":
            float(
                mean_absolute_error(
                    y_true,
                    y_pred,
                )
            ),
    }


def classification_metrics(
    y_true,
    y_pred,
) -> Dict[str, float]:

    y_true = _finite(
        y_true,
        "y_true",
    ).astype(
        np.int64
    )

    y_pred = _finite(
        y_pred,
        "y_pred",
    ).astype(
        np.int64
    )

    if y_true.shape != y_pred.shape:

        raise ValueError(
            "Classification target/prediction shape mismatch."
        )

    if not (
        np.isin(
            y_true,
            [0, 1, 2],
        ).all()
        and
        np.isin(
            y_pred,
            [0, 1, 2],
        ).all()
    ):

        raise ValueError(
            "Classification labels must lie in {0,1,2}."
        )

    return {
        "accuracy":
            float(
                accuracy_score(
                    y_true,
                    y_pred,
                )
            ),

        "macro_f1":
            float(
                f1_score(
                    y_true,
                    y_pred,
                    labels=[
                        0,
                        1,
                        2,
                    ],
                    average="macro",
                    zero_division=0,
                )
            ),

        "mcc":
            float(
                matthews_corrcoef(
                    y_true,
                    y_pred,
                )
            ),
    }


def multitask_metrics(
    *,
    rg_true,
    rg_pred,
    nu_true,
    nu_pred,
    regime_true,
    regime_pred,
) -> Dict[str, Dict[str, float]]:

    return {
        "rg":
            regression_metrics(
                rg_true,
                rg_pred,
            ),

        "nu":
            regression_metrics(
                nu_true,
                nu_pred,
            ),

        "folding_regime":
            classification_metrics(
                regime_true,
                regime_pred,
            ),
    }
