"""CPU baselines for the synthetic niche benchmark."""

from numbers import Integral

import numpy as np
from sklearn.linear_model import Ridge
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

__all__ = ["fit_predict"]


def _matrix(name, values):
    array = np.asarray(values)
    if array.ndim != 2 or array.shape[1] == 0 or array.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be a real numeric matrix with at least one column")
    array = array.astype(np.float64, copy=False)
    if not np.isfinite(array).all():
        raise ValueError(f"{name} must contain only finite values")
    return array


def fit_predict(method, X_train, Y_train, X_query, seed):
    """Fit a baseline on paired rows and predict each gene on the input Y scale."""
    if not isinstance(method, str) or method not in ("mean", "ridge", "mlp"):
        raise ValueError("method must be mean, ridge or mlp")
    if isinstance(seed, bool) or not isinstance(seed, Integral) or not 0 <= seed < 2**32:
        raise ValueError("seed must be an integer in [0, 2**32)")

    X_train = _matrix("X_train", X_train)
    Y_train = _matrix("Y_train", Y_train)
    X_query = _matrix("X_query", X_query)
    if len(X_train) == 0 or len(Y_train) != len(X_train):
        raise ValueError("X_train and Y_train must have the same positive row count")
    if X_query.shape[1] != X_train.shape[1]:
        raise ValueError("X_query and X_train must have the same feature count")

    shape = (len(X_query), Y_train.shape[1])
    if not len(X_query):
        return np.empty(shape, dtype=np.float64)
    if method == "mean":
        prediction = np.broadcast_to(Y_train.mean(axis=0), shape).copy()
    else:
        with threadpool_limits(limits=1, user_api="blas"):
            scaler = StandardScaler().fit(X_train)
            if method == "ridge":
                model = Ridge(alpha=1.0, fit_intercept=True, solver="cholesky")
            else:
                model = MLPRegressor(
                    hidden_layer_sizes=(16,), activation="tanh", solver="lbfgs",
                    alpha=0.0001, max_iter=500, tol=0.0001, random_state=int(seed),
                )
            # scikit-learn expects a vector for single-output MLP regression.
            target = Y_train[:, 0] if shape[1] == 1 else Y_train
            model.fit(scaler.transform(X_train), target)
            prediction = model.predict(scaler.transform(X_query)).reshape(shape)
    if not np.isfinite(prediction).all():
        raise ValueError("model produced nonfinite predictions")
    return prediction
