"""Point predictors with a common interface: fit(X, y) -> self; predict(X) -> array.
Targets are standardised internally using training statistics only."""
import os
import numpy as np
import lightgbm as lgb
from sklearn.neural_network import MLPRegressor
from .gblup import KernelBLUP

MAX_MARKERS_NONLINEAR = 2000


def thin_index(p, k=MAX_MARKERS_NONLINEAR):
    return np.unique(np.linspace(0, p - 1, min(k, p)).astype(int))


class _Std:
    def _sy(self, y):
        self.ym, self.ys = float(np.mean(y)), float(np.std(y) + 1e-12)
        return (y - self.ym) / self.ys

    def _uy(self, z):
        return z * self.ys + self.ym


class GBLUP:
    name = "GBLUP"
    def __init__(self, seed=0):
        self.m = KernelBLUP("G")
    def fit(self, X, y):
        self.m.fit(X, y); return self
    def predict(self, X):
        return self.m.predict(X)


class RKHS:
    name = "RKHS"
    def __init__(self, seed=0):
        self.m = KernelBLUP("rbf")
    def fit(self, X, y):
        self.m.fit(X, y); return self
    def predict(self, X):
        return self.m.predict(X)


class LGBM(_Std):
    name = "LGBM"
    def __init__(self, seed=0, objective="regression", alpha=None):
        kw = dict(n_estimators=300, learning_rate=0.05, num_leaves=15, colsample_bytree=0.3, subsample=0.8,
                  subsample_freq=1, min_child_samples=10, verbose=-1, n_jobs=int(os.environ.get("GS_NJOBS", "1")), random_state=seed, objective=objective)
        if alpha is not None:
            kw["alpha"] = alpha
        self.m = lgb.LGBMRegressor(**kw)
    def fit(self, X, y):
        self.idx = thin_index(X.shape[1])
        self.m.fit(X[:, self.idx], self._sy(y)); return self
    def predict(self, X):
        return self._uy(self.m.predict(X[:, self.idx]))


class MLP(_Std):
    name = "MLP"
    def __init__(self, seed=0):
        self.m = MLPRegressor(hidden_layer_sizes=(128,), alpha=1.0, early_stopping=True, validation_fraction=0.1,
                              max_iter=100, n_iter_no_change=8, random_state=seed, learning_rate_init=1e-3, batch_size=128)
    def fit(self, X, y):
        self.idx = thin_index(X.shape[1]); Xs = X[:, self.idx]
        self.mu = Xs.mean(0)
        self.m.fit(Xs - self.mu, self._sy(y)); return self
    def predict(self, X):
        return self._uy(self.m.predict(X[:, self.idx] - self.mu))


PREDICTORS = {"GBLUP": GBLUP, "RKHS": RKHS, "LGBM": LGBM, "MLP": MLP}
