"""GBLUP / kernel BLUP with REML variance components and prediction-error variance (PEV).

Model: y = 1*mu + g + e, g ~ N(0, s2g * K), e ~ N(0, s2e * I), delta = s2e / s2g.
K is either the VanRaden genomic relationship matrix computed from training-centred markers
(kernel='G') or a Gaussian kernel (kernel='rbf', RKHS regression).

For a new individual t with relationships k_t (to training) and k_tt (self):
  g_hat_t = k_t' Pt (y),             Pt = (K + delta I)^-1 - (K+dI)^-1 1 (1'(K+dI)^-1 1)^-1 1'(K+dI)^-1
  PEV_t   = s2g * (k_tt - k_t' Pt k_t)      (Henderson 1975; includes uncertainty in mu)
Predictive variance of a phenotype: PEV_t + s2e.
"""
import numpy as np
from scipy.optimize import minimize_scalar


class KernelBLUP:
    def __init__(self, kernel="G", bandwidth=None):
        self.kernel = kernel
        self.bandwidth = bandwidth

    # ---------- kernels ----------
    def _center(self, X):
        return X - self.mu_x

    def _kern(self, A, B=None, diag=False):
        if self.kernel == "G":
            if diag:
                return np.einsum("ij,ij->i", A, A) / self.c
            return A @ B.T / self.c
        # Gaussian (RBF) kernel on centred, scaled markers
        if diag:
            return np.ones(A.shape[0])
        d2 = (A * A).sum(1)[:, None] + (B * B).sum(1)[None, :] - 2 * A @ B.T
        return np.exp(-np.maximum(d2, 0) / self.h)

    # ---------- fit ----------
    def fit(self, X, y):
        X = np.asarray(X, np.float64); y = np.asarray(y, np.float64)
        self.mu_x = X.mean(0)
        p = self.mu_x / 2.0
        self.c = max(2.0 * float(np.sum(p * (1 - p))), 1e-8)
        Z = self._center(X)
        self.Ztr = Z
        if self.kernel == "G":
            K = Z @ Z.T / self.c
        else:
            sq = (Z * Z).sum(1)
            d2 = np.maximum(sq[:, None] + sq[None, :] - 2 * Z @ Z.T, 0)
            self.h = self.bandwidth or float(np.median(d2[np.triu_indices_from(d2, 1)]))
            K = np.exp(-d2 / self.h)
        lam, U = np.linalg.eigh(K)
        lam = np.maximum(lam, 0)
        self.lam, self.U = lam, U
        n = len(y)
        yr = U.T @ y; xr = U.T @ np.ones(n)

        def neg_reml(logd):
            dlt = np.exp(logd)
            h = lam + dlt
            xhx = np.sum(xr * xr / h); beta = np.sum(xr * yr / h) / xhx
            r = yr - xr * beta
            q = np.sum(r * r / h)
            s2g = q / (n - 1)
            return 0.5 * ((n - 1) * np.log(s2g) + np.sum(np.log(h)) + np.log(xhx))

        grid = np.linspace(-6, 6, 49)
        vals = [neg_reml(g) for g in grid]
        g0 = grid[int(np.argmin(vals))]
        res = minimize_scalar(neg_reml, bounds=(g0 - 0.25, g0 + 0.25), method="bounded")
        dlt = float(np.exp(res.x))
        h = lam + dlt
        xhx = np.sum(xr * xr / h); beta = np.sum(xr * yr / h) / xhx
        r = yr - xr * beta
        s2g = np.sum(r * r / h) / (n - 1)
        self.delta, self.beta, self.s2g, self.s2e = dlt, float(beta), float(s2g), float(dlt * s2g)
        self.h_eig = h
        self.alpha = U @ (r / h)              # (K + dI)^-1 (y - 1 beta)
        self.Kinv1 = U @ (xr / h)             # (K + dI)^-1 1
        self.one_Kinv1 = float(xhx)
        self.n = n
        return self

    # ---------- predict ----------
    def _ktest(self, X):
        Zt = self._center(np.asarray(X, np.float64))
        return self._kern(Zt, self.Ztr), self._kern(Zt, diag=True), Zt

    def predict(self, X, return_pev=False):
        Kt, ktt, _ = self._ktest(X)
        pred = self.beta + Kt @ self.alpha
        if not return_pev:
            return pred
        A = Kt @ self.U                        # k_t' U
        quad = np.sum(A * A / self.h_eig, 1)   # k_t'(K+dI)^-1 k_t
        b = Kt @ self.Kinv1                    # k_t'(K+dI)^-1 1
        pev = self.s2g * (ktt - quad + b * b / self.one_Kinv1)
        return pred, np.maximum(pev, 0.0)

    def predictive_sd(self, X):
        _, pev = self.predict(X, return_pev=True)
        return np.sqrt(pev + self.s2e)

    def max_relationship(self, X):
        """Max VanRaden relationship of each test individual to the training set (G kernel)."""
        Zt = self._center(np.asarray(X, np.float64))
        return (Zt @ self.Ztr.T / self.c).max(1)
