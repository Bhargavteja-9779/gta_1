import numpy as np
from src.models.gblup import KernelBLUP


def _data(n=120, p=300, seed=1):
    rng = np.random.default_rng(seed)
    X = rng.binomial(2, rng.uniform(0.1, 0.9, p), size=(n, p)).astype(float)
    b = rng.normal(0, 0.1, p)
    y = (X - X.mean(0)) @ b + rng.normal(0, 1, n) + 5
    return X, y


def test_pred_and_pev_match_brute_force():
    X, y = _data()
    tr, te = slice(0, 100), slice(100, 120)
    m = KernelBLUP("G").fit(X[tr], y[tr])
    pred, pev = m.predict(X[te], return_pev=True)
    Z = X[tr] - X[tr].mean(0); Zt = X[te] - X[tr].mean(0)
    K = Z @ Z.T / m.c; Kt = Zt @ Z.T / m.c; ktt = np.sum(Zt * Zt, 1) / m.c
    V = m.s2g * (K + m.delta * np.eye(100)); Vi = np.linalg.inv(V); one = np.ones(100)
    beta = (one @ Vi @ y[tr]) / (one @ Vi @ one)
    P = Vi - np.outer(Vi @ one, one @ Vi) / (one @ Vi @ one)
    g = m.s2g * Kt @ Vi @ (y[tr] - beta)
    pev_bf = m.s2g * ktt - m.s2g ** 2 * np.einsum("ij,jk,ik->i", Kt, P, Kt)
    assert np.allclose(beta, m.beta, atol=1e-6)
    assert np.allclose(pred, beta + g, atol=1e-6)
    assert np.allclose(pev, pev_bf, atol=1e-6)


def test_reml_recovers_heritability_roughly():
    rng = np.random.default_rng(0)
    n, p = 800, 1000
    X = rng.binomial(2, 0.5, size=(n, p)).astype(float)
    b = rng.normal(0, 1, p); g = (X - X.mean(0)) @ b; g = g / g.std()
    y = g + rng.normal(0, 1, n)  # h2 = 0.5
    m = KernelBLUP("G").fit(X, y)
    h2 = m.s2g / (m.s2g + m.s2e)
    assert 0.3 < h2 < 0.7


def test_rbf_runs_and_pev_positive():
    X, y = _data()
    m = KernelBLUP("rbf").fit(X[:100], y[:100])
    p, v = m.predict(X[100:], return_pev=True)
    assert np.all(np.isfinite(p)) and np.all(v >= 0)
