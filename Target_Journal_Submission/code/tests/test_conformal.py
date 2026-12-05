import numpy as np
from src.conformal.methods import weighted_upper_quantile, conformal_quantile, make_folds, intervals_for_split, group_weights
from src.models.predictors import GBLUP


def test_weighted_quantile_reduces_to_classical():
    rng = np.random.default_rng(0)
    s = rng.normal(size=99)
    q1 = weighted_upper_quantile(s[None, :], np.ones(99), 0.1)[0]
    assert q1 == conformal_quantile(s, 0.1)


def test_weighted_quantile_inf_when_too_few():
    assert np.isinf(weighted_upper_quantile(np.arange(5.0)[None, :], np.ones(5), 0.1)[0])


def test_group_folds_are_group_disjoint():
    g = np.repeat(np.arange(12), 10)
    f, K = make_folds(g, 5, "group", np.random.default_rng(1))
    for gg in range(12):
        assert len(np.unique(f[g == gg])) == 1
    assert K == 5


def test_group_weights_equalise_groups():
    g = np.array([0] * 10 + [1] * 2)
    w = group_weights(g)
    assert np.isclose(w[g == 0].sum(), w[g == 1].sum())


def test_coverage_exchangeable_simulation():
    rng = np.random.default_rng(3)
    n, p = 600, 400
    X = rng.binomial(2, 0.5, size=(n, p)).astype(float)
    y = (X - X.mean(0)) @ rng.normal(0, 0.05, p) + rng.normal(0, 1, n)
    g = rng.integers(0, 20, n)
    cov = {}
    for rep in range(3):
        perm = rng.permutation(n); tr, te = perm[:450], perm[450:]
        out = intervals_for_split(X[tr], y[tr], g[tr], X[te], GBLUP, seed=rep, alphas=(0.1,))
        for (mname, a), (lo, hi) in out["bounds"].items():
            cov.setdefault(mname, []).append(np.mean((y[te] >= lo) & (y[te] <= hi)))
    for k, v in cov.items():
        assert 0.8 < np.mean(v) < 0.98, (k, np.mean(v))
