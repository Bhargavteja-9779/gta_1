"""Interval evaluation metrics (computed per repeat over all test candidates of that repeat)."""
import numpy as np


def interval_score(y, lo, hi, alpha):
    return (hi - lo) + (2 / alpha) * np.maximum(lo - y, 0) + (2 / alpha) * np.maximum(y - hi, 0)


def summarise(y, lo, hi, alpha, rmax, groups, sd_y):
    cov = (y >= lo) & (y <= hi)
    width = hi - lo
    finite = np.isfinite(width)
    q = np.quantile(rmax, [0.2, 0.8])
    low, high = rmax <= q[0], rmax >= q[1]
    gcov = np.array([cov[groups == g].mean() for g in np.unique(groups)])
    isc = interval_score(y, lo, hi, alpha)
    return dict(
        coverage=float(cov.mean()),
        cov_gap=float(abs(cov.mean() - (1 - alpha))),
        cov_lowrel=float(cov[low].mean()),
        cov_highrel=float(cov[high].mean()),
        cov_gradient=float(cov[high].mean() - cov[low].mean()),
        group_cov_sd=float(gcov.std()),
        frac_groups_under=float(np.mean(gcov < (1 - alpha) - 0.10)),
        width=float(np.mean(width[finite]) / sd_y) if finite.any() else np.inf,
        width_median=float(np.median(width) / sd_y),
        frac_infinite=float(1 - finite.mean()),
        interval_score=float(np.mean(isc[np.isfinite(isc)]) / sd_y) if np.isfinite(isc).any() else np.inf,
        n=int(len(y)),
    )
