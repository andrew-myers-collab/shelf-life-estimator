"""Poolability of batches by analysis of covariance (ANCOVA)."""
from .dist import f_sf
from .regress import fit_common_slope, fit_full, fit_pooled


def _f_test(sse_small, sse_big, d1, sse_den, d2):
    # F test of the extra sum of squares; handle an exact fit (SSE = 0).
    num = max(sse_big - sse_small, 0.0) / d1
    if sse_den <= 0:
        return (float("inf"), 0.0) if num > 0 else (0.0, 1.0)
    f = num / (sse_den / d2)
    return f, f_sf(f, d1, d2)


def poolability(groups, alpha=0.25):
    """Return the ANCOVA table and the chosen model for {batch: (xs, ys)}."""
    k = len(groups)
    pooled = fit_pooled(groups)
    out = {"k": k, "alpha_pool": alpha, "pooled": pooled,
           "p_slope": None, "p_intercept": None, "F_slope": None, "F_intercept": None}
    if k == 1:
        out.update(model="single", full=None, common=None)
        return out
    full = fit_full(groups)
    common = fit_common_slope(groups)
    out.update(full=full, common=common)
    out["F_slope"], out["p_slope"] = _f_test(
        full["sse"], common["sse"], k - 1, full["sse"], full["df"])
    if out["p_slope"] < alpha:
        out["model"] = "separate"
        return out
    out["F_intercept"], out["p_intercept"] = _f_test(
        common["sse"], pooled["sse"], k - 1, common["sse"], common["df"])
    out["model"] = "common-slope" if out["p_intercept"] < alpha else "pooled"
    return out


def table_rows(res):
    """Rows (source, SS, df, MS, F, p) for printing."""
    if res["model"] == "single":
        return []
    k = res["k"]
    full, common, pooled = res["full"], res["common"], res["pooled"]
    rows = [("slopes", common["sse"] - full["sse"], k - 1, res["F_slope"], res["p_slope"])]
    if res["p_intercept"] is not None:
        rows.append(("intercepts", pooled["sse"] - common["sse"], k - 1,
                     res["F_intercept"], res["p_intercept"]))
    rows.append(("residual (separate)", full["sse"], full["df"], None, None))
    rows.append(("residual (common slope)", common["sse"], common["df"], None, None))
    rows.append(("residual (pooled)", pooled["sse"], pooled["df"], None, None))
    return [(src, ss, df, ss / df if df > 0 else None, f, p) for src, ss, df, f, p in rows]
