"""Least-squares fits: one line, common slope, and pooled."""
import math

from .data import InputError


def sums(xs, ys):
    """Return n, xbar, ybar, Sxx, Sxy, Syy."""
    n = len(xs)
    xbar = sum(xs) / n
    ybar = sum(ys) / n
    sxx = sum((x - xbar) ** 2 for x in xs)
    sxy = sum((x - xbar) * (y - ybar) for x, y in zip(xs, ys))
    syy = sum((y - ybar) ** 2 for y in ys)
    return n, xbar, ybar, sxx, sxy, syy


def fit_line(xs, ys):
    """Fit y = a + b x. Return a dict with the fit and its errors."""
    n, xbar, ybar, sxx, sxy, syy = sums(xs, ys)
    if n < 3 or sxx <= 0:
        raise InputError(f"a line fit needs 3 or more points at 2 or more times (n={n}), df <= 0")
    b = sxy / sxx
    a = ybar - b * xbar
    sse = max(sum((y - a - b * x) ** 2 for x, y in zip(xs, ys)), 0.0)
    df = n - 2
    s = math.sqrt(sse / df)
    return {
        "slope": b, "intercept": a, "n": n, "df": df, "sse": sse, "s": s,
        "xbar": xbar, "ybar": ybar, "sxx": sxx,
        "se_slope": s / math.sqrt(sxx),
        "se_intercept": s * math.sqrt(1.0 / n + xbar ** 2 / sxx),
    }


def fit_full(groups):
    """Separate slopes and intercepts. groups = {batch: (xs, ys)}."""
    fits = {b: fit_line(xs, ys) for b, (xs, ys) in groups.items()}
    n = sum(f["n"] for f in fits.values())
    sse = sum(f["sse"] for f in fits.values())
    return {"fits": fits, "sse": sse, "df": n - 2 * len(groups), "n": n}


def fit_common_slope(groups):
    """One slope, one intercept per batch."""
    stats = {b: sums(xs, ys) for b, (xs, ys) in groups.items()}
    sxx = sum(st[3] for st in stats.values())
    if sxx <= 0:
        raise InputError("common-slope fit needs time spread inside batches, df <= 0")
    b = sum(st[4] for st in stats.values()) / sxx
    intercepts, info = {}, {}
    sse = 0.0
    for batch, (xs, ys) in groups.items():
        n_i, xbar, ybar = stats[batch][:3]
        a = ybar - b * xbar
        intercepts[batch] = a
        info[batch] = {"n": n_i, "xbar": xbar}
        sse += sum((y - a - b * x) ** 2 for x, y in zip(xs, ys))
    n = sum(st[0] for st in stats.values())
    df = n - len(groups) - 1
    if df <= 0:
        raise InputError("common-slope fit has df <= 0")
    return {"slope": b, "intercepts": intercepts, "batch": info, "sxx": sxx,
            "sse": sse, "df": df, "n": n, "s": math.sqrt(sse / df)}


def fit_pooled(groups):
    """One line through all points of all batches."""
    xs = [x for g in groups.values() for x in g[0]]
    ys = [y for g in groups.values() for y in g[1]]
    return fit_line(xs, ys)
