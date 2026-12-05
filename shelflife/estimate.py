"""Shelf life from the one-sided confidence bound of the mean regression line."""
import math

from .data import InputError
from .dist import t_ppf
from .pool import poolability
from .regress import fit_line, fit_pooled

STEP = 0.01
BISECT_TOL = 1e-4


def finding(code, level, message):
    return {"code": code, "level": level, "message": message}


def bound(line, x, side):
    """One-sided confidence bound of the mean line at time x."""
    yhat = line["a"] + line["b"] * x
    se = line["s"] * math.sqrt(1.0 / line["n"] + (x - line["xbar"]) ** 2 / line["sxx"])
    return yhat - line["t"] * se if side == "lower" else yhat + line["t"] * se


def _gap(line, x, side, limit):
    # Positive while the bound is inside the limit.
    b = bound(line, x, side)
    return b - limit if side == "lower" else limit - b


def crossing(line, side, limit, max_search):
    """Return ('outside0', 0.0), ('cross', x) or ('none', None)."""
    if _gap(line, 0.0, side, limit) < 0:
        return "outside0", 0.0
    steps = int(round(max_search / STEP))
    prev = 0.0
    for i in range(0, steps + 1):
        x = min(i * STEP, max_search)
        if _gap(line, x, side, limit) <= 0:
            if i == 0:
                return "cross", 0.0
            lo, hi = prev, x
            while hi - lo > BISECT_TOL:
                mid = 0.5 * (lo + hi)
                if _gap(line, mid, side, limit) <= 0:
                    hi = mid
                else:
                    lo = mid
            return "cross", 0.5 * (lo + hi)
        prev = x
    return "none", None


def sides_for(spec):
    trend = spec["trend"]
    if trend == "decrease":
        return [("lower", spec["lower"])]
    if trend == "increase":
        return [("upper", spec["upper"])]
    return [(side, spec[side]) for side in ("lower", "upper") if side in spec]


def _lines(model, groups, res, used, t_of):
    """Build the line(s) whose bound gives the shelf life."""
    if model in ("single", "pooled"):
        f = fit_line(*groups[used[0]]) if model == "single" else fit_pooled({b: groups[b] for b in used})
        name = used[0] if model == "single" else "pooled"
        return [{"batch": name, "a": f["intercept"], "b": f["slope"], "s": f["s"], "df": f["df"],
                 "n": f["n"], "xbar": f["xbar"], "sxx": f["sxx"], "t": t_of(f["df"])}]
    if model == "common-slope":
        c = res["common"]
        return [{"batch": b, "a": c["intercepts"][b], "b": c["slope"], "s": c["s"], "df": c["df"],
                 "n": c["batch"][b]["n"], "xbar": c["batch"][b]["xbar"], "sxx": c["sxx"],
                 "t": t_of(c["df"])} for b in used]
    out = []
    for b in used:
        f = res["full"]["fits"][b]
        out.append({"batch": b, "a": f["intercept"], "b": f["slope"], "s": f["s"], "df": f["df"],
                    "n": f["n"], "xbar": f["xbar"], "sxx": f["sxx"], "t": t_of(f["df"])})
    return out


def estimate_attribute(attribute, groups, spec, confidence=0.95, alpha_pool=0.25,
                       max_months=None, no_cap=False):
    """Return the result dict for one attribute. groups = {batch: (xs, ys)}."""
    if not 0.5 < confidence < 0.999:
        raise InputError(f"confidence {confidence} is outside (0.5, 0.999)")
    if not 0.0 < alpha_pool < 1.0:
        raise InputError(f"alpha-pool {alpha_pool} is outside (0, 1)")
    if max_months is not None and max_months <= 0:
        raise InputError("--max-months must be > 0")
    findings = []
    all_x = [x for xs, _ in groups.values() for x in xs]
    max_t = max(all_x)
    if max_t <= 0:
        raise InputError(f"{attribute}: all results are at time 0, df <= 0")
    max_search = 5.0 * max_t
    cap = None if no_cap else (max_months if max_months is not None else 2.0 * max_t)

    distinct = {b: len(set(xs)) for b, (xs, _) in groups.items()}
    short = [b for b in groups if distinct[b] < 3]
    eligible = [b for b in groups if distinct[b] >= 3]

    # Model choice.
    res = None
    if len(groups) == 1:
        model, used = "single", list(groups)
        findings.append(finding("SLE011", "info", "model single (one batch), no poolability test"))
    elif len(eligible) >= 2:
        res = poolability({b: groups[b] for b in eligible}, alpha_pool)
        model = res["model"]
        used = list(groups) if model == "pooled" else eligible
        pi = "not tested" if res["p_intercept"] is None else f"{res['p_intercept']:.4f}"
        findings.append(finding("SLE011", "info",
                                f"model {model} (p_slope={res['p_slope']:.4f}, p_intercept={pi}, "
                                f"alpha_pool={alpha_pool})"))
    else:
        model, used = "pooled", list(groups)
        findings.append(finding("SLE011", "info",
                                "model pooled: fewer than 2 batches with 3 or more time points, "
                                "no poolability test"))
    for b in short:
        where = "used in the pooled fit" if b in used else f"skipped in model {model}"
        if model == "single":
            where = "used as the only batch"
        findings.append(finding("SLE001", "warning",
                                f"batch {b} has {distinct[b]} distinct time point(s) (< 3); {where}"))

    t_cache = {}

    def t_of(df):
        if df <= 0:
            raise InputError(f"{attribute}: df <= 0")
        if df not in t_cache:
            t_cache[df] = t_ppf(confidence, df)
        return t_cache[df]

    lines = _lines(model, groups, res, used, t_of)

    # Data checks that do not stop the estimate.
    trend = spec["trend"]
    for ln in lines:
        if (trend == "decrease" and ln["b"] > 0) or (trend == "increase" and ln["b"] < 0):
            findings.append(finding("SLE002", "warning",
                                    f"slope {ln['b']:.4g} of {ln['batch']} is against trend {trend}"))
    sides = sides_for(spec)
    for b, (xs, ys) in groups.items():
        for x, y in zip(xs, ys):
            if x == 0 and any((s == "lower" and y < lim) or (s == "upper" and y > lim)
                              for s, lim in sides):
                findings.append(finding("SLE003", "info",
                                        f"batch {b} value {y:g} at time 0 is outside the limit"))

    # Crossing per line and side.
    hits = [(crossing(ln, s, lim, max_search), ln, s, lim) for ln in lines for s, lim in sides]
    outside = [h for h in hits if h[0][0] == "outside0"]
    crosses = [h for h in hits if h[0][0] == "cross"]
    if outside:
        pick = outside[0]
    elif crosses:
        pick = min(crosses, key=lambda h: h[0][1])
    else:
        pick = None

    shelf, capped, cross_x = None, False, None
    if pick is not None:
        ln, side, limit = pick[1], pick[2], pick[3]
    else:
        # No crossing: describe the line with the smallest margin at max_search.
        ln, side, limit = min(((h[1], h[2], h[3]) for h in hits),
                              key=lambda h: _gap(h[0], max_search, h[1], h[2]))
        if len(sides) == 2:
            side, limit = "both", [sides[0][1], sides[1][1]]
    if outside:
        findings.append(finding("SLE020", "error",
                                f"the {side} bound of {ln['batch']} is outside the limit {limit:g} "
                                "at time 0: no shelf life"))
    elif crosses:
        cross_x = pick[0][1]
        shelf = math.floor(cross_x)
        if cap is not None and math.floor(cap) < shelf:
            shelf, capped = math.floor(cap), True
            findings.append(finding("SLE010", "info",
                                    f"crossing {cross_x:.1f} months is beyond the cap; "
                                    f"shelf life capped at {shelf} months"))
    elif cap is not None:
        shelf, capped = math.floor(cap), True
        findings.append(finding("SLE010", "info",
                                f"no crossing within {max_search:g} months; "
                                f"shelf life capped at {shelf} months"))
    else:
        findings.append(finding("SLE021", "error",
                                f"no crossing within {max_search:g} months (--no-cap): no shelf life"))

    if model in ("single", "pooled"):
        intercepts = {ln["batch"]: ln["a"]}
    else:
        intercepts = {x["batch"]: x["a"] for x in lines}
    return {
        "attribute": attribute,
        "unit": spec.get("unit", ""),
        "model": model,
        "batches": used,
        "limiting_batch": None if model == "pooled" else ln["batch"],
        "n": sum(len(groups[b][0]) for b in used),
        "df": ln["df"],
        "slope": ln["b"],
        "intercepts": intercepts,
        "s": ln["s"],
        "t_crit": ln["t"],
        "confidence": confidence,
        "bound_side": side,
        "limit": limit,
        "crossing_months": cross_x,
        "shelf_life_months": shelf,
        "capped": capped,
        "cap_months": cap,
        "max_search_months": max_search,
        "p_slope": res["p_slope"] if res else None,
        "p_intercept": res["p_intercept"] if res else None,
        "findings": findings,
        "_plot": {"groups": groups, "lines": lines, "sides": sides},
    }


def has_estimate(result):
    return result["shelf_life_months"] is not None


def fit_batch(groups, batch):
    """Fit one batch alone (for the 'fit' command)."""
    if batch not in groups:
        raise InputError(f"batch {batch} has no data for this attribute")
    return fit_line(*groups[batch])
