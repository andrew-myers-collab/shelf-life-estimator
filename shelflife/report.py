"""Text, JSON and CSV output."""
import csv
import io
import json

from .pool import table_rows

CSV_FIELDS = ["attribute", "model", "limiting_batch", "n", "df", "slope", "s", "t_crit",
              "bound_side", "limit", "crossing_months", "shelf_life_months", "capped",
              "p_slope", "p_intercept", "findings"]


def _unit(result):
    word = (result.get("unit") or "").split()
    return f"{word[0] if word else 'units'}/month"


def _limit(limit):
    return "/".join(f"{v:.1f}" for v in limit) if isinstance(limit, list) else f"{limit:.1f}"


def _p(v):
    return "not tested" if v is None else f"{v:.4f}"


def text_line(r):
    parts = [r["attribute"], f"model={r['model']}", f"slope={r['slope']:.3f} {_unit(r)}",
             f"bound={r['bound_side']}", f"limit {_limit(r['limit'])}"]
    codes = {f["code"] for f in r["findings"]}
    if "SLE020" in codes:
        parts += ["bound outside limit at time 0", "no shelf life"]
    elif r["crossing_months"] is None:
        parts.append(f"no crossing within {r['max_search_months']:g} months")
        parts.append("no shelf life" if r["shelf_life_months"] is None
                     else f"shelf life {r['shelf_life_months']} months (capped)")
    else:
        parts.append(f"crossing {r['crossing_months']:.1f} months")
        parts.append(f"shelf life {r['shelf_life_months']} months" + (" (capped)" if r["capped"] else ""))
    return "  ".join(parts)


def shortest(results):
    done = [r for r in results if r["shelf_life_months"] is not None]
    return min(done, key=lambda r: r["shelf_life_months"]) if done else None


def estimate_text(results):
    out = [text_line(r) for r in results]
    for r in results:
        out.append("")
        lim = f", limiting batch {r['limiting_batch']}" if r["limiting_batch"] else ""
        out.append(f"{r['attribute']}: model {r['model']}  p_slope={_p(r['p_slope'])}  "
                   f"p_intercept={_p(r['p_intercept'])}  n={r['n']}  df={r['df']}  "
                   f"s={r['s']:.4g}  t={r['t_crit']:.3f}{lim}")
        out.append(f"  batches: {', '.join(r['batches'])}")
        for f in r["findings"]:
            out.append(f"  {f['code']} {f['level']}: {f['message']}")
    out.append("")
    best = shortest(results)
    if best:
        out.append(f"shelf life (shortest): {best['shelf_life_months']} months, "
                   f"limited by {best['attribute']}")
    missing = [r["attribute"] for r in results if r["shelf_life_months"] is None]
    if missing:
        out.append(f"no estimate for: {', '.join(missing)}")
    out.append("Estimated by this method; the result is a statistical estimate "
               "for review by a qualified person.")
    return "\n".join(out) + "\n"


def public(r):
    return {k: v for k, v in r.items() if not k.startswith("_")}


def estimate_json(results):
    best = shortest(results)
    doc = {"results": [public(r) for r in results],
           "shelf_life_months": best["shelf_life_months"] if best else None,
           "limiting_attribute": best["attribute"] if best else None,
           "note": "Estimated by this method, for review by a qualified person."}
    return json.dumps(doc, indent=2, sort_keys=True) + "\n"


def estimate_csv(results):
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(CSV_FIELDS)
    for r in results:
        row = []
        for k in CSV_FIELDS:
            v = r[k]
            if k == "findings":
                v = ";".join(f["code"] for f in v)
            elif k == "limit" and isinstance(v, list):
                v = "/".join(f"{x:g}" for x in v)
            elif isinstance(v, float):
                v = f"{v:.6g}"
            elif v is None:
                v = ""
            row.append(v)
        w.writerow(row)
    return buf.getvalue()


def _fmt(v, spec):
    return "" if v is None else format(v, spec)


def pool_text(attribute, res):
    out = [f"{attribute}: poolability by ANCOVA, alpha_pool={res['alpha_pool']}, batches={res['k']}"]
    if res["model"] == "single":
        out.append("one batch: no poolability test")
    else:
        out.append(f"{'source':<26}{'SS':>12}{'df':>5}{'MS':>12}{'F':>10}{'p':>9}")
        for src, ss, df, ms, f, p in table_rows(res):
            out.append(f"{src:<26}{ss:>12.5g}{df:>5}{_fmt(ms, '>12.5g'):>12}"
                       f"{_fmt(f, '>10.3f'):>10}{_fmt(p, '>9.4f'):>9}")
    out.append(f"model: {res['model']}")
    return "\n".join(out) + "\n"


def pool_json(attribute, res):
    doc = {"attribute": attribute, "model": res["model"], "alpha_pool": res["alpha_pool"],
           "batches": res["k"], "p_slope": res["p_slope"], "p_intercept": res["p_intercept"],
           "F_slope": res["F_slope"], "F_intercept": res["F_intercept"],
           "table": [dict(zip(("source", "ss", "df", "ms", "F", "p"), row)) for row in table_rows(res)]}
    return json.dumps(doc, indent=2, sort_keys=True) + "\n"


def fit_text(attribute, batch, f):
    return (f"{attribute} {batch}\n"
            f"slope      {f['slope']:.6g}  (SE {f['se_slope']:.4g})\n"
            f"intercept  {f['intercept']:.6g}  (SE {f['se_intercept']:.4g})\n"
            f"residual SD {f['s']:.4g}\n"
            f"n {f['n']}  df {f['df']}\n")
