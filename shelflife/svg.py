"""Plot data, mean lines, confidence bounds and limits as SVG."""
import os
import re
from xml.sax.saxutils import escape

from .estimate import bound

W, H, L, R, T, B = 640, 400, 60, 20, 30, 45
COLORS = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]


def render(result):
    p = result["_plot"]
    groups, lines, sides = p["groups"], p["lines"], p["sides"]
    x_max = result["shelf_life_months"] or 0
    x_max = max([x for xs, _ in groups.values() for x in xs] + [x_max, result["crossing_months"] or 0])
    x_max = max(x_max * 1.1, 1.0)
    ys = [y for _, v in groups.values() for y in v] + [lim for _, lim in sides]
    curves = []
    for i, ln in enumerate(lines):
        col = COLORS[i % len(COLORS)]
        xs = [x_max * k / 100 for k in range(101)]
        curves.append((col, "", [(x, ln["a"] + ln["b"] * x) for x in xs]))
        for side, _ in sides:
            curves.append((col, "4 3", [(x, bound(ln, x, side)) for x in xs]))
    for _, _, pts in curves:
        ys += [y for _, y in pts]
    y_lo, y_hi = min(ys), max(ys)
    pad = (y_hi - y_lo) * 0.05 or 1.0
    y_lo, y_hi = y_lo - pad, y_hi + pad

    def px(x):
        return L + (W - L - R) * x / x_max

    def py(y):
        return T + (H - T - B) * (y_hi - y) / (y_hi - y_lo)

    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
           f'viewBox="0 0 {W} {H}" font-family="sans-serif" font-size="11">',
           f'<rect width="{W}" height="{H}" fill="white"/>',
           f'<text x="{L}" y="18" font-size="13">{escape(result["attribute"])}: model '
           f'{escape(result["model"])}, shelf life {result["shelf_life_months"]} months '
           f'(estimated by this method)</text>',
           f'<line x1="{L}" y1="{H - B}" x2="{W - R}" y2="{H - B}" stroke="black"/>',
           f'<line x1="{L}" y1="{T}" x2="{L}" y2="{H - B}" stroke="black"/>',
           f'<text x="{(L + W - R) / 2}" y="{H - 10}" text-anchor="middle">time (months)</text>']
    for k in range(6):
        x = x_max * k / 5
        y = y_lo + (y_hi - y_lo) * k / 5
        out.append(f'<text x="{px(x):.1f}" y="{H - B + 15}" text-anchor="middle">{x:.0f}</text>')
        out.append(f'<text x="{L - 5}" y="{py(y) + 4:.1f}" text-anchor="end">{y:.3g}</text>')
    for _, lim in sides:
        out.append(f'<line x1="{L}" y1="{py(lim):.1f}" x2="{W - R}" y2="{py(lim):.1f}" '
                   f'stroke="black" stroke-dasharray="8 4"/>')
        out.append(f'<text x="{W - R}" y="{py(lim) - 4:.1f}" text-anchor="end">limit {lim:g}</text>')
    for col, dash, pts in curves:
        d = " ".join(f"{px(x):.1f},{py(y):.1f}" for x, y in pts)
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        out.append(f'<polyline points="{d}" fill="none" stroke="{col}"{extra}/>')
    for i, (batch, (xs, vs)) in enumerate(groups.items()):
        col = COLORS[i % len(COLORS)]
        for x, y in zip(xs, vs):
            out.append(f'<circle cx="{px(x):.1f}" cy="{py(y):.1f}" r="3" fill="{col}"/>')
        out.append(f'<text x="{L + 10}" y="{T + 14 * (i + 1)}" fill="{col}">{escape(batch)}</text>')
    if result["crossing_months"] is not None:
        cx = px(result["crossing_months"])
        out.append(f'<line x1="{cx:.1f}" y1="{T}" x2="{cx:.1f}" y2="{H - B}" stroke="gray"/>')
    out.append("</svg>")
    return "\n".join(out) + "\n"


def write(results, directory):
    os.makedirs(directory, exist_ok=True)
    paths = []
    for r in results:
        name = re.sub(r"[^A-Za-z0-9_.-]", "_", r["attribute"]) + ".svg"
        path = os.path.join(directory, name)
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(render(r))
        paths.append(path)
    return paths
