"""Command line: estimate, poolability, fit."""
import argparse
import sys

from . import report, svg
from .data import InputError, attributes_in, groups_for, load_spec, load_study
from .estimate import estimate_attribute, fit_batch, has_estimate
from .pool import poolability


def build_parser():
    p = argparse.ArgumentParser(prog="shelflife",
                                description="Shelf life estimate from stability data (linear model).")
    sub = p.add_subparsers(dest="command", required=True)

    e = sub.add_parser("estimate", help="estimate shelf life per attribute")
    e.add_argument("study")
    e.add_argument("--spec", required=True)
    e.add_argument("--attribute")
    e.add_argument("--confidence", type=float, default=0.95)
    e.add_argument("--alpha-pool", type=float, default=0.25)
    cap = e.add_mutually_exclusive_group()
    cap.add_argument("--max-months", type=float)
    cap.add_argument("--no-cap", action="store_true")
    e.add_argument("--format", choices=["text", "json", "csv"], default="text")
    e.add_argument("--svg", metavar="DIR")

    q = sub.add_parser("poolability", help="ANCOVA table and chosen model")
    q.add_argument("study")
    q.add_argument("--attribute", required=True)
    q.add_argument("--alpha-pool", type=float, default=0.25)
    q.add_argument("--format", choices=["text", "json"], default="text")

    f = sub.add_parser("fit", help="fit one batch")
    f.add_argument("study")
    f.add_argument("--attribute", required=True)
    f.add_argument("--batch", required=True)
    return p


def _estimate(a):
    rows = load_study(a.study)
    spec = load_spec(a.spec)
    attrs = [a.attribute] if a.attribute else attributes_in(rows)
    for name in attrs:
        if name not in spec:
            raise InputError(f"attribute {name} is not in the spec")
    results = [estimate_attribute(name, groups_for(rows, name), spec[name], a.confidence,
                                  a.alpha_pool, a.max_months, a.no_cap) for name in attrs]
    writer = {"text": report.estimate_text, "json": report.estimate_json,
              "csv": report.estimate_csv}[a.format]
    sys.stdout.write(writer(results))
    if a.svg:
        for path in svg.write(results, a.svg):
            sys.stderr.write(f"wrote {path}\n")
    return 0 if all(has_estimate(r) for r in results) else 1


def _poolability(a):
    if not 0.0 < a.alpha_pool < 1.0:
        raise InputError(f"alpha-pool {a.alpha_pool} is outside (0, 1)")
    groups = groups_for(load_study(a.study), a.attribute)
    res = poolability(groups, a.alpha_pool)
    out = report.pool_json if a.format == "json" else report.pool_text
    sys.stdout.write(out(a.attribute, res))
    return 0


def _fit(a):
    groups = groups_for(load_study(a.study), a.attribute)
    sys.stdout.write(report.fit_text(a.attribute, a.batch, fit_batch(groups, a.batch)))
    return 0


def main(argv=None):
    a = build_parser().parse_args(argv)
    try:
        return {"estimate": _estimate, "poolability": _poolability, "fit": _fit}[a.command](a)
    except InputError as exc:
        sys.stderr.write(f"{exc}\n")
        return 2
