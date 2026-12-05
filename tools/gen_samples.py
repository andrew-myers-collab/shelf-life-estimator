"""Write the synthetic sample files. Usage: python tools/gen_samples.py [OUT_DIR]"""
import json
import os
import random
import sys

TIMES = [0, 3, 6, 9, 12, 18, 24]
BATCHES = ["DEMO-B1", "DEMO-B2", "DEMO-B3"]

SPEC = {"attributes": {
    "ASSAY": {"unit": "% label claim", "lower": 95.0, "upper": 105.0, "trend": "decrease"},
    "IMP-A": {"unit": "%", "upper": 0.50, "trend": "increase"},
    "PH": {"unit": "pH units", "lower": 6.0, "upper": 7.5, "trend": "either"},
}}


def series(rng, rows, attr, batch, intercept, slope, sd, digits):
    for t in TIMES:
        v = intercept + slope * t + rng.gauss(0.0, sd)
        rows.append((batch, attr, t, f"{round(v, digits):.{digits}f}"))


def write_csv(path, rows):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("batch,attribute,time_months,value\n")
        for b, a, t, v in rows:
            fh.write(f"{b},{a},{t},{v}\n")


def main(out_dir):
    os.makedirs(out_dir, exist_ok=True)
    rng = random.Random(84)
    # Draw order PH, IMP-A, ASSAY; the file lists ASSAY first.
    ph, imp, assay = [], [], []
    for b in BATCHES:  # flat -> no crossing, capped
        series(rng, ph, "PH", b, 6.80, 0.0, 0.02, 2)
    for b, a0 in zip(BATCHES, (0.05, 0.10, 0.15)):  # same slope, other intercepts -> common-slope
        series(rng, imp, "IMP-A", b, a0, 0.012, 0.01, 2)
    for b in BATCHES:  # same slope, same intercept -> pooled
        series(rng, assay, "ASSAY", b, 100.3, -0.15, 0.25, 1)
    rows = assay + imp + ph
    write_csv(os.path.join(out_dir, "study.csv"), rows)

    sep = []
    for b, slope in zip(BATCHES, (-0.15, -0.15, -0.30)):  # one batch twice the slope -> separate
        series(rng, sep, "ASSAY", b, 100.3, slope, 0.25, 1)
    write_csv(os.path.join(out_dir, "study_separate.csv"), sep)

    write_csv(os.path.join(out_dir, "bad.csv"), rows[:6] + [("DEMO-B1", "ASSAY", -3, "100.0")])

    with open(os.path.join(out_dir, "spec.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(SPEC, fh, indent=2)
        fh.write("\n")


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "samples"))
