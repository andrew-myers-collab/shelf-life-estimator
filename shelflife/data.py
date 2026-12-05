"""Read and check the study CSV and the specification JSON."""
import csv
import json
import math

COLUMNS = ("batch", "attribute", "time_months", "value")
TRENDS = ("decrease", "increase", "either")


class InputError(Exception):
    """SLE090: the input cannot be used."""

    def __init__(self, message):
        super().__init__(f"SLE090 {message}")


def _number(text, field, line):
    try:
        v = float(text)
    except (TypeError, ValueError):
        raise InputError(f"line {line}: {field} {text!r} is not a number")
    if not math.isfinite(v):
        raise InputError(f"line {line}: {field} {text!r} is not a finite number")
    return v


def load_study(path):
    """Return a list of (batch, attribute, time_months, value)."""
    try:
        with open(path, newline="", encoding="utf-8-sig") as fh:
            reader = csv.DictReader(fh)
            header = [h.strip() for h in (reader.fieldnames or [])]
            missing = [c for c in COLUMNS if c not in header]
            if missing:
                raise InputError(f"{path}: missing column(s) {', '.join(missing)}")
            reader.fieldnames = header
            rows = []
            for line, rec in enumerate(reader, start=2):
                batch = (rec["batch"] or "").strip()
                attr = (rec["attribute"] or "").strip()
                if not batch or not attr:
                    raise InputError(f"line {line}: empty batch or attribute")
                t = _number(rec["time_months"], "time_months", line)
                if t < 0:
                    raise InputError(f"line {line}: negative time_months {t:g}")
                rows.append((batch, attr, t, _number(rec["value"], "value", line)))
    except OSError as exc:
        raise InputError(f"cannot read {path}: {exc}")
    if not rows:
        raise InputError(f"{path}: no data rows")
    return rows


def load_spec(path):
    """Return the 'attributes' dict of the specification, checked."""
    try:
        with open(path, encoding="utf-8-sig") as fh:
            spec = json.load(fh)
    except (OSError, ValueError) as exc:
        raise InputError(f"cannot read spec {path}: {exc}")
    attrs = spec.get("attributes") if isinstance(spec, dict) else None
    if not isinstance(attrs, dict) or not attrs:
        raise InputError("spec must have a non-empty 'attributes' object")
    for name, a in attrs.items():
        check_spec_entry(name, a)
    return attrs


def check_spec_entry(name, a):
    if not isinstance(a, dict):
        raise InputError(f"spec {name}: entry must be an object")
    trend = a.get("trend")
    if trend not in TRENDS:
        raise InputError(f"spec {name}: trend must be one of {', '.join(TRENDS)}")
    for key in ("lower", "upper"):
        if key in a and not (isinstance(a[key], (int, float)) and math.isfinite(a[key])):
            raise InputError(f"spec {name}: {key} must be a number")
    if trend == "decrease" and "lower" not in a:
        raise InputError(f"spec {name}: trend decrease needs a lower limit")
    if trend == "increase" and "upper" not in a:
        raise InputError(f"spec {name}: trend increase needs an upper limit")
    if trend == "either" and "lower" not in a and "upper" not in a:
        raise InputError(f"spec {name}: trend either needs a lower or upper limit")
    if "lower" in a and "upper" in a and a["lower"] >= a["upper"]:
        raise InputError(f"spec {name}: lower must be less than upper")


def groups_for(rows, attribute):
    """Return {batch: (xs, ys)} for one attribute, batches in first-seen order."""
    groups = {}
    for batch, attr, t, v in rows:
        if attr == attribute:
            xs, ys = groups.setdefault(batch, ([], []))
            xs.append(t)
            ys.append(v)
    if not groups:
        raise InputError(f"attribute {attribute} has no data")
    return groups


def attributes_in(rows):
    seen = []
    for _, attr, _, _ in rows:
        if attr not in seen:
            seen.append(attr)
    return seen
