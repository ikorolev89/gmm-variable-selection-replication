"""Compare regenerated rows by key and printed tables/plot series exactly."""
import csv
from math import isclose, isfinite
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
KEYS = {
    "rankings.csv": ("design", "T", "multiplier", "method"),
    "paired.csv": ("design", "T", "multiplier", "method", "reference"),
    "overlap.csv": ("design", "eta", "method"),
    "overlap_pairs.csv": ("design", "eta", "method", "reference"),
    "grid/summary.csv": ("design", "grid"),
    "grid/paired.csv": ("design", "grid", "method", "reference"),
    "grid/grid_endpoints.csv": ("design", "grid"),
}
INTEGERS = {"draws", "capped", "capped_draws", "different_draws", "correct", "rank",
            "mask_diffs_vs_512", "mask_diffs_vs_2197", "new", "saved", "combinations"}
FREQUENCIES = {"exact", "omission", "extra", "empty", "full", "available",
               "agree", "omit", "bic_exact_pct", "bic_omitted_pct", "bic_extra_pct"}


def read(path, keys):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        rows = {}
        for row in reader:
            key = tuple(row[k] for k in keys)
            if key in rows:
                raise ValueError(f"Duplicate key {key} in {path}")
            rows[key] = row
        return rows, set(reader.fieldnames)


def compare(name, source):
    refs, schema = read(ROOT / "reference" / name, KEYS[name])
    fresh, fields = read(source / name, KEYS[name])
    if fields != schema or fresh.keys() != refs.keys():
        raise ValueError(f"{name}: inconsistent fields {schema ^ fields} or "
                         f"missing/extra records {set(fresh) ^ set(refs)}")
    worst = 0.
    for key, row in refs.items():
        for field, old in row.items():
            new = fresh[key][field]
            if old == new:
                continue
            # Exact count/rank checks. Decimal rates can have round-off when
            # converted from the percentage scale used in the original archive.
            try:
                a, b = float(old), float(new)
            except (TypeError, ValueError):
                raise ValueError(f"{name} {key}, {field}: {old} vs {new}") from None
            worst = max(worst, abs(a - b))
            if field in INTEGERS:
                ok = a == b
            elif field in FREQUENCIES:
                ok = abs(a - b) <= 1e-12
            else:
                ok = isclose(a, b, abs_tol=1e-10, rel_tol=1e-8)
            if not (ok and isfinite(a) and isfinite(b)):
                raise ValueError(f"{name} {key}, {field}: expected {old}, got {new}")
    return len(fresh), worst


def main():
    out = Path(sys.argv[1])
    if len(sys.argv) == 3:
        total = 0
        for filename in KEYS:
            count, diff = compare(filename, Path(sys.argv[2]))
            print(f"{filename}: {count} rows, largest absolute difference {diff:.3g}")
            total += count
        print(f"Compared all {total:,} rows against the original numerical summaries.")
    for name in ("signal1", "signal2", "signal_criteria", "elastic_grids", "signal_pairs", "overlap"):
        target = ROOT / "expected" / (name + ".tex")
        result = out / "tables" / target.name
        if target.read_text() != result.read_text():
            raise ValueError(f"Display mismatch: compare {result} with {target}")
    print("All five numerical tables and the Figure D.1 series match at the printed precision.")


if __name__ == "__main__":
    main()
