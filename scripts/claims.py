#!/usr/bin/env python3
"""Check numerical statements outside the tables against full-run summaries.

Usage: python3 scripts/claims.py SUMMARY_DIR OUTPUT_DIR
Grid sensitivity (Appendix B.2) is checked with the grid tables separately.
"""

import argparse
import csv
from collections import Counter
from math import ceil, expm1, isclose, log, log10, sqrt
from pathlib import Path
from statistics import NormalDist

DESIGNS = (1, 2)
SCALES = (.25, .5, 1, 2)
N = 10_000
LABELS = {
    "full": "Unrestricted", "aic": "AIC", "bic": "BIC",
    "lasso": "Lasso", "post": "Refitted Lasso",
    "pen_bridge": "Bridge", "bridge": "Refitted bridge",
    "elastic": "Elastic net", "post_elastic": "Refitted elastic net",
}
REFITS = {"lasso": "post", "pen_bridge": "bridge", "elastic": "post_elastic"}


def read_summary(path, overlap=False, pairs=False):
    """Index estimates or direct comparisons by setting and method."""
    groups = {}
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            d = int(row["design"])
            key = (d, float(row["eta"])) if overlap else (d, int(row["T"]), float(row["multiplier"]))
            m = (row["method"], row["reference"]) if pairs else row["method"]
            group = groups.setdefault(key, {})
            if m in group:
                raise ValueError(f"Duplicate row in {path.name} for {key} and {m}")
            group[m] = row
    return groups


def value(group, method, field="rmse"):
    return float(group[method][field])


def change(group, method, reference):
    return 100 * (value(group, method) / value(group, reference) - 1)


def interval_contains_one(pair):
    return float(pair["low"]) <= 1 <= float(pair["high"])


def ranked(group):
    # Exclude oracle GMM and the two fits under the alternative tuning criterion.
    return sorted(LABELS, key=lambda m: value(group, m))


def main(source, output):
    data = read_summary(source / "rankings.csv")
    pairs = read_summary(source / "paired.csv", pairs=True)
    overlap = read_summary(source / "overlap.csv", overlap=True)
    overlap_pairs = read_summary(source / "overlap_pairs.csv", overlap=True, pairs=True)

    lines = [
        "# Numerical checks for the paper and online appendix", "",
        "Each comparison uses the unrounded estimates. Unless indicated otherwise, the first "
        "number is for Design 1 and the second for Design 2. Percentage changes in RMSE "
        "equal 100 times the ratio of the two RMSEs minus 100. "
        "Positive changes indicate higher error for the first estimator. Intervals are "
        "pointwise paired 95% Monte Carlo intervals.", "",
        "Targets include the printed values and supporting calculations for qualitative "
        "comparisons. See the separate grid results for Appendix B.2.",
    ]
    failures = []

    def section(title):
        lines.extend(["", f"## {title}", "", "| Comparison | Computed | Target | Check |",
                      "|:---|:---|:---|:---|"])

    def check(description, observed, target):
        ok = observed == target
        if not ok:
            failures.append(f"{description}: got {observed}, expected {target}")
        lines.append(f"| {description} | {observed} | {target} | {'Pass' if ok else 'FAIL'} |")

    def numbers(description, values, targets, digits=1):
        def display(items):
            return ", ".join(f"{x:.{digits}f}" for x in items)
        check(description, display(values), display(targets))

    def both(n, c, func):
        return [func(data[d, n, c]) for d in DESIGNS]

    def rates(n, c, method, field):
        return both(n, c, lambda g: 100 * value(g, method, field))

    def gaps(n, c, m, ref):
        return both(n, c, lambda g: change(g, m, ref))

    section("Abstract, introduction, and conclusion")
    check("Combinations of design, sample size, and signal strength", len(data), 16)
    # An example of greater selection accuracy coexisting with larger RMSE.
    small = data[1, 100, .25], data[1, 100, .5]
    for field, label, factor, expected, digits in [
        ("correct", "exact selections", 1, (209, 3984), 0),
        ("omission", "omissions (%)", 100, (97.91, 60.15), 2),
        ("mse_omitted", "omission cost", 1, (.0176, .0289), 4),
        ("rmse", "RMSE", 1, (.1510, .1895), 4),
    ]:
        numbers(f"Design 1, n = 100, penalized bridge {label} at c = 1/4 and 1/2",
                [factor * value(g, "pen_bridge", field) for g in small], expected, digits)
    for m, count in zip(REFITS, (13, 13, 15)):
        check(f"Settings where refitting lowers RMSE for {LABELS[m]}",
              sum(change(g, REFITS[m], m) < 0 for g in data.values()), count)
    check("Designs where penalized bridge beats BIC in exact selection but loses in RMSE "
          "at n = 100, c = 1",
          sum(both(100, 1, lambda g: value(g, "pen_bridge", "correct") > value(g, "bic", "correct")
                   and change(g, "pen_bridge", "bic") > 0)), 2)
    check("Settings where a feasible estimate beats the oracle",
          sum(min(value(g, m) for m in LABELS) < value(g, "oracle") - 1e-12
              for g in data.values()), 0)
    matches = [g for g in data.values() if value(g, "bridge", "correct") == N]
    check("Settings with exact bridge selection on every draw", len(matches), 5)
    check("Of these, settings where refitted bridge matches oracle RMSE and BIC is "
          "within two percentage points in selection and 0.5% in RMSE",
          sum(isclose(value(g, "oracle"), value(g, "bridge"), abs_tol=1e-12)
              and value(g, "bic", "correct") >= .98 * N
              and abs(change(g, "bic", "bridge")) < .5 for g in matches), 5)

    section("Sections 2–4 and Appendix C.1")
    methods = list(LABELS) + ["oracle"]
    rows = [g[m] for g in data.values() for m in methods]
    check("Main estimates based on 10,000 draws", sum(int(r["draws"]) == N for r in rows), 160)
    check("Estimates affected by the bound", sum(int(r["capped_draws"]) for r in rows), 0)
    # Count each benchmark once per design and sample size, since its errors are invariant to c.
    z = NormalDist().inv_cdf(.90)
    precision = Counter(1 - ceil(log10(z * value(g, m, "mcse")))
                        for (d, n, c), g in data.items() for m in methods
                        if c == 1 or m not in ("oracle", "full"))
    check("RMSE entries with three and four suggested decimal places (Astier and Wolak)",
          f"{precision[3]}, {precision[4]}", "38, 98")
    for m in ("oracle", "full"):
        check(f"Design and sample size combinations with constant {m} RMSE across c",
              sum(all(abs(value(data[d, n, c], m) - value(data[d, n, 1], m)) < 1e-12
                      for c in SCALES) for d in DESIGNS for n in (100, 1000)), 4)
    for key, winners in [
        ((1, 100), ("lasso", "full", "post_elastic", "bic")),
        ((2, 100), ("full", "full", "post_elastic", "bridge")),
        ((1, 1000), ("aic", "bridge", "bridge", "bridge")),
        ((2, 1000), ("aic", "post_elastic", "bridge", "bridge")),
    ]:
        d, n = key
        check(f"Lowest feasible RMSE, Design {d}, n = {n}, c = 1/4, 1/2, 1, 2",
              ", ".join(LABELS[ranked(data[d, n, c])[0]] for c in SCALES),
              ", ".join(LABELS[m] for m in winners))

    section("Section 4 and Appendix C.2, n = 100")
    numbers("Design 1, c = 1/4, Lasso exact and empty models (%)",
            [value(small[0], "lasso", "correct") * 100 / N,
             value(small[0], "lasso", "empty") * 100], [10.3, 40.2])
    numbers("Lasso relative to unrestricted, c = 1/4 (%)", gaps(100, .25, "lasso", "full"), [-5.2, 5.3])
    for part, expected in [("omitted", [.0148, .0152]), ("retained", [.0028, .0064]),
                           ("irrelevant", [.0004, .0006])]:
        numbers(f"Lasso contribution to MSE from {part} regressors, c = 1/4",
                both(100, .25, lambda g: value(g, "lasso", "mse_" + part)), expected, 4)
    check("Designs with refitted elastic net below AIC and penalized elastic net above AIC, c = 1",
          sum(both(100, 1, lambda g: value(g, "post_elastic") < value(g, "aic") < value(g, "elastic"))), 2)
    for m, extra, omitted in [("elastic", [10.33, 14.96], [1.91, 6.08]),
                              ("aic", [27.12, 27.20], [2.31, 5.70])]:
        numbers(f"{LABELS[m]} extra regressors, c = 1 (%)", rates(100, 1, m, "extra"), extra, 2)
        numbers(f"{LABELS[m]} omissions, c = 1 (%)", rates(100, 1, m, "omission"), omitted, 2)

    section("Section 4.1, n = 1,000")
    numbers("Bridge omissions, c = 1/4 (%)", rates(1000, .25, "bridge", "omission"), [29.9, 60.9])
    numbers("AIC omissions, c = 1/4 (%)", rates(1000, .25, "aic", "omission"), [1.8, 9.3])
    numbers("Refitted bridge relative to AIC, c = 1/4 (%)",
            gaps(1000, .25, "bridge", "aic"), [53.5, 41.3])
    numbers("Bridge cutoff and Design 2 coefficient on regressor 5 at c = 1/4",
            [2 / (sqrt(2 * log(5)) * 1000 ** (1/3)), .5 * .25], [.111, .125], 3)
    for c in (1, 2):
        numbers(f"Bridge exact selections, c = {c}", both(1000, c, lambda g: value(g, "bridge", "correct")),
                [N, N], 0)
        numbers(f"AIC omissions, c = {c} (%)", rates(1000, c, "aic", "omission"), [0, 0], 2)
        numbers(f"AIC extra regressors, c = {c} (%)", rates(1000, c, "aic", "extra"), [24.53, 25.39], 2)
        numbers(f"BIC extra regressors, c = {c} (%)", rates(1000, c, "bic", "extra"), [1.59, 1.45], 2)
        numbers(f"AIC relative to oracle, c = {c} (%)", gaps(1000, c, "aic", "oracle"), [6.6, 6.7])
    g = data[2, 1000, .5]
    numbers("Design 2, c = 1/2, exact selection by bridge and elastic net (%)",
            [100 * value(g, m, "correct") / N for m in ("bridge", "elastic")], [99.1, 98.9])
    numbers("Design 2, c = 1/2, draws with omissions by bridge and elastic net",
            [N * value(g, m, "omission") for m in ("bridge", "elastic")], [90, 26], 0)
    numbers("Design 2, c = 1/2, refitted elastic net relative to BIC (%)",
            [change(g, "post_elastic", "bic")], [-.36], 2)

    section("Section 4.2 and Appendix C.3")
    for c, label, expected in [(.25, "1/4", [9.5, 3.0]), (1, "1", [-9.5, -10.7])]:
        numbers(f"Change from refitting Lasso, n = 100, c = {label} (%)",
                gaps(100, c, "post", "lasso"), expected)
        check(f"Designs where refitting bridge raises RMSE, n = 100, c = {label}",
              sum(x > 0 for x in gaps(100, c, "bridge", "pen_bridge")), 2 if c == .25 else 0)
    def settings(keys):
        return " and ".join(f"Design {d}, n = {n}, c = {c:g}" for d, n, c in sorted(keys)) or "None"

    check("Where refitting elastic net raises RMSE",
          settings(k for k, g in data.items() if change(g, "post_elastic", "elastic") > 0),
          "Design 1, n = 100, c = 0.25")
    rivals = {}
    for key, g in data.items():
        first, second = ranked(g)[:2]
        rivals[key] = pairs[key][second, first]
    check("Where the interval for the two lowest RMSEs covers a zero gap",
          settings(k for k, p in rivals.items() if interval_contains_one(p)),
          "Design 1, n = 100, c = 2")
    numbers("Largest variance share (%), Design 1 with n = 100 and c = 2, then both designs "
            "with n = 1,000 and c = 1", [100 * float(rivals[k]["max_influence_share"])
            for k in ((1, 100, 2), (1, 1000, 1), (2, 1000, 1))], [49.3, 34.2, 36.3])

    section("Introduction and Appendix B.1")
    numbers("Permitted increases in Q for dropping one regressor at n = 100, relative (%) "
            "then absolute", [100 * expm1(log(100) / 100), log(100)], [4.71, 4.61], 2)
    check("Settings with higher exact selection under Caner, Han, and Lee",
          sum(value(g, "elastic", "correct") > value(g, "cz_elastic", "correct")
              for g in data.values()), 16)
    for m in ("elastic", "post_elastic"):
        lower = {k for k, g in data.items() if change(g, m, "cz_" + m) < 0}
        check(f"{LABELS[m]} settings with lower RMSE under Caner, Han, and Lee", len(lower), 10)
        check(f"{LABELS[m]} settings where Caner and Zhang yield lower RMSE "
              "at c = 1/4 or at n = 100 and c = 1/2",
              sum(change(g, m, "cz_" + m) > 0 and (c == .25 or (n, c) == (100, .5))
                  for (d, n, c), g in data.items()), 6)
    numbers("Design 1, n = 100, c = 1/2, original unrestricted rate, original and revised "
            "omission rates (%)", [100 * value(small[1], m, field) for m, field in
            [("cz_elastic", "full"), ("cz_elastic", "omission"), ("elastic", "omission")]],
            [79.6, 1.7, 42.6])
    numbers("Original refit relative to unrestricted, n = 100, c = 1/2 (%)",
            gaps(100, .5, "cz_post_elastic", "full"), [-.0350, -.0289], 4)
    check("Designs where the paired interval for this gap includes zero",
          sum(interval_contains_one(pairs[d, 100, .5]["cz_post_elastic", "full"]) for d in DESIGNS), 2)

    section("Section 4.2 and Appendix D, n = 100 and c = 1")
    for eta in (0, .5, .8, .95):
        check(f"Lowest feasible RMSE at overlap {eta:.2f}",
              ", ".join(LABELS[ranked(overlap[d, eta])[0]] for d in DESIGNS),
              "Refitted elastic net, Refitted bridge" if eta == .95 else
              "Refitted elastic net, Refitted elastic net")
    numbers("Refitted elastic net relative to refitted bridge at overlap 0.95 (%)",
            [change(overlap[d, .95], "post_elastic", "bridge") for d in DESIGNS], [-2.6, 3.0])
    for d, expected in [(1, [.959, .990]), (2, [1.009, 1.050])]:
        p = overlap_pairs[d, .95]["post_elastic", "bridge"]
        numbers(f"Design {d}, interval endpoints for the RMSE ratio at overlap 0.95",
                [float(p["low"]), float(p["high"])], expected, 3)

    output.mkdir(parents=True, exist_ok=True)
    path = output / "claims.md"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    if failures:
        raise SystemExit("Numerical discrepancies:\n" + "\n".join(failures))
    print(f"Checked {sum(s.endswith(' Pass |') for s in lines)} numerical comparisons in {path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    main(args.summary, args.output)
