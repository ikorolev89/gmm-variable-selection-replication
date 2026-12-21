"""Sensitivity to the elastic net grid at n=100 and c=1, on paired draws."""
from pathlib import Path
from math import exp, isclose
from statistics import NormalDist
import csv
import sys

from table_formats import frequency, percent_change, rmse

SOURCE, OUT = map(Path, sys.argv[1:])
GRIDS = SOURCE / "grid"
ORDER = {"tied3": 3, "tied8": 8, "tied13": 13, "free3": 27, "free8": 512, "free13": 2197}


def read_grid(name, **filters):
    with (GRIDS / (name + ".csv")).open(newline="") as stream:
        selected = [x for x in csv.DictReader(stream)
                    if int(x["n"]) == 100 and float(x["c"]) == 1
                    and all(x[key] == val for key, val in filters.items())]
    rows = {(int(x["design"]), x["grid"]): x for x in selected}
    assert len(rows) == len(selected) == 12
    return rows


def close(a, b):
    assert isclose(float(a), float(b), rel_tol=1e-9, abs_tol=1e-11), (a, b)


estimates = read_grid("summary")
paired = read_grid("paired", method="modified_refit", reference="aic")
endpoints = read_grid("grid_endpoints")
with (SOURCE / "rankings.csv").open(newline="") as stream:
    base = {(int(x["design"]), x["method"]): x for x in csv.DictReader(stream)
            if int(x["T"]) == 100 and float(x["multiplier"]) == 1}
lines = []
report = ["# Appendix B.2. Changing the adaptive elastic net grid", "",
          "Differences compare refitted elastic net with AIC. Negative gaps favor the refit.", "",
          "| Design | Grid | Triples | Omission (%) | RMSE | Gap (%) | 95% interval |",
          "|:--|:--|--:|--:|--:|--:|--:|"]
for d in (1, 2):
    if d == 2:
        lines.append(r"\midrule")
    lines.append(r"\multicolumn{8}{l}{\emph{Design " + str(d) + r"}}\\")
    for g, count in ORDER.items():
        a, p = estimates[d, g], paired[d, g]
        assert int(a["draws"]) == int(p["draws"]) == 10000
        assert int(a["combinations"]) == int(p["combinations"]) == count
        assert int(a["capped"]) == 0
        if g == "tied3":
            x = base[d, "post_elastic"]
            close(a["bic_refit_rmse"], x["rmse"])
            close(a["bic_rmse"], base[d, "elastic"]["rmse"])
            for stat, key in [("exact", "exact"), ("omitted", "omission"), ("extra", "extra")]:
                close(a["bic_" + stat + "_pct"], 100 * float(x[key]))
        r = float(a["bic_refit_rmse"]) / float(base[d, "aic"]["rmse"])
        close(p["ratio"], r)
        h = NormalDist().inv_cdf(.975) * float(p["log_se"])
        close(p["low"], r * exp(-h))
        close(p["high"], r * exp(h))
        kind = "Tied" if g.startswith("tied") else "Independent"
        gap, interval = percent_change(r, p["low"], p["high"])
        report.append(f"| {d} | {kind} | {count:,} | {frequency(a['bic_omitted_pct'])} | "
                      f"{rmse(a['bic_refit_rmse'])} | {gap.strip('$')} | {interval.strip('$')} |")
        if g.startswith("tied"):
            assert r < 1
        if g == "free13":
            assert r > 1 and float(p['low']) > 1
            assert float(a["bic_omitted_pct"]) > float(estimates[d, "tied3"]["bic_omitted_pct"])
            assert int(base[d, 'post_elastic']['rank']) == 1 and int(base[d, 'aic']['rank']) == 2
            # In this comparison replace the original elastic net and its refit.
            assert float(a["bic_rmse"]) > float(base[d, "aic"]["rmse"])
        if g == "free3":
            lines.append(r"\addlinespace")
        lines.append(" & ".join([
            "Tied" if g.startswith("tied") else "Independent", f"{count:,}",
            frequency(a["bic_exact_pct"]), frequency(a["bic_omitted_pct"]),
            frequency(a["bic_extra_pct"]), rmse(a["bic_refit_rmse"]),
            *percent_change(r, p["low"], p["high"])]) + r" \\")
    for group, key in [("512", "free8"), ("2197", "free13")]:
        close(endpoints[d, group]["rmse"], estimates[d, key]["bic_refit_rmse"])
    for g in ("lower", "no100lasso"):
        assert int(endpoints[d, g]["mask_diffs_vs_512"]) == 0
    for g in ("higher", "no100ridge"):
        assert int(endpoints[d, g]["mask_diffs_vs_2197"]) == 0
    x = endpoints[d, "2197"]
    assert int(x["new"]) == (296, 439)[d-1] and int(x["saved"]) == d
    assert abs(float(x["mse_from_new_omissions"])/float(x["mse_change"])-1) < .01

(OUT / "elastic_grids.tex").write_text("\n".join(lines)+"\n")
report += ["", "## Endpoint checks", "",
           "Counts compare 512 and 2,197 combinations on the same 10,000 draws per design.", "",
           "| Design | New omissions | Avoided omissions | MSE change | From new omissions |",
           "|:--|--:|--:|--:|--:|"]
for d in (1, 2):
    x = endpoints[d, "2197"]
    report.append(f"| {d} | {x['new']} | {x['saved']} | {float(x['mse_change']):.7f} | "
                  f"{float(x['mse_from_new_omissions']):.7f} |")
report += ["", "In both designs, lowering the minimum alone changes no selected model. "
           "Allowing 100 at the two Lasso stages reproduces the largest grid's selections "
           "even when the ridge penalty is at most 10."]
(OUT.parent / "grid.md").write_text("\n".join(report) + "\n", encoding="utf-8")
print("Verified 12 paired grid comparisons and 12 endpoint checks.")
