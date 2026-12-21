"""Make Figure D.1 from paired RMSE ratios, including asymmetric error bars."""
import csv
from math import exp, isclose
from pathlib import Path
from statistics import NormalDist
import sys

source, out = map(Path, sys.argv[1:])
procedures = ["aic", "bic", "post", "bridge", "post_elastic"]
etas = [0, .5, .8, .95]


def read(name):
    with (source / name).open(newline="") as f:
        return list(csv.DictReader(f))


def key(row):
    return int(row["design"]), float(row["eta"]), row["method"]


fits = {key(x): float(x["rmse"]) for x in read("overlap.csv")}
pairs = {key(x): x for x in read("overlap_pairs.csv") if x["reference"] == "full"}
assert len(fits) == 80 and len(pairs) == 72
points = []
panels = []
z = NormalDist().inv_cdf(.975)
for d, suffix in ((1, "One"), (2, "Two")):
    panels.append(r"\pgfplotstableread{")
    panels.append("pos " + " ".join(m+k for m in procedures for k in ("", "lo", "hi")))
    for pos, eta in enumerate(etas):
        data = [str(pos)]
        for m in procedures:
            row = pairs[d, eta, m]
            r = fits[d, eta, m] / fits[d, eta, "full"]
            h = z * float(row["log_ratio_mcse"])
            mid, low, high = [float(row[f]) for f in ("ratio","low","high")]
            for a,b in ((mid,r),(low,r*exp(-h)),(high,r*exp(h))):
                assert isclose(a,b,rel_tol=1e-10), (d,eta,m,a,b)
            assert .5 < low <= mid <= high < 1.1
            data.extend(f"{v:.8f}" for v in (mid, mid-low, high-mid))
            points.append((d, eta, m, mid, low, high))
        panels.append(" ".join(data))
    panels.append(r"}\overlap" + suffix)
(out / "overlap.tex").write_text("\n".join(panels)+"\n")
with (out.parent / "figure_D1.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(("design","eta","method","rmse_ratio","lower","upper"))
    writer.writerows(points)
print("Verified 40 plotted ratios, each with a paired 95% Monte Carlo interval.")
