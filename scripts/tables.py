"""Tables 1, 2, B.1 and C.1. Compare before rounding."""
import sys
import csv
from math import ceil, exp, isclose, log10
from statistics import NormalDist
from collections import Counter
from table_formats import frequency, rmse, percent_change
from pathlib import Path

SOURCE, OUT = map(Path, sys.argv[1:])
OUT.mkdir(exist_ok=True, parents=True)
SCALE = {0.25: "$1/4$", 0.5: "$1/2$", 1: "$1$", 2: "$2$"}
SIZES = (100, 1000)
COEFS = {1: (.8, .7, .9), 2: (2, 1, .5)}
# Columns give the penalized estimate (if applicable) and the GMM estimate.
METHODS = (
    ("Oracle GMM", None, "oracle"),
    ("Unrestricted GMM", None, "full"),
    ("AIC", None, "aic"),
    ("BIC", None, "bic"),
    ("Normalized Lasso", "lasso", "post"),
    ("Bridge GMM", "pen_bridge", "bridge"),
    ("Elastic net", "elastic", "post_elastic"),
)
LABEL = {"aic": "AIC", "bic": "BIC", "lasso": "Lasso", "post": "Refitted Lasso",
         "bridge": "Refitted bridge", "pen_bridge": "Bridge", "full": "Unrestricted",
         "elastic": "Elastic net", "post_elastic": "Refitted elastic net"}
CZ = {"cz_elastic", "cz_post_elastic"}
ALL = set(LABEL) | {"oracle"} | CZ
results = {}
pairs = {}


def observations(name):
    with (SOURCE / name).open(newline="") as stream:
        for x in csv.DictReader(stream):
            d, t, c = int(x["design"]), int(x["T"]), float(x["multiplier"])
            if c not in SCALE or t not in SIZES:
                continue
            assert all(isclose(float(x["theta" + j]), c * b)
                       for j, b in zip("135", COEFS[d]))
            yield (d, t, c), x


for setting, x in observations("rankings.csv"):
    m = x["method"]
    assert m in ALL
    assert int(x["draws"]) == 10000 and int(x["capped_draws"]) == 0
    assert int(x["correct"]) == round(10000 * float(x["exact"]))
    assert isclose(float(x["rmse"])**2, sum(float(x["mse_" + k])
                   for k in ("omitted", "retained", "irrelevant")), rel_tol=1e-10)
    group = results.setdefault(setting, {})
    assert m not in group
    group[m] = x

for setting, x in observations("paired.csv"):
    m, ref = x["method"], x["reference"]
    if m in ALL and ref in ALL and m != ref:
        a = results[setting]
        ratio = float(a[m]["rmse"]) / float(a[ref]["rmse"])
        assert isclose(ratio, float(x["ratio"]), rel_tol=1e-12)
        if x["low"] != "NA":
            h = 1.959963984540054 * float(x["log_ratio_mcse"])
            assert all(isclose(ratio * exp(k), float(x[key]))
                       for key, k in (("low", -h), ("high", h)))
        assert (setting, m, ref) not in pairs
        pairs[setting, m, ref] = x

assert len(results) == 2 * len(SCALE) * len(SIZES)
assert len(pairs) == len(results) * len(ALL) * (len(ALL)-1)
top = {}
for setting, group in results.items():
    assert set(group) == ALL
    for _, raw, fit in (*METHODS, ("CZ", "cz_elastic", "cz_post_elastic")):
        if raw:
            assert all(group[raw][k] == group[fit][k]
                       for k in ("correct", "omission", "extra", "empty", "full"))
    # Recalculate ranks within the reported comparison, before rounding.
    ranking = sorted(LABEL, key=lambda k: float(group[k]["rmse"]))
    assert all(int(group[k]["rank"]) == i for i, k in enumerate(ranking, 1))
    m, second = ranking[:2]
    p = pairs[setting, second, m]
    top[setting] = (m, second, float(p["low"]) <= 1 <= float(p["high"]))


def write(name, rows):
    (OUT / (name + ".tex")).write_text(
        "\n".join(rows) + "\n")


def row(*cells):
    return " & ".join(cells) + r" \\"


# Astier and Wolak (2024, revised 2026), Corollary 1, with the Monte
# Carlo SE of each RMSE. Count each displayed benchmark only once.
z = NormalDist().inv_cdf(.90)
digits = Counter(1 - ceil(log10(z * float(x["mcse"])))
                 for (d, t, c), group in results.items() if t in (100, 1000)
                 for m, x in group.items() if m not in CZ and (m not in ("oracle", "full") or c == 1))
assert digits == {3: 38, 4: 98}
print("Main RMSE entries by suggested decimal places:", dict(digits))


def estimates(name, left, right):
    rows = []
    for d, t in (left, right):
        for key in ("oracle", "full"):
            values = [float(results[d, t, c][key]["rmse"]) for c in SCALE]
            assert max(values)-min(values) < 1.e-12
    for c in SCALE:
        # Start each signal level with both benchmarks.
        if rows:
            rows.append(r"\midrule")
        for i, (label, raw, fit) in enumerate(METHODS):
            cells = [SCALE[c] if i == 0 else "", label]
            for d, t in (left, right):
                setting = (d, t, c)
                group = results[setting]
                m, _, near = top[setting]
                cells.append("--" if i < 2 else frequency(int(group[fit]["correct"])/100))
                for key in (raw, fit):
                    val = "--" if key is None else rmse(group[key]["rmse"])
                    if key == m:
                        val = r"\textbf{" + val + "}" + (r"\rlap{$^{\dagger}$}" if near else "")
                    cells.append(val)
            rows.append(row(*cells))
    write(name, rows)


for d in COEFS:
    estimates("signal" + str(d), (d, 100), (d, 1000))

# Check the tuning-criterion comparison on precisely the main sample sizes.
main = [s for s in results if s[1] in (100, 1000)]
assert len(main) == 16
for s in main:
    group = results[s]
    assert int(group["elastic"]["correct"]) > int(group["cz_elastic"]["correct"])
    _, n, c = s
    for m in ("elastic", "post_elastic"):
        p = pairs[s, m, "cz_" + m]
        if c == .25 or (n == 100 and c == .5):
            assert float(p["low"]) > 1
        else:
            assert float(p["high"]) < 1
    if n == 100 and c == .5:
        p = pairs[s, "cz_post_elastic", "full"]
        assert .9996 < float(p["ratio"]) < 1
        assert float(p["low"]) < 1 < float(p["high"])

contrasts = []
criteria = []
for t in SIZES:
    for d in COEFS:
        if contrasts:
            contrasts.append(r"\midrule")
            criteria.append(r"\midrule")
        for i, c in enumerate(SCALE):
            setting = d, t, c
            first, second, _ = top[setting]
            p = pairs[setting, second, first]
            prefix = [f"{t:,}" if i == 0 else "", str(d) if i == 0 else "", SCALE[c]]
            group = results[setting]
            cells = []
            for key in ("cz_elastic", "elastic"):
                refit = key.replace("elastic", "post_elastic")
                cells.extend([frequency(int(group[key]["correct"])/100),
                              rmse(group[key]["rmse"]), rmse(group[refit]["rmse"])])
            criteria.append(row(*prefix, *cells))
            contrasts.append(row(*prefix, LABEL[first], LABEL[second],
                *percent_change(p["ratio"], p["low"], p["high"])))
write("signal_pairs", contrasts)
write("signal_criteria", criteria)
print("Checked %d settings, %d estimates, and %d paired ratios." %
      (len(results), sum(map(len, results.values())), len(pairs)))
