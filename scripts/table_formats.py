"""Display precision only. Compare and rank estimates before using these functions."""
from decimal import Decimal


def frequency(pct):
    # The simulation has 10,000 draws. Recover the count before rounding
    # half to even, so that floating-point noise cannot decide a tie.
    rate = Decimal(round(100 * float(pct))) / 100
    result = f"{rate:.1f}"
    if 0 < rate < 100 and result in ("0.0", "100.0"):
        return f"{rate:.2f}"
    return result


def rmse(x):
    return f"{float(x):.4f}"


def interval_numbers(values, places, null):
    """Preserve inclusion of the null and avoid collapsing interval endpoints."""
    for n in range(places, 10):
        display = [f"{v:.{n}f}" for v in values]
        if display[-2] == display[-1]:
            continue
        if null == 1:
            if ((values[-2] <= 1 <= values[-1]) ==
                    (float(display[-2]) <= 1 <= float(display[-1]))):
                return display
        elif all(v == 0 or float(s) != 0 for s, v in zip(display, values)):
            return display
    raise ValueError(f"Insufficient precision for {values}")


def percent_change(ratio, lo, hi):
    vals = [100 * (float(x) - 1) for x in (ratio, lo, hi)]
    mid, low, high = interval_numbers(vals, 2, 0)
    return "$" + mid + "$", "$[" + low + ", " + high + "]$"
