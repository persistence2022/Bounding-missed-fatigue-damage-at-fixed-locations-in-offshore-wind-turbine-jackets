import csv
import math
import sys
from pathlib import Path

RESULTS = Path(__file__).resolve().parent / "Supplement" / "results"
LABELS = {1: "Air", 2: "CP", 3: "Free"}


def records(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def masses(file, grid):
    candidates = [r for r in records(file) if int(r["grid"]) == grid]
    best = max(candidates, key=lambda r: int(r["depth"]))
    n, a, b, u = [int(best[s]) for s in ("total", "M36", "M31", "unclassified")]
    if n != a + b + u or n != 27 ** int(best["states"]) or min(a, b, u) < 0:
        raise ValueError("The integer outcome counts do not sum to the ordered sample space")
    return a / n, (n - b) / n


def summarize(root):
    ends = {int(r["position"]): (int(r["joint"]), int(r["member"]))
            for r in records(root / "studies" / "T_I" / "locations.csv")}
    if len(ends) != 60 * 64:
        raise ValueError("Expected the grid with 64 locations per end")
    draws = {i: set() for i in LABELS}
    count = {i: 0 for i in LABELS}
    for r in records(root / "pairs" / "T_D_from_T_I" / "bootstrap.csv"):
        i, j = int(r["law"]), int(r["draw"])
        if j in draws[i] or not float(r["end_gap"]) > 0:
            raise ValueError("A draw is repeated or the winning end is ambiguous")
        draws[i].add(j)
        end = ends[int(r["selected_position"])]
        if end not in ((6, 36), (22, 31)):
            raise ValueError("Unexpected winning end")
        count[i] += int(end == (6, 36))
    for i, label in LABELS.items():
        if draws[i] != set(range(1, 20001)):
            raise ValueError("Incomplete draw identifiers")
        n = len(draws[i])
        p = count[i] / n
        se = math.sqrt(p * (1 - p) / n)
        table = root / "resampling" / f"law_{i}" / "intervals.csv"
        low, high = masses(table, 64)
        a, b = masses(table, 0)
        yield (label, n, count[i], 100 * p, 100 * se, 100 * low, 100 * high,
               100 * (p - low), 100 * a, 100 * b)


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("curve", "draws", "M36_count", "frequency_pct", "mc_se_pp",
                     "grid_low_pct", "grid_high_pct", "frequency_minus_grid_low_pp",
                     "continuous_low_pct", "continuous_high_pct"))
    writer.writerows(summarize(RESULTS))


if __name__ == "__main__":
    main()
