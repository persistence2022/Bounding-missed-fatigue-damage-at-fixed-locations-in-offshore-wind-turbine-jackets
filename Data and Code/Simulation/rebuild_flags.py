from pathlib import Path
import argparse
import csv
import io
import json
import numpy as np
from compare_response import read

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "Analysis" / "inputs"


def require(test, label):
    if not test:
        raise ValueError(label)


def table(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def number(lines, label):
    matches = [s.split()[0] for s in lines if len(s.split()) >= 2 and s.split()[1] == label]
    require(len(matches) == 1, label)
    return float(matches[0])


def blade_shapes(series, record):
    ed = (HERE / "cases" / series / record / "ed.dat").read_text("latin1").splitlines()
    data = (HERE / "common" / "blade.dat").read_text("latin1").splitlines()
    n = int(number(ed, "BldNodes"))
    length = number(ed, "TipRad") - number(ed, "HubRad")
    width = length / n
    index = next(i + 2 for i, s in enumerate(data) if "BlFract" in s)
    count = int(number(data, "NBlInpSt"))
    prop = np.loadtxt(io.StringIO("\n".join(data[index:index+count])))
    require(np.all(np.diff(prop[:, 0]) > 0) and prop[0, 0] == 0 and prop[-1, 0] == 1, "Span")
    xi = (np.arange(n) + 0.5) / n
    twist = np.deg2rad(np.interp(np.r_[xi, 1.0], prop[:, 0], prop[:, 2]))
    c, s = np.cos(twist), np.sin(twist)
    names = ("BldFl1Sh", "BldFl2Sh", "BldEdgSh")
    coeff = [[number(data, f"{name}({p})") * p * (p - 1) / length**2 for p in range(2, 7)] for name in names]
    k = np.column_stack([np.polynomial.polynomial.polyval(xi, row) for row in coeff])
    kx = k * np.column_stack((c[:-1], c[:-1], s[:-1]))
    ky = k * np.column_stack((-s[:-1], -s[:-1], c[:-1]))
    integration = (np.tril(np.ones((n, n))) - np.eye(n) / 2) * width
    integral = np.vstack((integration, np.full(n, width)))
    sx, sy = integral @ kx, integral @ ky
    tip = np.stack((width * sx[:-1].sum(axis=0), width * sy[:-1].sum(axis=0)))
    slopes = np.stack((-c[:, None]*sy - s[:, None]*sx, c[:, None]*sx - s[:, None]*sy), axis=1)
    return slopes.reshape((-1, 3)), tip


def recover(series, record):
    f = INPUT / "response" / series / record / "base.outb"
    names, units, response = read(f, 700)
    times = np.arange(response.shape[0]) * 0.01
    ad = (HERE / "common" / "ad.dat").read_text("latin1").splitlines()
    nd = next(line.split("BlOutNd")[0] for line in ad if "BlOutNd" in line.split())
    require([int(i) for i in nd.replace(",", " ").split()] == list(range(42, 51)), "Blade nodes")

    def channels(keys, unit):
        ids = [names.index(key) for key in keys]
        require(all(i > 0 and units[i] == "(" + unit + ")" for i in ids), keys)
        q = response[:, np.array(ids)-1]
        require(np.isfinite(q).all(), keys)
        return q

    slopes, tip = blade_shapes(series, record)
    rotation = np.zeros(len(times))
    mach = np.zeros(len(times))
    error, signal = 0.0, 0.0
    for b in range(1, 4):
        q = channels([f"Q_B{b}{v}" for v in ("F1", "F2", "E1")], "m")
        displacement = channels([f"TipD{v}b{b}" for v in ("x", "y")], "m")
        error += np.square(displacement - q @ tip.T).sum()
        signal += np.square(displacement).sum()
        for i in range(0, len(times), 4096):
            a = slice(i, i + 4096)
            r = np.einsum("ti,ji->tj", q[a], slopes, optimize=False)
            rotation[a] = np.maximum(rotation[a], np.abs(r).max(axis=1))
        values = channels([f"B{b}N{i}M" for i in range(1, 10)], "-")
        mach = np.maximum(mach, values.max(axis=1))
    tip_error = float(np.sqrt(error / signal))
    require(tip_error < 3e-7, (series, record, tip_error))
    return times, rotation, mach, tip_error


def summarize(series, record):
    t, phi, mach, error = recover(series, record)
    states, events = [], []
    for window, skip in [("complete", 0), ("retained", 10000)]:
        a, m = phi[skip:], mach[skip:]
        row = dict(series=series, record=record, window=window, samples=len(a),
                   maximum_angle_rad=a.max(), maximum_mach=m.max(),
                   angle_samples=int((a > 0.4).sum()), mach_samples=int((m > 0.3).sum()),
                   either=int(((a > 0.4) | (m > 0.3)).sum()), tip_relative=error)
        states.append(row)
        if skip:
            for name, values, threshold in [("angle", a, 0.4), ("mach", m, 0.3)]:
                flags = values > threshold
                edges = np.diff(np.r_[False, flags, False].astype(np.int8))
                for i, j in zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1), strict=True):
                    events.append(dict(series=series, record=record, indicator=name, first=t[i+skip],
                                       last=t[j+skip-1], samples=int(j-i), maximum=values[i:j].max()))
    return states, events


def compare(observed, expected, key, floating):
    def index(row):
        return tuple(float(row[k]) if k in floating else row[k] for k in key)
    a, b = sorted(observed, key=index), sorted(expected, key=index)
    require(len(a) == len(b), "Row count")
    worst = 0.0
    for x, y in zip(a, b, strict=True):
        for name, value in x.items():
            if name in floating:
                difference = abs(float(value) - float(y[name]))
                require(difference <= 1e-10, (name, value, y[name]))
                worst = max(worst, difference)
            else:
                require(str(value) == str(y[name]), (name, value, y[name]))
    return worst


def main():
    parser = argparse.ArgumentParser(description='Recover blade rotation and Mach number indicators at the saved times.')
    parser.add_argument("--example", action="store_true", help="Read only the full aligned F04_R07 response")
    parser.add_argument("--out", type=Path, help="New output directory outside Data and Code")
    args = parser.parse_args()
    tasks = table(INPUT / "jobs.csv")
    selected = {("aligned", "F04_R07")} if args.example else {(r["series"], r["record"]) for r in tasks}
    require(len(selected) == (1 if args.example else 56), "Jobs")
    states, events = [], []
    for series, record in sorted(selected):
        rows, passages = summarize(series, record)
        states.extend(rows)
        events.extend(passages)
    def expected(name):
        return [r for r in table(INPUT / "operating" / name) if (r["series"], r["record"]) in selected]
    state_delta = compare(states, expected("states.csv"), ("series", "record", "window"),
                          {"maximum_angle_rad", "maximum_mach", "tip_relative"})
    event_delta = compare(events, expected("excursions.csv"), ("series", "record", "indicator", "first"),
                          {"first", "last", "maximum"})
    report = dict(responses=len(selected), windows=len(states), retained_intervals=len(events),
                  peak_absolute_difference=state_delta, interval_absolute_difference=event_delta,
                  largest_tip_relative_error=max(r["tip_relative"] for r in states))
    for k in ("complete", "retained"):
        a = [r for r in states if r["series"] == "aligned" and r["window"] == k]
        report[k] = {x: sum(r[x+"_samples"] > 0 for r in a) for x in ("angle", "mach")}
    if args.out is not None:
        out = args.out.resolve()
        require(not out.is_relative_to(HERE.parent), "Output must be outside Data and Code")
        out.mkdir(exist_ok=False, parents=True)
        for filename, data in [("sample_flags.csv", states), ("excursions.csv", events)]:
            with (out / filename).open("x", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(data[0]))
                writer.writeheader()
                writer.writerows(data)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
