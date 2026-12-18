import argparse
import csv
import json
import math
import os
from pathlib import Path

for name in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import fields
import axial
import bending
import recover_shell
import clearance


def compare(reference, result):
    rows = numeric = other = different = 0
    largest = 0.
    with reference.open(newline="", encoding="utf-8-sig") as src, result.open(newline="", encoding="utf-8-sig") as target:
        a, b = csv.reader(src), csv.reader(target)
        header = next(a)
        if next(b) != header:
            raise ValueError(("Header", result))
        for i, x in enumerate(a, 1):
            y = next(b)
            if len(x) != len(y) or len(x) != len(header):
                raise ValueError(("Column count", result, i))
            rows += 1
            for col, p, q in zip(header, x, y):
                try:
                    expected, got = float(p), float(q)
                except ValueError:
                    if p != q:
                        raise ValueError((result, i, col, p, q))
                    other += 1
                    continue
                if not (math.isfinite(expected) and math.isfinite(got)):
                    if p != q or p.lower() != "nan" or col != "stress_face_relative":
                        raise ValueError((result, i, col, p, q))
                    other += 1
                    continue
                numeric += 1
                delta = abs(got - expected)
                different += int(delta != 0)
                largest = max(largest, delta / max(1., abs(expected)))
                if delta > 1e-10 + 1e-9 * abs(expected):
                    raise ArithmeticError((result, i, col, p, q))
        if next(b, None) is not None:
            raise ValueError(("Row count", result))
    return dict(file=result.parent.name + "/" + result.name, rows=rows, numeric=numeric,
                other=other, unequal_numeric=different, maximum_scaled_difference=largest)


def junction(output):
    tags = fields.models("Junction")
    if len(tags) != 12 or len(set(tags)) != 12:
        raise ValueError("Incomplete junction set")
    ver = fields.REFERENCE / "shell" / "verification.csv"
    checked = {row["tag"]: row for row in fields.table(ver)}
    with ver.open(encoding="utf-8-sig") as source:
        columns = next(csv.reader(source))
    rebuilt = []
    for tag in tags:
        recover_shell.analyze(output, tag)
        data = output / "shell" / tag / "read_1024_interpolate_p1_s1" / "sections.json"
        metric = json.loads(data.read_text(encoding="utf-8"))
        model = metric["model"]
        assert model["label"] == checked[tag]["sequence"]
        print("Read", tag, flush=True)
    for name, selected in [("clearance", tags[:6]), ("refinement", tags[6:])]:
        clearance.collect(output, name, selected)
        points = fields.table(output / name / "points.csv")
        for tag in selected:
            place = output / "shell" / tag / "read_1024_interpolate_p1_s1"
            data = json.loads((place / "sections.json").read_text(encoding="utf-8"))
            geo, scores = data["model"], data["report"]
            picked = [row for row in points if row["tag"] == tag and row["state"] == "open"]
            ok = sum(float(r["wall_lo"]) >= 0. for r in picked)
            assert len(picked) == data["open"]
            normals = [fields.table(place / (part + "_normal.csv")) for part in ("interface", "cuts")]
            coeff = fields.table(output / name / "coefficients.csv")
            error = 0.
            for row in picked:
                cut = int(row["local_id"]) - 1
                idx = int(row["index"]) - 1
                signed = [float(v) for block in normals for v in list(block[cut].values())[8:]]
                if len(signed) != 36:
                    raise ValueError("Missing stress components")
                for num, val in enumerate(signed, 1):
                    err = abs(float(coeff[idx]["v" + str(num)]) - val) / max(1., abs(val))
                    error = max(error, err)
            rebuilt.append([tag, geo["label"], "/".join(map(str, geo["order"])), geo["L"], 1000*geo["h"],
                            len(picked), ok, error] + [scores[k] for k in
                            ("reaction", "reciprocity", "stress_tp", "stress_mix", "max_backward")])
    fields.rowsave(output / "verification.csv", " ".join(columns), rebuilt)
    clearance.pair(output)


def main():
    parser = argparse.ArgumentParser(description='Read signed finite element fields and recover the published interface, cut and gauge tables.')
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--fields", type=Path, default=fields.DEFAULT_FIELDS)
    parser.add_argument("--scope", choices=["junction", "tests", "all"], default="all")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    fields.FIELDS = args.fields.resolve(strict=True)
    out = args.out.resolve()
    if out.is_relative_to(fields.DATA):
        raise ValueError("Choose a new folder outside the supplied data")
    out.mkdir(exist_ok=False, parents=True)
    checks = []
    if args.scope in ("tests", "all"):
        for component, folder in [(axial, "benchmark"), (bending, "ipb")]:
            component.run(out)
            for path in sorted((fields.REFERENCE / "reference_tests" / folder).glob("*.csv")):
                checks.append(compare(path, out / folder / path.name))
    if args.scope in ("junction", "all"):
        junction(out)
        root = fields.REFERENCE / "shell"
        for path in sorted(root.rglob("*.csv")):
            checks.append(compare(path, out / path.relative_to(root)))
    size = {"tests": 6, "junction": 8, "all": 14}[args.scope]
    if len(checks) != size:
        raise ValueError(("Table count", len(checks)))
    (out / "comparisons.json").write_text(json.dumps(checks, indent=2), encoding="utf-8")
    print("Tables", len(checks), "numeric values", sum(v["numeric"] for v in checks))


if __name__ == "__main__":
    main()
