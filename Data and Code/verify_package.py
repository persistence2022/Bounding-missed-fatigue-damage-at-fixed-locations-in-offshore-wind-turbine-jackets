from pathlib import Path
from collections import Counter
from itertools import combinations
from math import fsum, isclose, isfinite
import csv
import hashlib
import json

root = Path(__file__).resolve().parent
analysis = root / "Analysis"
records = analysis / "inputs"
supplement = root / "Supplement"
results = supplement / "results"
primary = root / "Main Figures" / "Results" / "results"
laws = ("air", "cp", "free")


def require(condition, label):
    if not condition:
        raise ValueError(str(label))


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def check_files():
    found = {}
    for row in table(root / "files.csv"):
        name = row["path"]
        path = (root / name).resolve()
        require(path.is_relative_to(root) and name == path.relative_to(root).as_posix(), name)
        require(name not in found and path.is_file() and path.stat().st_size == int(row["bytes"]), name)
        with path.open("rb") as stream:
            value = hashlib.file_digest(stream, "sha256").hexdigest()
        require(value == row["sha256"], name)
        found[name] = value
    for folder, manifest, field in [(analysis, "input_hashes.csv", "relative_path"), (supplement, "files.csv", "path")]:
        for item in table(folder / manifest):
            path = (folder / item[field]).relative_to(root).as_posix()
            require(found[path] == item["sha256"], path)
    return found


def unique_rows(items, field, convert=int):
    out = {}
    for item in items:
        key = convert(item[field])
        require(key not in out, ("repeated key", field, key))
        out[key] = item
    return out


def population(files):
    jobs = list(table(records / "jobs.csv"))
    kind = Counter(j["series"] for j in jobs)
    require(kind == dict(aligned=33, oblique=11, timehalf=3, mesh03=3, modes06=3, modes30=3), kind)
    aligned = unique_rows((j for j in jobs if j["series"] == "aligned"), "record", str)
    require(set(aligned) == {f"F{h:02d}_R{r:02d}" for h in range(1, 12) for r in (7, 8, 9)}, "aligned IDs")
    require(len({(j["wind_seed"], j["wave_seed"]) for j in aligned.values()}) == 33, "paired seeds")
    settings = dict(aligned=(0, 21, 2, 0.005), oblique=(45, 21, 2, 0.005),
                    timehalf=(0, 21, 2, 0.0025), mesh03=(0, 21, 3, 0.005),
                    modes06=(0, 6, 2, 0.005), modes30=(0, 30, 2, 0.0025))
    inputs = {}
    for job in jobs:
        family, label = job["series"], job["record"]
        address = (family, label)
        require(address not in inputs, address)
        name = "Analysis/inputs/response/" + family + "/" + label + "/base.outb"
        inputs[address] = files[name]
        for key in ("group", "realization", "wind_seed", "wave_seed"):
            require(job[key] == aligned[label][key], (family, label, key))
        h, r = int(job["group"]), int(job["realization"])
        require(label == f"F{h:02d}_R{r:02d}", address)
        spec = tuple(float(job[key]) for key in ("heading", "modes", "divisions", "dt"))
        require(spec == settings[family] and float(job["seconds"]) == 700 and float(job["output_s"]) == 0.01, address)
        if family != "aligned":
            require(r == 7 and (family == "oblique" or h in {4, 5, 11}), address)
            require(float(job["annual_blocks"]) == 0, address)
    require(len(set(inputs.values())) == 56, "response identity")
    acts = list(table(supplement / "inputs/actions/index.csv"))
    require(len(acts) == len(aligned) == 33, "action files")
    require(set(unique_rows(acts, "record", str)) == set(aligned), "aligned action coverage")
    for row in acts:
        name = row["record"]
        require(row["group"] == aligned[name]["group"] and row["realization"] == aligned[name]["realization"], name)
        require(int(row["slot"]) == 3 * (int(row["group"]) - 1) + int(row["realization"]) - 6, name)
        require(isclose(float(row["annual_blocks"]), float(aligned[name]["annual_blocks"]), rel_tol=1e-13), name)
        require(int(row["retained"]) == 60001 and row["input_sha256"] == inputs["aligned", name], name)
        require(row["mat_sha256"] == files["Supplement/inputs/actions/" + name + ".mat"], name)
    blocks = list(table(records / "observation/blocks.csv"))
    require(len(blocks) == 475 and len(set(x["path"] for x in blocks)) == 475, "tower blocks")
    for row in blocks:
        require(row["sha256"] == files["Supplement/inputs/observation/" + row["path"]], row["path"])
    return aligned


def annual(label, jobs, files):
    folder = results / "studies" / label
    env = list(table(records / "environment.csv"))
    cfg = json.loads((analysis / "parameters.json").read_text(encoding="utf-8-sig"))
    prob = [float(row["probability"]) for row in env]
    require(len(prob) == 11 and all(0 < p < 1 for p in prob), "state probabilities")
    require(isclose(fsum(prob), 1, rel_tol=0, abs_tol=1e-14), "state sum")
    require(cfg["year_blocks"] == 365 * 24 * 6, "ten-minute blocks")
    require(cfg["grid"] == 64 and cfg["draws"] == 20000, "grid and resampling design")
    weights = {}
    states = Counter()
    assigned = unique_rows(table(folder / "records.csv"), "record", str)
    require(set(assigned) == set(jobs), (label, "one assignment per record"))
    for row in assigned.values():
        slot, h = int(row["slot"]), int(row["group"])
        job = jobs[row["record"]]
        require(int(job["group"]) == h and row["series"] == "aligned" and slot not in weights, slot)
        require(row["realization"] == job["realization"] and slot == 3 * (h - 1) + int(job["realization"]) - 6, row)
        expected = cfg["year_blocks"] * prob[h - 1] / 3
        require(isclose(expected, float(row["weight"]), rel_tol=1e-13), (label, h))
        require(isclose(expected, float(job["annual_blocks"]), rel_tol=1e-13), job["record"])
        weights[slot] = expected
        states[h] += 1
    require(set(weights) == set(range(1, 34)) and all(states[h] == 3 for h in range(1, 12)), states)
    require(isclose(fsum(weights.values()), 52560, rel_tol=0, abs_tol=1e-9), "annual total")
    values = unique_rows(table(folder / "fixed.csv"), "position")
    sites = unique_rows(table(folder / "locations.csv"), "position")
    require(len(values) == 3840 and values.keys() == sites.keys(), label)
    require(len({row["section"] for row in sites.values()}) == 60, label)
    expected_grid = {(e, j * 360 / cfg["grid"]) for e in range(1, 61) for j in range(cfg["grid"])}
    require({(int(row["section"]), float(row["theta_deg"])) for row in sites.values()} == expected_grid, "addresses")
    ends = {(row["section"], row["joint"], row["member"], row["side"]) for row in sites.values()}
    require(len(ends) == len({end[1:] for end in ends}) == 60, "physical ends")
    for file in ("fixed.csv", "locations.csv", "records.csv"):
        name = "studies/" + label + "/" + file
        key = "Main Figures/Results/results/" + name
        if key in files:
            require(files[key] == files["Supplement/results/" + name], key)
    sums = {j: {k: [] for k in laws} for j in values}
    seen = {j: set() for j in values}
    for row in table(folder / "record_values.csv"):
        j, slot = int(row["position"]), int(row["slot"])
        require(slot not in seen[j], (label, j, slot))
        seen[j].add(slot)
        for k in laws:
            cost = float(row[k])
            require(isfinite(cost) and cost >= 0, (j, slot, k))
            sums[j][k].append(weights[slot] * cost)
    gap = 0.0
    for j, row in values.items():
        require(seen[j] == weights.keys(), (label, j, "coverage"))
        for k in laws:
            total = fsum(sums[j][k])
            target = float(row[k])
            require(target > 0 and isclose(total, target, rel_tol=1e-12, abs_tol=0.0), (label, k, j))
            gap = max(gap, abs(total - target) / target)
            row[k] = total
    return values, sites, gap


def pairwise(cover):
    columns = ("first", "second", "third", "fourth", "fifth", "sixth")
    pairs = dict.fromkeys(combinations(range(1, 7), 2), 0.0)
    arcs = {j: [] for j in range(1, 61)}
    for row in cover:
        start, width = float(row["start_deg"]), float(row["width_deg"])
        require(width > 0, "arc width")
        arcs[int(row["section"])].append((start, start + width))
        scores = [float(row[c]) for c in columns]
        require(all(isfinite(v) and v >= 0 for v in scores), "arc bound")
        for i, j in pairs:
            pairs[i, j] = max(pairs[i, j], min(scores[i - 1], scores[j - 1]))
    for end, intervals in arcs.items():
        cursor = 0
        for a, b in sorted(intervals):
            require(a == cursor, ("arc continuity", end, cursor, a))
            cursor = b
        require(cursor == 360, ("incomplete circle", end))
    return pairs


def design():
    path = results / "readings"
    frontier = unique_rows(table(path / "frontier/frontier.csv"), "points")
    for goal, size in [(0.99, 3), (0.999, 5)]:
        require(float(frontier[size - 1]["upper"]) < goal <= float(frontier[size]["lower"]), (goal, size))
    overlap = pairwise(table(path / "frontier/cover.csv"))
    stored = list(table(path / "frontier/overlap.csv"))
    keys = [(int(x["first"]), int(x["second"])) for x in stored]
    require(set(keys) == set(overlap) and len(keys) == len(overlap), "scenario pairs")
    for key, row in zip(keys, stored):
        require(isclose(overlap[key], float(row["upper"]), rel_tol=1e-13), key)
    scores = list(table(path / "frontier/performance.csv"))
    for size in (3, 4, 5):
        subset = [x for x in scores if int(x["size"]) == size]
        require(set(unique_rows(subset, "law")) == {1, 2, 3}, (size, "annual curves"))
        floor = min(float(x[t]) for x in subset for t in ("M36", "M31", "M58"))
        require(isclose(floor, float(frontier[size]["lower"]), rel_tol=1e-13), (size, "lower"))
    largest = max(overlap[pair] for pair in combinations(range(1, 6), 2))
    require(largest < 0.999 and isclose(largest, float(frontier[4]["upper"]), rel_tol=1e-13), "five disjoint regions")
    plans = list(table(path / "integer/retained.csv"))
    require(set(unique_rows(plans, "plan")) == set(range(1, 7)), "settings")
    sites = list(table(path / "integer/sites.csv"))
    require(len(sites) == sum(int(r["points"]) for r in plans), "placement rows")
    for row in plans:
        require(min(float(row[k]) for k in laws) == float(row["lower"]) >= 0.999, row["plan"])
        sel = [s for s in sites if s["plan"] == row["plan"]]
        require(set(unique_rows(sel, "point")) == set(range(1, int(row["points"]) + 1)), row["plan"])
        require(all(s["radius_deg"] == row["radius_deg"] for s in sel), row["plan"])
        if float(row["radius_deg"]) == 1:
            settings = sorted((int(s["section"]), float(s["centre_deg"])) for s in sel)
            base = [(46, 183), (52, 309), (52, 318), (52, 327)]
            expected = [(18, 356), (18, 357)] if row["plan"] == "2" else [(18, 356.6)]
            require(settings == expected + base, row["plan"])
    precise = {int(row["plan"]): int(row["points"]) for row in plans if float(row["radius_deg"]) == 1}
    require(precise == {2: 6, 3: 5}, precise)
    exclusion = unique_rows(table(path / "integer/critical.csv"), "policy")[2]
    require(int(exclusion["policy"]) == 2 and float(exclusion["excluded_from_deg"]) < 1, "integer exclusion")
    return dict(size_at_99=3, size_at_99_9=5, largest_shared_bound=largest,
                one_degree_points=dict(integer=precise[2], tenths=precise[3]))


def check():
    files = check_files()
    jobs = population(files)
    dynamic, sites, err_d = annual("T_D", jobs, files)
    static, other, err_i = annual("T_I", jobs, files)
    require(sites == other, "map addresses")
    report = dict(files=len(files), grid_size=len(sites), annual_records=len(jobs),
                  maximum_relative_error=max(err_d, err_i), design=design())
    for law in laws:
        selected = max(static, key=lambda j: static[j][law])
        target = max(dynamic, key=lambda j: dynamic[j][law])
        end = sites[selected]["section"]
        local = max((j for j in sites if sites[j]["section"] == end), key=lambda j: dynamic[j][law])
        loss = 100 * (1 - dynamic[selected][law] / dynamic[target][law])
        if law == "air":
            require(local == selected and round(loss, 4) == 74.0623, "air transfer")
        def address(j):
            site = sites[j]
            return [int(site["joint"]), int(site["member"]), float(site["theta_deg"])]
        a, b = dynamic[target][law], dynamic[local][law]
        end_loss, angle_loss = 100 * (a - b) / a, 100 * (b - dynamic[selected][law]) / a
        require(isclose(end_loss + angle_loss, loss, abs_tol=1e-12, rel_tol=0), "additive loss")
        report[law] = dict(dynamic_peak=a, dynamic_location=address(target),
                           static_peak=static[selected][law], static_at_dynamic=static[target][law],
                           reverse_loss_percent=100 * (1 - static[target][law] / static[selected][law]),
                           end_loss_pp=end_loss, angle_loss_pp=angle_loss,
                           static_location=address(selected), dynamic_peak_on_selected_end=address(local),
                           dynamic_at_static=dynamic[selected][law], loss_percent=loss)
    count = unique_rows(table(results / "studies/T_D/screen_cost.csv"), "method")[3]
    require((int(count["queries"]), int(count["full"])) == (33066, 126720), "aligned count")
    return report


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, allow_nan=False))
