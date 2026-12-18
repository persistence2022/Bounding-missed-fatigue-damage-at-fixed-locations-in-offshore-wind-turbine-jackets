from pathlib import Path
import argparse
import csv
import hashlib
import shutil
import struct

HERE = Path(__file__).resolve().parent
DATA = HERE.parent
CONTROLLER = "61ba418128e115fbf8cb8e9ef29ce6fbaad1ce5cd0d2a5405ce89befce6eef1e"


def digest(file):
    with Path(file).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def require(ok, label):
    if not ok:
        raise ValueError(str(label))


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def inventory():
    jobs = table(DATA / "Analysis" / "inputs" / "jobs.csv")
    keys = {(j["series"], j["record"]) for j in jobs}
    require(len(keys) == len(jobs) == 56, "Duplicate or missing case")
    entries = {key: {} for key in keys}
    for row in table(HERE / "inputs.csv"):
        key = row["series"], row["record"]
        name = row["file"]
        if key == ("*", "*"):
            target = keys
            src = HERE / "common"
        else:
            require(key in keys, key)
            target = [key]
            src = HERE / "cases" / key[0] / key[1]
        file = (src / name).resolve()
        require(file.is_relative_to(HERE) and file.relative_to(src).as_posix() == name, name)
        for k in target:
            require(name not in entries[k], (name, k))
            entries[k][name] = file, row["sha256"]
    wind = table(HERE / "wind.csv")
    grid = {row["record"]: row for row in wind}
    require(len(wind) == len(grid) == 33, "Wind records")
    for j in jobs:
        key = j["series"], j["record"]
        require(len(entries[key]) == 114, key)
        require(grid[key[1]]["wind_seed"] == j["wind_seed"], key)
    return entries, grid


def wind_hashes(raw, target=None):
    hraw = hashlib.sha256()
    hused = hashlib.sha256()
    with raw.open("rb") as inp:
        old = inp.read(2)
        require(struct.unpack("<h", old)[0] == 8, raw)
        new = struct.pack("<h", 7)
        hraw.update(old)
        hused.update(new)
        if target is not None:
            target.write(new)
        while chunk := inp.read(1024 * 1024):
            hraw.update(chunk)
            hused.update(chunk)
            if target is not None:
                target.write(chunk)
    return hraw.hexdigest(), hused.hexdigest()


def check_wind(tag, info, out=None):
    require(digest(HERE / "TurbSim" / (tag + ".inp")) == info["input_sha256"], tag)
    raw = DATA / "Raw" / "Wind" / (tag + ".bts")
    raw_id, solver_id = wind_hashes(raw, out)
    require((raw_id, solver_id) == (info["raw_sha256"], info["solver_sha256"]), tag)


def check():
    decks, grid = inventory()
    checked = {}
    for items in decks.values():
        for path, want in items.values():
            if path not in checked:
                checked[path] = digest(path)
            require(checked[path] == want, path)
    for tag, info in grid.items():
        check_wind(tag, info)
    return dict(cases=len(decks), wind_fields=len(grid), shared_and_specific_texts=len(checked))


def assemble(key, destination, controller):
    decks, grid = inventory()
    require(key in decks, key)
    dest = Path(destination).resolve()
    require(not dest.is_relative_to(DATA), "Choose a new directory outside the supplied data")
    require(digest(controller) == CONTROLLER, "Controller checksum")
    dest.mkdir(parents=True, exist_ok=False)
    for name, (src, want) in decks[key].items():
        out = dest / name
        require(out.resolve().is_relative_to(dest), name)
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, out)
        require(digest(out) == want, name)
    with (dest / "wind.bts").open("xb") as out:
        check_wind(key[1], grid[key[1]], out)
    require(digest(dest / "wind.bts") == grid[key[1]]["solver_sha256"], key)
    shutil.copyfile(controller, dest / "libdiscon.dll")
    require(digest(dest / "libdiscon.dll") == CONTROLLER, key)
    return dest


def main():
    parser = argparse.ArgumentParser(description='Build one OpenFAST input directory from the supplied simulation data.')
    parser.add_argument("--case", nargs=2, metavar=("SERIES", "RECORD"))
    parser.add_argument("--out", type=Path)
    parser.add_argument("--controller", type=Path)
    opts = parser.parse_args()
    if not any((opts.case, opts.controller, opts.out)):
        print(check())
        return
    if not all((opts.case, opts.controller, opts.out)):
        parser.error("Use --case, --out and --controller together")
    print(assemble(tuple(opts.case), opts.out, opts.controller))


if __name__ == "__main__":
    main()
