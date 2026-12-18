from pathlib import Path
import argparse
import shutil
import assemble as sim

HERE = Path(__file__).resolve().parent
EX = HERE / "examples"
PREFIX = "F04_R01"
KINDS = ("aligned", "oblique", "mesh03", "modes06", "modes30", "timehalf")


def example(name, directory, library):
    sim.require(name in KINDS, name)
    dest = Path(directory).resolve()
    sim.require(not dest.is_relative_to(sim.DATA), "Choose a new folder outside the supplied data")
    sim.require(sim.digest(library) == sim.CONTROLLER, "Controller checksum")
    decks, _ = sim.inventory()
    plan = decks["aligned", "F04_R07"].copy()
    replacements = [r for r in sim.table(EX / "settings.csv") if r["series"] == name]
    sim.require({r["file"] for r in replacements} == {"base.fst", "sea.dat", "sd.dat"}
                and len(replacements) == 3, name)
    for row in replacements:
        file = row["file"]
        plan[file] = EX / name / file, row["sha256"]
    wind = sim.table(EX / "wind.csv")
    sim.require(len(wind) == 1 and wind[0]["record"] == PREFIX, "Example wind")
    info = wind[0]
    sim.require(sim.digest(EX / "wind.inp") == info["input_sha256"], "TurbSim inputs")
    dest.mkdir(parents=True, exist_ok=False)
    for filename, (source, expected) in plan.items():
        out = dest / filename
        sim.require(out.resolve().is_relative_to(dest), filename)
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, out)
        sim.require(sim.digest(out) == expected, filename)
    with (dest / "wind.bts").open("xb") as out:
        hashes = sim.wind_hashes(sim.DATA / "Raw" / "Example" / (PREFIX + ".bts"), out)
    sim.require(hashes == (info["raw_sha256"], info["solver_sha256"]), "Example wind output")
    shutil.copyfile(library, dest / "libdiscon.dll")
    sim.require(sim.digest(dest / "libdiscon.dll") == sim.CONTROLLER, "Controller copy")
    return dest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Prepare a five-second response used by the numerical examples.')
    parser.add_argument("--case", required=True, choices=KINDS)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--controller", type=Path, required=True)
    args = parser.parse_args()
    print(example(args.case, args.out, args.controller))
