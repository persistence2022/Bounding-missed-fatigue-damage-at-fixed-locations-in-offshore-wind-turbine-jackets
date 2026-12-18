import csv
import json
from pathlib import Path
import numpy as np

HOME = Path(__file__).resolve().parent
DATA = HOME.parent
MODELS = HOME / "Models"
REFERENCE = DATA / "Supplement" / "inputs"
DEFAULT_FIELDS = DATA / "Derived" / "Fields"
FIELDS = DEFAULT_FIELDS


def metadata(folder):
    return json.loads((folder / "geometry.json").read_text(encoding="utf-8-sig"))


def table(path):
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def models(kind):
    return [row["model"] for row in table(HOME / "models.csv") if row["study"] == kind]


def arrays(name):
    with np.load(name, allow_pickle=False) as archive:
        return dict(archive)


def sample_data(series, tag, name):
    return arrays(FIELDS / series / tag / (name + ".npz"))


def rowsave(path, names, data):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(names.split())
        writer.writerows(data)
