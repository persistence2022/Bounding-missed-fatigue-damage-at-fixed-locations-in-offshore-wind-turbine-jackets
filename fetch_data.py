import argparse
import bisect
import csv
import hashlib
import io
import itertools
import os
from pathlib import Path, PurePosixPath
import re
import tempfile
import time
import urllib.request
import zipfile


ROOT = Path(__file__).resolve().parent
URL = "https://github.com/persistence2022/Bounding-missed-fatigue-damage-at-fixed-locations-in-offshore-wind-turbine-jackets/releases/download/fixed-locations/"
ARCHIVE = "bb2b45cddcc967fa5c0846643eafeca841a94eb56a7a1d504510e1a4ed27b2a1"
MANIFEST = "a20e0c1ea8dd3016babb40b8526bcefa11ad5a1ea56bbd1177e530b04462dbbb"
BLOCK = 4 * 1024 * 1024


def require(value, message):
    if not value:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src))


def read_parts():
    listing = ROOT / "parts.csv"
    require(digest(listing) == "2e243ce23fbda1a3a2ce060af464b488467eb6b2897e48bdc91efe63b3dab359", "Unexpected parts.csv")
    entries = records(listing)
    for number, row in enumerate(entries, 1):
        require(row["name"] == f"Data_and_Code.zip.{number:03d}", "Part order")
        require(0 < int(row["bytes"]) < 2 ** 31, "Part size")
        require(re.fullmatch("[0-9a-f]{64}", row["sha256"]), "Part hash")
    return entries


def obtain(row, folder, offline):
    path = folder / row["name"]
    size = int(row["bytes"])
    matches = lambda f: f.stat().st_size == size and digest(f) == row["sha256"]
    if path.exists():
        require(matches(path), f"Check the local copy of {path.name}")
        return path
    if offline:
        raise FileNotFoundError(path)
    request = urllib.request.Request(URL + path.name, headers={"User-Agent": "Jacket-research-data"})
    for attempt in range(5):
        tmp = None
        try:
            with tempfile.NamedTemporaryFile(dir=folder, delete=False) as target:
                tmp = Path(target.name)
                with urllib.request.urlopen(request, timeout=180) as response:
                    require(response.url.startswith("https://"), "Expected HTTPS")
                    while chunk := response.read(BLOCK):
                        target.write(chunk)
                        require(target.tell() <= size, f"Excess bytes in {path.name}")
            require(matches(tmp), f"Incomplete or incorrect download of {path.name}")
            tmp.replace(path)
            return path
        except (OSError, ValueError) as exc:
            if attempt == 4:
                raise
            print(path.name, type(exc).__name__, "retrying", flush=True)
            time.sleep(2 ** (attempt + 1))
        finally:
            if tmp is not None:
                tmp.unlink(missing_ok=True)


class Parts(io.RawIOBase):
    def __init__(self, paths):
        self.paths = paths
        self.limits = list(itertools.accumulate(p.stat().st_size for p in paths))
        self.pos = 0
        self.index = -1
        self.handle = None

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=os.SEEK_SET):
        origin = {os.SEEK_SET: 0, os.SEEK_CUR: self.pos, os.SEEK_END: self.limits[-1]}[whence]
        if origin + offset < 0:
            raise OSError("Negative offset")
        self.pos = origin + offset
        return self.pos

    def readinto(self, buffer):
        index = bisect.bisect_right(self.limits, self.pos)
        if index == len(self.paths):
            return 0
        if self.index != index:
            if self.handle is not None:
                self.handle.close()
            self.handle = self.paths[index].open("rb")
            self.index = index
        self.handle.seek(self.pos - (self.limits[index - 1] if index else 0))
        count = self.handle.readinto(buffer)
        self.pos += count
        return count

    def close(self):
        if self.handle is not None:
            self.handle.close()
        super().close()


def install(paths, location):
    with io.BufferedReader(Parts(paths), buffer_size=1024 * 1024) as src:
        require(hashlib.file_digest(src, "sha256").hexdigest() == ARCHIVE, "Archive checksum")
        src.seek(0)
        with zipfile.ZipFile(src) as archive:
            key = "Data and Code/files.csv"
            info = archive.read(key)
            require(hashlib.sha256(info).hexdigest() == MANIFEST, "File manifest checksum")
            tab = list(csv.DictReader(io.StringIO(info.decode("utf-8-sig"))))
            files = {"Data and Code/" + row["path"]: (int(row["bytes"]), row["sha256"]) for row in tab}
            files[key] = (len(info), MANIFEST)
            require(len(files) == len(tab) + 1 == len(archive.infolist()), "File count")
            require(set(files) == set(archive.namelist()), "Archive members")
            todo = []
            for name, (length, signature) in files.items():
                parts = PurePosixPath(name).parts
                require(parts[0] == "Data and Code" and ".." not in parts and "\\" not in name and ":" not in name, name)
                target = location.joinpath(*parts)
                require(target.resolve() == target, f"Check links on the path to {target}")
                require(archive.getinfo(name).file_size == length, name)
                if target.exists():
                    require(target.is_file() and target.stat().st_size == length and digest(target) == signature,
                            f"Local file differs. Choose a new destination with --destination. File {target}")
                else:
                    todo.append((name, target, signature))
            for i, (name, target, signature) in enumerate(todo, 1):
                target.parent.mkdir(exist_ok=True, parents=True)
                tmp = None
                try:
                    with archive.open(name) as source, tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as dest:
                        tmp = Path(dest.name)
                        while block := source.read(BLOCK):
                            dest.write(block)
                    require(digest(tmp) == signature, name)
                    require(not target.exists(), name)
                    tmp.replace(target)
                finally:
                    if tmp is not None:
                        tmp.unlink(missing_ok=True)
                if i % 100 == 0:
                    print(f"Extracted {i} of {len(todo)} files", flush=True)
            print(f"Verified {len(files)} files in", location / "Data and Code")


def main():
    arg = argparse.ArgumentParser(description="Download and verify the jacket fatigue data and programs")
    arg.add_argument("--parts", type=Path, default=ROOT / "parts", help="Directory for the archive parts")
    arg.add_argument("--destination", type=Path, default=ROOT, help="Parent directory for Data and Code")
    arg.add_argument("--offline", action="store_true", help="Use local parts only")
    args = arg.parse_args()
    args.parts.mkdir(parents=True, exist_ok=True)
    entries = read_parts()
    paths = []
    for index, row in enumerate(entries, 1):
        path = obtain(row, args.parts, args.offline)
        print(f"{index} of {len(entries)} parts verified", flush=True)
        paths.append(path)
    install(paths, args.destination.resolve())


if __name__ == "__main__":
    main()
