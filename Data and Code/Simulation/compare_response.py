import argparse
import struct
from pathlib import Path
import numpy as np


def read(path, seconds):
    if seconds not in (5, 700):
        raise ValueError("Choose the duration of the example or full case")
    with path.open("rb") as stream:
        fid, count, samples, t0, dt, size = struct.unpack("<hiiddi", stream.read(30))
        if (fid, count, samples, t0, dt) != (3, 484, 100 * seconds + 1, 0., 0.01) or not 0 < size <= 4096:
            raise ValueError((fid, count, samples, t0, dt, size))
        stream.read(size)
        channels = [stream.read(10).decode("ascii").strip() for _ in range(count + 1)]
        units = [stream.read(10).decode("ascii").strip() for _ in range(count + 1)]
        offset = stream.tell()
        if len(set(channels)) != count + 1 or channels[0] != "Time":
            raise ValueError("Channel order or names")
        if path.stat().st_size != offset + count * samples * 8:
            raise ValueError("Incomplete or excess data")
    return channels, units, np.memmap(path, mode="r", offset=offset, dtype="<f8", shape=(samples, count))


def compare(reference, simulated, seconds=700):
    names, units, ref = read(reference, seconds)
    channels, labels, test = read(simulated, seconds)
    if names != channels or units != labels:
        raise ValueError("Channel or unit mismatch")
    count = np.zeros(484, dtype=np.int64)
    difference = np.zeros(484, dtype=np.float64)
    peak = difference.copy()
    identical = True
    for lo in range(0, len(ref), 2048):
        a, b = ref[lo:lo+2048], test[lo:lo+2048]
        if not (np.isfinite(a).all() and np.isfinite(b).all()):
            raise ValueError("Non-finite response")
        identical = identical and np.array_equal(a.view("<u8"), b.view("<u8"))
        count += np.count_nonzero(a != b, axis=0)
        difference = np.maximum(difference, np.max(np.abs(a - b), axis=0))
        peak = np.maximum(peak, np.max(np.abs(a), axis=0))
    rows = [[x, unit, int(n), float(d), float(p), float(d/p) if p > 0 else None]
            for x, unit, n, d, p in zip(names[1:], units[1:], count, difference, peak)]
    summary = dict(channels=ref.shape[1], samples=ref.shape[0], values=ref.size,
                   equal_payload=bool(identical), changed=int(count.sum()))
    return rows, summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Compare sampled OpenFAST responses while allowing the creation time to change.')
    parser.add_argument("reference", type=Path)
    parser.add_argument("simulation", type=Path)
    parser.add_argument("--seconds", type=int, choices=(5, 700), default=700)
    args = parser.parse_args()
    detail, result = compare(args.reference, args.simulation, args.seconds)
    print(result)
    for row in detail:
        if row[2]:
            print(*row)
    if result["changed"]:
        raise SystemExit("Response samples differ")
