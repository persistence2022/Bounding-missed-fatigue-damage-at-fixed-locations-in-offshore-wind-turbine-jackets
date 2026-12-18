import argparse
from collections import Counter
import csv
from datetime import datetime, timedelta
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

HOME = Path(__file__).resolve().parent
RAW = HOME / 'Raw'
INDEX = HOME / 'Supplement' / 'inputs' / 'observation'
CHANNELS = ('L1_FBSG_01', 'L1_FBSG_02')
WINDOW = 120000


def read_rows(file):
    with (INDEX / file).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def paired_values(g, item):
    if any(name not in g for name in CHANNELS):
        assert item['result'] == 'missing_pair'
        return None
    clocks = []
    data = []
    for i, name in enumerate(CHANNELS, 1):
        key = str(i)
        assert name == item['key' + key]
        sensor = g[name]
        attrs = sensor.attrs
        assert attrs['SamplingFrequency'] == item['sample_rate' + key] == '200Hz'
        assert attrs['StartTime'] == item['start' + key]
        assert attrs['StopTime'] == item['stop' + key]
        time = sensor['Time'][...].reshape(-1)
        value = sensor['Value'][...].reshape(-1)
        assert time.dtype == value.dtype == np.dtype('<f4')
        assert len(time) == len(value) == int(item['n' + key])
        clocks.append(time)
        data.append(value)
    assert np.array_equal(*clocks)
    samples, tail = divmod(len(clocks[0]), WINDOW)
    assert (samples, tail) == (int(item['blocks']), int(item['tail']))
    if samples == 0:
        assert item['result'] == 'short'
        return None
    assert item['result'] == 'segmented'
    x = np.column_stack((clocks[0], *data))
    assert np.isfinite(x).all()
    t = clocks[0].astype(np.float64)
    assert np.all(np.diff(t) > 0)
    assert abs(np.max(np.abs(np.diff(t) - 0.005)) - float(item['max_dt_error_s'])) < 1e-12
    return x[:samples * WINDOW].reshape(samples, WINDOW, 3)


def rebuild(output=None):
    if output is not None:
        if output.resolve().is_relative_to(HOME):
            raise ValueError('Choose a new directory outside Data and Code')
        output.mkdir(parents=True, exist_ok=False)
    groups = read_rows('groups.csv')
    retained = read_rows('blocks.csv')
    files = read_rows('files.csv')
    index = {(a['source'], a['group'], int(a['offset'])): a for a in retained}
    assert len(index) == len(retained) == 475
    assert len(groups) == 487 and len(files) == 10
    results = Counter()
    seen = set()
    intervals = []
    for file in files:
        name = file['source']
        path = RAW / name
        assert path.resolve().is_relative_to(RAW.resolve())
        assert path.stat().st_size == int(file['bytes'])
        cases = {u['group']: u for u in groups if u['source'] == name}
        with h5py.File(path, 'r') as store:
            parent = store['Aventa']
            assert set(cases) == set(parent.keys()) and len(cases) == int(file['groups'])
            for key, row in cases.items():
                series = paired_values(parent[key], row)
                results[row['result']] += 1
                if series is None:
                    continue
                assert row['start1'] == row['start2']
                start = datetime.strptime(row['start1'], '%Y/%m/%d %H:%M:%S')
                for k, block in enumerate(series):
                    info = index.pop((name, key, k * WINDOW))
                    assert info['number'] == row['number']
                    a = start + timedelta(seconds=600 * k)
                    b = a + timedelta(seconds=600)
                    assert datetime.fromisoformat(info['first']) == a
                    assert datetime.fromisoformat(info['finish']) == b
                    intervals.append((a, b))
                    raw = block.astype('<f4', copy=False).tobytes(order='C')
                    digest = hashlib.sha256(raw).hexdigest()
                    assert digest not in seen and digest == info['sha256']
                    seen.add(digest)
                    label = 'E' + info['block'].zfill(4) + '.bin'
                    assert info['path'] == 'series/' + label
                    assert (INDEX / info['path']).read_bytes() == raw
                    if output is not None:
                        with (output / label).open('xb') as stream:
                            stream.write(raw)
    intervals.sort()
    assert all(u[1] <= v[0] for u, v in zip(intervals, intervals[1:]))
    assert results == dict(segmented=475, short=8, missing_pair=4)
    assert not index and len(seen) == len(retained)
    return dict(files=len(files), groups=len(groups), outcomes=results,
                dates=len({d.date() for d, _ in intervals}), records=len(seen),
                samples_per_record=WINDOW, sample_pairs=WINDOW * len(seen),
                nonoverlap=True, identical_bytes=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path)
    print(json.dumps(rebuild(parser.parse_args().out), indent=2))
