from pathlib import Path
import csv
import sys
from decimal import Decimal as D
from itertools import combinations

BASE = Path(__file__).resolve().parent / 'Supplement' / 'results' / 'readings' / 'integer'
TARGET = D('0.999')


def read_table(name):
    with (BASE / (name + '.csv')).open(encoding='utf-8-sig', newline='') as source:
        return list(csv.DictReader(source))


def degrees(value):
    exact = D(value)
    fixed = exact.quantize(D('0.001'))
    if abs(exact - fixed) > D('1e-12'):
        raise ValueError(value)
    return fixed


def geometry():
    limits = read_table('necessary')
    assert len(limits) == 7
    assert [int(t['section']) for t in limits] == [18, 46, 52, 52, 52, 18, 18]
    assert all(max(D(t['other_cap']), D(t['exterior_cap'])) < TARGET for t in limits)
    for a, b in combinations(limits[:5], 2):
        if a['section'] == b['section']:
            assert D(a['upper_deg']) < D(b['lower_deg'])
    a, b = read_table('endcaps')
    for v, u in zip([a, b], limits[-2:]):
        assert u['vertex'] == v['vertex']
        assert max(D(v[x]) for x in ['other_cap', 'clipped_cap', 'outside_cap']) < TARGET
    left = degrees(a['stop_deg'])
    right = degrees(b['start_deg'])
    assert left == degrees(limits[5]['lower_deg']) and right == degrees(limits[6]['upper_deg'])
    assert max(D(limits[j]['lower_deg']) for j in [0, 6]) < left
    assert min(D(limits[j]['upper_deg']) for j in [0, 5]) > right
    return left, right


def feasible_counts():
    points = read_table('sites')
    for row in read_table('retained'):
        settings = [r for r in points if r['plan'] == row['plan']]
        radius = degrees(row['radius_deg'])
        assert int(row['points']) == len(settings)
        assert all(degrees(s['radius_deg']) == radius for s in settings)
        assert min(D(row[k]) for k in ['air', 'cp', 'free']) == D(row['lower'])
        assert D(row['lower']) >= TARGET
        yield radius, len(settings), [degrees(s['centre_deg']) for s in settings]


def report():
    a, b = geometry()
    choices = list(feasible_counts())
    for row in read_table('intersection'):
        d = degrees(row['radius_deg'])
        left, right = a + d, b - d
        assert degrees(row['left_deg']) == left and degrees(row['right_deg']) == right
        for step in (D('1'), D('0.1')):
            grid = [step * k for k in range(int(D(360) / step))]
            closed = [p for p in grid if left <= p <= right]
            guard = [p for p in grid if left < p < right]
            if step == 1:
                assert bool(closed) == bool(int(row['integer_overlap']))
            if d == 1:
                assert guard == ([] if step == 1 else [D('356.6')])
            if d == D('0.625') and step == 1:
                assert closed == [357] and not guard
            lower = 5 if guard else 6
            plans = [n for r, n, points in choices if d <= r and all(x % step == 0 for x in points)]
            assert not plans or min(plans) >= lower
            upper = min(plans) if plans else None
            yield [d, step, left, right, len(closed), len(guard), ' '.join(map(str, guard)),
                   lower, upper, lower if lower == upper else None]


def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['radius_deg', 'step_deg', 'open_left_deg', 'open_right_deg',
                     'closed_count', 'strict_count', 'strict_candidates_deg',
                     'necessary_count', 'demonstrated_count', 'proved_minimum'])
    writer.writerows(report())


if __name__ == '__main__':
    main()
