from collections import Counter, defaultdict
from pathlib import Path
from decimal import Decimal
from math import isclose, fsum
import csv
import json
import sys


def table(path):
    with path.open('r', encoding='utf-8-sig', newline='') as source:
        yield from csv.DictReader(source)


def collect(data):
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    results = data / 'Supplement' / 'results'
    study = results / 'studies'
    points = results / 'readings' / 'integer'
    geometry = data / 'Main Figures' / 'Geometry' / 'inputs' / 'structure'
    nodes = {int(float(q['joint'])): [float(q[x + '_m']) for x in 'XYZ'] for q in table(geometry / 'nodes.csv')}
    diameter = {int(float(q['prop'])): float(q['D_m']) for q in table(geometry / 'properties.csv')}
    bars = {int(q['member']): [int(q['first']), int(q['second']), diameter[int(q['prop'])]]
            for q in table(geometry / 'members.csv')}
    assert len(nodes) == 30 and len(bars) == 63 and min(r[2] for r in nodes.values()) == -60
    assert all(i in nodes and j in nodes and i != j and d > 0 for i, j, d in bars.values())
    assert [j for j, v in nodes.items() if v[2] == 14.1] == [1, 2, 3]
    assert [j for j, v in nodes.items() if v[2] == -60] == [16, 17, 18]
    conditions = list(table(data / 'Analysis' / 'inputs' / 'environment.csv'))
    parameters = json.loads((data / 'Analysis' / 'parameters.json').read_text(encoding='utf-8-sig'))
    assert len(conditions) == 11 and parameters['grid'] == 64
    record_map = list(table(study / 'T_D' / 'records.csv'))
    assert record_map == list(table(study / 'T_I' / 'records.csv'))
    assert len({r['record'] for r in record_map}) == 33
    assert Counter(int(r['group']) for r in record_map) == {k: 3 for k in range(1, 12)}
    weights = {}
    for r in record_map:
        i, h = int(r['slot']), int(r['group'])
        w = parameters['year_blocks'] * float(conditions[h - 1]['probability']) / 3
        assert isclose(w, float(r['weight']), rel_tol=1e-13) and r['series'] == 'aligned'
        weights[i] = w
    assert len(weights) == 33 and abs(fsum(weights.values()) - 52560) < 1e-9
    locs = list(table(study / 'T_D' / 'locations.csv'))
    assert locs == list(table(study / 'T_I' / 'locations.csv'))
    loc = {int(a['position']): [int(a['joint']), int(a['member']), float(a['theta_deg'])] for a in locs}
    sections = {int(q['section']): loc[int(q['position'])][:2] for q in locs}
    assert len(sections) == 60 and len(loc) == len(locs) == 3840
    assert {tuple(v) for v in loc.values()} == {(j, m, i * 360 / 64) for j, m in sections.values() for i in range(64)}
    assert all(j in bars[m][:2] for j, m in sections.values())

    def annual(model):
        by_address = defaultdict(dict)
        for r in table(study / model / 'record_values.csv'):
            p, i = int(r['position']), int(r['slot'])
            assert i not in by_address[p] and float(r['air']) >= 0
            by_address[p][i] = weights[i] * float(r['air'])
        assert by_address.keys() == loc.keys() and all(x.keys() == weights.keys() for x in by_address.values())
        values = {p: fsum(v.values()) for p, v in by_address.items()}
        summary = {int(r['position']): float(r['air']) for r in table(study / model / 'fixed.csv')}
        assert values.keys() == summary.keys() and all(isclose(v, summary[p], rel_tol=1e-12) for p, v in values.items())
        return values

    static, dynamic = annual('T_I'), annual('T_D')
    i, d = max(static, key=static.get), max(dynamic, key=dynamic.get)
    local = max((k for k in dynamic if loc[k][:2] == loc[i][:2]), key=dynamic.get)
    assert loc[i] == [6, 36, 354.375] and loc[d] == [14, 58, 185.625] and local == i
    assert sum(v == static[i] for v in static.values()) == sum(v == dynamic[d] for v in dynamic.values()) == 1
    loss = 100 * (1 - dynamic[i] / dynamic[d])
    assert 0 < loss < 100
    target = Decimal('0.999')
    radius = Decimal(1)
    decimal_angle = lambda z: Decimal(z).quantize(Decimal('0.001'))
    constraints = list(table(points / 'necessary.csv'))
    assert [int(r['section']) for r in constraints] == [18, 46, 52, 52, 52, 18, 18]
    assert all(max(Decimal(r[k]) for k in ['other_cap', 'exterior_cap']) < target for r in constraints)
    assert all(Decimal(constraints[k]['upper_deg']) < Decimal(constraints[k + 1]['lower_deg']) for k in [2, 3])
    caps = list(table(points / 'endcaps.csv'))
    assert len(caps) == 2 and [r['vertex'] for r in caps] == [r['vertex'] for r in constraints[-2:]]
    assert all(max(Decimal(r[k]) for k in ['clipped_cap', 'outside_cap', 'other_cap']) < target for r in caps)
    left, right = decimal_angle(caps[0]['stop_deg']) + radius, decimal_angle(caps[1]['start_deg']) - radius
    limits = [r for r in table(data / 'Derived' / 'angular_limits.csv') if Decimal(r['radius_deg']) == radius]
    sites = list(table(points / 'sites.csv'))
    selected = [r for r in table(points / 'retained.csv') if Decimal(r['radius_deg']) == radius]
    assert [r['plan'] for r in selected] == ['2', '3'] and len(limits) == 2
    layouts = []
    for step, plan in zip([Decimal('1'), Decimal('0.1')], selected):
        rule, = (r for r in limits if Decimal(r['step_deg']) == step)
        assert left == Decimal(rule['open_left_deg']) and right == Decimal(rule['open_right_deg'])
        candidates = [x * step for x in range(int(360 / step)) if left < x * step < right]
        assert candidates == [Decimal(x) for x in rule['strict_candidates_deg'].split()]
        lower = 5 if candidates else 6
        guarantee = min(Decimal(plan[k]) for k in ['air', 'cp', 'free'])
        assert guarantee == Decimal(plan['lower']) and guarantee >= target
        settings = {}
        for q in sites:
            if q['plan'] != plan['plan']:
                continue
            j, m = sections[int(q['section'])]
            centre = decimal_angle(q['centre_deg'])
            assert Decimal(q['radius_deg']) == radius and centre % step == 0
            assert abs(Decimal(q['centre_deg']) - centre) < Decimal('1e-12')
            settings.setdefault(m, dict(joint=j, angles_deg=[]))['angles_deg'].append(float(centre))
        assert set(settings) == {36, 31, 58} and len(settings[31]['angles_deg']) == 3 and len(settings[58]['angles_deg']) == 1
        count = sum(len(s['angles_deg']) for s in settings.values())
        assert lower == count == int(rule['proved_minimum']) == int(plan['points'])
        layouts.append(dict(step_deg=float(step), minimum=count, retained_lower=float(guarantee), settings=settings))
    assert all(layouts[0]['settings'][m] == layouts[1]['settings'][m] for m in [31, 58])
    assert layouts[0]['settings'][36]['angles_deg'] == [356, 357]
    assert layouts[1]['settings'][36]['angles_deg'] == [356.6] and left < Decimal('356.6') < right
    return dict(jacket=dict(nodes_m=nodes, connectivity_and_diameter_m=bars, interface_m=[0, 0, 30],
                            rigid_links=[1, 2, 3], feet=[16, 17, 18], rated_MW=15),
                states=len(conditions), aligned_simulations=len(record_map), ends=len(sections), angles=parameters['grid'],
                annual_air=dict(static_choice=loc[i], dynamic_choice=loc[d], dynamic_on_static_end=loc[local],
                                dynamic_at_static=dynamic[i], dynamic_peak=dynamic[d], missed_percent=loss),
                design=dict(target=float(target), radius_deg=float(radius), laws=parameters['law_names'],
                            open_bounds_deg=[float(left), float(right)], layouts=layouts))


if __name__ == '__main__':
    root = Path(__file__).resolve().parent
    data = Path(sys.argv[1]) if len(sys.argv) > 1 else root.parent
    dest = Path(sys.argv[2]) if len(sys.argv) > 2 else root / 'inputs.json'
    content = json.dumps(collect(data), ensure_ascii=False, allow_nan=False, indent=2)
    dest.write_text(content + '\n', encoding='utf-8', newline='\n')
