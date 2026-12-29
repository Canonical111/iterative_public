"""Check the supplementary CSV projections from the recorded sector endpoints.

All comparisons use exact fractions. No optimization or certificate evaluation.
"""
from collections import defaultdict
from fractions import Fraction as F
import hashlib
import json
from tables import ROOT, rows

DATA = ROOT / 'data' / 'additional'


def read(name):
    return rows(DATA / (name + '.csv'))


def interval(r):
    return F(r['lo']), F(r['hi'])


def check_additional():
    meta = json.loads((ROOT / 'snapshot.json').read_text())['additional']
    assert hashlib.sha256((DATA / 'SHA256SUMS').read_bytes()).hexdigest() == meta['sha256']
    inputs = json.loads((DATA / 'inputs.json').read_text())
    chains = read('chains')
    direct = {r['case']: r for r in chains}
    assert len(inputs) == len(chains) == meta['systems'] == 9 and direct.keys() == inputs.keys()
    bounds = read('bounds')
    names = {r['side'] for r in bounds}
    assert len(names) == len(bounds) == meta['spectra'] == 14
    assert {r['case'] for r in bounds} == inputs.keys()
    channels, floors = defaultdict(list), {}
    for r in read('levels'):
        key = r['case'], F(r['j']), r['g']
        lo, hi = interval(r)
        assert key[0] in inputs and key[1] <= lo <= hi
        assert (key[1].denominator == 2) == (key[2] == '2')
        assert set(r['bulk'].split()) <= names and bool(r['bulk']) == (key[2] != '2')
        assert int(r['k']) == 1 + len(channels[key])
        channels[key].append(r)
    for r in read('residual'):
        key = r['case'], F(r['j']), r['g']
        assert key not in floors and len(channels[key]) == int(r['ranks'])
        floors[key] = max(key[1], F(r['floor']))
    assert channels.keys() == floors.keys()
    ordered = read('ordered')
    assert len(ordered) == meta['ordered_rows'] == sum(int(r['ranks']) for r in bounds)
    counts, twist = read('counts'), read('finite_twists')
    for tab in (ordered, counts, twist):
        assert {r['side'] for r in tab} == names
    for case, cfg in inputs.items():
        related = [r for r in bounds if r['case'] == case]
        paired = cfg['family'] == 'zpair'
        assert len(related) == (2 if paired else 1)
        assert len({(r['c0'], r['c1']) for r in related}) == 1
        assert direct[case]['family'] == cfg['family']
        c, dc = F(cfg['c']), F(cfg['dc'])
        for r in related:
            assert c - dc <= F(r['c0']) <= F(r['c1']) <= c + dc
            assert r['round'] == direct[case]['after']
            name = r['side']
            sectors = {g for (tag, _, g), rs in channels.items() if tag == case
                       and any(name in row['bulk'].split() for row in rs)}
            assert sectors in ({'1'}, {'1', '-1'}, {'1', '3'})
            if cfg['family'] == 'ordinary':
                assert sectors == {'1'}
            if paired:
                assert len(sectors) == 2
            for (tag, _, g), rs in channels.items():
                if tag == case:
                    assert all((name in row['bulk'].split()) == (g in sectors) for row in rs)
            check_projection(r, sectors, channels, floors, ordered, counts, twist)
    print(f"{len(names)} supplementary spectra from {len(inputs)} systems verified against "
          f"{len(ordered)} local ranks, {len(counts)} counts and {len(twist)} finite-spin twist bounds.")


def check_projection(summary, sectors, channels, floors, ordered, counts, twist):
    case, name = summary['case'], summary['side']
    local = [r for r in ordered if r['side'] == name]
    assert len(local) == int(summary['ranks']) and all(r['case'] == case for r in local)
    assert max(int(r['spin']) for r in local) == int(summary['peak_spin'])
    limits = {j: (int(summary[p + '_lo']), int(summary[p + '_hi']) if summary[p + '_hi'] else None)
              for j, p in enumerate(('scalar', 'pair'))}
    intervals, edges = {}, {}
    for spin in range(max(8, 1 + int(summary['peak_spin']))):
        records = [r for r in local if int(r['spin']) == spin]
        bands = [(*interval(r), g) for g in sectors for r in channels.get((case, spin, g), [])]
        assert len(bands) == len(records), (name, spin)
        by_sector = {g: floors.get((case, spin, g), F(spin)) for g in sectors}
        edge = edges[spin] = min(by_sector.values())
        left = sorted(a for a, _, _ in bands)
        right = sorted(b for _, b, _ in bands)
        low_count, high_count = limits.get(spin, (0, None))
        values = intervals[spin] = list(map(interval, records))
        for i, rec in enumerate(records):
            k = i + 1
            lo, hi = min(edge, left[i]), right[i]
            if high_count is not None and k > high_count:
                lo = max(lo, F(2))
            if k <= low_count:
                hi = min(hi, F(2))
            assert int(rec['rank']) == k and values[i] == (lo, hi) and lo <= hi, (name, spin, k)
            candidates = {g for a, b, g in bands if a <= hi and lo <= b}
            candidates.update(g for g, floor in by_sector.items() if floor <= hi)
            assert candidates == set(rec['sectors'].split())
            assert rec['tail_possible'] == str(hi >= edge)
            separated = hi < edge and (i == 0 or values[i-1][1] < lo)
            separated &= k == len(values) or hi < values[k][0]
            assert rec['isolated'] == str(separated)
    assert intervals[0][0] == (F(summary['light0']), F(summary['light1']))
    cuts = [r for r in counts if r['side'] == name]
    assert sorted(int(r['below']) for r in cuts) == [1, 2, 3, 4, 5, 6, 8]
    for row in cuts:
        d = int(row['below'])
        minimum, maximum = 0, 0
        for spin in range(d):
            forced = sum(b < d for a, b in intervals[spin])
            possible = sum(a < d for a, b in intervals[spin]) if edges[spin] >= d else None
            lb, ub = limits.get(spin, (0, None))
            if d >= 2:
                forced = max(forced, lb)
            if d <= 2 and ub is not None:
                possible = min(ub, possible) if possible is not None else ub
            if spin == 0:
                assert row['scalar_low'] == str(forced)
                assert row['scalar_high'] == ('' if possible is None else str(possible))
            weight = 2 if spin else 1
            minimum += weight * forced
            maximum = None if possible is None or maximum is None else maximum + weight * possible
        assert row['signed_low'] == str(minimum)
        assert row['signed_high'] == ('' if maximum is None else str(maximum))
    for r in twist:
        if r['side'] == name:
            spins = range(int(r['spin_min']), int(r['spin_max']) + 1)
            lo = min((intervals[j][0][0] if intervals[j] else edges[j]) - j for j in spins)
            hi, who = min((intervals[j][0][1] - j, j) for j in spins if intervals[j])
            assert interval(r) == (lo, hi)
            assert who == int(r['upper_from_spin'])
