import argparse
import csv
import itertools
import math
import os
import sys
from pathlib import Path

import continuous_controls as cc
import grid_extension as grid
import numpy as np


ACTIONS = ('Moment', 'Thrust')
PAIRS = ('Design', 'A24', 'A20MATCH')
FIXED = tuple(str(digit)*7 for digit in range(6))
MODELS = [(0, 0.)] + list(itertools.product((147, 148, 167), (-0.01, 0.01)))
REFERENCE = '2333033'
WITNESS = '0555255'
THRESHOLD = 0.8


def orbit(word):
    pairs = list(itertools.combinations(range(4), 2))
    words = []
    for offset, sign in itertools.product(range(4), (-1, 1)):
        perm = [str(pairs.index(tuple(sorted((offset+sign*x) % 4 for x in pair))))
                for pair in pairs]
        words.append(''.join(perm[int(digit)] for digit in word))
    assert len(set(words)) == 8 and WITNESS in words
    return words


def attain(a, guess):
    x = cc.components(a)
    ids = np.arange(456)[:, None]
    angles = np.arange(128)*2*np.pi/128
    peak = sum(cc.response(x, ids, angles, guess))
    ends, ang = np.unravel_index(np.argpartition(peak.ravel(), -72)[-72:], peak.shape)
    phi = angles[ang]
    for width in (.04, .002, .0001, 5.e-6, 2.5e-7, 1.25e-8):
        phis = phi[:, None] + np.linspace(-width, width, 41)
        val = sum(cc.response(x, ends[:, None], phis, guess))
        phi = phis[np.arange(len(ends)), val.argmax(1)]
    left, right = .8, 1.3
    for _ in range(48):
        mid = .5*(left+right)
        val = sum(cc.response(x, ends, phi, mid))
        if val.max() > THRESHOLD + 2.e-10:
            right = mid
        else:
            left = mid
    j = sum(cc.response(x, ends, phi, right)).argmax()
    return ends[j], phi[j] % (2*np.pi), right


def bracket(model, reduced, force, word, lo, hi, guess):
    uniform = word == 'uniform'
    a, residual = cc.solve(model, force, '' if uniform else word, lo, hi)
    assert residual < 1.e-7
    _, _, guess = attain(a, guess)
    i, phi, upper = attain(a, guess)
    lower = upper - 4.e-9
    bound, _, coverage = cc.cover(reduced, a, uniform, lo, hi, lower)
    dy, dz = cc.response(cc.components(a), i, phi, upper, True)
    assert dy + dz > THRESHOLD + 1.e-10 and bound <= THRESHOLD - 1.e-10
    assert abs(coverage-1.) < 1.e-9
    return dict(word=word, upper=upper, lower=lower, upperJ_at_lower=bound,
                attainedJ_at_upper=dy+dz, member=i//2+1, end=i%2+1, angle=np.degrees(phi),
                Dy=dy, Dz=dz)


def summarise(case, results, variants):
    low = {row['word']: row['lower'] for row in results}
    high = {row['word']: row['upper'] for row in results}
    assert len(results) == len(low) == 15
    first = min(variants, key=high.get)
    first_fixed = min(high[k] for k in FIXED)
    first_fixed_lower = min(low[k] for k in FIXED)
    assert high[first] < first_fixed_lower and first_fixed < low['uniform']
    assert all(high[k] < low['uniform'] or low[k] > high['uniform'] for k in FIXED)
    load, count_fixed, count_candidates = '', '', ''
    if case['loading'] == 'Moment':
        load = 1.0754 if case['pair'] == 'Design' else 1.07595
        assert all(high[k] <= load or low[k] >= load for k in high)
        count_fixed = sum(high[k] <= load for k in FIXED)
        count_candidates = sum(high[k] <= load for k in variants)
    return dict(**case, uniform=high['uniform'], fixed_first=first_fixed,
                fixed_last=max(high[k] for k in FIXED), choice=first,
                candidate_first=high[first], gap_minimum=first_fixed_lower-high[first],
                candidate_last=max(high[k] for k in variants), common_load=load,
                fixed_above=count_fixed, candidate_above=count_candidates,
                uniform_lower=low['uniform'], fixed_first_lower=first_fixed_lower,
                fixed_before_uniform=sum(high[k] < low['uniform'] for k in FIXED),
                upper_2333033=high[REFERENCE], upper_0555255=high[WITNESS])


def compute(root):
    sys.path.insert(0, str(root/'spatial_study'))
    from check_critical import components
    cc.components, cc.grid = components, grid
    inputs = root/'mechanical_study'/'inputs'
    nodes = np.loadtxt(inputs/'nodes.csv', delimiter=',', skiprows=1)[:, 1:]
    members = grid.readrows(inputs/'members.csv')
    bins = grid.readrows(inputs/'spectra_bins.csv')
    assert len(members) == 228 and nodes.shape == (89, 3) and len(bins) == 4007
    cc.sy, cc.sz = [grid.Spectrum(ch, bins) for ch in ('My', 'Mz')]
    ratios = {r['Scale']: (float(r['LowRatio']), float(r['HighRatio']))
              for r in grid.readrows(root/'spatial_study/results/layouts.csv')}
    variants = orbit(REFERENCE)
    summary, points = [], []
    for elem, dt in MODELS:
        model = grid.assemble(nodes, members, 17, elem, dt)
        cc.beta, cc.knee, cc.a1, cc.a2 = cc.material(model[2])
        for action in ACTIONS:
            force = cc.load_matrix(action == 'Thrust')
            reduced = cc.condensation(model, force)
            guess = 1.0755 if action == 'Moment' else 1.0545
            for pair in PAIRS:
                lo, hi = ratios[pair]
                case = dict(changed_member=elem, delta_mm=dt, loading=action, pair=pair)
                rows = [bracket(model, reduced, force, word, lo, hi, guess)
                        for word in ['uniform', *FIXED, *variants]]
                points.extend(dict(**case, **row) for row in rows)
                summary.append(summarise(case, rows, variants))
    assert len(points) == 630 and len(summary) == 42
    return points, summary


def shared_status(witness_upper, restricted_lower, restricted_upper, baseline_lower):
    if witness_upper < restricted_lower:
        return 'yes'
    if restricted_upper <= baseline_lower:
        return 'no'
    return 'unresolved'


def shared_windows(summary, families, controls):
    rows = []
    for action, pair in itertools.product(ACTIONS, PAIRS):
        fs = {r['family']: r for r in families if r['loading'] == action and r['pair'] == pair}
        scenario = 'Reference' if action == 'Moment' else action
        uniform, = [r for r in controls if r['Scenario'] == scenario and
                    r['Scale'] == pair and r['Class'] == 'Uniform']
        cases = [r for r in summary if r['loading'] == action and r['pair'] == pair]
        assert {(r['changed_member'], r['delta_mm']) for r in cases} == set(MODELS)
        base, = [r for r in cases if r['changed_member'] == 0]
        all_lo, all_hi = (float(fs['All'][key]) for key in ('lower', 'upper'))
        fixed_lo = min(float(fs[k]['lower']) for k in ('Adjacent', 'Opposite'))
        fixed_hi = min(float(fs[k]['upper']) for k in ('Adjacent', 'Opposite'))
        uniform_hi = float(uniform['LoadUpper'])
        assert abs(base['candidate_first']-all_hi) < 1.e-10
        assert abs(base['fixed_first']-fixed_hi) < 1.e-10
        assert abs(base['uniform']-uniform_hi) < 1.e-10
        witness = max(r['upper_0555255'] for r in cases)
        u_lo = min(r['uniform_lower'] for r in cases)
        u_hi = min(r['uniform'] for r in cases)
        f_lo = min(r['fixed_first_lower'] for r in cases)
        f_hi = min(r['fixed_first'] for r in cases)
        rows.append(dict(loading=action, pair=pair, baseline_all_lower=all_lo,
                         baseline_all_upper=all_hi, baseline_fixed_upper=fixed_hi,
                         baseline_uniform_upper=uniform_hi,
                         drop_from_fixed_pct=100*(1-all_hi/fixed_hi),
                         drop_from_uniform_pct=100*(1-all_hi/uniform_hi),
                         range_limit_ppm=1.e6*(fixed_lo-all_hi)/(fixed_lo+all_hi),
                         max_0555255_upper=witness, min_uniform_lower=u_lo,
                         min_uniform_upper=u_hi, min_fixed_upper=f_hi,
                         common_uniform_miss=shared_status(witness, u_lo, u_hi, all_lo),
                         common_fixed_miss=shared_status(witness, f_lo, f_hi, all_lo),
                         min_fixed_lower=f_lo, uniform_witness_width=u_lo-witness,
                         uniform_exclusion_margin=all_lo-u_hi, fixed_exclusion_margin=all_lo-f_hi,
                         baseline_fixed_lower=fixed_lo))
    return rows


def level_gaps(sweep):
    rows = []
    comparisons = math.comb(6, 2)*6**6
    for case in sweep:
        flips = [int(case['flips_'+str(i)]) for i in range(1, 8)]
        other = max(flips[:3]+flips[4:])
        lead = flips[3]-other
        assert all(0 <= count <= comparisons for count in flips)
        rows.append(dict(loading=case['loading'], pair=case['pair'], s=case['s'],
                         multiplier=case['multiplier'], level4=flips[3], best_other=other,
                         advantage_pairs=lead, advantage_pp=100*lead/comparisons))
    assert len(rows) == len({(r['loading'], r['pair'], r['s']) for r in rows}) == 54
    return rows


def save(path, rows):
    with path.open('x', encoding='utf-8', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
        out.flush()
        os.fsync(out.fileno())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--families', type=Path)
    parser.add_argument('--controls', type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    if not __debug__:
        parser.error('Keep assertions enabled.')
    args.output.mkdir(exist_ok=False, parents=True)
    results = root/'extension/results'
    family_dir = args.families or results
    control_dir = args.controls or results
    families = grid.readrows(family_dir/'family_critical.csv')
    controls = grid.readrows(control_dir/'continuous_controls.csv')
    sweep = grid.readrows(family_dir/'load_sweep.csv')
    points, summary = compute(root)
    windows = shared_windows(summary, families, controls)
    leads = level_gaps(sweep)
    for name, rows in [('paired_points', points), ('paired_summary', summary),
                       ('windows', windows), ('level_gaps', leads)]:
        save(args.output/(name+'.csv'), rows)


if __name__ == '__main__':
    main()
