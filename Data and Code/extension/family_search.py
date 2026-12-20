from pathlib import Path
from itertools import combinations
import csv
import sys
import os


for key in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"
sys.dont_write_bytecode = True
import numpy as np

T = .8
CASES = ("Design", "A24", "A20MATCH")
DIGITS = 6 ** np.arange(6, -1, -1)


def actions(loading):
    t = search.t
    load = np.eye(6)[:, 3:]
    if loading == "Thrust":
        arm = 180000. - 81900.
        load[3, 0] = load[4, 1] = (180000. - 87500.) / arm
        load[1, 0], load[0, 1] = -1. / arm, 1. / arm
    t.F = t.Fr6 @ load
    t.u0 = t.q6 @ load
    t.B3 = t.Bp.T @ t.u0
    t.a0 = search.to_coefficients(t, t.recover_many(t.u0, np.zeros((56, 3))))
    search.B = search.harmonics(t.a0)


def families():
    pairs = list(combinations(range(4), 2))
    idx = np.arange(6 ** 7)
    digits = search.codes(idx)
    smallest = idx.copy()
    for i in range(4):
        for m in (-1, 1):
            labels = [pairs.index(tuple(sorted((np.array(p)*m+i) % 4))) for p in pairs]
            smallest = np.minimum(smallest, np.array(labels)[digits] @ DIGITS)
    reps, inv, sizes = np.unique(smallest, return_inverse=True, return_counts=True)
    assert len(reps) == 35072 and np.all(smallest[reps] == reps)
    fixed = np.ptp(digits, axis=1) == 0
    opposite = np.isin(digits[:, 0], (1, 4))
    masks = {"All": idx >= 0, "C34": digits[:, 2]+digits[:, 3] == 5,
             "C45": digits[:, 3]+digits[:, 4] == 5,
             "Adjacent": fixed & ~opposite, "Opposite": fixed & opposite}
    assert [a.sum() for a in masks.values()] == [279936, 46656, 46656, 4, 2]
    assert all(np.array_equal(m, m[reps][inv]) for m in masks.values())
    return reps, inv, sizes, masks


def raw(h, theta):
    return h[..., 0, :] + np.cos(theta)[..., None]*h[..., 1, :] + np.sin(theta)[..., None]*h[..., 2, :]


def point(h, theta, load):
    m = raw(h, theta)*np.asarray(load)[..., None]
    return damage(np.hypot(m[..., 0], m[..., 1]), by) + damage(abs(m[..., 2]), bz)


def damage(v, bins):
    r, a, b = bins
    idx = np.searchsorted(r, 1 / np.maximum(v, 1.e-100))
    return a[idx]*v**5 + b[idx]*v**3


def fixed_branch(x, y, bins):
    r, a, b = bins
    split = np.searchsorted(r, 2 / np.maximum(x+y, 1.e-100))
    poly5, poly3 = a[split], b[split]
    return poly5*x**5+poly3*x**3, poly5*y**5+poly3*y**3


def branches(channel, cls, beta):
    a1 = 10. ** (11.855 if cls == 1 else 11.261)
    a2 = 10. ** (15.091 if cls == 1 else 14.101)
    knee = np.sqrt(a2 / a1)
    (mean, r, lo, hi), = search.k.groups[channel, False]
    assert mean == 0.
    scale = beta*1e10/knee
    return r*scale, lo*(knee**3/a1)*scale**5, hi*(knee**3/a1)*scale**3


def candidate(h, load):
    theta = np.arctan2(h[..., 2, 2], h[..., 1, 2]) + np.pi*(h[..., 0, 2] < 0)
    theta += np.pi*(point(h, theta+np.pi, load) > point(h, theta, load))
    for step in (.32, .08, .01, .001):
        l, mid, r = (point(h, theta+offset, load) for offset in (-step, 0., step))
        delta = step*.5*(r-l)/np.maximum(2*mid-r-l, 1.e-16)
        theta += np.clip(delta, -step, step)

    return theta, point(h, theta, load)


def brackets(loading, pair, reps, masks, h, idx, lo, hi, cap):
    angle, values = candidate(h, cap)
    rows = []
    lower = np.zeros(len(reps))
    for name, mask in masks.items():
        subset = mask[reps]
        i, j = np.unravel_index(np.where(subset[:, None], values, -1.).argmax(), values.shape)
        H = h[i, j]
        phi = angle[i, j]
        up = cap
        for _ in range(3):
            a, b = .8, cap
            for _ in range(47):
                m = .5*(a+b)
                if point(H, phi, m) > T + 2.e-10:
                    b = m
                else:
                    a = m
            up = b
            for step in (1.e-4, 1.e-5, 1.e-6, 1.e-7):
                tests = phi + step*np.arange(-9, 10)
                phi = tests[point(H, tests, up).argmax()]
        low = up-4.e-9
        phi = phi % (2*np.pi)
        y = point(H, phi, up)
        assert abs(search.score(H, phi, idx[j], up)[0]-y) < 1.e-12
        direct = search.direct(search.ratios(reps[i], lo, hi), idx[j], phi, up)
        assert direct > T+1.e-10 and abs(direct-y) < 1.e-10
        rows.append(dict(loading=loading, pair=pair, family=name, lower=low, upper=up,
                         layout=''.join(map(str, search.codes(reps[i]))), member=idx[j]//2+1, end=idx[j]%2+1,
                         phi_deg=np.degrees(phi), point_upper=y, direct_upper=direct,
                         layouts=mask.sum(), orbits=subset.sum()))
        lower[subset] = np.maximum(lower[subset], low)
    return rows, lower, angle, values


def boundary(h, loads, choices, excluded, cap, point_gap):
    L, E = h.shape[:2]
    witness = np.zeros(L, dtype=bool)
    frontier = np.full(L, excluded)
    corner = search.component_upper(h)
    upper = (1.+1.e-11)*corner*loads[:, None, None]+1.e-22
    high = damage(np.hypot(upper[:, :, 0], upper[:, :, 1]), by) + damage(upper[:, :, 2], bz)
    assert loads.max() <= cap
    check = high >= T-point_gap
    rest = np.where(check, 0., high)
    frontier = np.maximum(frontier, rest.max(1))
    i, j = np.where(check)
    ids = i*E+j
    H = h.reshape(-1, 3, 3)
    amp = np.hypot(H[:, 1], H[:, 2])
    for first in range(0, len(ids), 4000):
        sel = ids[first:first+4000]
        n = 12
        width = 2*np.pi/n
        k = np.repeat(sel, n)
        x = np.tile(np.arange(n)*width, len(sel))
        for depth in range(32):
            p = k // E
            load = loads[p, None]
            v0 = raw(H[k], x)
            v1 = raw(H[k], x+width)
            rem = (width*width/8)*amp[k]
            x0 = (abs(v0)+rem)*(1.+1.e-12)*load+1.e-23
            x1 = (abs(v1)+rem)*(1.+1.e-12)*load+1.e-23
            aa, bb = fixed_branch(np.hypot(x0[:, 0], x0[:, 1]), np.hypot(x1[:, 0], x1[:, 1]), by)
            cc, dd = fixed_branch(x0[:, 2], x1[:, 2], bz)
            bound = np.maximum(aa+cc, bb+dd)
            done = bound < T-point_gap
            np.maximum.at(frontier, p[done], bound[done])
            keep = ~done
            if not np.any(keep):
                break
            p = p[keep]
            x, k = x[keep], k[keep]
            actual = point(H[k], x+width*.5, loads[p])
            over = actual > T+point_gap
            if np.any(over):
                witness[p[over]] = True
                if choices is None:
                    raise RuntimeError(('failed lower certificate', p[over][0], actual[over].max()))
                live = ~witness[p]
                x, k = x[live], k[live]
            if not len(k):
                break
            width *= .5
            x = np.r_[x, x+width]
            k = np.tile(k, 2)
        else:
            raise ArithmeticError(('unresolved', x[:3], p[:3], actual[:3]))
    assert np.all(frontier[~witness] < T)
    return frontier, witness


def save(path, rows):
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
        stream.flush()
        os.fsync(stream.fileno())

def evaluate(loading, pair, lo, hi, reps, masks):
    global by, bz

    cap = 1.077 if loading == "Moment" else 1.056
    idx, excluded = search.eligible(lo, hi, cap)
    assert np.ptp(search.cls[idx]) == np.ptp(search.beta[idx]) == 0
    by, bz = (branches(name, search.cls[idx[0]], search.beta[idx[0]]) for name in ("My", "Mz"))
    h = np.concatenate([search.harmonic_batch(reps[i:i+512], idx, lo, hi)
                        for i in range(0, len(reps), 512)])
    rows, lower, angle, values = brackets(loading, pair, reps, masks, h, idx, lo, hi, cap)
    frontier, witness = boundary(h, lower, None, excluded, cap, 1.e-10)
    assert not witness.any()
    for row in rows:
        subset = masks[row['family']][reps]
        row['pass_bound'] = max(frontier[subset])
        row['retained_ends'] = len(idx)
        row['discard_bound'] = excluded
    return rows, (angle, values, h, excluded, cap)


def sweep(loading, pair, rows, work, inv, masks):
    angle, _, h, excluded, cap = work
    a = rows[0]["upper"]
    b = min(r["lower"] for r in rows if r["family"] in ("Adjacent", "Opposite"))
    assert a < b
    points = a + (b-a)*(np.arange(1, 10)/10)
    low = np.zeros(len(h), dtype=int)
    high = np.full(len(h), 9, dtype=int)
    active = np.arange(len(h))
    for _ in range(4):
        if not len(active):
            break
        mid = (low[active]+high[active])//2
        attained = point(h[active], angle[active], points[mid, None]).max(axis=1)
        over = attained > T + 1.e-11
        high[active[over]] = mid[over]
        low[active[~over]] = mid[~over]+1
        active = np.flatnonzero(high > low)
    assert np.array_equal(low, high)
    for _ in range(10):
        keep = low > 0
        frontier, witness = boundary(h[keep], points[low[keep]-1], True, excluded, cap, 1.e-11)
        if not np.any(witness):
            break
        low[np.flatnonzero(keep)[witness]] -= 1
    else:
        raise ArithmeticError("sweep")
    assert frontier.max() < T
    output = []
    for i, multiplier in enumerate(points):
        decision = low[inv] <= i
        assert not decision[masks["Adjacent"] | masks["Opposite"]].any()
        table = decision.reshape((6,)*7)
        row = dict(loading=loading, pair=pair, s=(i+1)/10, multiplier=multiplier,
                   exceeding=decision.sum(), exceeding_C34=decision[masks["C34"]].sum(),
                   exceeding_C45=decision[masks["C45"]].sum())
        for j in range(7):
            count = table.sum(axis=j)
            row["flips_"+str(j+1)] = (count*(6-count)).sum()
        output.append(row)
    return output


if __name__ == "__main__":
    root = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    if any((out/f).exists() for f in ("family_critical.csv", "load_sweep.csv")):
        raise FileExistsError("Choose a new output directory")
    sys.path.insert(0, str(root/"level_search"))
    import level_search as search

    with (root/'spatial_study'/'results'/'layouts.csv').open(encoding='utf-8-sig') as stream:
        data = {r['Scale']: (float(r['LowRatio']), float(r['HighRatio'])) for r in csv.DictReader(stream)}
    reps, inv, sizes, masks = families()
    rows, levels = [], []
    for loading in ("Thrust", "Moment"):
        actions(loading)
        for pair in CASES:
            r, work = evaluate(loading, pair, *data[pair], reps, masks)
            rows.extend(r)
            save(out/"family_critical.csv", rows)
            levels.extend(sweep(loading, pair, r, work, inv, masks))
            save(out/"load_sweep.csv", levels)
