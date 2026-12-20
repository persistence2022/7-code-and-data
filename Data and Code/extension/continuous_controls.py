import argparse
import os
import sys
from pathlib import Path
from types import SimpleNamespace

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def linear_solve(matrix, load):
    c = np.diag(matrix)**(-.5)
    return c[:, None]*np.linalg.solve(matrix*c[:, None]*c[None, :], c[:, None]*load)


def load_matrix(thrust):
    f = np.eye(grid.TOTAL)[:, 483:486]
    if thrust:
        f[483, 0] = f[484, 1] = 92500./98100.
        f[481, 0], f[480, 1] = -1./98100., 1./98100.
    return f


def cardinal(end_rows, solution):
    x = np.stack([b @ solution[ids] for ids, b, _, _ in end_rows])
    return np.stack([x[:, 0]-x[:, 2], x[:, 0]+x[:, 1], x[:, 0]+x[:, 2], x[:, 0]-x[:, 1]], axis=1)


def condensation(model, f):
    k, ports, ends = model
    n = grid.REDUCED
    scales = np.array([p[2] for p in ports])
    assert np.max(abs(k[n:, n:]-np.diag(scales))) < 1.e-10*scales.min()
    p = k[:n, n:]/np.sqrt(scales)
    u = linear_solve(k[:n, :n], f[:n])
    z = linear_solve(k[:n, :n], p)
    h = cardinal(ends, np.vstack((-z, np.diag(1/np.sqrt(scales)))))
    a0 = cardinal(ends, np.vstack((u, np.zeros((56, 3)))))
    return SimpleNamespace(Cp=p.T @ z, B3=-p.T @ u, a0=a0, h=h)


def solve(model, f, word, lo, hi):
    k, ports, ends = model
    matrix = k.copy()
    idx = np.arange(grid.REDUCED, grid.TOTAL)
    kappa = np.array([hi if word and grid.LINES[line] in grid.PAIRS[int(word[level-1])].split('+')
                      else lo for line, level, _ in ports])
    matrix[idx, idx] += kappa*np.array([s for _, _, s in ports])
    u = linear_solve(matrix, f)
    res = np.max(abs(matrix @ u-f))
    assert res < 1.e-7
    return cardinal(ends, u), res


def material(ends):
    cls = np.array([r[2] for r in ends])
    beta = np.array([r[3] for r in ends])
    a1 = 10.**np.where(cls, 11.855, 11.261)
    a2 = 10.**np.where(cls, 15.091, 14.101)
    return beta, np.sqrt(a2/a1), a1, a2


def response(x, i, phi, load, direct=False):
    c0, cc, cs = (v[i] for v in x)
    val = c0 + np.cos(phi)[..., None]*cc + np.sin(phi)[..., None]*cs
    y, z = np.hypot(val[..., 0], val[..., 1]), abs(val[..., 2])
    scale = load*beta[i]
    def d(spec, v):
        if direct:
            return spec.direct(scale*v, a1[i], a2[i])
        return spec.damage(scale*v, knee[i], a1[i], a2[i])
    return d(sy, y), d(sz, z)


def witness(a, grid_load):
    x = components(a)
    indices = np.arange(456)[:, None]
    angles = np.arange(128)*2*np.pi/128
    peak = sum(response(x, indices, angles, grid_load))
    i, j = np.unravel_index(peak.argmax(), peak.shape)
    phi = angles[j]
    upper = grid_load
    for _ in range(2):
        for width in [0.04, .002, .0001, 5.e-6, 2.5e-7, 1.25e-8]:
            phis = phi+np.linspace(-width, width, 41)
            phi = phis[np.argmax(sum(response(x, i, phis, upper)))]
        lower, upper = .5, 1.5
        for _ in range(48):
            mid = .5*(lower+upper)
            if sum(response(x, i, phi, mid)) > .8+2.e-10:
                upper = mid
            else:
                lower = mid
    return i, phi % (2*np.pi), upper


def majorants(spec, left, right, i):
    branch = np.searchsorted(spec.x, 2*knee[i]/np.maximum(left+right, 1.e-40))
    p5 = spec.left[branch]/a2[i]
    p3 = spec.right[branch]/a1[i]
    return p5*left**5 + p3*left**3, p5*right**5 + p3*right**3


def cover(t, a, uniform, lo, hi, lower):
    a0, ac, ass = components(a)
    if uniform:
        b = t.B3
        mat = np.eye(56)-t.Cp
        x0, xc, xs = components(t.a0)
        h0, hc, hs = components(t.h)
        mu = np.linalg.eigvalsh(mat)[0]+lo
        assert mu > 0
        bn = np.linalg.norm(b, axis=0)/mu
        amp = np.hypot(abs(xc)+np.outer(np.linalg.norm(hc, axis=1), bn),
                       abs(xs)+np.outer(np.linalg.norm(hs, axis=1), bn))
    else:
        amp = np.hypot(ac, ass)
        lo, hi = 0., 1.
    amp = amp*(1+1.e-12)+1.e-24
    n = 64
    ids = np.repeat(np.arange(456), n)
    angle = np.tile(np.arange(n), 456)*2*np.pi/n
    active = [(lo, hi, ids, angle, angle+2*np.pi/n)]
    covered = 0.
    count = 0
    bound = 0.
    for _ in range(28):
        unresolved = []
        for l, u, i, al, au in active:
            if uniform:
                rl = np.linalg.inv(mat+l*np.eye(56))
                ru = np.linalg.inv(mat+u*np.eye(56))
                delta = rl-ru
                central = .5*(rl+ru) @ b
                radius = .5*np.sqrt(np.maximum((b*(delta @ b)).sum(axis=0), 0))
            rem = amp[i]*((au-al)**2/8)[:, None]
            def endpoint(phi):
                co = np.cos(phi)[:, None]
                sn = np.sin(phi)[:, None]
                if uniform:
                    h = h0[i]+co*hc[i]+sn*hs[i]
                    v = x0[i]+co*xc[i]+sn*xs[i]+h @ central
                    r = np.outer(np.sqrt(np.maximum((h*(h @ delta)).sum(axis=1), 0)), radius)
                    z = abs(v)+r
                else:
                    z = abs(a0[i]+co*ac[i]+sn*ass[i])
                z += rem+1.e-12*z.max(axis=1)[:, None]+1.e-24
                scale = lower*beta[i]
                return scale*np.hypot(z[:, 0], z[:, 1]), scale*z[:, 2]
            yl, zl = endpoint(al)
            yu, zu = endpoint(au)
            dy0, dy1 = majorants(sy, yl, yu, i)
            dz0, dz1 = majorants(sz, zl, zu, i)
            ceiling = np.maximum(dy0+dz0, dy1+dz1)
            assert np.all(np.isfinite(ceiling))
            count += len(i)
            accepted = ceiling <= .8-1.e-10
            if accepted.any():
                bound = max(bound, ceiling[accepted].max())
                covered += (au-al)[accepted].sum()*(u-l)
            if not accepted.all():
                j, a, b1 = i[~accepted], al[~accepted], au[~accepted]
                mid = .5*(a+b1)
                split = np.linspace(l, u, 5 if uniform else 2)
                for left, right in zip(split, split[1:]):
                    unresolved.append((left, right, np.tile(j, 2), np.r_[a, mid], np.r_[mid, b1]))
        active = unresolved
        if not active:
            break
        assert sum(len(v[2]) for v in active) < 500000
    coverage = covered/(2*np.pi*456*(hi-lo))
    assert not active and abs(coverage-1) < 1.e-9
    return bound, count, coverage


def verify_controls(out):
    stored = grid.readrows(root/'spatial_study/results/critical_load_intervals.csv')
    grid_states = grid.readrows(root/'extension/results/grid_cases.csv')
    answers = []
    for scenario in ('Thrust', 'Reference'):
        f = load_matrix(scenario == 'Thrust')
        t = condensation(model, f)
        for control in stored:
            pair, kind, label = (control[s] for s in ('Scale', 'Class', 'StiffLines'))
            lo, hi = ratios[pair]
            uniform = kind == 'Uniform'
            word = '' if uniform else str(grid.PAIRS.index(label))*7
            a, res = solve(model, f, word, lo, hi)
            if uniform:
                central = np.linalg.solve((1+lo)*np.eye(56)-t.Cp, t.B3)
                assert np.max(abs(a-t.a0-t.h @ central)) < 1.e-19
            record, = [r for r in grid_states if r['Scenario'] == scenario and r['Scale'] == pair
                       and r['Class'] == ('Low' if uniform else kind) and r['StiffLines'] == label]
            gr = float(record['CriticalLoad'])
            i, phi, upper = witness(a, gr)
            lower = upper-4.e-9
            bound, count, cov = cover(t, a, uniform, lo, hi, lower)
            dy, dz = response(components(a), i, phi, upper, True)
            diff = abs(dy+dz-sum(response(components(a), i, phi, upper)))
            assert dy+dz > .8+1.e-10 and diff < 1.e-10 and gr >= lower
            archive_diff = ''
            if scenario == 'Reference':
                archive_diff = abs(upper-float(control['LoadUpper']))
                assert archive_diff < 1.e-10
            answers.append(dict(Scenario=scenario, Scale=pair, Class=kind, StiffLines=label,
                                LowRatio=lo, HighRatio=hi, LoadLower=lower, LoadUpper=upper,
                                UpperAtLowerLoad=bound, AttainedAtUpperLoad=dy+dz, Member=i//2+1,
                                End=i%2+1, PhiDegrees=np.degrees(phi), Dy=dy, Dz=dz,
                                GridCriticalLoad=gr, GridMinusUpper=gr-upper, AbsWitnessDiff=diff,
                                AbsArchiveUpperDiff=archive_diff, MaxAbsResidual=res,
                                Evaluated=count, Coverage=cov))
            print(scenario, pair, kind, label, lower, upper, count, flush=True)
    assert len(answers) == 42
    grid.save(out/'continuous_controls.csv', answers)


def verify_families(file, out):
    answers = []
    for r in grid.readrows(file):
        pair, family, loading = r['pair'], r['family'], r['loading']
        lo, hi = ratios[pair]
        word = r['layout']
        assert len(word) == 7 and loading in ('Moment', 'Thrust')
        if family in ('C34', 'C45'):
            assert sum(int(word[int(d)-1]) for d in family[1:]) == 5
        if family in ('Adjacent', 'Opposite'):
            assert len(set(word)) == 1 and (word[0] in '14') == (family == 'Opposite')
        a, res = solve(model, load_matrix(loading == 'Thrust'), word, lo, hi)
        lower, upper = float(r['lower']), float(r['upper'])
        i = (int(r['member'])-1)*2+int(r['end'])-1
        phi = np.deg2rad(float(r['phi_deg']))
        dy, dz = response(components(a), i, phi, upper, True)
        diff = abs(dy+dz-float(r['point_upper']))
        bound, count, coverage = cover(None, a, False, lo, hi, lower)
        assert 0 < upper-lower < 1.e-8 and dy+dz > .8+1.e-10 and diff < 1.e-10
        answers.append(dict(Loading=loading, Pair=pair, Family=family, Layout=word,
                            LoadLower=lower, LoadUpper=upper, UpperAtLowerLoad=bound,
                            AttainedAtUpperLoad=dy+dz, Member=i//2+1, End=i%2+1, PhiDegrees=r['phi_deg'],
                            Dy=dy, Dz=dz, AbsWitnessDiff=diff, MaxAbsResidual=res,
                            Evaluated=count, Coverage=coverage))
    assert len(answers) == len({(r['Loading'], r['Pair'], r['Family']) for r in answers}) == 30
    grid.save(out/'winning_layouts.csv', answers)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--families', type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    sys.path[:0] = [str(root/'extension'), str(root/'spatial_study')]
    import grid_extension as grid
    from check_critical import components
    data = root/'mechanical_study/inputs'
    nodes = np.loadtxt(data/'nodes.csv', skiprows=1, delimiter=',')[:, 1:]
    assert nodes[-1, 2] == 87500 and np.all(nodes[-5:-1, 2] == 81900)
    model = grid.assemble(nodes, grid.readrows(data/'members.csv'), 17, 0, 0.)
    bins = grid.readrows(data/'spectra_bins.csv')
    assert len(bins) == 4007
    sy, sz = [grid.Spectrum(channel, bins) for channel in ('My', 'Mz')]
    beta, knee, a1, a2 = material(model[2])
    ratios = {r['Scale']: (float(r['LowRatio']), float(r['HighRatio']))
              for r in grid.readrows(root/'spatial_study/results/layouts.csv')}
    args.output.mkdir(exist_ok=False, parents=True)
    verify_controls(args.output)
    if args.families is not None:
        verify_families(args.families, args.output)
