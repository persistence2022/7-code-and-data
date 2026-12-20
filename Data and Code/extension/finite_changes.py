import argparse
from pathlib import Path
import grid_extension as g
import numpy as np


def resolve(matrix, rhs):
    scale = np.diag(matrix)**(-.5)
    return scale[:, None]*np.linalg.solve(matrix*scale[:, None]*scale, rhs*scale[:, None])


def mechanical_state(model, ratios, thrust):
    matrix, ports, ends = model
    k = matrix.copy()
    j = np.arange(g.REDUCED, g.TOTAL)
    strength = np.array([v for _, _, v in ports])*ratios
    k[j, j] += strength
    f = np.eye(g.TOTAL)[:, 483:486]
    if thrust:
        f[483, 0] = f[484, 1] = 92500./98100.
        f[481, 0], f[480, 1] = -1./98100., 1./98100.
    u = resolve(k, f)
    assert np.max(abs(k @ u-f)) < 1.e-7
    return k, u, strength


def damage(state, spectra, load):
    y, z, a1, a2, _ = state
    knee = np.sqrt(a2/a1)
    return tuple(spec.damage(load*coef, knee, a1, a2) for spec, coef in zip(spectra, [y, z]))


def compare(root, output):
    inputs = root/'mechanical_study'/'inputs'
    nodes = np.loadtxt(inputs/'nodes.csv', skiprows=1, delimiter=',')[:, 1:]
    elements = g.readrows(inputs/'members.csv')
    bins = g.readrows(inputs/'spectra_bins.csv')
    spectra = [g.Spectrum(channel, bins) for channel in ('My', 'Mz')]
    pairs = {r['Scale']: (float(r['LowRatio']), float(r['HighRatio']))
             for r in g.readrows(root/'spatial_study'/'results'/'layouts.csv')}
    rows, contributions = [], []
    for span in (15, 17, 19):
        model = g.assemble(nodes, elements, span, 0, 0.)
        _, ports, ends = model
        for thrust in (False, True):
            for pair, (lo, hi) in pairs.items():
                def state(word):
                    ratios = np.array([hi if g.LINES[line] in g.PAIRS[int(word[level-1])].split('+')
                                       else lo for line, level, _ in ports])
                    return g.solve(model, ratios, thrust), mechanical_state(model, ratios, thrust)
                ref, (_, u0, k0) = state('0000000')
                refroot = g.evaluate(ref, spectra)['CriticalLoad']
                for word in ('0000300', '2333033', '2323033', '2334133'):
                    row = dict(Span=span, Loading='Thrust' if thrust else 'Moment', Pair=pair,
                               Reference='0000000', Target=word)
                    changed, (matrix, u, k) = state(word)
                    root1 = g.evaluate(changed, spectra)['CriticalLoad']
                    y, z = damage(changed, spectra, root1)
                    y0, z0 = damage(ref, spectra, root1)
                    index = np.unravel_index((y+z).argmax(), y.shape)
                    i, j = index
                    phi = g.PHI[j]
                    ids, recover, _, beta = ends[i]
                    c = np.zeros((g.TOTAL, 1))
                    c[ids, 0] = np.array([1., np.sin(phi), -np.cos(phi)]) @ recover
                    adjoint = resolve(matrix, c)
                    terms = -(k-k0)[:, None]*adjoint[g.REDUCED:]*u0[g.REDUCED:]
                    stress = (c.T @ u).ravel()
                    stress0 = (c.T @ u0).ravel()
                    error = np.max(abs(terms.sum(axis=0)-(stress-stress0)))
                    scale = max(np.max(abs(stress)), np.max(abs(stress0)))
                    assert error < 2.e-8*scale
                    for a, val in ((stress, changed), (stress0, ref)):
                        theta = np.deg2rad(5*round(np.rad2deg(np.arctan2(-a[0], a[1]))/5))
                        by = beta*abs(-np.sin(theta)*a[0]+np.cos(theta)*a[1])
                        assert abs(by-val[0][index]) < 1.e-9*scale
                        assert abs(beta*abs(a[2])-val[1][index]) < 1.e-9*scale
                    delta_y, delta_z = y[index]-y0[index], z[index]-z0[index]
                    relocation = (y0+z0).max()-(y0+z0)[index]
                    delta_j = (y+z).max()-(y0+z0).max()
                    assert abs(delta_j-(delta_y+delta_z-relocation)) < 1.e-13
                    assert abs((y+z).max()-.8) < 1.e-10
                    levels = np.array([terms[[j for j, port in enumerate(ports) if port[1] == lev]].sum(axis=0)
                                       for lev in range(1, 8)])
                    for lev, triplet in enumerate(levels, 1):
                        contributions.append(dict(**row, Level=lev, DeltaX=triplet[0], DeltaY=triplet[1], DeltaZ=triplet[2]))
                    rows.append(dict(**row, RefCritical=refroot, TargetCritical=root1, Member=i//2+1,
                                     End=i%2+1, PhiDeg=np.rad2deg(phi), Dy0=y0[index], Dz0=z0[index],
                                     Dy=y[index], Dz=z[index], DeltaDy=delta_y, DeltaDz=delta_z,
                                     Offset=relocation, DeltaJ=delta_j, TransferErrorScaled=error/scale,
                                     SignedX=stress[0], SignedY=stress[1], SignedZ=stress[2],
                                     SignedX0=stress0[0], SignedY0=stress0[1], SignedZ0=stress0[2]))
    assert len(rows) == 72 and len(contributions) == 504
    output.mkdir(parents=True, exist_ok=True)
    g.save(output/'finite_changes.csv', rows)
    g.save(output/'level_transfer.csv', contributions)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    compare(args.root, args.output)
