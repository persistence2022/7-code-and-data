from check_layouts import csvrows, output, solve, independent_states, to_coefficients
import numpy as np

def response(t, k, state):
    force = solve(t, state)
    a = to_coefficients(t, force, 1.25)
    angles = np.deg2rad(np.arange(0, 360, 5))
    dirs = np.stack([-np.sin(angles), np.cos(angles)], axis=0)
    value = np.empty(len(a))
    for start in range(0, len(a), 4096):
        part = slice(start, start + 4096)
        value[part] = np.max(np.abs(a[part, :2] @ dirs), axis=1)
    level = 1.0756
    total = k.damage(level * value, t.cls, t.beta, 'My', False)
    total += k.damage(level * a[:, 2], t.cls, t.beta, 'Mz', False)
    ids = np.flatnonzero(total >= total.max() * (1 - 1e-10))
    result = {}
    for i in ids:
        y = a[i, :2] @ dirs
        for j in np.flatnonzero(np.abs(y) >= value[i] * (1 - 1e-12)):
            if j >= 36:
                continue
            key = (*t.meta[i].tolist(), j * 5)
            d = [float(k.dense(np.array([z * level]), t.cls[[i]], t.beta[[i]], channel, False)[0])
                 for z, channel in [(y[j], 'My'), (a[i, 2], 'Mz')]]
            assert abs(sum(d) - total.max()) < 1e-10
            result[key] = [float(y[j]), float(a[i, 2]), *d]
    z = a[:, 2].reshape(-1, 288)
    grid = np.arange(288) * (2 * np.pi / 288)
    c, s = 2 * (z @ np.cos(grid)) / 288, 2 * (z @ np.sin(grid)) / 288
    phi0 = np.arctan2(s, c)
    v = z.mean(axis=1)
    amp = c * np.cos(phi0) + s * np.sin(phi0)
    zmax = np.maximum(abs(v - amp), abs(v + amp))
    upper = k.damage(level * zmax, t.cls[::288], t.beta[::288], 'Mz', False)
    idx = np.argmax(upper)
    direct = k.dense(level * zmax[[idx]], t.cls[[288 * idx]], t.beta[[288 * idx]], 'Mz', False)[0]
    assert abs(upper.max() - direct) < 1e-10
    return result, float(direct)

def check_channels(t, k, out, folder):
    retained = csvrows(folder / 'channel_exchange.csv')
    keys = {(r['Scale'], r['Adjacent'], r['Opposite']): r for r in retained}
    assert len(keys) == len(retained) == 24
    values = {(scale, name): response(t, k, ratio)
              for scale, mode, name, ratio in independent_states(t)
              if mode in ('Adjacent', 'Opposite')}
    assert len(values) == 18
    rows = []
    for (scale, left, right), ref in keys.items():
        a, za = values[scale, left]
        b, zb = values[scale, right]
        keys_shared = set(a) & set(b)
        assert len(keys_shared) == 1
        pos = next(iter(keys_shared))
        assert pos == tuple(float(ref[z]) for z in ('Member', 'End', 'Phi', 'Theta'))
        d1, d2 = a[pos], b[pos]
        err = []
        for kind, vals, maximum in [('Adjacent', d1, za), ('Opposite', d2, zb)]:
            for key, v in zip(('Ay', 'Az', 'Dy', 'Dz', 'VerticalMax'), [*vals, maximum]):
                error = abs(v - float(ref[kind + key]))
                if key in ('Ay', 'Az'):
                    assert error < 1.e-20 + 1.e-9 * abs(v)
                else:
                    err.append(error)
        dy, dz = np.subtract(d1[2:], d2[2:])
        share = 100 * dz / (dy + dz)
        err.extend([abs(dy - float(ref['DeltaY'])), abs(dz - float(ref['DeltaZ'])),
                    abs(dy + dz - float(ref['DeltaIndex']))])
        offset = abs(share - float(ref['VerticalSharePercent']))
        assert max(err) < 1.e-10 and offset < 1.e-6
        assert (sum(d1[2:]) > .8) == (scale == 'Design')
        assert max(za, zb, sum(d2[2:])) < .8
        rows.append(dict(Scale=scale, Adjacent=left, Opposite=right, Member=int(pos[0]),
                         End=int(pos[1]), Phi=pos[2], Theta=pos[3], AdjacentDy=d1[2],
                         AdjacentDz=d1[3], OppositeDy=d2[2], OppositeDz=d2[3], MaxZAdj=za,
                         MaxZOpp=zb, DeltaY=dy, DeltaZ=dz, VerticalSharePercent=share,
                         MaxIndexDifference=max(err), ShareDifference=offset))
    output(out / 'independent_channels.csv', rows)
    return dict(channel_pairs=len(rows), max_channel_difference=max(r['MaxIndexDifference'] for r in rows),
                max_share_difference=max(r['ShareDifference'] for r in rows))
