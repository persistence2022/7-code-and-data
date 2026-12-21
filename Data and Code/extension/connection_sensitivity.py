"""Static connection sensitivity for a lattice tower with a 17 m span.

From the data directory, run the following command using Python with NumPy.
    python -B extension/connection_sensitivity.py . OUTPUT_DIR
"""
import argparse
import csv
from itertools import combinations
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

E, G = 206000., 79000.
PAIRS = list(combinations(range(4), 2))
LAYOUTS = ("0555255", "0000000", "1111111", "Low", "High")
TAU = .8


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def stiffness_pairs(root, beam):
    """Recover physical k at the original port. Keep k fixed as arm length varies."""
    rows = read(root / "connection_mapping/inputs/port_matrices.csv")
    pairs = {"Design": (.1*beam, 10.*beam)}
    for name in ("A24", "A20MATCH"):
        k = np.full((6, 6), np.nan)
        for row in rows:
            if row["Family"] == name and row["Matrix"] == "central_half":
                i, j = int(row["OutputComponent"])-1, int(row["InputComponent"])-1
                k[i, j] = float(row["K_Nmm"])
        assert np.isfinite(k).all()
        pairs[name] = (1./np.linalg.inv(k)[4, 4], k[4, 4])
    return pairs


def beam_matrix(area, inertia, length):
    k = np.zeros((12, 12))
    for i, rigidity in [(0, E*area), (3, 2*G*inertia)]:
        k[i, i] = k[i+6, i+6] = rigidity/length
        k[i, i+6] = k[i+6, i] = -rigidity/length
    for y, angle, sign in [(1, 5, 1.), (2, 4, -1.)]:
        chord = np.zeros((2, 12))
        chord[:, [angle, angle+6]] = np.eye(2)
        chord[:, y], chord[:, y+6] = sign/length, -sign/length
        k += (E*inertia/length)*chord.T @ np.array([[4., 2.], [2., 4.]]) @ chord
    return k


class Frame:
    """Condense each spring rotation locally before assembling nodal equations."""
    def __init__(self, src):
        nodes = np.loadtxt(src / "nodes.csv", delimiter=",", skiprows=1)[:, 1:]
        members = np.genfromtxt(src / "members.csv", names=True, delimiter=",")
        assert nodes.shape == (89, 3) and np.array_equal(members["ElementID"], np.arange(1, 229))
        c = np.zeros((534, 486))
        c[24:504, :480] = np.eye(480)
        c[-6:, -6:] = np.eye(6)
        for j in range(84, 88):
            cap = np.eye(6)
            cap[:3, 3:] = np.cross(np.eye(3), nodes[j]-nodes[-1]).T
            c[6*j:6*j+6, -6:] = cap
        d, t = members["D_mm"], members["T_mm"]
        area = np.pi*t*(d-t)
        inertia = np.pi/64*(d**4-(d-2*t)**4)
        self.factors = np.repeat(np.stack([1./area, d/(2*inertia), -d/(2*inertia)], axis=1), 2, axis=0)
        self.factors[::2] *= -1.
        records = read(src / "spectra_bins.csv")
        self.spectra = [Spectrum(records, key) for key in ("My", "Mz")]
        self.a1 = np.repeat(np.where(members["MemberClass"] == 1, 10.**11.855, 10.**11.261), 2)
        self.a2 = np.repeat(np.where(members["MemberClass"] == 1, 10.**15.091, 10.**14.101), 2)
        self.beta = np.repeat(1.265*np.maximum(1., (t/25.)**.25), 2)
        self.parts = []
        scales = []
        for n, member in enumerate(members):
            i, j = int(member["NodeI"])-1, int(member["NodeJ"])-1
            length = np.linalg.norm(nodes[j]-nodes[i])
            ex = (nodes[j]-nodes[i])/length
            ey = np.cross([0, 0, 1] if abs(ex[2]) < .95 else [1, 0, 0], ex)
            ey /= np.linalg.norm(ey)
            axes = np.array([ex, ey, np.cross(ex, ey)])
            dofs = (6*np.array([i, j])[:, None]+np.arange(6)).ravel()
            trans = np.kron(np.eye(4), axes) @ c[dofs]
            ids = np.flatnonzero(np.any(trans != 0., axis=0))
            port = None
            if member["MemberClass"] == 3 and nodes[j, 2] < 81900.:
                assert np.linalg.norm(nodes[j, :2]) > 8000 and abs(ex[2]) < 1e-8
                line = np.argmax(np.r_[nodes[j, :2], -nodes[j, :2]])
                port = (line, int(member["Panel"])-1)
                scales.append(4*E*inertia[n]/length)
            self.parts.append((ids, trans[:, ids], length, area[n], inertia[n], port))
        assert len(scales) == 56 and np.ptp(scales) < 1e-4
        self.beam = scales[0]

    def solve(self, layout, pair, arm):
        assert layout in LAYOUTS and 0 <= arm < 6010.
        stiffness = np.zeros((486, 486))
        recovery, ports, high = [], [], []
        for ids, trans, length, area, inertia, port in self.parts:
            b = trans.copy()
            if port is not None:
                length -= arm
                b[7] -= arm*b[11]
                b[8] += arm*b[10]
            k = beam_matrix(area, inertia, length)
            q = b.copy()
            if port is not None:
                line, level = port
                stiff = line in PAIRS[int(layout[level])] if layout.isdigit() else layout == "High"
                high.append(stiff)
                relative = -(k[11] @ b)/(k[11, 11]+pair[int(stiff)])
                q[11] += relative
                ports.append((ids, relative))
            end_force = k @ q
            stiffness[np.ix_(ids, ids)] += b.T @ end_force
            recovery.append((ids, end_force))
        assert len(high) == 56
        assert sum(high) == {"Low": 0, "High": 56}.get(layout, 28)
        load = np.zeros((486, 6))
        load[-6:] = np.eye(6)
        scale = np.diag(stiffness)**(-.5)
        u = scale[:, None]*np.linalg.solve(stiffness*scale*scale[:, None], scale[:, None]*load)
        assert np.max(np.abs(stiffness @ u-load)) < 1.e-6
        force = np.array([b @ u[ids] for ids, b in recovery]).reshape(456, 6, 6)
        rotation = np.array([b @ u[ids] for ids, b in ports])
        return force[:, [0, 4, 5], :]*self.factors[:, :, None], rotation, np.array(high)

    def damage(self, i, y, z, multiplier):
        s = multiplier*self.beta[i]
        return sum(spec.damage(s*v, self.a1[i], self.a2[i]) for spec, v in zip(self.spectra, (y, z)))


class Spectrum:
    def __init__(self, rows, channel):
        mean, span, self.n = np.array([(float(r["Mean_Nmm"]), float(r["Range_Nmm"]), float(r["Count"]))
                                       for r in rows if r["Channel"] == channel]).T
        assert min(self.n) > 0. and min(span) > 0.
        self.span = span
        self.peak = np.max(abs(mean)+span/2.)
        self.half = np.max(span)/2.
        self.r, loc = np.unique(span, return_inverse=True)
        n = np.bincount(loc, weights=self.n)
        self.small = np.r_[0., np.cumsum(n*self.r**5)]
        self.large = np.r_[np.cumsum((n*self.r**3)[::-1])[::-1], 0.]

    def damage(self, v, a1, a2):
        j = np.searchsorted(self.r, np.sqrt(a2/a1)/np.maximum(v, 1e-80))
        return self.small[j]*v**5/a2 + self.large[j]*v**3/a1


def project(stress, phi):
    a = stress[..., 0, :] + np.sin(phi)[..., None]*stress[..., 1, :] + np.cos(phi)[..., None]*stress[..., 2, :]
    return np.hypot(a[..., 0], a[..., 1]), abs(a[..., 2])


def pass_bound(frame, stress, multiplier):
    """Bound each channel by the larger endpoint magnitude plus interpolation error."""
    radius = np.hypot(stress[:, 1], stress[:, 2])
    error_y, error_z = np.hypot(radius[:, 0], radius[:, 1]), radius[:, 2]
    end = np.repeat(np.arange(456), 12)
    width = np.pi/6.
    start = np.tile(np.arange(12)*width, 456)
    upper = 0.
    for _ in range(36):
        left = project(stress[end], start)
        right = project(stress[end], start+width)
        y, z = [(np.maximum(x0, x1)+amp[end]*width**2/8.)*(1.+1e-12)+1e-23
                for x0, x1, amp in zip(left, right, (error_y, error_z))]
        bound = frame.damage(end, y, z, multiplier)
        keep = bound >= TAU-1e-10
        if np.any(~keep):
            upper = max(upper, bound[~keep].max())
        if not np.any(keep):
            return upper
        width *= .5
        end = np.tile(end[keep], 2)
        start = np.r_[start[keep], start[keep]+width]
    raise ArithmeticError("Unable to separate pass bound from threshold")


def crossing(frame, stress):
    end = np.arange(456)[:, None]
    trial = 1.08
    for _ in range(3):
        center = np.zeros((456, 1))
        for j in range(5):
            step = np.pi/(144*12**j)
            offsets = np.arange(288) if j == 0 else np.arange(-12, 13)
            phi = center+step*offsets
            y, z = project(stress[:, None], phi)
            value = frame.damage(end, y, z, trial)
            col = value.argmax(axis=1)
            center = phi[np.arange(456), col][:, None]
        i = np.unravel_index(value.argmax(), value.shape)[0]
        v = y[i, col[i]], z[i, col[i]]
        low, high = .5, 1.5
        for _ in range(45):
            mid = (low+high)/2.
            if frame.damage(i, *v, mid) > TAU+2e-10:
                high = mid
            else:
                low = mid
        trial = high
    direct = 0.
    for spec, a in zip(frame.spectra, v):
        x = high*a*frame.beta[i]*spec.span
        direct += spec.n @ np.minimum(x**3/frame.a1[i], x**5/frame.a2[i])
    assert TAU+1e-10 < direct < TAU+3e-10
    low = high-4e-9
    bound = pass_bound(frame, stress, low)
    return low, high, bound, direct


def envelopes(frame, stress, rotation, high, witness, reference):
    """Use the equivalent horizontal direction at the recorded critical point."""
    end_index = 2*(int(witness["member"])-1)+int(witness["end"])-1
    phi = np.deg2rad(float(witness["phi_deg"]))
    a = np.array([1., np.sin(phi), np.cos(phi)]) @ stress[end_index, :, :2]
    unit = a/np.linalg.norm(a)
    multiplier = float(witness["upper"])
    y, z = frame.spectra
    scale = multiplier*1.e6
    horizontal = abs(rotation[:, :2] @ unit)*scale
    torque = abs(rotation[:, 2])*scale
    y_peak = horizontal*y.peak
    z_peak = torque*z.peak
    y_max = np.hypot(rotation[:, 0], rotation[:, 1])*y.peak*scale
    for name, members in (("Low", ~high), ("High", high)):
        assert members.sum() == 28
        loading, pair = witness["loading"], witness["pair"]
        ref = reference[pair, name]
        probe = ref["ProbeHalfSpan_urad"]
        if loading == "Moment":
            assert abs(z_peak[members].max()-float(ref["MaxAbsPeak_urad"])) < 1.e-6

        def outside(values):
            return int(np.sum(values[members] > float(probe))) if probe else ""

        yield dict(loading=loading, pair=pair, layout=witness["layout"], lambda_upper=multiplier,
                   group=name, probe_urad=probe, horizontal_peak_urad=y_peak[members].max(),
                   horizontal_half_range_urad=(horizontal[members]*y.half).max(),
                   torque_peak_urad=z_peak[members].max(),
                   torque_half_range_urad=(torque[members]*z.half).max(),
                   sum_bound_urad=(y_peak+z_peak)[members].max(),
                   any_direction_bound_urad=(y_max+z_peak)[members].max(),
                   horizontal_ports_outside=outside(y_peak), torque_ports_outside=outside(z_peak))


def calculate(root, output):
    for filename in ("offset_sensitivity.csv", "rotation_envelopes.csv"):
        if (output / filename).exists():
            raise FileExistsError(output / filename)
    src = root / "mechanical_study/inputs"
    stored = root / "extension/results"
    frame = Frame(src)
    families = {(r["loading"], r["pair"], r["family"]): r for r in read(stored / "family_critical.csv")}
    reference = {(r["Pair"], r["Group"]): r for r in read(stored / "rotation_demand.csv")}
    moment = np.eye(6)[:, 3:]
    thrust = moment.copy()
    thrust[:2, :2] = np.array([[0., 1.], [-1., 0.]])/98100.
    thrust[3:5, :2] *= 92500./98100.
    results, amplitudes = [], []
    for pair, k in stiffness_pairs(root, frame.beam).items():
        for arm in (0, 475, 675):
            for layout in LAYOUTS:
                stress, rotation, high = frame.solve(layout, k, arm)
                for loading, load in (("Moment", moment), ("Thrust", thrust)):
                    transfer = stress @ load
                    lo, hi, bound, attained = crossing(frame, transfer)
                    if not arm and layout.isdigit():
                        family = ("All", "Adjacent", "Opposite")[LAYOUTS.index(layout)]
                        source = families[loading, pair, family]
                        assert lo <= float(source["upper"]) and hi >= float(source["lower"])
                        if layout == "0555255":
                            assert source["layout"] == layout
                            amplitudes.extend(envelopes(frame, transfer, rotation @ load, high, source, reference))
                    results.append(dict(loading=loading, pair=pair, arm_mm=arm, layout=layout,
                                        low_k_Nmm_per_rad=k[0], high_k_Nmm_per_rad=k[1],
                                        lambda_lower=lo, lambda_upper=hi, J_bound_at_lower=bound,
                                        J_attained_at_upper=attained))
    assert len(results) == 90 and len(amplitudes) == 12
    output.mkdir(exist_ok=True, parents=True)
    write(output / "offset_sensitivity.csv", results)
    write(output / "rotation_envelopes.csv", amplitudes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    calculate(args.root, args.output)
