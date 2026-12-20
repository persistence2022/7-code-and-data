import argparse
import csv
from itertools import combinations
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

NODES = 89
REDUCED = 486
TOTAL = REDUCED + 56
THRESHOLD = 0.8
TOL = 1e-10
LINES = ("Xplus", "Yplus", "Xminus", "Yminus")
PAIRS = ["+".join(pair) for pair in combinations(LINES, 2)]
PHI = np.deg2rad(np.arange(288)*1.25)


def readrows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class Spectrum:

    def __init__(self, channel, rows):
        bins = [(float(r["Range_Nmm"]), float(r["Count"]))
                for r in rows if r["Channel"] == channel]
        self.raw, self.count = np.array(bins).T
        self.x, group = np.unique(self.raw, return_inverse=True)
        n = np.bincount(group, weights=self.count)
        self.left = np.r_[0., np.cumsum(n*self.x**5)]
        self.right = np.r_[np.cumsum((n*self.x**3)[::-1])[::-1], 0.]
        assert np.all(self.count > 0) and np.all(self.raw > 0)

    def damage(self, v, knee, a1, a2):
        split = np.searchsorted(self.x, knee/np.maximum(v, 1e-50))
        return self.left[split]*v**5/a2 + self.right[split]*v**3/a1

    def direct(self, v, a1, a2):
        x = v*self.raw
        return self.count @ np.minimum(x**3/a1, x**5/a2)


def dof_map(i, nodes):
    g = np.zeros((6, REDUCED))
    if 4 <= i < 84:
        g[:, 6*(i-4):6*(i-3)] = np.eye(6)
    elif i >= 84:
        g[:, -6:] = np.eye(6)
        x, y, z = nodes[i]-nodes[88]
        g[:3, -3:] = [[0,z,-y], [-z,0,x], [y,-x,0]]
    return g


def assemble(coords, members, span, member, delta):
    nodes = coords.copy()
    nodes[:, :2] *= span/17.
    maps = [dof_map(i, nodes) for i in range(NODES)]
    stiff = np.zeros((TOTAL, TOTAL))
    ports, ends = [], []
    for row in members:
        i, j = int(row["NodeI"])-1, int(row["NodeJ"])-1
        diameter, t = float(row["D_mm"]), float(row["T_mm"])
        if int(row["ElementID"]) == member:
            assert t == 9 and int(row["MemberClass"]) == 2
            t += delta
        area = np.pi/4*(diameter**2-(diameter-2*t)**2)
        inertia = np.pi/64*(diameter**4-(diameter-2*t)**4)
        v = nodes[j]-nodes[i]
        length = np.linalg.norm(v)
        ex = v/length
        ey = np.cross([0.,0.,1.] if abs(ex[2]) < .95 else [1.,0.,0.], ex)
        ey /= np.linalg.norm(ey)
        rot = np.vstack((ex, ey, np.cross(ex, ey)))
        trans = np.zeros((12, TOTAL))
        trans[:, :REDUCED] = np.kron(np.eye(4), rot) @ np.vstack((maps[i], maps[j]))
        k = np.zeros((12,12))
        for axis, factor in [(0,206000*area/length), (3,79000*2*inertia/length)]:
            ind = [axis, axis+6]
            k[np.ix_(ind,ind)] = factor*np.array([[1.,-1.], [-1.,1.]])
        for disp, angle, sign in [(1,5,1), (2,4,-1)]:
            q = np.zeros((2,12))
            q[:, disp] = sign/length
            q[:, disp+6] = -sign/length
            q[0, angle] = q[1, angle+6] = 1.
            k += (206000*inertia/length)*q.T @ np.array([[4.,2.],[2.,4.]]) @ q
        if int(row["MemberClass"]) == 3 and min(nodes[i,2], nodes[j,2]) < 81899:
            e = int(np.linalg.norm(nodes[j,:2]) > np.linalg.norm(nodes[i,:2]))
            x, y, z = nodes[[i,j][e]]
            trans[5+6*e, REDUCED+len(ports)] = 1.
            ports.append((np.argmax([x,y,-x,-y]), round((z+5850)/11700),
                          4*206000*inertia/length))
        ids = np.flatnonzero(np.any(trans,axis=0))
        b = trans[:,ids]
        stiff[np.ix_(ids,ids)] += b.T @ k @ b
        for end in range(2):
            factors = np.array([area, 2*inertia/diameter, 2*inertia/diameter])
            recover = (2*end-1)*(k @ b)[6*end+np.array([0,4,5])]/factors[:,None]
            ends.append((ids, recover, int(row["MemberClass"]) == 1,
                         1.265*max(1.,(t/25)**.25)))
    assert len(ports) == 56 and np.ptp([p[2] for p in ports]) < 1e-4
    return stiff, ports, ends


def solve(model, ratios, thrust):
    stiff, ports, ends = model
    k = stiff.copy()
    ii = np.arange(REDUCED, TOTAL)
    k[ii,ii] += ratios*np.array([p[2] for p in ports])
    f = np.eye(TOTAL)[:,483:486]
    if thrust:
        arm = 180000.-81900.
        f[483,0] = f[484,1] = (180000.-87500.)/arm
        f[481,0], f[480,1] = -1./arm, 1./arm
    c = 1/np.sqrt(np.diag(k))
    disp = c[:,None]*np.linalg.solve(k*c[:,None]*c[None,:], f*c[:,None])
    res = np.max(abs(k @ disp-f))
    assert res < 1e-7
    stress = np.stack([b @ disp[ids] for ids,b,_,_ in ends])
    a = (stress[:,0,None,:] + np.sin(PHI)[None,:,None]*stress[:,1,None,:]
         - np.cos(PHI)[None,:,None]*stress[:,2,None,:])
    theta = np.arctan2(-a[:,:,0], a[:,:,1])
    best = np.deg2rad(5*np.rint(np.rad2deg(theta)/5))
    beta = np.array([r[3] for r in ends])[:,None]
    y = beta*np.abs(-np.sin(best)*a[:,:,0]+np.cos(best)*a[:,:,1])
    z = beta*np.abs(a[:,:,2])
    iscol = np.array([r[2] for r in ends])[:,None]
    a1 = 10.**np.where(iscol, 11.855, 11.261)
    a2 = 10.**np.where(iscol, 15.091, 14.101)
    return y, z, a1, a2, res


def evaluate(state, spectra):
    y, z, a1, a2, residual = state
    sy, sz = spectra
    knee = np.sqrt(a2/a1)

    def grid(load):
        return (sy.damage(load*y,knee,a1,a2) + sz.damage(load*z,knee,a1,a2))

    def verify(load, val):
        i, j = np.unravel_index(val.argmax(), val.shape)
        dy = sy.direct(load*y[i,j],a1[i,0],a2[i,0])
        dz = sz.direct(load*z[i,j],a1[i,0],a2[i,0])
        assert abs(dy+dz-val[i,j]) < TOL
        return dy, dz

    unit = grid(1.)
    dy, dz = verify(1., unit)
    ties = np.unique(np.where(unit >= unit.max()*(1.-TOL))[0]//2+1)
    lo, hi = .5, 1.5
    top = grid(hi)
    assert grid(lo).max() < THRESHOLD < top.max()
    scale = THRESHOLD/unit.max()
    upper = max(scale**(1/3),scale**(1/5))
    hi = min(hi, upper+1e-9)
    i, j = np.where(grid(hi) >= THRESHOLD-TOL)
    xy, xz = y[i,j], z[i,j]
    pars = knee[i,0], a1[i,0], a2[i,0]
    for _ in range(42):
        mid = (lo+hi)*.5
        v = sy.damage(mid*xy,*pars)+sz.damage(mid*xz,*pars)
        if v.max() > THRESHOLD:
            hi = mid
        else:
            lo = mid
    crossing = (lo+hi)*.5
    at_crossing = grid(crossing)
    verify(crossing, at_crossing)
    assert abs(at_crossing.max()-THRESHOLD) < TOL
    out = dict(JUnit=unit.max(), DyUnit=dy, DzUnit=dz,
               TiedMembers=",".join(map(str,ties)), CriticalLoad=crossing)
    for key, load in [("J10754",1.0754), ("J10756",1.0756), ("J10760",1.076)]:
        val = grid(load)
        verify(load, val)
        out[key] = val.max()
    out["MaxAbsResidual"] = residual
    return out


def cases():
    yield "Reference", 17, False, 0, 0.
    yield "Thrust", 17, True, 0, 0.
    for span in (15,19):
        yield f"Span{span}", span, False, 0, 0.
    for member in (147,148,167):
        for label, change in [("Thin",-.01),("Thick",.01)]:
            yield f"{label}{member}",17,False,member,change


def run(root, out):
    source = root/"mechanical_study"/"inputs"
    coords = np.loadtxt(source/"nodes.csv",skiprows=1,delimiter=",")[:,1:]
    members = readrows(source/"members.csv")
    bins = readrows(source/"spectra_bins.csv")
    archive = readrows(root/"spatial_study"/"results"/"layouts.csv")
    assert len(members) == 228 and coords.shape == (89,3) and len(bins) == 4007
    spectra = [Spectrum(channel,bins) for channel in ("My","Mz")]
    for ch, g in zip(("My","Mz"),spectra):
        print(ch, "DEL4 (kN m)", (g.count @ (g.raw/1e6)**4/1e7)**.25)
    rows, summary = [], []
    for scenario, span, thrust, member, delta in cases():
        model = assemble(coords,members,span,member,delta)
        for scale in ("Design","A24","A20MATCH"):
            ref = [r for r in archive if r["Scale"] == scale]
            lo, hi = float(ref[0]["LowRatio"]),float(ref[0]["HighRatio"])
            tests = [(r["Class"],r["StiffLines"],0,"",r) for r in ref]
            if not thrust and not member:
                tests.extend(("Switch",PAIRS[0],h,p,None)
                             for h in range(1,8) for p in PAIRS[1:])
            group = []
            for kind, default, h, change, r in tests:
                if default == "uniform":
                    ratios = np.full(56,float(r["MeanRatio"]))
                else:
                    ratios = np.array([hi if LINES[line] in
                                       (change if height == h else default).split("+")
                                       else lo for line,height,_ in model[1]])
                    assert sum(ratios == hi) == 28
                row = dict(Scenario=scenario,Span_m=span,PerturbedMember=member,
                           DeltaT_mm=delta,Scale=scale,LowRatio=lo,HighRatio=hi,
                           Class=kind,StiffLines=default,SwitchLevel=h,
                           SwitchLines=change)
                row.update(evaluate(solve(model,ratios,thrust),spectra))
                row["IndexDiff"] = row["CrossingDiff"] = ""
                if r and scenario == "Reference":
                    row["IndexDiff"] = max(abs(float(r[c])-row[c])
                                           for c in ("JUnit","J10760"))
                    row["CrossingDiff"] = abs(float(r["CriticalLoad"])-row["CriticalLoad"])
                    assert max(row["IndexDiff"],row["CrossingDiff"]) < 1e-9
                    assert row["TiedMembers"] == r["TiedMembers"]
                group.append(row)
            rows.extend(group)
            uniform = [r for r in group if r["StiffLines"] == "uniform"]
            adj = [r for r in group if r["Class"] == "Adjacent"]
            opp = [r for r in group if r["Class"] == "Opposite"]
            switches = [r for r in group if r["Class"] == "Switch"]
            assert (len(uniform),len(adj),len(opp)) == (3,4,2)
            s = dict(Scenario=scenario,Scale=scale,PortScale_Nmm=model[1][0][2])
            for label, subset in [("Uniform3",uniform),("Adjacent",adj),
                                  ("Opposite",opp),("Switch",switches)]:
                s[label+"MinJ"] = min((r["JUnit"] for r in subset), default="")
                s[label+"MaxJ"] = max((r["JUnit"] for r in subset), default="")
                s[label+"First"] = min((r["CriticalLoad"] for r in subset),default="")
                s[label+"Last"] = max((r["CriticalLoad"] for r in subset),default="")
            mx = max(r["JUnit"] for r in adj+opp)
            s["SwitchesAboveSix"] = sum(r["JUnit"] > mx+TOL for r in switches)
            s["SwitchesAbove10754"] = sum(r["J10754"] > THRESHOLD for r in switches)
            summary.append(s)
            print(scenario, scale, len(group), mx, s["SwitchMaxJ"],s["SwitchesAboveSix"],
                  s["AdjacentFirst"], s["OppositeFirst"], s["SwitchFirst"], flush=True)
    assert len(rows) == 585 and len(summary) == 30
    save(out/"grid_cases.csv", rows)
    save(out/"grid_summary.csv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    run(args.root, args.output)

