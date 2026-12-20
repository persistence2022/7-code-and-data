import argparse
import json
import math
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from grid_extension import assemble, readrows, save, np


def check(record, ratios, model, spectra):
    stiff, ports, ends = model
    design = record["witness"]
    assert len(design) == 7 and set(design) <= set("012345")
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    high = [line in pairs[int(design[level-1])] for line, level, _ in ports]
    assert sum(high) == 28
    k = stiff.copy()
    for j, (line, level, scale) in enumerate(ports):
        k[486+j,486+j] += scale*ratios[int(high[j])]
    force = np.zeros((542,3))
    force[483:486] = np.eye(3)
    s = np.sqrt(k.diagonal())
    lower = np.linalg.cholesky(k/s[:,None]/s[None,:])
    z = np.linalg.solve(lower, force/s[:,None])
    u = np.linalg.solve(lower.T,z)/s[:,None]
    residual = np.max(abs(k @ u-force))
    assert residual < 1e-7
    end = 2*(record["member"]-1)+(record["end"]-1)
    ids, recovery, column, beta = ends[end]
    phi = math.radians(record["phi_deg"])
    aa = np.array([1., math.sin(phi), -math.cos(phi)]) @ recovery @ u[ids]
    ay = math.hypot(aa[0],aa[1])
    az = abs(aa[2])
    a1 = 10.**(11.855 if column else 11.261)
    a2 = 10.**(15.091 if column else 14.101)
    knee = math.sqrt(a2/a1)

    def index(load):
        values = []
        for row in spectra:
            coeff = ay if row["Channel"] == "My" else az
            x = beta*coeff*load*float(row["Range_Nmm"])
            values.append(float(row["Count"])*(x**3/a1 if x >= knee else x**5/a2))
        return math.fsum(values)

    level = index(record["load"])
    jl = index(record["critical_lower"])
    ju = index(record["critical_upper"])
    error = abs(level-record["attained"])
    assert error < 1e-10 and jl < .8 < ju
    return dict(Pair=record["pair"], Layout=design, Member=record["member"],
                End=record["end"], PhiDeg=record["phi_deg"], Load=record["load"],
                HorizontalMagnitude=ay, VerticalMagnitude=az, PointIndex=level,
                AbsDiffAttained=error, CriticalLower=record["critical_lower"],
                PointIndexLower=jl, CriticalUpper=record["critical_upper"],
                PointIndexUpper=ju, MaxAbsResidual=residual)


def main(root, summary, output):
    data = root/"mechanical_study"/"inputs"
    coords = np.loadtxt(data/"nodes.csv",skiprows=1,delimiter=",")[:,1:]
    members = readrows(data/"members.csv")
    spectra = readrows(data/"spectra_bins.csv")
    reference = readrows(root/"spatial_study"/"results"/"layouts.csv")
    model = assemble(coords,members,17,0,0.)
    records = json.loads(summary.read_text(encoding="utf-8-sig"))
    assert len(records) == 3
    assert {r["pair"] for r in records} == {"Design", "A24", "A20MATCH"}
    rows = []
    for r in records:
        base = next(c for c in reference if c["Scale"] == r["pair"])
        pair = float(base["LowRatio"]), float(base["HighRatio"])
        rows.append(check(r,pair,model,spectra))
    save(output,rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    main(args.root,args.summary,args.output)

