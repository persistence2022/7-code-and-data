import argparse
import json
from pathlib import Path

import grid_extension as g
from finite_changes import mechanical_state
import numpy as np


def local_probes(records, pair, mode):
    samples = {}
    for rec in records:
        key = rec["CaseID"]
        if not key.startswith(f"CTJ_{pair}_{mode}_"):
            continue
        tag = key.rsplit("_", 1)[-1]
        target = int(tag[1:]) * (1 if tag[0] == "p" else -1)
        rotation = rec["q"][4]
        assert abs(rotation * 1e6 - target) < 1e-8
        ref = rec["ReferencePort"]
        initial = np.r_[200. * np.array(ref["RF"]), ref["RM"]]
        increment = np.array(rec["p_Nmm"]) - initial
        fixed = increment if mode == "MIX" else rec["q"]
        assert np.max(np.abs(np.delete(fixed, 4))) < (1e-7 if mode == "MIX" else 1e-12)
        assert target not in samples
        samples[target] = (rotation, increment[4], rec["ReferenceEvidenceSHA256"])
    assert samples and set(samples) == {-k for k in samples}
    assert len({s[2] for s in samples.values()}) == 1
    amplitude = max(samples)
    positive, negative = samples[amplitude], samples[-amplitude]
    slope = (positive[1] - negative[1]) / (positive[0] - negative[0])
    return amplitude, slope


def locations(model, members, nodes):
    _, ports, ends = model
    positions = {}
    for i, row in enumerate(members):
        ids = ends[2*i][0]
        if ids[-1] < g.REDUCED:
            continue
        j = int(ids[-1] - g.REDUCED)
        assert int(row["MemberClass"]) == 3 and j not in positions
        pair = [int(row["NodeI"]), int(row["NodeJ"])]
        end = int(np.argmax(np.linalg.norm(nodes[np.array(pair)-1, :2], axis=1)))
        node = pair[end]
        x, y, z = nodes[node-1]
        assert np.argmax([x, y, -x, -y]) == ports[j][0]
        assert int(row["Panel"]) == ports[j][1]
        assert abs(nodes[pair[1-end]-1, 2] - z) < 1e-8
        positions[j] = (int(row["ElementID"]), end+1, node, z/1000.)
    assert set(positions) == set(range(len(ports)))
    return positions


def rotation_demand(root, output):
    inputs = root / "mechanical_study" / "inputs"
    nodes = np.loadtxt(inputs / "nodes.csv", skiprows=1, delimiter=",")[:, 1:]
    members = g.readrows(inputs / "members.csv")
    model = g.assemble(nodes, members, 17, 0, 0.)
    ports = model[1]
    positions = locations(model, members, nodes)
    bins = g.readrows(inputs / "spectra_bins.csv")
    mean, span, count = np.array([(float(b["Mean_Nmm"]), float(b["Range_Nmm"]), float(b["Count"]))
                                  for b in bins if b["Channel"] == "Mz"]).T
    assert np.all(count > 0) and np.all(span > 0)
    endpoint = np.maximum(abs(mean - span/2), abs(mean + span/2))
    a, b = np.argmax(span), np.argmax(endpoint)
    equivalent = (count @ span**4 / 1e7)**.25
    ratios = {r["Scale"]: (float(r["LowRatio"]), float(r["HighRatio"]))
              for r in g.readrows(root / "spatial_study" / "results" / "layouts.csv")}
    archive = root / "data" / "archived_ctj" / "0046_analysis_inputs.json"
    probes = json.loads(archive.read_text(encoding="utf-8-sig"))["Endpoints"]
    cases = g.readrows(root / "extension" / "results" / "family_critical.csv")
    rows = []
    for case in cases:
        if case["loading"] != "Moment" or case["family"] != "All":
            continue
        word, pair, scale = case["layout"], case["pair"], float(case["upper"])
        assert word == "0555255"
        low, high = ratios[pair]
        assignment = np.array([high if g.LINES[line] in g.PAIRS[int(word[level-1])].split("+")
                               else low for line, level, _ in ports])
        _, u, stiffness = mechanical_state(model, assignment, False)
        transfer = u[g.REDUCED:, 2]
        for group, value, mode in [("Low", low, "MIX"), ("High", high, "C5")]:
            indices = np.flatnonzero(assignment == value)
            assert len(indices) == 28
            j = indices[np.argmax(abs(transfer[indices]))]
            line, level, _ = ports[j]
            element, end, node, height = positions[j]
            factor = abs(transfer[j]) * scale * 1e6
            half_range = factor * span/2
            peak = factor * endpoint
            assert np.allclose(peak, abs(mean)*factor + half_range, rtol=1e-13, atol=0.)
            row = dict(Span_m=17, Loading="Moment", Channel="Mz", Pair=pair, Layout=word,
                       CrossingUpper=scale, Group=group, Ratio=value, Spring_Nmm_per_rad=stiffness[j],
                       Port=j+1, Level=level, Line=g.LINES[line], Member=element, End=end, Node=node,
                       Elevation_m=height, Transfer_rad_per_Nmm=transfer[j], PositiveBins=len(span),
                       EquivalentRange4_1e7_kNm=equivalent/1e6, EquivalentHalfRange4_1e7_urad=factor*equivalent/2,
                       MaxHalfRange_urad=half_range[a], HalfRangeBinMean_kNm=mean[a]/1e6,
                       HalfRangeBinRange_kNm=span[a]/1e6, HalfRangeBinCount=count[a],
                       MaxAbsPeak_urad=peak[b], PeakBinMean_kNm=mean[b]/1e6,
                       PeakBinRange_kNm=span[b]/1e6, PeakBinCount=count[b], Probe="",
                       ProbeHalfSpan_urad="", OuterProbeChord_Nmm_per_rad="", HalfRangeWithinSpan="",
                       PeakWithinSpan="", PortsBeyondSpan="", BinsBeyondSpan="", CyclesBeyondSpan="")
            if pair != "Design":
                bound, chord = local_probes(probes, pair, mode)
                outside = peak > bound
                port_peaks = abs(transfer[indices]) * scale * 1e6 * endpoint[b]
                row.update(Probe=mode, ProbeHalfSpan_urad=bound, OuterProbeChord_Nmm_per_rad=chord,
                           HalfRangeWithinSpan=half_range[a] <= bound, PeakWithinSpan=peak[b] <= bound,
                           PortsBeyondSpan=np.count_nonzero(port_peaks > bound),
                           BinsBeyondSpan=np.count_nonzero(outside), CyclesBeyondSpan=count[outside].sum())
            rows.append(row)
    assert len(rows) == 6 and {r["Pair"] for r in rows} == {"Design", "A24", "A20MATCH"}
    output.mkdir(parents=True, exist_ok=True)
    g.save(output / "rotation_demand.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rotation_demand(args.root, args.output)
