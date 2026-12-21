"""Screen a tower when the stiff pairs on one or two levels are known."""

import argparse
import csv
from itertools import combinations
import os
from pathlib import Path
import sys

for key in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[key] = "1"
sys.dont_write_bytecode = True

import numpy as np


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def transitions(solver, work, loads):
    """Return the index of the first exceedance for each symmetry class."""
    angles, _, h, excluded, cap = work
    threshold = solver.T
    gap = 1.e-11
    lo = np.zeros(len(h), dtype=int)
    hi = np.full(len(h), len(loads), dtype=int)
    while np.any(lo < hi):
        active = np.flatnonzero(lo < hi)
        mid = (lo[active] + hi[active]) // 2
        value = solver.point(h[active], angles[active], loads[mid, None])
        over = value.max(axis=1) > threshold + gap
        hi[active[over]] = mid[over]
        lo[active[~over]] = mid[~over] + 1

    for _ in range(len(loads) + 1):
        ids = np.flatnonzero(lo > 0)
        if not len(ids):
            return lo
        upper, witness = solver.boundary(
            h[ids], loads[lo[ids] - 1], True, excluded, cap, gap
        )
        if not np.any(witness):
            assert np.all(upper < threshold)
            return lo
        lo[ids[witness]] -= 1
    raise ArithmeticError("Unresolved angular search")


def count_completions(case, cube, summary, groups, example):
    total_over = int(cube.sum())
    for k in (1, 2):
        for known in combinations(range(7), k):
            unknown = tuple(j for j in range(7) if j not in known)
            counts = cube.sum(axis=unknown)
            n = 6 ** (7 - k)
            passed = int(np.count_nonzero(counts == 0))
            exceeded = int(np.count_nonzero(counts == n))
            mixed = counts.size - passed - exceeded
            assert counts.sum() == total_over and counts.size * n == cube.size

            prefix = dict(**case, level_1=known[0] + 1,
                          level_2=known[1] + 1 if k == 2 else "")
            summary.append(dict(
                **prefix, groups=counts.size, layouts_per_group=n,
                all_pass_groups=passed, all_exceed_groups=exceeded,
                mixed_groups=mixed, min_exceed=counts.min(), max_exceed=counts.max()
            ))
            for code in np.ndindex(counts.shape):
                r = int(counts[code])
                status = "all_pass" if r == 0 else "all_exceed" if r == n else "mixed"
                groups.append(dict(
                    **prefix, pair_1=code[0], pair_2=code[1] if k == 2 else "",
                    completions=n, passing=n-r, exceeding=r, status=status
                ))
            if (case["loading"] == "Moment" and case["pair"] == "Design"
                    and case["s"] == 0.9 and known == (3, 4)):
                for j, row in enumerate(counts):
                    cells = {"level_5_" + str(col): int(x) for col, x in enumerate(row)}
                    example.append(dict(level_4=j, **cells, exceeding=row.sum(),
                                        passing=6*n-row.sum()))


def analyse(solver, loading, pair, ratios, reps, inv, masks, archive, tables):
    cases = sorted((row for row in archive
                    if row["loading"] == loading and row["pair"] == pair),
                   key=lambda row: float(row["s"]))
    positions = np.arange(1, 10) / 10
    assert np.array_equal([float(row["s"]) for row in cases], positions)
    loads = np.array([float(row["multiplier"]) for row in cases])
    bounds, work = solver.evaluate(loading, pair, *ratios, reps, masks)
    by_family = {r["family"]: r for r in bounds}
    a = by_family["All"]["upper"]
    b = min(by_family[x]["lower"] for x in ("Adjacent", "Opposite"))
    assert a < b and np.max(abs(a + positions*(b-a) - loads)) < 1.e-10
    first = transitions(solver, work, loads)[inv]

    for i, row in enumerate(cases):
        decision = first <= i
        assert decision.sum() == int(row["exceeding"])
        for name in ("C34", "C45"):
            assert decision[masks[name]].sum() == int(row["exceeding_" + name])
        cube = decision.reshape((6,) * 7)
        for j in range(7):
            r = cube.sum(axis=j)
            assert (r*(6-r)).sum() == int(row["flips_" + str(j+1)])
        case = dict(loading=loading, pair=pair, s=positions[i], multiplier=loads[i])
        count_completions(case, cube, tables["screening"], tables["groups"], tables["example"])

    for name in ("C45_adjacent", "C45_opposite", "C34_opposite", "adaptive"):
        r = by_family[name]
        lower, upper = r["lower"], r["upper"]
        excess = int((first[masks[name]] < len(loads)).sum())
        assert lower < upper and r["pass_bound"] < solver.T < r["direct_upper"]
        assert (excess == 0 and loads[-1] <= lower) or (excess > 0 and loads[-1] >= upper)
        table = "limits" if name.startswith("C45") else "tree"
        tables[table].append(dict(
            loading=loading, pair=pair, family=name, layouts=r["layouts"],
            orbits=r["orbits"], lower=lower, upper=upper, layout=r["layout"],
            member=r["member"], end=r["end"], phi_deg=r["phi_deg"],
            pass_bound=r["pass_bound"], attained=r["direct_upper"],
            load_at_s09=loads[-1], exceeding_at_s09=excess,
            pass_limit_ppm=1.e6*(lower/loads[-1]-1) if excess == 0 else "",
            exceed_limit_ppm=1.e6*(1-upper/loads[-1]) if excess > 0 else ""
        ))


def adaptive_tables(groups):
    """Maximise all-pass coverage under a budget of two level observations."""
    cases = {}
    for r in groups:
        if r["s"] != 0.9:
            continue
        if r["level_2"] == "":
            assert r["status"] == "mixed"
            continue
        if r["status"] == "all_pass":
            cells = cases.setdefault((r["loading"], r["pair"]), set())
            a, b = r["level_1"], r["level_2"]
            x, y = r["pair_1"], r["pair_2"]
            cells.update([(a, x, b, y), (b, y, a, x)])
    assert len(cases) == 6
    cases[("Common", "All")] = set.intersection(*cases.values())

    choices, coverage = [], []
    levels = range(1, 8)
    digits = range(6)
    maps = np.indices((6,) * 6, dtype=np.int8).reshape(6, -1)
    for (loading, pair), cells in cases.items():
        for first in levels:
            fixed = {second: 0 for second in levels if second != first}
            optimum, rule = 0, 0
            gains = np.zeros((6, 6), dtype=int)
            for x in digits:
                scores = {}
                for second in fixed:
                    good = [y for y in digits if (first, x, second, y) in cells]
                    scores[second] = len(good)
                    fixed[second] += len(good)
                    use = (first == 4 and second == (3 if x in (1, 4) else 5))
                    if use:
                        rule += len(good)
                        assert good == [5-x]
                    choices.append(dict(
                        loading=loading, pair=pair, s=0.9, first=first, digit=x,
                        second=second, all_pass_digits=" ".join(map(str, good)),
                        all_pass_groups=len(good), rule_branch=int(use)
                    ))
                gains[x] = list(scores.values())
                optimum += max(scores.values())
            totals = gains[np.arange(6)[:, None], maps].sum(axis=0)
            assert int(totals.max()) == optimum
            best = max(fixed.values())
            assert int(gains.sum(axis=0).max()) == best
            coverage.append(dict(
                loading=loading, pair=pair, s=0.9, first=first,
                best_fixed_groups=best, best_fixed_completions=best*6**5,
                best_adaptive_groups=optimum, best_adaptive_completions=optimum*6**5,
                rule_groups=rule if first == 4 else "",
                rule_completions=rule*6**5 if first == 4 else ""
            ))
    return choices, coverage


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root, out = args.root.resolve(), args.output.resolve()
    if not __debug__:
        parser.error("Run with Python assertions enabled.")
    names = ("screening", "groups", "example", "limits", "choices", "coverage", "tree")
    tables = {key: [] for key in names}
    out.mkdir(parents=True, exist_ok=True)
    if any((out / f"conditional_{key}.csv").exists() for key in tables):
        raise FileExistsError("Choose a fresh output directory.")

    sys.argv[1:] = [str(root)]
    sys.path[:0] = [str(root / "extension"), str(root / "level_search")]
    import family_search as solver
    import level_search as search
    solver.search = search

    archive = records(root / "extension/results/load_sweep.csv")
    layouts = records(root / "spatial_study/results/layouts.csv")
    ratios = {r["Scale"]: (float(r["LowRatio"]), float(r["HighRatio"])) for r in layouts}
    reps, inv, _, masks = solver.families()
    digits = search.codes(np.arange(6**7))
    opposite = np.isin(digits[:, 3], (1, 4))
    masks["C45_adjacent"] = masks["C45"] & ~opposite
    masks["C45_opposite"] = masks["C45"] & opposite
    masks["C34_opposite"] = masks["C34"] & opposite
    masks["adaptive"] = masks["C45_adjacent"] | masks["C34_opposite"]
    for name, n in (("C45_adjacent", 31104), ("C45_opposite", 15552),
                    ("C34_opposite", 15552), ("adaptive", 46656)):
        mask = masks[name]
        assert mask.sum() == n and np.array_equal(mask, mask[reps][inv])

    for loading in ("Moment", "Thrust"):
        solver.actions(loading)
        for pair in solver.CASES:
            analyse(solver, loading, pair, ratios[pair], reps, inv, masks, archive, tables)
    tables["choices"], tables["coverage"] = adaptive_tables(tables["groups"])
    expected = dict(screening=54*28, groups=54*(7*6+21*36), example=6,
                    limits=12, choices=7*7*6*6, coverage=7*7, tree=12)
    for key, rows in tables.items():
        assert len(rows) == expected[key]
        solver.save(out / f"conditional_{key}.csv", rows)


if __name__ == "__main__":
    main()
