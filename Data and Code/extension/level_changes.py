from pathlib import Path
from itertools import combinations
import argparse
import csv
import numpy as np


def transitions(source):
    pairs = tuple(map(set, combinations(range(4), 2)))
    for case, load in [('Design', '1.07540'), ('A24', '1.07595'), ('A20MATCH', '1.07595')]:
        flags = np.load(source / (case + '.npy'), allow_pickle=False)
        if flags.dtype != np.bool_ or flags.size != 6 ** 7:
            raise ValueError(case)
        grid = flags.reshape((6,) * 7)
        for level in range(7):
            block = np.moveaxis(grid, level, 0).reshape(6, -1)
            total = single = 0
            for i, j in combinations(range(6), 2):
                changed = np.count_nonzero(block[i] != block[j])
                total += changed
                if pairs[i] & pairs[j]:
                    single += changed
            r = block.sum(axis=0, dtype=np.int64)
            if total != int(r @ (6 - r)):
                raise ArithmeticError(case)
            yield (case, load, level + 1, 15 * 6 ** 6, total, single, total - single,
                   int(np.count_nonzero((r > 0) & (r < 6))), int(np.count_nonzero(r == 6)),
                   int(r.sum()))


def overlaps(source):
    pairs = tuple(map(set, combinations(range(4), 2)))
    scores = np.array([[len(i & j) for i in pairs] for j in pairs], dtype=int)
    for case, load in [('Design', '1.07540'), ('A24', '1.07595'), ('A20MATCH', '1.07595')]:
        grid = np.load(source / (case + '.npy'), allow_pickle=False).reshape((6,) * 7)
        for i, j in combinations(range(7), 2):
            counts = np.moveaxis(grid, (i, j), (0, 1)).reshape(6, 6, -1).sum(axis=2)
            groups = [int(counts[scores == k].sum()) for k in range(3)]
            if sum(groups) != int(grid.sum()):
                raise ArithmeticError(case)
            yield (case, load, i + 1, j + 1, *groups)


def main():
    parser = argparse.ArgumentParser(description='Compare all pairs of layouts differing at exactly one level.')
    parser.add_argument('--results', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--overlaps', type=Path, required=True)
    args = parser.parse_args()
    rows = list(transitions(args.results))
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with args.output.open('x', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle, lineterminator='\n')
        writer.writerow(['case', 'multiplier', 'level', 'pairs', 'flips', 'flips_one_line_replaced',
                         'flips_both_lines_replaced', 'mixed_backgrounds', 'all_exceed_backgrounds',
                         'exceeding_layouts'])
        writer.writerows(rows)
    args.overlaps.parent.mkdir(exist_ok=True, parents=True)
    with args.overlaps.open('x', newline='', encoding='utf-8') as handle:
        writer = csv.writer(handle, lineterminator='\n')
        writer.writerow(['case', 'multiplier', 'level_i', 'level_j', 'zero_shared', 'one_shared', 'two_shared'])
        writer.writerows(overlaps(args.results))


if __name__ == '__main__':
    main()
