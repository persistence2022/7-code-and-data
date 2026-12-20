import argparse
import csv
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np


def count(folder):
    n = 6**7
    digits = np.arange(n)[:,None]//(6**np.arange(6,-1,-1)) % 6
    pairs = list(combinations(range(4),2))
    common = np.array([[len(set(a) & set(b)) for b in pairs] for a in pairs])
    changes = np.diff(digits,axis=1) != 0
    nc = changes.sum(axis=1)
    shared = common[digits[:,3], digits[:,4]]
    groups = []
    for k in range(7):
        at_k = nc == k
        assert at_k.sum() == 6*comb(6,k)*5**k
        groups.append((f"Changes_{k}", at_k))
    for i in range(6):
        groups.append((f"Change_{i+1}_{i+2}", changes[:,i]))
        groups.append((f"SoleChange_{i+1}_{i+2}", (nc == 1) & changes[:,i]))
    for k in range(3):
        selection = shared == k
        assert selection.sum() == (1,4,1)[k]*6**6
        groups.append((f"SharedLines_4_5_{k}",selection))
    for j in range(5):
        selection = ~changes[:,j:j+2].any(axis=1)
        assert selection.sum() == 6**5
        groups.append((f"Unchanged_{j+1}_{j+2}_{j+3}",selection))
    records = json.loads((folder/"summary.json").read_text(encoding="utf-8-sig"))
    for r in records:
        flag = np.load(folder/(r["pair"]+".npy"),allow_pickle=False)
        assert flag.shape == (n,) and flag.dtype == np.bool_
        assert int(flag.sum()) == r["exceed"]
        assert np.bincount(nc[flag],minlength=7).tolist() == r["level_counts"]
        for name, mask in groups:
            total = int(mask.sum())
            high = int((mask & flag).sum())
            yield r["pair"],r["load"],name,total,high,total-high


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args = p.parse_args()
    rows = list(count(args.results))
    with args.output.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(["Pair","Load","Subset","Total","Above","AtOrBelow"])
        writer.writerows(rows)

