"""Rank open LJCR entries for the annealing sweep.

Usage: python select_targets.py coverdata.json out_keys.txt [max_tsets] [max_size]

Open means size > lower bound. Entries whose incumbent came from a recursive
or "simple" construction go first: nobody may have run local search on them
since. Then entries with no recorded method, then the rest. Within a group,
cheaper entries (fewer blocks, cheaper moves) go first.
"""

import json
import math
import sys


def cls(method):
    m = method.lower()
    if any(w in m for w in ("constr", "combin", "multiple", "product")):
        return 0
    if m == "":
        return 1
    return 2


def main():
    data = json.load(open(sys.argv[1]))
    out = sys.argv[2]
    max_tsets = float(sys.argv[3]) if len(sys.argv) > 3 else 3e8
    max_size = int(sys.argv[4]) if len(sys.argv) > 4 else 5000
    rows = []
    for key, e in data.items():
        v, k, t = map(int, key[2:-1].split(","))
        if e["size"] <= e["low_bd"]:
            continue
        if math.comb(v, t) > max_tsets or e["size"] > max_size:
            continue
        move_cost = math.comb(k - 1, t - 1) + e["size"] / 8
        if move_cost > 2e5:
            continue
        rows.append((cls(e["imps"][0][1]), e["size"] * move_cost, key))
    rows.sort()
    with open(out, "w") as f:
        for _, _, key in rows:
            f.write(key + "\n")
    print(len(rows), "targets;", sum(r[0] == 0 for r in rows), "construction,",
          sum(r[0] == 1 for r in rows), "blank,", sum(r[0] == 2 for r in rows), "search")


if __name__ == "__main__":
    main()
