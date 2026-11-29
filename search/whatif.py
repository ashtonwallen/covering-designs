"""For each target the live table loses to a product construction, find single components
that, at a size we could reach, make the construction beat the live value using frozen
covers for everything else. Prints component, size needed, targets it unlocks.

Usage: python whatif.py live.b36 coverdata.json derived.tsv
"""
import json
import re
import sys
from collections import defaultdict

import numpy as np

from derived import table
from live_table import load

INF = float("inf")


def bound(v, k, t, A, cap):
    best = INF
    for v1 in range(1, v // 2 + 1):
        v2 = v - v1
        tot = 0.0
        for i in range(t + 1):
            k1 = np.arange(k + 1)
            x, y = A[v1, k1, i], A[v2, k - k1, t - i]
            a = np.where((x == 0) | (y == 0), 0, x * y)
            tot += a.min()
            if tot >= min(best, cap):
                break
        best = min(best, tot)
    return best


def main():
    live = load(sys.argv[1])
    fr = {tuple(map(int, key[2:-1].split(","))): e["size"]
          for key, e in json.load(open(sys.argv[2], encoding="utf-8")).items()}
    rows = [l.split("\t") for l in open(sys.argv[3])]
    targets = [tuple(map(int, r[:3])) for r in rows]
    comps = set()
    for r in rows:
        for c in re.findall(r"C\((\d+),(\d+),(\d+)\)", r[5]):
            c = tuple(map(int, c))
            if c[2] >= 2 and c[1] < c[0] and c[1] > c[2] and live[c] < fr.get(c, 10**9):
                comps.add(c)
    A0 = table(fr)
    unlock = defaultdict(list)
    for c in sorted(comps, key=lambda c: live[c]):
        # largest size of c (between live and frozen-1) that still beats each target
        for (v, k, t) in targets:
            m = live[(v, k, t)]
            lo, hi, ok = live[c], fr[c] - 1, None
            while lo <= hi:
                mid = (lo + hi) // 2
                A0[c] = mid
                if bound(v, k, t, A0, m) < m:
                    ok, lo = mid, mid + 1
                else:
                    hi = mid - 1
            A0[c] = fr[c]
            if ok is not None:
                unlock[c].append((v, k, t, ok))
    for c, lst in sorted(unlock.items(), key=lambda x: -len(x[1])):
        need = max(x[3] for x in lst)
        print(f"C{c} live {live[c]} frozen {fr[c]}: unlocks {len(lst)} targets; "
              f"easiest needs <= {need}: " + " ".join(f"C({v},{k},{t})@{n}" for v, k, t, n in sorted(lst, key=lambda x: -x[3])[:6]))


if __name__ == "__main__":
    main()
