"""Find live-table entries that a simple construction from other live entries beats.

Constructions (all standard):
  delete a point:   C(v,k,t) <= C(v+1,k,t)
  pad blocks:       C(v,k,t) <= C(v,k-1,t)
  product:          split the points v = v1 + v2; a t-set has i points in part 1, so
                    C(v,k,t) <= sum_i min_{k1+k2=k} C(v1,k1,i) * C(v2,k2,t-i)
                    (adding a point is the case v1 = 1)

Usage: python derived.py live.b36 [out.tsv] [coverdata.json]
With coverdata.json, components use the frozen sizes (covers we hold), targets the live sizes.
"""
import json
import math
import sys

import numpy as np

from live_table import load

INF = float("inf")
VMAX, KMAX, TMAX = 100, 26, 9


def table(live):
    A = np.full((VMAX + 1, KMAX + 1, TMAX + 1), INF)
    for v in range(VMAX + 1):
        for k in range(KMAX + 1):
            for i in range(TMAX + 1):
                if i == 0:
                    x = 1
                elif i > v:
                    x = 0  # no i-sets to cover
                elif k >= v:
                    x = 1
                elif k < i:
                    x = INF
                elif k == i:
                    x = math.comb(v, i)
                elif i == 1:
                    x = -(-v // k)
                else:
                    x = live.get((v, k, i), INF)
                A[v, k, i] = x
    return A


def main():
    live = load(sys.argv[1])
    comp = live
    if len(sys.argv) > 3:
        comp = {tuple(map(int, key[2:-1].split(","))): e["size"]
                for key, e in json.load(open(sys.argv[3], encoding="utf-8")).items()}
    A = table(comp)
    out = []
    for (v, k, t), m in sorted(live.items()):
        best, how = INF, ""
        if (v + 1, k, t) in comp and comp[(v + 1, k, t)] < best:
            best, how = comp[(v + 1, k, t)], f"delete point from C({v+1},{k},{t})"
        if k - 1 > t and (v, k - 1, t) in comp and comp[(v, k - 1, t)] < best:
            best, how = comp[(v, k - 1, t)], f"pad C({v},{k-1},{t})"
        for v1 in range(1, v // 2 + 1):
            v2 = v - v1
            tot, parts = 0.0, []
            for i in range(t + 1):
                k1 = np.arange(k + 1)
                a = A[v1, k1, i] * A[v2, k - k1, t - i]
                # 0 * inf (no i-sets in a part) counts as 0
                z = (A[v1, k1, i] == 0) | (A[v2, k - k1, t - i] == 0)
                a = np.where(z, 0, a)
                j = int(np.argmin(a))
                tot += a[j]
                parts.append((i, j, a[j]))
                if tot >= best:
                    break
            if tot < best:
                best = tot
                how = f"product [{v1}|{v2}] " + " + ".join(
                    f"C({v1},{j},{i})xC({v2},{k-j},{t-i})={int(c)}" for i, j, c in parts if c)
        if best < m:
            out.append((v, k, t, m, int(best), how))
    for r in out:
        print(*r, sep="\t")
    print(f"{len(out)} entries beaten by a construction", file=sys.stderr)
    if len(sys.argv) > 2:
        open(sys.argv[2], "w").write("".join("\t".join(map(str, r)) + "\n" for r in out))


if __name__ == "__main__":
    main()
