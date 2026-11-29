"""Build a C(v,k,t) covering by the product construction over a split of the points.

Split the points into V1 (v1 points) and V2 (v - v1). A t-set T has i = |T & V1| points in V1.
For each i, take a C(v1,k1,i) covering D1 and a C(v2,k-k1,t-i) covering D2 (k1 chosen per i);
the unions B1 | B2 cover every t-set with that split. Size = sum_i |D1|*|D2|.
Trivial pieces: i = 0 is one block, i = 1 is ceil(n/k) blocks, k >= n is the whole part,
k = i is every i-set. Larger pieces are read from held cover files.

Usage:
  python build_product.py v k t --sizes coverdata.json --held DIR [DIR ...] [--plan] [--out FILE] [--strip]

Held files: DIR/v_k_t.txt (extracted record covers) or DIR/v_k_t_<size>.txt (our search output);
the smallest held cover of each (v,k,t) is used. With --plan, entries known only from
coverdata.json may be used and are listed as "extract" (cover not on disk yet).
--strip then removes blocks whose t-sets are all covered by other blocks.
"""
import argparse
import glob
import itertools
import json
import math
import os
import re
import sys

import numpy as np

INF = float("inf")


def held_covers(sizes_path, dirs, plan):
    held = {}
    if plan and sizes_path:
        for key, e in json.load(open(sizes_path, encoding="utf-8")).items():
            held[tuple(map(int, key[2:-1].split(",")))] = (e["size"], None)
    for d in dirs:
        for path in glob.glob(os.path.join(d, "*.txt")):
            m = re.fullmatch(r"(\d+)_(\d+)_(\d+)(?:_(\d+))?\.txt", os.path.basename(path))
            if not m:
                continue
            key = tuple(map(int, m.groups()[:3]))
            n = sum(1 for line in open(path) if line.strip() and not line.lstrip().startswith("#"))
            if key not in held or n <= held[key][0]:
                held[key] = (n, path)
    return held


def piece_size(n, kk, i, held):
    if i == 0:
        return 1
    if i > n:
        return 0
    if kk >= n:
        return 1
    if kk < i:
        return INF
    if kk == i:
        return math.comb(n, i)
    if i == 1:
        return -(-n // kk)
    return held.get((n, kk, i), (INF,))[0]


def best_split(v, k, t, held):
    best = (INF, None)
    for v1 in range(1, v // 2 + 1):
        v2 = v - v1
        tot, terms = 0, []
        for i in range(t + 1):
            if i > v1 or t - i > v2:
                continue  # no t-sets with this split
            opts = [(piece_size(v1, k1, i, held) * piece_size(v2, k - k1, t - i, held), k1)
                    for k1 in range(k + 1)]
            c, k1 = min(opts)
            tot += c
            terms.append((i, k1, c))
            if tot >= best[0]:
                break
        else:
            if tot < best[0]:
                best = (tot, (v1, terms))
    return best


def piece(n, kk, i, held):
    if i == 0:
        return [list(range(min(kk, n)))]
    if kk >= n:
        return [list(range(n))]
    if kk == i:
        return [list(c) for c in itertools.combinations(range(n), i)]
    if i == 1:
        return [list(range(s, min(s + kk, n))) for s in range(0, n, kk)]
    path = held[(n, kk, i)][1]
    blocks = []
    for line in open(path):
        s = line.strip()
        if s and not s.startswith("#"):
            b = [int(x) - 1 for x in s.replace(",", " ").split()]
            assert len(b) == kk and len(set(b)) == kk and 0 <= min(b) and max(b) < n, (path, b)
            blocks.append(b)
    return blocks


def colex_ranks(B, t):
    """Colex ranks of all t-subsets of each sorted block (rows of B)."""
    k = B.shape[1]
    pos = np.array(list(itertools.combinations(range(k), t)), dtype=np.int64)
    vmax = int(B.max()) + 1
    binom = np.array([[math.comb(a, r) for r in range(t + 1)] for a in range(vmax + 1)], dtype=np.int64)
    sub = B[:, pos]
    r = np.zeros(sub.shape[:2], dtype=np.int64)
    for j in range(t):
        r += binom[sub[..., j], j + 1]
    return r


def strip(blocks, v, t):
    B = np.array(blocks, dtype=np.int64)
    B.sort(axis=1)
    cnt = np.zeros(math.comb(v, t), dtype=np.uint16)
    chunk = max(1, 2_000_000 // math.comb(B.shape[1], t))
    for s in range(0, len(B), chunk):
        np.add.at(cnt, colex_ranks(B[s:s + chunk], t).ravel(), 1)
    assert cnt.min() >= 1, "not a covering"
    keep = np.ones(len(B), dtype=bool)
    for j in range(len(B)):
        r = colex_ranks(B[j:j + 1], t)[0]
        if cnt[r].min() >= 2:
            cnt[r] -= 1
            keep[j] = False
    return [list(b) for b in B[keep]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("v", type=int)
    ap.add_argument("k", type=int)
    ap.add_argument("t", type=int)
    ap.add_argument("--sizes")
    ap.add_argument("--held", nargs="*", default=[])
    ap.add_argument("--plan", action="store_true")
    ap.add_argument("--out")
    ap.add_argument("--strip", action="store_true")
    a = ap.parse_args()
    v, k, t = a.v, a.k, a.t
    held = held_covers(a.sizes, a.held, a.plan)
    size, recipe = best_split(v, k, t, held)
    if recipe is None:
        sys.exit("no product split found")
    v1, terms = recipe
    v2 = v - v1
    print(f"C({v},{k},{t}) product [{v1}|{v2}] size {int(size)}")
    for i, k1, c in terms:
        for n, kk, ii in ((v1, k1, i), (v2, k - k1, t - i)):
            src = held.get((n, kk, ii), (None, None))[1]
            triv = ii <= 1 or kk >= n or kk == ii
            tag = "trivial" if triv else (src or "extract")
            print(f"  i={i}: C({n},{kk},{ii}) size {piece_size(n, kk, ii, held)}  {tag}")
        print(f"     term {int(c)}")
    if a.plan:
        return
    out = set()
    for i, k1, c in terms:
        D1 = piece(v1, k1, i, held)
        D2 = piece(v2, k - k1, t - i, held)
        for b1 in D1:
            for b2 in D2:
                b = set(b1) | {v1 + x for x in b2}
                p = 0
                while len(b) < k:  # pad short blocks
                    b.add(p)
                    p += 1
                out.add(tuple(sorted(b)))
    blocks = sorted(out)
    print(f"built {len(blocks)} distinct blocks")
    if a.strip:
        blocks = strip(blocks, v, t)
        print(f"after strip {len(blocks)} blocks")
    if a.out:
        with open(a.out, "w") as f:
            f.write(f"# covering {v} {k} {t}\n")
            for b in blocks:
                f.write(" ".join(str(x + 1) for x in b) + "\n")
        print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
