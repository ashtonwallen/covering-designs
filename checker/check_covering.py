"""Independent checker for (v,k,t) covering designs.

Usage: python check_covering.py CERT [--v V --k K --t T] [--samples 200000]

CERT is a text file with one block per line (points 1..v separated by spaces
or commas). Lines starting with '#' are comments; a header line
"# covering v k t" sets the parameters if they aren't given on the command line.

The check shares no code with the search. It does three things:
  1. Validates every block: exactly k distinct points in 1..v. Counts distinct blocks.
  2. Exhaustive check: marks the lexicographic rank of every t-subset of every
     block in a C(v,t) bitmap and confirms nothing is left unmarked. The ranking
     formula is first tested against itertools on small cases.
  3. Rank-free spot check: draws random t-subsets and tests containment directly
     against block bitmasks.
Exit code 0 only if all checks pass.
"""

import argparse
import hashlib
import itertools
import math
import random
import sys

import numpy as np


def read_cert(path):
    params, blocks = None, []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                parts = s[1:].split()
                if len(parts) == 4 and parts[0].lower() == "covering":
                    params = tuple(map(int, parts[1:]))
                continue
            blocks.append([int(x) for x in s.replace(",", " ").split()])
    return params, blocks


def lex_rank(c, n, binom):
    """Lexicographic rank of sorted 0-based combinations c (rows) of n points."""
    t = c.shape[-1]
    r = np.full(c.shape[:-1], math.comb(n, t) - 1, dtype=np.int64)
    for i in range(t):
        r -= binom[n - 1 - c[..., i], t - i]
    return r


def binom_table(n, t):
    b = np.zeros((n + 1, t + 2), dtype=np.int64)
    for a in range(n + 1):
        for r in range(t + 2):
            b[a, r] = math.comb(a, r)
    return b


def self_test():
    for n, t in [(7, 3), (9, 4), (10, 2), (8, 5), (12, 6)]:
        b = binom_table(n, t)
        combs = np.array(list(itertools.combinations(range(n), t)), dtype=np.int64)
        r = lex_rank(combs, n, b)
        assert np.array_equal(r, np.arange(len(combs))), (n, t)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cert")
    ap.add_argument("--v", type=int)
    ap.add_argument("--k", type=int)
    ap.add_argument("--t", type=int)
    ap.add_argument("--samples", type=int, default=200000)
    a = ap.parse_args()

    raw = open(a.cert, "rb").read()
    params, blocks = read_cert(a.cert)
    if a.v:
        v, k, t = a.v, a.k, a.t
    elif params:
        v, k, t = params
    else:
        sys.exit("parameters missing: give --v --k --t or a '# covering v k t' header")
    print(f"certificate {a.cert}")
    print(f"sha256 {hashlib.sha256(raw).hexdigest()}")
    print(f"parameters v={v} k={k} t={t}; {len(blocks)} blocks listed")

    ok = True
    for i, bl in enumerate(blocks):
        if len(bl) != k or len(set(bl)) != k or min(bl) < 1 or max(bl) > v:
            print(f"FAIL: block {i + 1} invalid: {bl}")
            ok = False
    if not ok:
        sys.exit(1)
    distinct = {tuple(sorted(b)) for b in blocks}
    print(f"distinct blocks: {len(distinct)}")

    self_test()
    B = np.array(sorted(distinct), dtype=np.int64) - 1
    total = math.comb(v, t)
    binom = binom_table(v, t)
    covered = np.zeros(total, dtype=bool)
    pos = np.array(list(itertools.combinations(range(k), t)), dtype=np.int64)
    chunk = max(1, 4_000_000 // (len(pos) * t))
    for s in range(0, len(B), chunk):
        sub = B[s:s + chunk][:, pos]  # (blocks, C(k,t), t), rows already sorted
        covered[lex_rank(sub, v, binom).ravel()] = True
    missing = total - int(np.count_nonzero(covered))
    print(f"exhaustive: {total} t-subsets, {missing} not covered")
    if missing:
        idx = np.flatnonzero(~covered)[:5]
        print("first uncovered lex ranks:", idx.tolist())
        ok = False

    # Rank-free spot check with bitmasks (two 64-bit words).
    lo = np.zeros(len(B), dtype=np.uint64)
    hi = np.zeros(len(B), dtype=np.uint64)
    for j, row in enumerate(B):
        for p in row:
            if p < 64:
                lo[j] |= np.uint64(1) << np.uint64(p)
            else:
                hi[j] |= np.uint64(1) << np.uint64(p - 64)
    rng = random.Random(12345)
    bad = 0
    for _ in range(a.samples):
        S = rng.sample(range(v), t)
        sl = np.uint64(sum(1 << p for p in S if p < 64))
        sh = np.uint64(sum(1 << (p - 64) for p in S if p >= 64))
        if not np.any(((lo & sl) == sl) & ((hi & sh) == sh)):
            bad += 1
    print(f"spot check: {a.samples} random t-subsets, {bad} not covered")
    if bad:
        ok = False

    if ok:
        print(f"PASS: valid ({v},{k},{t}) covering with {len(distinct)} blocks")
        sys.exit(0)
    print("FAIL")
    sys.exit(1)


if __name__ == "__main__":
    main()
