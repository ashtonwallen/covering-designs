"""List live-table entries that a product of covers we hold (or can extract) beats.

Usage: python plan_targets.py live.b36 coverdata.json derived.tsv held_dir [held_dir ...]
"""
import math
import sys

from build_product import best_split, held_covers, piece_size
from live_table import load


def main():
    live = load(sys.argv[1])
    held = held_covers(sys.argv[2], sys.argv[4:], plan=True)
    targets = [tuple(map(int, l.split("\t")[:3])) for l in open(sys.argv[3])]
    rows = []
    for v, k, t in targets:
        size, (v1, terms) = best_split(v, k, t, held)
        if size < live[(v, k, t)]:
            ext = set()
            for i, k1, c in terms:
                for n, kk, ii in ((v1, k1, i), (v - v1, k - k1, t - i)):
                    if not (ii <= 1 or kk >= n or kk == ii) and held[(n, kk, ii)][1] is None:
                        ext.add(f"C({n},{kk},{ii})")
            rows.append((math.comb(v, t) * 0 + int(size) * math.comb(k, t), v, k, t, live[(v, k, t)], int(size), sorted(ext)))
    rows.sort()
    for cost, v, k, t, m, s, ext in rows:
        print(f"C({v},{k},{t}) live {m} ours {s} (-{m - s}) check {cost:.1e} extract {' '.join(ext)}")
    print(len(rows), "targets")


if __name__ == "__main__":
    main()
