# Results: eight covering-design records

2026-11-07. Problem: covering designs C(v,k,t), the smallest set of k-point blocks from v points that contains every t-point subset. The public record table is the Covering Repository (coveringrepository.com), successor to the La Jolla Covering Repository (frozen March 2026, Zenodo 19735294).

Eight table entries are beaten. Each has a certificate (the full list of blocks) that passes two independent exhaustive checkers. Values compared with the live table archive (`download_archive_vkt.aspx`), re-read at 11:42 EST on 2026-11-07.

## Records

| Entry | Live record | Ours | Gain | How | Certificate | sha256 (first 16) |
|---|---|---|---|---|---|---|
| C(46,16,4) | 140 | **138** | 2 | search | `certs/search/C_46_16_4_138.txt` | 0ac3b3d1e03c0bbd |
| C(78,21,3) | 83 | **81** | 2 | search | `certs/search/C_78_21_3_81.txt` | 07ce26972ea6b482 |
| C(82,19,3) | 135 | **134** | 1 | search | `certs/search/C_82_19_3_134.txt` | 8bb14def594c8e89 |
| C(98,22,3) | 148 | **147** | 1 | search | `certs/search/C_98_22_3_147.txt` | 354960d1aebb8707 |
| C(90,15,5) | 45,574 | **45,108** | 466 | product | `certs/derived/C_90_15_5.txt` | faa56b15769bc56f |
| C(91,15,5) | 48,421 | **48,192** | 229 | product | `certs/derived/C_91_15_5.txt` | 450b18f476363380 |
| C(94,15,5) | 57,586 | **57,239** | 347 | product | `certs/derived/C_94_15_5.txt` | cc6417224a0cd922 |
| C(86,23,7) | 144,905 | **139,766** | 5,139 | product | `certs/derived/C_86_23_7.txt` | ba2c238abd406857 |

Full hashes and checker output are in each `*.check.txt` next to the certificate.

**Search records** come straight from weighted local search (`search/cover_wls2.c`). It starts from the record cover, deletes a block, and repairs the hole by point swaps scored with clause weights.
- C(46,16,4): 147 at the freeze (Atzeni, Oct 2025). Someone reached 140 later. Another group's public baseline file has a 139 that is not on the table. Lower bound 115.
- C(78,21,3), C(82,19,3) and C(98,22,3) had not changed since 2014–2025. Their covers came from constructions (point deletion, dynamic programming). Lower bounds: 71, 108 and 116.

**Product records** are built, not searched. Split the points into two parts (v = v1 + v2). A t-set has i points in the first part. For each i, pair a covering of the first part for i-sets with a covering of the second part for (t−i)-sets, and take all unions. The block size split (k1, k − k1) is chosen separately for each i. Recipes are in `certs/derived/*.recipe.txt`.
- C(86,23,7) uses only frozen La Jolla covers.
- The three (·,15,5) entries use our own C(55,13,4) cover of 701 blocks (frozen 852, found by search; it ties the live 701) together with frozen covers.

Why the product entries were open: the old repository ran this construction automatically, but the new site apparently doesn't. The 2,372 entries improved since March created new openings. Another group scanned products on Oct 20 and 24 (272 entries). These four were not covered by that scan.

## Verification

Two checkers, neither sharing code with the search or the builder:
- `checker/check_covering.py` (numpy). It validates every block, then marks the lexicographic rank of every t-subset of every block in a C(v,t) bitmap and requires every bit set. The rank formula is self-tested against `itertools`. It then spot-checks 100,000–200,000 random t-sets directly against block bitmasks.
- `checker/check_covering_fast.c` (C). Same exhaustive bitmap, written separately, with the rank formula tested against brute-force enumeration at startup. Used for C(86,23,7): 5.37 billion 7-subsets, too large for numpy.

Every certificate passes both, except C(86,23,7), which is C-checker only. Both checkers fail a cover with one block removed, as they should. The builder removes duplicate blocks, and `sort -u` confirms 139,766 distinct blocks for C(86,23,7).

Rerun:

```bash
uv run python checker/check_covering.py certs/search/C_46_16_4_138.txt
clang -O3 -o check_fast checker/check_covering_fast.c && ./check_fast certs/derived/C_86_23_7.txt
```

## Novelty checks

- Live table archive at 11:42 EST: the values in the table above.
- WynandVStaden/covering-design-records (`data/search_plain.tsv`, `data/derived.tsv`, fetched 11:35): none of the eight, except the 139 for C(46,16,4) in `baselines/random_sample/verify_plain.txt`.
- arhancanli/quantavane-covering-records, last commit 05:19 UTC today: its uploads are already in the live table.
- GitHub code search for the entry names: only that 139.

Nothing was posted or submitted. `docs/submission_draft.md` is a draft for review.

## What didn't work

- Simulated annealing (`cover_sa.c`) was too slow to matter.
- 40 s weighted local search over the 3,790 entries unchanged since March got through 256 entries (64 on the PC, 192 on the Mac) before I moved compute to component runs. It produced the three t=3 hits. Close misses: C(15,7,4), C(33,16,3) and C(48,23,3), each one t-set short of a smaller cover.
- Early hits on C(63,10,3), C(71,12,3), C(72,12,3) and C(82,15,3) were already beaten on the live table. The frozen snapshot was months stale.
- A solver crash: when the block dropped after a full cover was redundant, the loop sampled an empty list. Fixed in `cover_wls2.c`; saved covers were never affected, since each is recounted before saving.

## With more time or compute

- 42 more product entries fall with covers already on disk: 15 at t=5, 24 at t=6 and 3 larger. The list is in `docs/product_targets.md`. The t=6 ones need about 3–5 billion subset checks each with the C checker, a few minutes per entry.
- Longer component runs open more. For example, C(64,13,4) is at 1,764 and ≤1,720 opens C(91,16,5). C(48,19,5) is at 342, which already opens 17 t=6 entries.
- The rest of the untouched-entry sweep: about 3,500 entries at 40 s, roughly 6 hours on the Mac at 6 workers. It hit at 3 of 256 entries so far.
- The four search records don't improve any neighbour by point deletion or padding (checked against the live table). C(46,16,4) = 138 does feed into several of the 42 product entries.
