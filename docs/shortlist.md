# Shortlist: where a computer search could beat a record tonight

Surveyed 2026-11-07, about 02:00. Compute: Ryzen 7 5800X (16 threads, 64 GB), RTX 4080 (mostly in use by another session), Mac mini M4 (10 cores, 24 GB). One night.

Odds are my rough estimate of beating at least one published record before morning.

| # | Problem | Current state (checked tonight) | Odds | Why |
|---|---------|----------------------------------|------|-----|
| 1 | Covering designs C(v,k,t), v<100, k≤25, t≤8 | La Jolla Covering Repository froze its database in March 2026 and put everything on Zenodo (record 19735294, v1.2, 2026-04-24). Successor site coveringrepository.com takes new improvements. | High (60–80%) | 9,482 entries. Over 3,000 improvements were logged in Jan–Mar 2026 alone, most by plain local search, so the table is far from converged. Any smaller covering is checkable in seconds. Each win is one table entry, so it's a small record, but a real one. |
| 2 | Linear codes over GF(q), q=3..9 (codetables.de lower bounds on d) | Grassl's tables still the standard. Papers keep adding QC/QT codes that beat entries. | Moderate (20–35%) | Quasi-twisted search finds records regularly. Needs a fast exact minimum-distance routine (Brouwer–Zimmermann), which is a few hours of careful work before any search starts. |
| 3 | AlphaEvolve problem set (autocorrelation constants, Erdős minimum overlap, etc.) | Repo marks 19 problems as AlphaEvolve records; several since beaten by TTT-Discover (Jan 2026) and SimpleTES (minimum overlap 0.380868). | Low–moderate (10–20%) | Exact checking is easy (rational step functions), but several well-funded groups are now competing for the last decimal. |
| 4 | No-three-in-line, 2n points on n×n | Prellberg (arXiv 2602.07751, Feb 2026) settled all n ≤ 60 by constraint programming; Epoch AI lists 2n as tight for n ≤ 70. | Low (~5%) | Next open case is around n=71. Needs heavy CP/SAT time with symmetry choices that others have already explored. |
| 5 | Small Ramsey lower bounds R(s,t) | Nagda–Raghavan–Thakurta (arXiv 2603.09172, Mar 2026) used AlphaEvolve to raise 5–9 bounds, e.g. R(3,13) ≥ 61. | Low (<5%) | Freshly worked over with far more compute than I have. |
| 6 | Kissing numbers | 2026 saw new bounds in dims 19 (Ho, 11948) and 25–31 (Takhanov–Yun); PackingStar 1146 in dim 13. | Very low | Active and deep; constructions are structural, not search-friendly. |
| 7 | Cap sets in AG(n,3) | Dim 8: 512 (FunSearch 2023, matched by X-evolve 2025). Asymptotic constant 2.2203 (X-evolve). | Very low | Small dims near exhaustive; large dims need new product ideas. |
| — | Covering arrays (Colbourn tables) | Table now behind an ASU login. | Skipped | Can't check current records, so can't claim novelty. |
| — | OEIS unknown terms | Plenty available. | — | New terms are new facts, but not "beating a record"; kept as fallback. |

## Plan

1. **Covering designs first.** Highest odds, fastest checker. Method: simulated annealing in C on the uncovered-t-set count (Nurmela–Östergård moves), started from the best known covering minus one block. Sweep many entries with short runs, then put long runs on the ones that come close.
   - Pick entries where the incumbent came from a recursive construction and has not been locally optimized since, and where C(v,t) fits in memory.
2. **Linear codes second**, if (1) is running unattended and time allows.
3. Everything else stays on the list as "what more compute would buy".

## Sources

- La Jolla Covering Repository data: https://zenodo.org/records/19735294 (v1.2), README notes the March 2026 freeze.
- Successor: https://coveringrepository.com (Cloudflare blocks scripted access; read in a browser).
- AlphaEvolve problems: https://github.com/google-deepmind/alphaevolve_repository_of_problems (status.json).
- Georgiev, Gómez-Serrano, Tao, Wagner, arXiv 2511.02864.
- TTT-Discover, arXiv 2601.16175; minimum overlap summary on Wikipedia.
- Prellberg, arXiv 2602.07751; https://epoch.ai/frontiermath/open-problems/no-three-in-line
- Nagda, Raghavan, Thakurta, arXiv 2603.09172.
- Ho, arXiv 2603.10425; Takhanov–Yun, arXiv 2609.21591; Ma et al., arXiv 2511.13391.
- X-evolve, arXiv 2508.07932; Tyrrell, arXiv 2209.10045.
- HorizonMath benchmark, arXiv 2603.15617.
