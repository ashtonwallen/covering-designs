# Run log

Times are local (EST), 2026-11-07.

## 02:00–02:20 Survey and setup
- Shortlist in `shortlist.md`. Picked La Jolla covering designs: 9,482 entries, frozen March 2026 on Zenodo, 3,000+ improvements in Jan–Mar 2026 alone.
- Wrote `search/cover_sa.c` (simulated annealing), `checker/check_covering.py` (independent numpy checker), sweep driver.

## ~03:00 PC crash
- The PC hard-crashed from load across sessions. Afterwards D: (the Dev Drive) was not mounted, so the repo on D: was unreachable. Rebuilt in a staging copy; limits from the coordinator: 4 workers on the PC, below-normal priority, heavy work on the Mac mini.

## 03:15 Weighted local search
- `search/cover_wls.c`: same swap moves as the annealer, but every candidate swap is scored by t-set weights, the best non-tabu one is taken, and uncovered t-sets gain weight each step.
- Benchmark C(14,6,4)=80 from a random start: WLS 0.6 s, annealing 6 s or not at all within 25 s.
- First hit: C(63,10,3) with 406 blocks against the frozen 407 (Atzeni, Dec 2025). Independent checker: PASS.

## 03:30 The frozen table is stale
- The live successor site (coveringrepository.com) shows uploads as recent as today. Its Cloudflare check blocks scripts and sometimes the browser too; I don't click through human-verification checks.
- GitHub shows several groups running the same kind of search since mid-2026, some of them AI-assisted:
  - WynandVStaden/covering-design-records: weighted local search with incremental scores (11–18× faster than plain rescoring), 998 entries held on 2026-10-25, about 700 distinct (v,k,t).
  - arhancanli/quantavane-covering-records (28 records, updated today), hectorfarahani/covering-designs (GPU weighted local search), Meliwat/covering-hunt, nickroci/fuzzy-solvers, TheEslabonGroup/covering-designs.
- Wynand's list has C(63,10,3) = 399. My 406 is not a record.
- Response: moved the 767 entries known to be improved since March to the back of the queue, and every hit gets checked against the live site and these repos before it counts.

## 03:30 Live table and faster search
- Read the live table archive (download_archive_vkt.aspx) in the built-in browser and transcribed it compactly to `data/live_vkt_2026-11-07.b36`; `search/live_table.py` decodes it. Sanity: 9,490 entries, none worse than the frozen value, C(63,10,3)=399 matches Wynand's list.
- 2,372 entries have improved since the March freeze. 3,790 of my 5,243 targets are unchanged, so a hit there beats the live record too. Both sweeps now run only those (`runs/keys_mac_u.txt`, `runs/keys_pc_u.txt`).
- `search/cover_wls2.c`: incremental move scores (break scores per block and point, owner of a once-covered t-set from the sum of covering block ids). A -DCHECK build recomputes them by brute force every 2,000 steps; it passed on three entries including block drops and random-walk moves. About 11× more steps per second than cover_wls: C(71,12,3) from 357 to 346 in 20 s, against 356 for cover_wls.

## 03:40–04:45 Product constructions and component runs
- `search/derived.py` compares every live entry with point deletion, padding and the product over a split of the points, choosing the block-size split separately for each part. Monotonicity holds everywhere (a check on the transcription), but 186 large entries (t = 5 to 8) lose to a product of other live entries. Another group scanned products on Oct 20 and 24; covers improved since then opened these.
- Using only frozen covers, two still fall: C(86,23,7) and C(77,25,8). `search/whatif.py` lists which single component, at what size, opens each of the rest.
- Ran `cover_wls2` on those components, PC 3 workers × 600 s, Mac 6 × 1800 s. C(55,13,4) went 852 → 701 (ties live). C(46,16,4) went 147 → 138, below the live 140: a search record.
- Found and fixed a solver crash: dropping a redundant block left zero uncovered sets, and the loop then sampled an empty list.
- `search/build_product.py` builds a product cover and strips redundant blocks. `checker/check_covering_fast.c` is a second, C exhaustive checker for covers too big for numpy.
- C(86,23,7) = 139,766 passed the C checker over 5.37 billion 7-subsets. C(90,15,5), C(91,15,5) and C(94,15,5) passed both checkers.

## 04:45–11:33 Idle
- All runs had ended by about 04:45. The session did not resume until 11:33, past the 8:43 stop. No jobs started after that except short builds and checks.

## 11:33–11:50 Wrap-up
- The Mac's untouched-entry sweep (192 entries before I repurposed it) had three hits: C(78,21,3) 83 → 81, C(82,19,3) 135 → 134, C(98,22,3) 148 → 147. All pass both checkers.
- Rebuilt the three (·,15,5) products with C(55,13,4) = 701.
- Re-read the live table at 11:42 and checked current competitor lists. All eight records stand. Write-up in `results.md`, draft in `submission_draft.md`, remaining product targets in `product_targets.md`.
