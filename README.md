<!-- public -->
# covering-designs

Eight new upper bounds for covering designs C(v,k,t), the smallest set of k-point blocks from v points that contains every t-point subset. Compared against the Covering Repository on 2026-11-07.

| Entry | Previous record | New | How |
|---|---:|---:|---|
| C(46,16,4) | 140 | **138** | search |
| C(78,21,3) | 83 | **81** | search |
| C(82,19,3) | 135 | **134** | search |
| C(98,22,3) | 148 | **147** | search |
| C(90,15,5) | 45,574 | **45,108** | product |
| C(91,15,5) | 48,421 | **48,192** | product |
| C(94,15,5) | 57,586 | **57,239** | product |
| C(86,23,7) | 144,905 | **139,766** | product |

Status on 2026-11-29, against the live table: six still beat the listed record. C(78,21,3) is now tied at 81 by someone else, and C(98,22,3) has been beaten (145). Several groups run the same kind of search, so the table moves fast.

## How

- **Search.** Weighted local search (`search/cover_wls2.c`). Start from the record cover, delete a block, repair the gap with point swaps scored by clause weights.
- **Product.** Split the points into two parts and pair coverings of each part, choosing the block-size split separately for each overlap size. The old La Jolla repository ran this construction automatically; the new site doesn't, so entries improved since March 2026 opened new gaps.

Full write-up: `docs/results.md`. Run log: `docs/log.md`.

## Checking

Two checkers, neither sharing code with the search:

- `checker/check_covering.py` (numpy): exhaustive bitmap over every t-subset, plus random spot checks.
- `checker/check_covering_fast.c` (C): same idea, written separately. Used alone for C(86,23,7), which has 5.37 billion 7-subsets.

Both reject a cover with one block removed.

## Certificates

Small certificates are in `certs/`. Large ones, plus the raw search runs and the downloaded record tables, are left out. Each is listed with size and SHA-256 in `DATA.md` and `data-manifest.csv`, and `certs/derived/*.recipe.txt` rebuilds the product covers.

Worked on with AI tools. Results are checked by machine, not by hand.

## License

Code: MIT. Certificates and text: CC BY 4.0.
