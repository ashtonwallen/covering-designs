<!-- public -->
# covering-designs

Eight new upper bounds for covering designs. A covering design C(v,k,t) is the smallest set of k-point blocks, chosen from v points, that together contain every t-point subset. Compared against the Covering Repository on 7 November 2026.

| Entry | Previous record | New | Method |
|---|---:|---:|---|
| C(46,16,4) | 140 | **138** | search |
| C(78,21,3) | 83 | **81** | search |
| C(82,19,3) | 135 | **134** | search |
| C(98,22,3) | 148 | **147** | search |
| C(90,15,5) | 45,574 | **45,108** | product |
| C(91,15,5) | 48,421 | **48,192** | product |
| C(94,15,5) | 57,586 | **57,239** | product |
| C(86,23,7) | 144,905 | **139,766** | product |

As of 29 November 2026, six of these still beat the record in the live table. Someone else has since tied C(78,21,3) at 81, and C(98,22,3) has been beaten with 145. Several groups run the same kind of search, so the table changes quickly.

## Methods

The search results come from a weighted local search (`search/cover_wls2.c`). It starts from the current record, removes a block, and then tries to cover what's missing by swapping points, scoring each swap with clause weights.

The product results split the points into two groups and pair up coverings of each group, choosing how to split the block sizes separately for each overlap size. The old La Jolla repository ran this construction automatically. The new site doesn't, so entries that improved after March 2026 left gaps that this construction can fill.

The full write-up is in `docs/results.md`, and the run log is in `docs/log.md`.

## Checking

There are two checkers, and neither shares code with the search. `checker/check_covering.py` uses numpy to go through every t-subset, plus random spot checks. `checker/check_covering_fast.c` does the same thing in C and was written separately. C(86,23,7) has 5.37 billion 7-subsets, so only the C checker was used for it. Both checkers reject a cover with one block removed.

## Certificates

Small certificates are in `certs/`. The large ones, the raw search runs and the downloaded record tables aren't in the repo. `DATA.md` and `data-manifest.csv` list each of them with its size and SHA-256 hash, and `certs/derived/*.recipe.txt` rebuilds the product covers.

Worked on with AI tools. The results are checked by machine, not by hand.

## License

Code is MIT. Certificates and text are CC BY 4.0.
