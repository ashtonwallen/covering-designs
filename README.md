<!-- public -->
# covering-designs

Eight covering designs that improve on bounds listed in the Covering Repository on November 7, 2026. C(v,k,t) is the fewest k-point blocks needed to cover every t-point subset of v points.

| Entry | November 7 bound | Blocks used | Method |
|---|---:|---:|---|
| C(46,16,4) | 140 | **138** | search |
| C(78,21,3) | 83 | **81** | search |
| C(82,19,3) | 135 | **134** | search |
| C(98,22,3) | 148 | **147** | search |
| C(90,15,5) | 45,574 | **45,108** | product |
| C(91,15,5) | 48,421 | **48,192** | product |
| C(94,15,5) | 57,586 | **57,239** | product |
| C(86,23,7) | 144,905 | **139,766** | product |

Six of the eight still improved on the live table as of November 29, 2026. Another contributor matched C(78,21,3) at 81, and C(98,22,3) dropped to 145.

## Methods

The weighted local search in [`search/cover_wls2.c`](search/cover_wls2.c) starts from an existing cover and removes a block. It uses clause weights to score swaps of points that might cover the missing subsets.

The product construction splits the points into two groups and pairs their covers. It chooses how to divide the block size separately for each overlap size. The old La Jolla repository ran this construction automatically. Rerunning it on entries that improved after March 2026 turned up smaller covers.

See the [results](docs/results.md) and [run log](docs/log.md) for details.

## Verify a cover

[`checker/check_covering.py`](checker/check_covering.py) uses NumPy to enumerate the t-subsets and also runs random spot checks. [`checker/check_covering_fast.c`](checker/check_covering_fast.c) checks the cover in C. The two checkers were written independently of the search and both reject test covers with a block removed. C(86,23,7) has 5.37 billion 7-subsets and was checked with the C program only.

## Certificates

Small certificates are in [`certs/`](certs/). For large certificates, raw runs, and downloaded tables, [`DATA.md`](DATA.md) and [`data-manifest.csv`](data-manifest.csv) list file sizes and SHA-256 hashes. The recipes in `certs/derived/` show how to rebuild the product covers.

AI tools helped with the work. The results were checked by machine.

## License

Code is MIT. Certificates and text are CC BY 4.0.
