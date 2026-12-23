# A held-out check of the gap-12 overlaps

Across two fresh sets of grid points, **1,428 prime pairs** appeared where
the local prime rates alone suggested 897. Accounting for four small
divisors raised the expected count to 1,437. The overlap offers no
demonstrated advantage beyond the shared divisibility checks.

[Replay](grid_gap_sanity.py) · [Original study](grid_proth_windows.md) · [Grid](<../../../../../../Explore Prime Grid.html>)

## What was tested

The original study picked exponent gap 12 from 15 gaps using
\(k\equiv5\pmod 6\) and checked it on \(k\equiv2\pmod 6\).
For the new check, fix gap 12 throughout and pair
\(32768k+s3^a\) with \(32768k+s3^{a+12}\)
for \(s=\pm1\) and \(a=1,2,3,4\). The eight pairs use 16 distinct
offsets modulo 32,768. The two fresh sets use every sixth \(k\)
from 1,315 through 15,067 and from 1,318 through 15,064, respectively.

The replay runs the installed viewer's coordinate and sieve functions.
Each step up and left on the upper half adds 32,768 where it stays in
bounds. Sampling by integer handles row wraps. Both reflected positions
mapped to the same integer in every case. FLINT independently agreed
with the viewer on all 73,360 unique integers, including 11,471 primes.

| Filter on both numbers | k mod 6 | Eligible pairs | Both prime | Expected | Observed / expected | Central 95% reference |
|---|---:|---:|---:|---:|---:|---:|
| None | 1 | 18,344 | 701 | 454.415 | 1.543 | 419–490 |
| None | 4 | 18,336 | 727 | 442.382 | 1.643 | 408–477 |
| None | Both | 36,680 | 1,428 | 896.797 | 1.592 | 848–946 |
| Avoid 5, 7, 13, 73 | 1 | 11,448 | 701 | 728.372 | 0.962 | 689–768 |
| Avoid 5, 7, 13, 73 | 4 | 11,447 | 727 | 708.616 | 1.026 | 670–748 |
| Avoid 5, 7, 13, 73 | Both | 22,895 | 1,428 | 1,436.988 | 0.994 | 1,382–1,493 |
| Avoid primes 5 through 251 | 1 | 2,624 | 701 | 699.837 | 1.002 | 675–724 |
| Avoid primes 5 through 251 | 4 | 2,597 | 727 | 717.059 | 1.014 | 693–742 |
| Avoid primes 5 through 251 | Both | 5,221 | 1,428 | 1,416.896 | 1.008 | 1,382–1,452 |

The difference \(s3^a(3^{12}-1)\) contains
\(3^{12}-1=16\cdot5\cdot7\cdot13\cdot73\). Both numbers always
have the same residue for each of these four odd primes. One check
per divisor therefore rules out both positions together. All endpoints
are coprime to six and exceed 251.

## Interpretation

Each residue class and signed pair uses 12 contiguous blocks, cut at
\(\lfloor iN/12\rfloor\) before filtering. Within each block of \(n\)
eligible pairs with \(a,b\) prime flags on the two sides, independent
random rematching has hypergeometric overlap with mean \(ab/n\).
Convolving the block distributions gives the central reference ranges
above. Under that specific model the pooled upper-tail probabilities
are 0.631 with four divisors and 0.274 with all primes through 251.
The intervals describe random rematching conditional on these counts.
Arithmetic correlations can still exist within each block.

The held-out classes have \(32768k+1\equiv0\pmod3\). This first comparison checks
the neighboring pairs only.

## Does the same gap predict a prime at the center?

I repeated the comparison with the center itself as the first endpoint.
For \(s=13,14\), use \(n=2^s k+1\) and \(n+531440=2^s k+3^{12}\).
Take every odd \(0<k<2^s\) with \(n\equiv5\pmod{12}\).
All 8,192 endpoints are distinct. Their residues modulo 32,768 avoid
every offset in the original scan. The viewer and FLINT agreed on all
endpoints, and the base-three Proth test verified all 4,096 centers.

| Filter on both endpoints | Pairs | Prime centers | Prime neighbors | Both prime | Conditional expectation | Central 95% reference |
|---|---:|---:|---:|---:|---:|---:|
| None | 4,096 | 676 | 695 | 182 | 115.05 | 98–133 |
| Avoid 5, 7, 13, 73 | 2,557 | 676 | 695 | 182 | 184.24 | 165–204 |
| Avoid primes 5 through 251 | 580 | 327 | 326 | 182 | 184.29 | 173–195 |

Picking centers with a prime neighbor gave **182/695 = 26.19%** prime
centers. The four shared divisibility checks alone gave **676/2,557 =
26.44%**, up from 16.50% across all centers. Testing whether the neighbor
was prime added no measurable advantage. The conditional comparison used
12 blocks per exponent and gave an upper-tail probability of 0.608 after
the four checks. These rates describe this small Proth sample only.
The [prize grid](grid_gaussian_scalar.md) already excludes all four
divisors by construction.

Run from this directory with the existing Node, RTK and uv installation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gap_sanity.py
~~~
