# Do early trial divisors predict failures at neighboring grid positions?

Neither neighborhood rule identified a repeatable concentration of
later failures. Positions with an earlier failure on the same prime
pair gave **11,380 failures against 11,477.38 expected** in the test
interval, then **9,245 against 9,228.73** in replication. Edges touching
the highest-count primes had slightly fewer failures in both intervals.
All four differences were within one reference standard deviation.

[Replay](grid_eisenstein_transfer.py) · [Trial records](grid_eisenstein_150m.bin) · [Source calculation](grid_eisenstein_150m.py) · [Grid construction](grid_eisenstein_wheel.md)

## Plan fixed before examining the records

The original 75-million grid has 3,259 split primes. Each unordered
pair \(r<s\) defines an edge with four distinct coordinates satisfying
\(a^2+3b^2=4rs\). Each coordinate denotes one candidate integer.
A failure here means finding a trial prime divisor of that integer.

For each coordinate keep the smallest recorded divisor q. Train on
\(75\,000\,000<q\le100\,000\,000\), test on the next 25 million and
replicate on the following 25 million. Remove a failed coordinate from
the population at risk in every subsequent interval. Freeze the
following groups and scores at 100 million, including for replication.

* **Sibling.** A coordinate is exposed when another coordinate on its
  edge failed in training. The comparison group has no training failure
  on that edge.
* **Shared endpoint.** Use only edges with no training failures. For
  each split prime r count all failed training coordinates incident to
  r. Call this count \(d_r\). Select the 326 highest counts, breaking
  ties by smaller prime. A coordinate is exposed if at least one of
  its endpoints is selected. The comparison group has neither endpoint
  selected. An edge touching two selected primes enters only once.
* **Continuous score.** On those same training-clean edges use
  \(d_r+d_s\) to check for a trend across the full range of counts.

The endpoint counts ranged from 152 to 253 and the 326th was 222.
Within each later interval a coordinate can fail at most once. A
sibling that first fails during the test interval changes the risk
population for replication while leaving the training groups fixed.

## Record checks

The input contains sorted little-endian unsigned 32-bit triples
\((a,b,q)\) with q in increasing order allowing ties. Its SHA-256 is
`10959fe52dd8736ac87b2df1ff4516dfa2495c74b6e47c6d311da390205403c5`.
The replay verified the 15,436 distinct coordinates through 76 million
against the earlier coordinate hash. It joined each norm
\((a^2+3b^2)/4\) to the triangular table of all 5,308,911 products
rs and checked that every coordinate mapped to one edge and each edge
had at most four failures in total. Divisibility evidence comes from
the supplied trial records.

| Divisor interval, millions | At risk at start | Records | First failures |
|---|---:|---:|---:|
| (75, 100] | 21,235,644 | 333,662 | 331,076 |
| (100, 125] | 20,904,568 | 254,777 | 249,208 |
| (125, 150] | 20,655,360 | 207,030 | 200,357 |

Of 795,469 records, 14,828 repeated a previously counted coordinate.
The 780,641 distinct exclusions leave 20,455,003 positions unresolved.

## Direct comparisons

| Exposure | Interval | Exposed failures / at risk | Rate | Control failures / at risk | Rate |
|---|---|---:|---:|---:|---:|
| Sibling | Test | 11,380 / 962,772 | 1.1820% | 237,828 / 19,941,796 | 1.1926% |
| Sibling | Replication | 9,245 / 951,392 | 0.9717% | 191,112 / 19,703,968 | 0.9699% |
| Shared endpoint | Test | 44,702 / 3,762,704 | 1.1880% | 193,126 / 16,179,092 | 1.1937% |
| Shared endpoint | Replication | 35,916 / 3,718,002 | 0.9660% | 155,196 / 15,985,966 | 0.9708% |

## Conditional comparison by prime size

Assign each split prime at zero-based rank i in ascending order to bin
\(\lfloor8i/3259\rfloor\). There are 36 unordered pairs of bins.
For each comparison, take the positions at risk in each bin pair
and draw the observed number of failures uniformly without replacement.
For a binary exposure the statistic counts exposed failures. For the
continuous score it sums the scores on failed coordinates.

If a stratum has n positions, f failures, and scores with mean
\(\mu\) and population variance \(v\), the reference sum has mean
\(f\mu\) and variance \(f(n-f)v/(n-1)\). A singleton has zero
variance. Sum the means and variances over strata, assuming independent
draws for the reference. For the continuous comparison divide the sum
and its reference standard deviation by the total number of failures.

| Exposure | Interval | Observed failures | Conditional mean | Reference SD | Difference in SD |
|---|---|---:|---:|---:|---:|
| Sibling | Test | 11,380 | 11,477.38 | 104.01 | −0.94 |
| Sibling | Replication | 9,245 | 9,228.73 | 93.37 | +0.17 |
| Shared endpoint | Test | 44,702 | 44,868.38 | 189.61 | −0.88 |
| Shared endpoint | Replication | 35,916 | 36,067.79 | 170.19 | −0.89 |

| Continuous score on failed coordinates | Observed mean | Conditional mean | Reference SD | Difference in SD |
|---|---:|---:|---:|---:|
| Test | 406.23093 | 406.22716 | 0.04076 | +0.09 |
| Replication | 406.21643 | 406.23116 | 0.04552 | −0.32 |

The conditional means use later failure totals within each size
stratum. The reference measures variation from random allocation.
The actual divisibility pattern is deterministic, a single q can hit
several coordinates, and all candidates share one multiplier.
Survival through these intervals still leaves primality unknown.

The replay used 0.59 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_eisenstein_transfer.py
~~~
