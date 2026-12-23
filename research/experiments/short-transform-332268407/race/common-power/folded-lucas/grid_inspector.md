# December 20 estimate and the inspector's trial range

The current direct Mersenne search projects to **165,480 T4 GPU-years
for a 50% chance of discovery**. That is about 0.75 GPU-year above
the [December 19 schedule](grid_census.md), before final proof and
independent confirmation. The difference is much smaller than the
uncertainty in the timing and probability assumptions.

[Refresh receipts](grid_inspector_effort.json) ·
[Schedule replay](grid_inspector_effort.py) ·
[Previous queries and hashes](grid_census_20261219/manifest.json) ·
[T4 benchmark](../../broad-screen/cuda/summary.json)

## Projected time

The refreshed sample includes 2,329,787 candidates, including 727,173
within the measured transform's exponent limit of 369,177,120.
Use the [existing per-exponent probabilities](grid_census.md#costs-and-assumptions),
independent outcomes, the remaining steps for each exponent, and
descending ratio of negative log failure probability to remaining
steps. One checked T4 run at exponent 337,223,773 took 27.401922131
seconds for 4,096 steps. For comparability with the previous schedule
use a 365-day GPU-year.

| Quantity | Refreshed estimate |
|---|---:|
| Full candidates through the modeled 50% crossing | 2,032,622 |
| Remaining steps to test that selection | 780,064,805,638,073 |
| Fractional and whole final test, in T4-years | 165,479.797 to 165,479.865 |
| Whole tests affordable in a year at that speed | 14 |
| Modeled discovery probability in those 14 tests | 0.0006233% |
| Seconds allowed per test for the full selection in a year | 15.515 |
| Modeled chance at 110,000 times that throughput for a year | 39.33% |

The fractional bound concerns rounding the last test only. The
constant 6.6899223953 ms step time is optimistic for larger transforms.
The largest selected exponent is 464,061,209. All entries within
the measured plan together have a modeled chance of 23.67%. Using
the alternative Mertens density from the previous comparison gives
1,940,108 tests and 156,987 T4-years. Both estimates credit the
public screening work for free. The old 110,663 T4-year scenario
gave every test the odds and cost of one especially favorable entry.

The [paired-grid traffic estimate](grid_parallel_pelldiskmiddenserectsignsampleaudit.md)
prices a write per squaring in a different algorithm. Its 4,067
GPU-years omits reads and arithmetic. A full test on that family
still lacks a GPU timing.

## Reconstructing the change

I repeated the 33 PrimeNet effort queries from the earlier export
between 06:52:40 and 06:53:06 UTC on December 20, 2026. The refresh
stores each date, size and digest, with row differences for the five
changed pages. The replay reconstructs each new response from its
archived predecessor and checks its hash. The two pages overlapping
at 339,586,771 still agree at their shared endpoint. The unassigned
search pool can change as work is claimed and returned.
[PrimeNet effort report](https://www.mersenne.org/report_factoring_effort/)

After deduplication, 62 prior rows left and 43 entered the sample.
One addition at exponent 999,990,259 is below the efficiency cutoff.
The remaining schedule changes through the old cutoff reduce the
step sum by 7,355,282,764. Twenty-five additional depth-76 tests from
just above 435,031,171 through 435,032,473 add 10,875,797,933 steps.
This reproduces the refreshed step total directly from the previous
780,061,285,122,904. Recomputing only the changed log failure rates
gives a final test fraction of 0.261405905, consistent with the full
ranking. The sorted unsigned little-endian 32-bit exponent digest is

~~~text
0f68d893a65f7b933541a3813b79eddeae8cccf50ed7b0d2b8dac13496b104cc
~~~

## Can completed tests shorten the schedule?

At 08:38 UTC on December 20, I compared the full GIMPS LL, PRP and
PRP-CF exports with the archived [December 19 results](grid_census.md#completed-results-and-reuse).
The exports covered **3,541 distinct exponents**, up from 3,536.
Their intersection with the 2,329,787 unassigned entries was empty.
The comparison saved zero tests. Both the LL and PRP-CF exports
matched their previous digests. The PRP export contained 2,282
verified rows, including 2,099 distinct exponent and result-type
pairs accepted by the existing base-3 parser.
[Archive differences and proof fields](grid_inspector_results.json) ·
[Offline reconstruction](grid_inspector_results.py) ·
[GIMPS results](https://www.mersenne.org/report_prp/?exp_lo=332192807&exp_hi=1999999973&txt=2)

| Exponent | Normalized base-3 word | Status at retrieval |
|---:|---|---|
| 332,237,557 | 0CCFB1F351C95FF8 | New, verified |
| 332,417,549 | D0125DED923393__ | New, provisional |
| 333,069,361 | 97071360378798__ | New, provisional, PRP only |
| 335,023,397 | 4C5ADF78202D27__ | New, provisional |
| 661,257,787 | CB14CE84AB273C__ | New, provisional |
| 787,232,917 | 06BE5CE0DDEE79E6 | Already present, verification seen December 19 |

The two verified results have matching proof and certificate hashes.
Subtracting nine times the normalized word from the type-3 word
modulo \(2^{64}\) gives 6 and 3 respectively. The provisional
words have a hidden last byte. All six visible prefixes exclude
the required value 1 for a prime if the computation is correct.
The four provisional entries still need verification.
[PrimeNet proofs](https://www.mersenne.org/report_proof/)

## What the inspector misses

For the selected prime exponent 334,424,399 and every prime exponent
within 8,192 of it, the [local replay](grid_inspector.py) checked
the full 44-bit interval. I also verified all 762 reported prime
divisors by modular powering and FLINT primality. Every exponent is
accounted for by either at least one divisor or the unassigned,
untested export. The [snapshot](grid_inspector.csv) records the
witnesses or trial depth for each exponent.
[Factors](https://www.mersenne.org/report_factors/?exp_lo=334416207&exp_hi=334432591&txt=1&dispdate=1) · [Effort](https://www.mersenne.org/report_factoring_effort/?exp_lo=334416207&exp_hi=334432591&bits_lo=1&bits_hi=95&txt=1&download=1&assigned=-1&ll=-1&prp=-1&pm1=0)

| Screen | Eliminated | Remaining |
|---|---:|---:|
| Prime exponents in this interval | 0 | 859 |
| Inspector through k = 25,000 | 291 | 568 |
| Full 44-bit interval | 292 | 567 |
| All reported factors | 538 | 321 |

A prime divisor of \(2^p-1\) has the form \(q=2pk+1\) and is
one or seven modulo eight. The replay checks every compatible k
through \(\lfloor(2^{44}-1)/(2p)\rfloor\). The 44-bit matches agree
exactly with the corresponding subset of the archive. The selected
exponent supplied the only new exclusion between the inspector's
limit and the full 44-bit check. Its divisor 17,055,644,349,001
occurs at k = 25,500. Its [100,671,763-digit cofactor](grid_inspector_proof.md)
has no archived proof or whole-number residue in the checked reports.

Of the 568 inspector survivors, **247 were already proven composite**
by larger factors. The same three residue filters as the selected
exponent reduce the sample to 47 prime exponents. Twenty failed the
initial screen and another 13 already have larger factors.
Of the remaining 321 in the full sample, 317 had public trial depth
76 and four had depth 77. Both the local and broad effort exports
agree. The combined modeled chance across those 321 is 0.01247%.
The current global estimate already includes this public screening.
