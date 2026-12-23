# Can any combination of line and square counts put a discovery first?

**The combined rule picked 17 prize-sized numbers. Eight are
composite and nine await primality tests.** In the archived
early screen, 15 passed against 16.08 expected at random.
The standout historical group of 377 came from cutoffs chosen
after seeing the discoveries. Under random placement, 18.9%
of replays would contain a group that small or smaller.
[All 17 and their PrimeNet reports](#the-17-picks-at-prize-size)
· [Historical ranking limits](#best-possible-historical-ranking-from-these-counts)

## Protocol before counting · December 23, 2026

The [line](prime_thirteen_first.md) and [pixel](prime_thirteen_pixel_forecast.md)
rankings have been tried individually. A new linear combination
or nonlinear interaction might reorder the front of the queue.
Test a whole class at once on the existing complete historical
replay. A barrier beyond 14 picks for every strictly increasing
combination would rule out a short list of this form in the replay.
This is retrospective. The reports and individual scores have
been examined before.

Take the 4,103,240 prime exponents p from 500,000 to below
84 million that passed through k = 32, excluding the original
picture's center. Use all 20 reported Mersenne primes in this
range. Score only the neighborhood of p. Define C as the
prime count on the 12 other sites of the original column, S on
the other 22 marked sites in the square, D on the 12 sites at
double spacing and E on the 134 originally blank sites.
Use these four nested comparisons.

* C alone.
* C and S. These permit any increasing mix of the column
  and the original 34-site overlap C+S.
* C, S and D.
* C, S, D and E. The overall density C+S+E is then available.

For each discovery count competitors with every selected count
at least as high and some higher. Also count those strictly
higher in every coordinate and those matching all counts.
Report the minimum forced rank over discoveries for strictly
increasing scores, allowing favorable ties. For arbitrary
nondecreasing scores with uniform ties, bound the chance of
a discovery in one or fourteen picks. Use a global ordering,
without features outside the chosen counts. Do not infer a
prime probability at a new size from this bound.

Separately show the coordinates of the known discovery at
136,279,841 and the three highest prize-size overlap matches.
Within the previously verified prize stream that passed
through k = 32 and failed by k = 128, count how many proven
composites match or beat the four counts at the known discovery.
Give an explicit example if possible. These are different-size
comparisons. Do not include any of the four examples as labels
in the historical replay.

Check stream digests and verify the counts independently with a
second calculation. Verify displayed witnesses by two methods.
Check the ranking bound on exhaustively enumerable small cases.
Use a single low-priority CPU thread and existing data only.
No new full tests, reserved data or device time.

## Follow-up after the rank counts

The initial simultaneous bounds sum separate chances. They
ignore the cost of placing several discoveries in the same
top group. Use the sorted sizes of each discovery's set of
competitors at least as good in all counts, including itself.
For a group with h discoveries, its size must reach at least
the h-th such size if it includes every competitor scoring
at least as highly as its lowest member. For one and fourteen
picks, compare this bound to the actual success probability
of simple joint thresholds at each of the 20 discoveries.
Claim an optimum only on exact equality. Compare rational
hypergeometric probabilities with sequential calculations
and test the sharper bound in the same finite controls.
This is an optimistic bound after seeing all outcomes.

## Transfer protocol after the 377-row result

The most favorable four-count threshold was C ≥ 5, S ≥ 9,
D ≥ 6, E ≥ 11. It included one of the 20 discoveries in 377
rows. Measure how surprising a group this small is when the
cutoffs can be chosen at any one of the 20 reports. Under
independent uniform report locations in the same historical
million and residue modulo four, calculate the exact chance
of at least one report whose four-count upper set contains
at most 377 candidates. This tests the smallest single-report
group, conditional on this choice of features.

Transfer these four lower cutoffs together without retuning.
On the existing 5,107,068 prize-size candidates passing through
k = 32, count how many meet the thresholds and how many of
these pass through k = 128. Compare to drawing the same
number uniformly in each million and residue modulo four
and to drawing among passes through k = 64 in those groups.
For the primary uniform comparison compute the upper tail
of the pass count by convolving the within-group sampling
laws without replacement. Verify the counts a second way.
Require a historical tail below .025, a prize tail below
.025, a prize pass ratio of at least 1.05 over uniform and
more passes than direct screening to justify pursuing a
fresh test. This reuses previously analyzed outcomes and
tests early survival only. No further screening.

## Public status protocol after the transfer counts

The locked thresholds selected 17 exponents, 15 of which
passed the existing check. For those 15 look up the public
PrimeNet status pages, recording known divisors or current
trial-factoring depths. Verify a reported divisor with two
arithmetic implementations. Also verify both first hits in
the archived screen. This is a status check on previously
generated nominations. Use no new screening or large tests.
For any untested entries give the size and the generic
trial-factoring-only estimate from the earlier model. Assume
independence only for the illustrative combined probability.
Grant the pattern no boost. Confirm every nomination's four
counts independently, and keep the cutoffs fixed.

## The 17 picks at prize size

The four cutoffs selected **17 out of 5,107,068**. The grid
measures primes around p. Each status below concerns
**2ᵖ − 1**. Two numbers failed the archived check through
k = 128. PrimeNet supplied factors for six more. For each of
these eight entries, Python and FLINT verified 2ᵖ mod q = 1
and 1 < q < 2ᵖ − 1. Replacing q by q+2 broke each equality.

The nine open reports list trial factoring through 76 or 77
bits as of December 23, 2026. TF b indicates a check below
2ᵇ. The last column is the denominator of an approximate
one-in-N chance under the [project model](mersenne.py)
using the exponent and TF depth alone. The model assigns
probability (b−1)/(pγ) where γ is Euler's constant.

| Exponent p and PrimeNet report | Digits | C, S, D, E | Status or verified divisor | Model N |
| ---: | ---: | --- | --- | ---: |
| [334,115,863](https://www.mersenne.org/M334115863) | 100,578,897 | 7, 9, 7, 12 | Untested, TF 77 | 2,537,591 |
| [334,175,923](https://www.mersenne.org/M334175923) | 100,596,977 | 6, 11, 7, 11 | Divisor 110,278,054,591 | — |
| [339,775,153](https://www.mersenne.org/M339775153) | 102,282,513 | 6, 11, 6, 11 | Untested, TF 77 | 2,580,573 |
| [342,930,229](https://www.mersenne.org/M342930229) | 103,232,286 | 5, 10, 6, 11 | Untested, TF 76 | 2,639,263 |
| [354,521,353](https://www.mersenne.org/M354521353) | 106,721,562 | 6, 9, 7, 12 | Divisor 4,070,639,700,683,417 | — |
| [364,810,003](https://www.mersenne.org/M364810003) | 109,818,754 | 5, 9, 7, 11 | Untested, TF 76 | 2,807,654 |
| [376,785,553](https://www.mersenne.org/M376785553) | 113,423,754 | 5, 10, 6, 12 | Divisor 1,979,631,295,463 | — |
| [385,102,303](https://www.mersenne.org/M385102303) | 115,927,345 | 5, 9, 6, 11 | Untested, TF 76 | 2,963,828 |
| [387,473,623](https://www.mersenne.org/M387473623) | 116,641,184 | 5, 10, 6, 12 | Divisor 31,772,837,087 (archive) | — |
| [405,281,713](https://www.mersenne.org/M405281713) | 122,001,953 | 7, 9, 8, 12 | Untested, TF 76 | 3,119,133 |
| [407,264,323](https://www.mersenne.org/M407264323) | 122,598,778 | 5, 9, 6, 11 | Untested, TF 76 | 3,134,391 |
| [409,925,143](https://www.mersenne.org/M409925143) | 123,399,765 | 5, 9, 6, 11 | Divisor 68,159,073,376,897 | — |
| [416,113,933](https://www.mersenne.org/M416113933) | 125,262,776 | 6, 9, 7, 11 | Divisor 1,437,257,524,583 | — |
| [420,075,499](https://www.mersenne.org/M420075499) | 126,455,326 | 5, 10, 7, 12 | Divisor 36,966,643,913 (archive) | — |
| [437,391,043](https://www.mersenne.org/M437391043) | 131,667,824 | 6, 9, 6, 11 | Untested, TF 76 | 3,366,253 |
| [446,502,313](https://www.mersenne.org/M446502313) | 134,410,590 | 6, 10, 6, 11 | Untested, TF 76 | 3,436,375 |
| [447,597,463](https://www.mersenne.org/M447597463) | 134,740,263 | 6, 9, 6, 11 | Divisor 351,811,605,919 | — |

The first two exponents are just two grid rows apart.
Their center columns share 11 of 13 positions. The second
Mersenne number has a verified divisor. Neither the 13-row
spacing nor proximity to an open entry certifies a prime.

The nine modeled probabilities sum to 0.000003081764.
Independence would give about **1 in 324,490** for at least
one. The union bound under the same assumed marginal rates
is nearly identical. These estimates are conjectural.
The smallest open exponent has the best generic odds here
because of its size and trial-factoring depth. The
[earlier full-square leader](prime_thirteen_pixel_forecast.md)
at p = 356,185,933 has counts (5, 15, 5, 8) and misses both
of the last two cutoffs.

## Did the cutoffs predict anything?

The four counts for the historical discovery at p = 24,036,583
were (5, 9, 6, 11). Taking every row that reached or exceeded
all four counts kept 377 of 4,103,240 candidates, including
just this one discovery. Allowing each of the 20 reports to
set its own cutoffs gives **18.91%** probability of finding
a group at least this small under the stated random-location
model. For each winning stratum count the fraction of locations
with more than 377 rows meeting their four thresholds.
Multiply the 20 fractions and subtract from one. Each stratum
contains one report. The result is 0.1891101526.

| Rule at prize size | Passes through k = 128 in 17 slots |
| --- | ---: |
| At least 5, 9, 6, 11 | 15 |
| Uniform after k = 32, expected | 16.081923 |
| Direct through k = 64, expected | 16.552796 |

The selected pass count was 93.27% of the uniform expectation.
Under uniform sampling at the matched quotas, the chance of
15 or more passes was 0.939291. In each group with n rows,
h passes and t choices, the weight for j passes is
binom(h,j) × binom(n−h,t−j). Multiply the generating
polynomials across groups and sum the coefficients from
15 upwards, dividing by the sum of all coefficients.
The mean of this distribution agrees with summing t·h/n.
The six additional public factors are outside this comparison.
The sample is small. This rule failed the transfer criteria.
There is no evidence here for an increase in the modeled
chance of a prime or a reduction in required GPU time.

## Best possible historical ranking from these counts

For a report with vector x let U(x) contain every candidate
with counts at least x in each chosen coordinate, including
the report itself. Let T(x) be the subset with counts equal
to x. A score strictly increasing in each input must place
all of U(x) outside T(x) ahead of that report. This lower
bound can be attained in hindsight with favorable ties.
Give one point for membership in U(x) plus a strictly
positive multiple of the sum of counts small enough to make
the entire second term less than one. Then x has exactly
|U(x)|−|T(x)| rows ahead of it.
| Counts used | Fewest forced ahead | Earliest possible rank | Same vector including report at best rank | Fewest higher in every count |
| --- | ---: | ---: | ---: | ---: |
| C | 26,883 | 26,884 | 100,834 | 26,883 |
| C, S | 6,256 | 6,257 | 3,711 | 1,480 |
| C, S, D | 2,088 | 2,089 | 506 | 222 |
| C, S, D, E | 348 | 349 | 29 | 22 |

For the full four counts, even a linear score using any
nonnegative weights with at least one positive weight must
place at least 22 rows ahead of each discovery. Every one of
those rows is higher on all four counts. Scores using exact
positions, other information or penalties for higher counts
can lie outside these bounds.

### Uniform ties and scores that can stay flat

Now allow any fixed nondecreasing score with ties broken
uniformly. Sort |U(x)| over all reports, counting repeats,
to give u₁ ≤ u₂ ≤ … . For a budget J ≤ u₁ no report can
score strictly above the J-th row. Such a report would
force all of U(x) strictly above the cutoff. If the cutoff
itself has no report, success is impossible.

Suppose h reports tie at the cutoff, a rows score higher
and N rows score at least the cutoff. Then N ≥ uₕ because
the N rows must include the entire U(x) of each tied report.
The probability of missing all reports is

    binom(N−J,h) / binom(N−a,h)
      ≥ binom(N−J,h) / binom(N,h)
      ≥ binom(uₕ−J,h) / binom(uₕ,h).

The first inequality flattens the higher scores into the
cutoff tie. The second uses the increasing chance of missing
h successes as the population grows at fixed budget.
Take the smallest right-hand side over h and subtract from
one. A binary score for reaching all the thresholds below
attains this upper bound in each comparison. The choices
use knowledge of the historical discoveries.

| Cutoffs in order | Rows | Reports | Best chance in one pick | Best chance in 14 |
| --- | ---: | ---: | ---: | ---: |
| 5 | 1,088,792 | 9 | 0.000827% | 0.011572% |
| 5, 9 | 9,967 | 1 | 0.010033% | 0.140464% |
| 5, 9, 6 | 2,594 | 1 | 0.038551% | 0.539707% |
| 5, 9, 6, 11 | 377 | 1 | 0.265252% | 3.713528% |

For example, the best four-count threshold awards an equal
score to all 377 rows over the cutoffs. That gives the one
known report a chance of selection in 14 picks. A strictly
increasing score must place 348 competitors ahead of this
report. Both statements concern this fixed replay, global
quotas and the specified tie rules.

## Comparison with a known record

The [known Mersenne prime](https://www.mersenne.org/primes/?press=M136279841)
at p = 136,279,841 has counts **(6, 0, 3, 6)**. Among 277,374
proved prize-sized composites with first recorded divisor
at 33 ≤ k ≤ 128, 36 have exactly those four counts, 5,375
reach all four and exceed at least one, and 698 exceed every
count. The last group is contained in the 5,375.

| Exponent | Counts | Digits | Verified divisor |
| ---: | --- | ---: | ---: |
| 336,255,251 | 6, 0, 3, 6 | 101,222,917 | 32,280,504,097 |
| 333,062,237 | 7, 1, 5, 7 | 100,261,724 | 49,959,335,551 |
| 333,038,809 | 6, 8, 3, 7 | 100,254,672 | 39,964,657,081 |

The two composite leaders from the earlier full-square test
at p = 391,596,763 and 403,573,063 have (7, 13, 4, 8) and
(6, 14, 4, 12). All three earlier leaders fail the D cutoff.

## Reproduction

Use the [coverage streams](prime_thirteen_coverage.md#reproduction)
and the [pixel stream](prime_thirteen_pixel_forecast.md#reproduction)
in one directory. Use the same offline run13 environment.
The public TF depths and six external divisors used in this
snapshot are in the [Python replay](prime_thirteen_dominance.py).

~~~sh
run13 prime_thirteen_dominance.py "$trial_dir"
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++17 -O2 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all prime_thirteen_dominance_check.cpp -o "$trial_dir/dominance-check"
rtk proxy /usr/bin/time -l nice -n 19 "$trial_dir/dominance-check" "$trial_dir"
~~~

Python checked three stream digests and computed reverse
cumulative counts in each dimension. The [C++ replay](prime_thirteen_dominance_check.cpp)
used direct comparisons on a sparse table and trial division
at the example sites. The implementations agreed on all 80
per-report counts, all 17 picks, historical tail, expected
yields and best tie probabilities. The cutoff probabilities
use exact fractions in Python and sequential products in C++.
The finite checks covered 9,000 tie and rank inequalities on
the Boolean square with each possible duplicate. The observed
minimum ranks in those controls attained their bounds.

| Final low-priority M4 runs | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Python replay | 1.93 | 2.34 | 383,156,224 |
| C++ build | 0.81 | 0.92 | 161,234,944 |
| C++ replay | 2.90 | 3.01 | 18,808,832 |

Preliminary runs and checks used a further 10.07 CPU seconds.
Public status lookups were separate. Zero accelerator or Colab
use, new full-size tests or reserved outcomes.
