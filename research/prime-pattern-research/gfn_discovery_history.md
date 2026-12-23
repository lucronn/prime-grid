# Do balanced products occur unusually often among large generalized Fermat primes?

## Protocol before computing the outcome counts · December 21, 2026

The [working grid](gfn_shift_four.md#inventory-and-the-shared-calculation)
consists entirely of balanced products. A change in their actual
prime rate would affect the full price estimate. The [earlier
experiment](gfn_core_rank.md) compared smoothness *within* a product
grid at small powers. Here ask whether an even base B that admits
**any** representation \(B/2=uv,\ u<v<2u\) earns a premium over
the eligible population at the same height, exponent, valuation
and screening depth. Count each B once. For the working grid take
u=2x and v=4y, since x/2 < y < x throughout. This property is
cheap to generate for candidates and can link many base values.

Use two disjoint historical intervals for \(B^{2^n}+1\). Source
selection used the aggregate project totals, coverage notes,
and examples, including the minimum bases. This is an observational
test on pre-existing positive reports. It cannot independently
verify the project's search or prove every unlisted value composite.

* Use the green double-checked cells in [PrimeGrid's December 20
  history](https://www.primegrid.com/gfn_history.php) for n=16 on
  [2²⁸,9·2²⁶) and n=17 on [2²⁶,2²⁸). Both lie well inside the
  two-pass ranges and below the [remaining bases](https://www.primegrid.com/server_status_subprojects.php).
  Exclude n=15 with its ambiguous zero trailing edge. Reserve n=18
  on [2²⁴,2²⁶) for confirmation only. Archive just the two selected
  lists with provenance. Require coverage, distinctness, ordering,
  and direct modular checks on the reported bases. Keep publication
  evidence separate from the project's deterministic proof standard.
* Enumerate all even B coprime to three, removing those with odd
  part one or a perfect power. Apply the exact progression screen
  through 24 and then 27 bits to both policies. Require agreement
  with another implementation. Use consecutive blocks of 2²² in
  B, splitting each at exact valuations 1, 2, 3, 4 and ≥5. For each
  stratum take the balanced survivors at 24 bits. Compare with
  uniform selection at the same quota before and after the deeper
  screen, leaving unfilled slots idle. Compare again at 27 bits
  against the corresponding uniform control. Predeclare a fixed
  one-sided alternative favoring the product class. Count hits,
  misses, recall, lift, and the number of occupied blocks.
* Use exact within-stratum label shuffles by convolution and 8,191
  paired whole-block bootstrap replicates with NumPy PCG64 seed
  20261222100+n at 24 bits and 20261222200+n at 27 bits. Require
  ≥1.05× lift, p < .0125 and 95% lower endpoint above one at each
  depth on both powers. Require at least the deeper control's expected
  hits at the 24-bit quota. Any failure retires the enrichment rule.
  A missed or unevenly reported class could bias this test. Report
  the imbalance needed to mimic the observed lift.
* As diagnostics, measure the fraction of reports on bases divisible
  by 16, and separately by 32 given 16, conditional on the actual
  eligible counts in each height block. Compare absolute reported
  counts with the working rate \(e^\gamma d/\log_2 N\) averaged
  over *all* eligible rows at each depth d. Bound the sum with
  height endpoints. These are two views of the same primes.
  Give the economic sensitivity to a genuine class premium, including
  the available supply, proof and independent replay. Neither this
  public sample nor a relative exposure calculation alone validates
  the assumptions at n=23. Use a low-priority offline CPU thread,
  no device allocation. Record generation, screening and analysis cost.

## Follow-up before measuring campaign outcomes

The product screen failed both panels. The eligible panels had 1,903
and 630 positive reports. Mean calibration alone cannot tell whether
nearby candidates cluster. Test whether spreading tests apart helps
the chance of finding a prime at the same cost, on the same panels.
Keep the separate n=18 interval out of the study.

* In each 2²² block use all eligible survivors at 27 bits. Let p be
  the working probability at the midpoint height, with density one.
  For S survivors use \(m=\lfloor Sp/\log 2+1/2\rfloor\) groups
  and \(c=\lfloor S/m\rfloor\) jobs per group. Use the first mc
  in ascending B and drop the tail for both policies. Contiguous
  groups use floor(rank/c), spread groups use rank modulo m,
  starting at rank zero. Both cover the identical jobs once. The
  comparison is descriptive on reported primes. A group is occupied
  if one or more prime reports land in it.
* Measure contiguous, spread and predicted occupied fractions at
  each power, the number of reported hits dropped, and the range
  predicted by midpoint replacement with block endpoints. Also
  compare against the exact mean if the observed number of reports
  in each block were uniformly placed without replacement.
* Use 8,191 shuffles of unique positions within each block for a
  one-sided upper-tail test of the paired occupancy difference.
  Then take 8,191 paired block bootstrap samples of that difference
  divided by total groups. Use PCG64 seeded by 20261222500+n.
  Demand a gain of ≥2 percentage points with p < .025 and a
  positive 95% lower endpoint at each power. Check the ranks
  independently. A promoted ordering would require confirmation
  and a physical price for data movement. This comparison reuses
  observations and has no lift credit on its own.

## Reported primes and coverage

PrimeGrid lists **2,533 eligible prime reports** in the two windows.
The working rate predicts 2,521.58–2,523.51 reports at 27 bits.
This pooled agreement masks deviations in opposite directions. Only
106 reports have both the balanced geometry and a base divisible by
16, two properties shared by all the physical jobs. The experiment
supports neither a premium for that class nor a revised campaign price.

The [snapshot](gfn_discovery_history.tsv) contains the base, level
and source marks for these windows. On December 21 the December 20
history listed 5,735 and 2,353 positives across the full n=16 and
n=17 levels. Extract decimal bases from the first green cell in each
applicable table row, preserving the printed order and annotations.
Green is the page's double-check color. Require the stated numeric
interval in addition to the color, since the cells include independent
reports outside the two-pass ranges. The n=16 trailing edge on that
page was 631,470,018. The n=17 two-pass search starting at 42,597,774
had reached 527,558,324. On December 21 the subproject page listed
minimum remaining bases 634,926,922 and 524,473,942 respectively.
[History](https://www.primegrid.com/gfn_history.php) ·
[Subproject status](https://www.primegrid.com/server_status_subprojects.php)

| n | Decimal digits in window | Distinct reports | Removed for 3∣B | Removed for odd power structure | Eligible |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 552,393–575,474 | 2,856 | 953 | 0 | 1,903 |
| 17 | 1,025,872–1,104,785 | 927 | 296 | 1 | 630 |

The additional exclusion is \(113431922=2\cdot7531^2\).
The geometry filter omits this report even though it is a reported
prime. The three starred n=16 entries are 271018852, 350006744
and 399878576. Omitting all three would leave 332 balanced reports
among 1,900. A separate download and extraction matched the ascending
decimal bases with LF terminators at both levels. The December 21
[Top 5000 list](https://t5k.org/primes/lists/all.zip) contained the
same 927 n=17 bases in this interval. Its 895,701-digit minimum
exceeds the n=16 interval. Publications can share a reporting source.

The historical results were available before this study. The
arithmetic checks below detect some transcription and coverage
problems. The study uses reported positives, with completeness
and comparable detection across the intervals as assumptions.
It leaves unreported survivors unresolved.

## Product selection

For \(L=2^n\), any odd prime q dividing \(B^L+1\) gives B order
2L. Thus the exact small-prime screen needs only primes q congruent
to 1 modulo 2L. At each q an element z of order 2L gives all L
roots as the distinct odd powers of z. Mark their halves modulo
q in an array indexed by B/2. There were 20 / 10 primes in the
24-bit screens and 120 / 60 through 27 bits. Both implementations
also checked the direct powers at every one of these positions for
every raw report. Neither found a conflict.

The [Python census](gfn_discovery_history.py) marks balanced bases by
u, the [C++ census](gfn_discovery_history_check.cpp) by v. Both
exclude perfect powers in the odd part and count each qualifying
base once. The two methods matched all 1,280 stratum rows. The C++
implementation rechecks each positive product decision by a direct
search in the indicated ratio interval.

| n | Bits | Eligible population | Product quota | Reports kept | Uniform mean | Deeper mean at 24-bit quota | Lift | 95% block interval | Upper tail |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| 16 | 24 | 84,551,290 | 15,490,672 | 333 | 345.423 | 388.659 | .96404 | .8783–1.0516 | .78511 |
| 17 | 24 | 49,763,936 | 9,223,353 | 121 | 118.123 | 132.415 | 1.02435 | .8938–1.1572 | .39755 |
| 16 | 27 | 75,146,336 | 13,768,583 | 333 | 345.447 | — | .96397 | .8796–1.0501 | .78555 |
| 17 | 27 | 44,393,685 | 8,227,724 | 121 | 118.137 | — | 1.02423 | .8963–1.1551 | .39811 |

At 24 bits the rule selected 454 reports against 463.546 expected
under uniform selection and 521.074 under deeper screening. All
control quotas fit. The two powers gave 17.50% and 19.21% recall,
missing 1,570 and 509 reports. Product selections contained reports
in 80/80 and 47/48 blocks. Both primary comparisons fail.

With m eligible rows, q selections and h observed positives in a
stratum, uniform placement gives probability
\(\binom qk\binom{m-q}{h-k}/\binom mh\) for k selected positives.
The driver convolves these laws with 112-bit interval arithmetic.
A separate recurrence for successive hypergeometric weights on
the C++ output matched all four tail probabilities within
\(10^{-14}\). These comparisons require exchangeability within
strata and independent shuffles across them. For an aggregate
reporting sensitivity, write x for the predicted share of positives
on products given the strata and y for their observed share. The
ratio of reporting rates on products and other bases that maps
x to y is \(y(1-x)/(x(1-y))\). The 24-bit values are .9564 and
1.0301. This concerns marginal composition before conditioning
on the observed reports. Block-specific reporting may differ.

At 27 bits the number of positives with 16∣B was 226 versus 237.86
expected, then 83 versus 78.72. Among those reports the number
with 32∣B was 107 versus 113.00 and 42 versus 41.50. All four
one-sided upper tails exceed .32. The two diagnostics compare
actual class sizes within each height block.

## A test at approximately even odds

| n | Equal-size groups within blocks | Jobs used | Contiguous occupied | Spread occupied | Conditional random mean | Independent midpoint prediction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 2,770 | 75,144,977 | 1,378 (49.75%) | 1,359 (49.06%) | 1,375.20 | 50.071% |
| 17 | 869 | 44,393,280 | 436 (50.17%) | 461 (53.05%) | 446.78 | 49.777% |

Each grouping uses every retained job once. The discarded tails
of 1,359 and 405 jobs contained zero reports. The independent
group hit probability in a block is \(1-(1-p)^c\), evaluated
at its midpoint base. Replacing it with the endpoints gives
50.0621–50.0800% and 49.7500–49.8038%. Given h uniformly placed
positives among mc jobs the expected occupied count in that block
is \(m[1-\binom{mc-c}{h}/\binom{mc}h]\). Both implementations
matched all 2,533 ranks and both group assignments' totals.

At n=17 spreading raised coverage by **2.877 percentage points**,
upper-tail p=.01404, block interval +.345 to +5.543 points.
At n=16 it reduced coverage by **.686 points**, p=.83203, interval
−2.271 to +.939 points. The paired null draws h different ranks in
each block and uses identical positions for the two assignments.
The two powers disagree. Pooled coverage is 1,814/3,639 (49.85%)
versus 1,820/3,639 (50.01%). This is a retrospective partition
of a known archive with thousands of *hypothetical* campaigns.
The observed difference earns no time credit. The [spacing bound](gfn_discovery_history_spacing.md)
examines why a small-inventory search has different constraints.

## Calibrating the expected count

Sum \(e^\gamma d/\log_2(B^{2^n}+1)\) at surviving bases. The
actual log height is between \(2^n\log_2 b_0\) and
\(2^n\log_2 b_1\) on each integer block \([b_0,b_1)\).
The displayed bounds allow for rounding. The intervals for
the rate multiplier divide Garwood count limits by these mean
limits under a common independent Poisson model. They omit
coverage uncertainty, correlations and transfer across families.
The last two grouped views are retrospective diagnostics.

| 27-bit survivors | Count | Reports | Predicted reports | Rate ratio | Illustrative 95% interval |
| --- | ---: | ---: | ---: | ---: | ---: |
| n=16 | 75,146,336 | 1,903 | 1,923.51–1,924.51 | .989 | .9448–1.0349 |
| n=17 | 44,393,685 | 630 | 598.06–599.00 | 1.053 | .9712–1.1390 |
| Both | 119,540,021 | 2,533 | 2,521.58–2,523.51 | 1.004 | .9650–1.0445 |
| Balanced product | 21,996,307 | 454 | 463.29–463.66 | .980 | .8911–1.0744 |
| Divisible by 16 | 14,939,902 | 309 | 315.15–315.40 | .980 | .8735–1.0962 |
| Both properties | 5,652,769 | 106 | 118.96–119.06 | .891 | .7289–1.0777 |

The 24-bit screen gives 2,519.70–2,521.63 expected reports on
134,315,226 rows. Reusing those positives at the deeper cut
adds zero independent observations. The 106 reports meeting both
conditions are only 76 and 30 respectively. The working grid also
restricts the component ranges and smoothness much more tightly.
The [physical model](gfn_wave_final.md#conditioning-on-the-final-screen)
requires a per-row floor at 79 bits on n=23. Aggregate agreement
in these windows leaves that stronger assumption unresolved.

## Cost of a change in the rate

The [price sensitivity](gfn_discovery_history_price.py) varies
the common marginal multiplier at 79 bits while fixing the
[nominal wider schedule](gfn_wave_late_signs.md#results-at-the-same-modeled-odds),
offset −.5 and the same sign evidence. It checks both neighbors
of each local crossing against .500088362461610258. The full
serial price includes screening, 256 width groups, shortfall,
13 delivery checkpoints, retries, recovery, deterministic proof,
164 independent replays, previous expenses and audit. Use the
unsplit controller here to avoid extrapolating a different
controller's retry guarantee to a larger quota.

| Assumed multiplier | Primary jobs | Retry cap | T4-years | Saving | Speedup |
| ---: | ---: | ---: | ---: | ---: | ---: |
| .95 | 1,644,748 | 3,276,111 | 118,452.422 | −5.1756% | .95079× |
| .99 | 1,578,222 | 3,143,907 | 113,742.052 | −.9932% | .99017× |
| 1 | 1,562,424 | 3,112,512 | 112,623.480 | 0% | 1× |
| 1.05 | 1,487,993 | 2,964,594 | 107,353.514 | 4.6793% | 1.04909× |

The fixed nominal offset and score require one additional .99
job versus the earlier separately optimized .99 schedule. The
model's mean supply floor is 1,673,666.78. The four projections
depend on the price transfer, discovery law and supply assumptions.
The [bounded-retry comparison](gfn_wave_grant_limit.md#result)
still costs 112,535.807783 / 113,653.136004 conditional T4-years.
No new campaign saving or qualifying prime.

## Reproduction

Use the [offline Python prefix](gfn_direct_sass.md#reproduction)
with each argument line from the project directory.

~~~text
gfn_discovery_history.py
gfn_discovery_history_spacing.py
gfn_discovery_history_price.py
~~~

Compile the independent census into a fresh temporary directory.
The first digest covers stdout and the second covers the rank lines.

~~~sh
history_dir=$(mktemp -d)
rtk proxy nice -n 19 clang++ -std=c++17 -O3 -Wall -Wextra -pedantic gfn_discovery_history_check.cpp -o "$history_dir/census"
rtk proxy nice -n 19 "$history_dir/census" > "$history_dir/counts" 2> "$history_dir/ranks"
rtk proxy shasum -a 256 "$history_dir/counts"
rtk proxy rg '^rank ' "$history_dir/ranks" | rtk proxy shasum -a 256
~~~

~~~text
Counts   03e5da374cc57c2858498533e2064735a2ec31aecbdd534237677aa89a7ad771
Ranks    54d82e6703ada280469c8482ea9f103a61bd2989eed1ab86cb8fdf2304725a0e
TSV      17b47cad98fbbb23c758f7d5c61ef3583558c18d786164cd6fd91ca1139b696c
n16      1a165d6be1d48def7dfcab58633dfcd47ae62760d6dd053283528aebc08fba0a
n17      0fc03ac4be95a4febc68d15502f6daa3103f854ebcfaca401937e5fd5efb102e
T5K zip  0cb576faf0da82fa78da891af1aeed6fae91d6fe5f96ab9616467ad8d3ffeb51
~~~

| Final M4 runs, one low-priority CPU thread | CPU s | Elapsed s | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Census, calibration and partitions | 2.44 | 2.57 | 174,129,152 |
| C++ build | .82 | 1.06 | 122,044,416 |
| C++ census | .72 | .76 | 43,794,432 |
| Spacing checks | .21 | .24 | 45,744,128 |
| Campaign sensitivity | 4.12 | 4.23 | 92,897,280 |

The final Python census used .0544 CPU seconds preparing the
screen, .1361 checking raw reports, .3673 for product generation
and exclusions, .2727 / .3667 for the two sieve passes, .3404 for
counts, .0766 for ranks, .1189 for per-level analysis and .4846
for partitions. The program also charges startup and pooled
calculations in its total. Pilot and audit runs are accounted for
in the ledger. No GPU or cloud work.
