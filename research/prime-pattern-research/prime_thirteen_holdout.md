# Can the 13-prime line predict which neighboring squares are dense?

## Protocol fixed before the held-out scans · December 23, 2026

Test the [earlier ranking](prime_thirteen_records.md#how-much-of-the-density-was-predictable)
at larger magnitudes. Keep the known 13 central primes in each 13 by 13
square and count the remaining 156 sites that avoid all prime divisors
through **719**. In one dyadic band with no other fixed center primes on
the sides, this ranks squares exactly as the earlier conditional mean
does, for any positive common survivor rate. Compare with counting the
corresponding sites after divisors through 23. The original threshold
of 35 is descriptive here because few such squares are expected.

**Population.** Each of two disjoint panels starts at the first multiple
of M = 223,092,870 (the product of all primes through 23) at or above
2^46 or 2^47. Use rows of width M and 64 distinct column residues in
each panel. Draw uniformly from 7 through M−7 inclusive with Python 3.12
Random(130000 + band), rejecting nonunits and columns within 12 of an
earlier draw. Use every positive step mM and start row that fits the
chosen rows. The columns are separated so their side pixels never
overlap and the entire center search, including rejected center
candidates, stays off all side pixels. These panels are above the
20-trillion continuous scan and below the two isolated higher record
witnesses.

This wheel changes the eligible population. It favors long lines by
requiring every step divisible by 17, 19 and 23 as well as 30,030.
It also forces persistent side-column exclusions through 23. The
experiment tests the ranking among lines on these selected columns
and steps only. In particular, the original step 30,030 is outside
this sample.

**Work cap.** Use a synthetic 80,000-row scan to time just the
intersection loop, with random independent bits at density about
0.18 and no arithmetic labels. Start at 300,000 rows per panel.
Scale down both row counts together before opening the panels if the
two scans combined project over 12 CPU seconds from the pilot.
Keep one low-priority M4 thread. Use a full divisor sieve on each
column and independently verify every reported progression and every
side label by FLINT and GMP. Check the two rankings by a separate
eligibility calculation. Reproduce the synthetic intersection output
against a simple independent traversal on a short sample.

**Scoring.** Retain the lexicographically first (start, step) per
occupied column, so there are no repeated sites and no column gets
extra weight from overlapping windows. Fix these choices and both
rankings before checking side labels. The outcome is the number of
side primes. Within each panel and count through 23, compare each
unordered pair of retained squares. Score +1 for agreement of the
719 ranking and the outcome order, −1 for disagreement, zero for any
tie. Average over *all* within-group pairs, including ties. Require
positive scores in both panels and a pooled one-sided shuffled-label
probability below 0.05. Use 19,999 independent permutations of the
outcomes within each panel and 23-count group, add one to numerator
and denominator, and use NumPy PCG64 seed 130719. The reference assumes
exchangeability within each group. It preserves the number of ties
and the wheel disadvantage of sparse columns. If either panel has no
usable pairs the comparison is inconclusive.

As descriptive checks report total hits and distinct occupied columns,
the highest count per panel, and top-quarter side-prime yield and
recall by both rankings with ties resolved by smaller start then step.
Round group sizes up. Compare with the mean of uniform selection and
count the eligible cells that would need primality checks. A ranking
can raise yield per square simply by raising that workload. Check
timings for scoring separately from enumerating all the lines.
The comparison concerns ordinary side primes and supplies no estimate
of discovery odds in the prize search.

### Panel sizes locked after the synthetic pilot

The 80,000-row pilot at bit probability 3/16 took 0.384519 CPU
seconds. Both artificial boundary lines matched a separate traversal.
Quadratic scaling gives 10.815 seconds for both 300,000-row
intersections, so retain **300,000 rows per panel**. This fixes
the row count before either panel is opened.

### Verification added after the rank test

The two observed scores were positive, with 11 permutations out
of 19,999 reaching or exceeding their pooled sum. Use
[the recorded starts and steps](prime_thirteen_holdout.csv) for
a fast independent arithmetic and statistical replay. Calculate the
exact permutation tail for that same statistic, conditioning on
ties and the observed count multiset in each stratum. Report how
many of the sites passing 719 were actually prime inside the two
shortlists and overall. Treat this workload comparison as descriptive.

## Results on fresh 13-prime lines

**Among 234 comparisons with a clear ordering, the 719 screen picked
the denser square 169 times (72.22%).** These pairs began with the same
number of eligible side columns after screening through 23. Another
91 comparisons tied on either the ranking or the observed count. All
325 comparisons enter the score. Several comparisons share squares.

| Panel of full rows | Lines | Retained | Correct | Ties | Reversed | Mean score |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 70,368,845,426,880–137,296,706,426,879 | 49 | 33 | 80 | 58 | 31 | +0.28994 |
| 140,737,690,853,760–207,665,551,853,759 | 45 | 29 | 89 | 33 | 34 | +0.35256 |
| Combined | 94 | 62 | 169 | 91 | 65 | +0.32000 |

Both panel scores passed. The [locked ranking and shuffle](prime_thirteen_holdout.py)
gave a one-sided reference probability of 0.0006.
The [exact calculation](prime_thirteen_holdout_check.py) gave
**0.0004494472** for a sum of at least 104. The unit being shuffled
is an entire square's side-prime count within its panel and wheel
count, preserving all comparisons involving that square. Exchangeability
is a model assumption. In particular, prime density still varies a
little within a dyadic band. The result tests a fixed ranking among
these sampled lines. It gives no probability for the original square
having 35 primes.

The effect was concentrated. In each panel, squares with two side
columns available through 23 accounted for 46 net agreements. Together
they supplied **92 of 104** net points. Squares with one available
side column contributed −3 and +9. Those with three contributed +6
and 0. These breakdowns are exploratory.

The densest new square had **25 primes**. Its first center is
173,168,877,102,647 and its row spacing is 1,849,886,078,040.
Of 39 possible side cells through 23, 19 survived through 719 and
12 were prime. The first panel peaked at 21 primes, or 20 among
the retained squares. No sampled square matched the original 35.
These are larger integers on a different family of spacings.

### How many extra primes did the ranking find?

The two shortlists select nine squares from the first panel and
eight from the second. Of the 231 neighboring primes in the 62
retained squares, uniform selection would find 63.39 on average.
The table compares the same number of squares and applies the same
719 screen before counting the surviving primality checks.

| Ranking cutoff | Side primes A | Side primes B | Total | Missed | Recall | Cells to check | Prime per check |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 23 | 34 | 59 | 93 | 138 | 40.26% | 280 | 33.21% |
| 719 | 45 | 58 | 103 | 128 | 44.59% | 308 | 33.44% |

The deeper ranking found ten more side primes while exposing 28 more
cells to check, an increase of 10.75% in prime count and 10.00% in
work at that stage. The second panel alone lost one prime. Across
all retained squares, 231 of 722 survivors were prime (31.99%).
Screening and ranking all 62 squares took 7.326 ms at 719 versus
1.343 ms at 23 in a single run, excluding the independent replay.
The evidence supports prioritizing denser squares for viewing.
It establishes no reliable increase in prime yield per surviving
cell or saving for the prize search.

## Arithmetic and reproducibility

At each spacing mM, a 300,000-row column admits 300,000−12m starts,
with 1 ≤ m ≤ 24,999. For 64 columns this gives 239,990,400,000
candidate progressions per panel, or **479,980,800,000 total**.
In each column the start of row j is B + c + jM, where B is the
first row boundary and c the column. For every prime p above 23
through the square root of the panel maximum, eliminate exactly rows
j congruent to −(B+c)/M modulo p. The division is defined because
M is a product of the smaller primes. Every center exceeds the
divisors being tested. The [column sieve](prime_thirteen_holdout.cpp)
keeps one bit per column in each row. Intersecting 13 row words at
each allowed start and spacing covers every sampled progression.

FLINT and GMP agreed on all centers and side cells. A separate
standard-library check on the saved list used strong probable-prime
tests to bases 2, 3, 5, 7, 11, 13 and 17, deterministic below
341,550,071,728,321. It reproduced the counts, rankings and pair
scores. This replay checks the reported lines. Repeating the full
census requires the original column sieve.

To count shuffles exactly, process distinct 719 scores in increasing
order within each stratum. A tied group of size b receives counts
hᵢ from the remaining outcome labels, with multiplicity b! / ∏ hᵢ!.
For each assigned outcome i, add the number of earlier lower outcomes
and subtract the number of earlier higher ones. Members of the same
tied group contribute zero to one another. Accumulate counts by used
label multiplicities and running score. The final mass is the number
of distinct orders of the multiset. Exhaustive permutations checked
all strata with at most seven squares. Convolving the seven exact
score distributions gives the pooled tail.

Use the [offline Python environment](gfn_discovery_prefix42.md#reproduction)
with Clang and the existing single-thread settings. The replay only
needs Python 3.12 and the CSV.

~~~sh
python -B prime_thirteen_holdout.py --pilot
python -B prime_thirteen_holdout.py
python -I -B prime_thirteen_holdout_check.py
~~~

The two full panels took 0.518 CPU seconds for sieving and 11.101
for intersections. The main run including compilation took 12.55
CPU / 21.17 wall seconds. The saved-list replay took 0.30 CPU /
0.34 wall seconds. Peak resident memory was 116,506,624 bytes.
The pilot and development checks are additional. All measurements
used one low-priority M4 thread. GPU and Colab use was zero.
