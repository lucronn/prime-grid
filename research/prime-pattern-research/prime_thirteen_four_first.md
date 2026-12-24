# Can reflected prime patterns pick the end of a list to test first?

## Protocol before counting pivotal panels · December 24, 2026

Use the [already analyzed power-four products](prime_thirteen_four_fresh.md)
and their frozen four-direction ranks. This exploration reuses the
same outcomes. Preserve all later screens and confirmation families.
The previous tests measured individual recall. Here the outcome is
finding **at least one** proved prime in 16 attempts from 20 rows.

* Use the archived ordering of all 973,880 survivors. Recover strata
  from height, power of two dividing the product and stratum size.
  Drop any ambiguous groups of equal size within the same physical
  stratum. Permute each remaining group with PCG64 seed 20261224681.
  Use disjoint panels of 20 and discard the short tails. Freeze all
  decisions before checking the archived proof digest.
* Use either the first 16 rows or the last 16 in reverse. Compare the
  sums of the four exclusive ranks on each side, preferring smaller
  sums. Use independent PCG64 seed 20261224682 for ties. Score pivotal
  panels where the middle twelve miss and exactly one end hits.
  Compare against a fair end coin, always taking the left, and ranks
  reshuffled inside each group with PCG64 seed 20261224683. Check by
  reversing the selected lists and counting first-hit positions.
* Test enrichment against an exact upper binomial tail under within-group
  exchangeability. Report 95% Wilson limits, the change on deleting any
  height block and the two disjoint height parities. Advance only if
  the tail is below .025, each parity beats chance, the full selection
  beats both controls and the gain over a fair coin exceeds 1% of the
  matched success rate. Shared grid structure can invalidate the null.
* Also test taking the best 16 by rank with **every possible panel**
  inside each eligible group. Weight groups by their number of complete
  panels. Compare to a uniform set of 16 and to perfect knowledge of
  whether either end hits. Count misses in two independent ways and
  exhaust small examples. This secondary diagnostic is descriptive.
  Price a hypothetical error rate separately from observed results.
  Require independent evidence at matching sizes and full delivery costs
  before changing the search estimate. Use one low-priority CPU thread.

### Follow-up after seeing the 16-row score

The 16-row end choice scored 3,862 wins in 7,765 pivotal panels.
Compare equal discovery probability when a panel stops at its first
success. Use whole list lengths followed by a randomized final test
for the exact empirical 50% crossing. Include both orderings, a fair
choice, the rank choice, shuffled ranks and an oracle. Price the
choice separately as the maximum affordable overhead in units of
a test. Treat this post hoc diagnostic as an empirical comparison.

## Measured on the released products

The [replay](prime_thirteen_four_first.py) recovered the 43,744
previously proved primes by matching the archived digest. All 984
strata were unambiguous. The 821 groups large enough for a panel
contained all but 1,266 rows. After dropping the incomplete tails,
48,249 panels contained 964,980 products and 43,309 primes.
SHA-256 of the little-endian 64-bit indices followed by the two
Boolean direction arrays was
`c5ba863e9fd69b1b8bf502a5aa11847ea9cf74819d697da92a36a238cde6b515`.

Both ends succeeded in 21,247 panels. Neither succeeded in 19,237.
In the remaining 7,765 the predictor was correct **3,862 times**,
49.7360% with a nominal Wilson interval of 48.6243% to 50.8479%.
The exact one-sided binomial tail was .68318. Under the sharp
within-group permutation null, condition on the center and the
unordered label allocations of each pair of ends. Swapping the
ends of pivotal panels independently leaves the null invariant.
The interval and tail depend on that sampling model. Shared
grid axes and previous analysis of the same labels limit inference.

* Odd height blocks gave 1,899 wins out of 3,852. Even blocks
  gave 1,963 of 3,913. Deleting any of the 47 represented
  pivotal blocks left accuracy between 49.462% and 49.947%.
* The rank selector succeeded in 25,109 panels, shuffled ranks
  in 25,114, always starting left in 25,005 and a fair end coin
  in 25,129.5 in expectation. Perfect information gives 29,012.
  At fixed cap the pattern rule lost .08158% relative to the
  fair coin. A 1% gain would require more than 53.236% accuracy
  on the pivotal panels. The promoted direction fails the test.

### Removing random panel assignment from the sorted comparison

Within one group of size m with h primes, order by increasing
frozen rank. On a uniformly drawn 20-subset, the number of ways
for the first 16 to miss is exactly
$$
  \sum_{j\ \mathrm{nonprime}}\binom{c_j}{15}\binom{m-j-1}{4}
  =\binom{m-h}{20}+
    \sum_{j\ \mathrm{prime}}\sum_{t=16}^{19}
    \binom{c_j}{t}\binom{m-j-1}{19-t},
$$
where j starts at zero and $c_j$ is the number of preceding
nonprimes. On the left choose the last of 16 nonprimes. On the
right choose the first prime, if present. The two integer counts
agreed in every group and in 1,920 exhaustive small comparisons.
Weight each group's exact probability by $\lfloor m/20\rfloor$.
The expected number of successful panels was **25,079.14** for
the best 16 by rank, **25,121.37** for uniform 16 and **29,005.62**
for access to all 20. The rank rule lost .16812% on this comparison.
The two counting formulas share labels. Their agreement verifies
the count, with no additional statistical sample.

### Cost at equal empirical odds

For first-hit position T, set $T=21$ if all 20 rows miss.
At cap k the average test count is
$E\min(T,k)=\sum_{i=0}^{k-1}\Pr(T>i)$.
Interpolate the two adjacent caps where the empirical success
fraction crosses .5. The last-test probability below is conditional
on reaching it. All earlier rows are tested in order until a hit.

| Direction rule | Last test | Probability | Mean tests per panel |
| --- | ---: | ---: | ---: |
| Fair coin | 16 | 29/364 | 11.137691 |
| Pattern | 16 | 161/2130 | 11.157984 |
| Shuffled ranks | 16 | 237/2216 | 11.152869 |
| Always left | 16 | 439/2200 | 11.225968 |
| Always right | 15 | 167/174 | 11.049116 |
| Knowing the closer hit | 8 | 2623/4548 | 5.708427 |

Even assigning zero cost to training and selection, the pattern
used .020294 additional tests per panel, an increase of .18221%
or .998181× speedup. Always right is a random orientation on
these permuted panels. The measured difference gives no basis
for favoring right on a new permutation.

## What a useful selector would need

For M independent rows with equal prime probability p, let
$F(k)=1-(1-p)^k$. Two prescribed orders expose at most
$\min(2k,M)$ distinct rows by their kth tests. Reverse orders
attain this bound at **every** k. A selector that knows the
closer end and flips its answer independently with probability
$\epsilon$ therefore has first-discovery CDF
$$
  F(k)+(1-2\epsilon)\big[F(\min(2k,M))-F(k)\big].
$$
Indeed the two orders have identical marginal CDF and the
oracle succeeds on their union. More generally, on any fixed
panel sample the improvement at k equals the pivotal fraction
times the excess accuracy over .5 among those pivotal panels.
That accuracy can depend on k.

For scale only, use the [earlier illustrative stock](prime_thirteen_four_fresh.md)
$M=1937681$ and set $p=1-2^{-1/1548370}$ so the reference
crosses .5 at 1,548,370. With zero information cost, at
$k=\lfloor1548370(1-s)\rfloor$ solve the preceding equation
for $1-\epsilon$ at .5. Saving 1%, 5%, 10%, 25% or 50% of
the maximum test count requires pivotal accuracy of 52.084%,
59.033%, 65.488%, 77.096% or 100% respectively. A costed
search would need the accuracy at each recovery checkpoint,
the spending order, availability, prediction cost and proof
fees. The small-product measurement supplies none of those
large-size probabilities.

## Decision and reproduction

Retire this use of the trained reflected ranks. Keep the
[working estimate](gfn_family_intervals.md#recount-of-the-existing-schedule).
For any future selector measure discovery at the relevant
prefixes and compute its advantage on pivotal choices. A
constant accuracy on individual products need not transfer.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction)
and the [released inventory](gfn_family_four_even_census.md#replay).

~~~sh
probe prime_thirteen_four_first.py live.bin
~~~

The final local M4 replay used 80.49 CPU / 80.99 elapsed seconds
and 750,895,104 bytes peak resident memory. Of these, preparation
and training took 22.91 CPU seconds, freezing decisions .239,
recovering the archived labels 55.24 and assessment .268.
The initial 16-row comparison took 106.20 CPU / 108.62 elapsed
seconds. No training on new outcomes, GPU or cloud use.
