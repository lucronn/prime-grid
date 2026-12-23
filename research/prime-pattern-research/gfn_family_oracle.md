# How much can perfect prediction within each five-prime product save?

## Protocol before the histogram calculation · December 23, 2026

For the [multiplier experiment](prime_thirteen_balanced.md),
give the predictor its strongest possible advantage. Let it
concentrate **all** the chance of success in each group of
related bases on just one choice of d and identify that choice
free of charge. Use the public 3,603,715 records after 42 bits
and the nominal prefix of 3,418,894. Each group contains all
bases dS with the same five-prime product S. Measure the actual
histogram by two independent methods.

Use conditional caps on the chance that a group has a winner.
For m records allow m times the nominal 82.6875-bit rate after
observations, even if fewer than m survived. Compare this
assumption alone with also capping the pre-observation mean at
m times the 42-bit rate. These are hypothetical **upper** caps
for a sensitivity study. The [delivery forecast](gfn_family_intervals.md)
uses other assumptions and cannot establish these caps.

For both lists and both hypotheses, bound the least number of
full binary trials needed for 50% odds with arbitrary dependence
and with conditional independence between groups. Check
attainability in the relaxed probability model. Also price
the chance in 14 trials, the scale of a 110,000-fold cut in
the 1,582,313 primary tests. Give the predictor all screening,
proof, choice and failure handling for free. Vary the caps to
identify the scale of a signal that would overturn the bound.
Restrict input to the public combinatorial records. Use one
low-priority host thread and no device or deeper outcomes.

## Conditional result

Even if one test could cover all the chance of finding a prime
within a given S, reaching 50% on the full list takes at least
**139,045 tests with both caps**, rising to **255,036** with
conditional independence. The latter corresponds to a maximum
6.20-fold reduction in the count of primary tests compared with
the current 1,582,313. This is an optimistic limit under the
stated caps. The [actual multiplier experiment](prime_thirteen_balanced.md)
earned zero scheduling credit.

| List and caps | Any dependence, minimum tests | Independent groups, minimum tests | Any dependence, upper chance in 14 tests |
| --- | ---: | ---: | ---: |
| Prefix, both | 155,833 | 291,966 | .012511% |
| Prefix, posterior only | 114,734 | 181,135 | .012642% |
| Full, both | 139,045 | 255,036 | .015650% |
| Full, posterior only | 96,972 | 156,707 | .015824% |

The probability entries round up. At 158,231 tests (about a
tenfold cut) the independent-group bound with both caps is
39.604% for the prefix and 41.834% for the full list. With
arbitrary dependence the corresponding upper bounds are
50.424% and 54.187%. The difference is important when setting
a target for improving the screening process.

## Information and assumptions

The [ranked census](gfn_family_repartition.md#reproduction)
after 42 bits has 815,023 groups, with multiplicities up to
27. The prefix has 812,599 groups and maximum multiplicity 21.
Use p_b = 1.781072417990198 b / 333,192,839 as a **scenario**.
Thus p₄₂ = 2.24509751710445 × 10⁻⁷ and p = p₈₂․₆₈₇₅ =
4.42003573679939 × 10⁻⁷. Their ratio is 32/63. These nominal
rates use one conservative length for all candidates. A
forecast using a lower rate for success does not certify an
upper cap for any individual group.

Let T include every signal available to the ranking policy
before binary primality answers, including deeper screening
and its own random seed. Give it all such information upfront.
Let Qₛ(T) be the conditional probability of any winner in
group S given T. Only the following group bounds are imposed.

* Posterior cap. Qₛ(T) ≤ mₛ p for every observation.
* Optional prior cap. E Qₛ(T) ≤ mₛ p₄₂.

Here mₛ is the **original** number of 42-bit survivors, even
if the later screen leaves fewer. A high score can put the
whole group's probability on one candidate. No lower bound
is imposed on the other candidates. No model of the deeper
survival count is required. Applying the posterior cap requires
ruling out large changes to the chance that a **group** wins.
For example, discovering a signal that almost identifies the
winning S could violate that cap. The prior alone cannot
exclude such a signal. The caps are on probabilities in a
search model. Each specific integer has a fixed truth value.

### Adaptive selection bound

Run an adaptive policy along the branch where every binary test
fails. The sequence touches at most J groups. Any success must
occur in one of these groups since the two executions agree
until the first success. This argument allows only binary
terminal answers. Additional diagnostics learned on failures
would have to be included in T and covered by the same caps.

Use g(q) = q with arbitrary dependence. Conditional success
is at most the sum of the J largest g(Qₛ). If group win
indicators are independent conditional on T, take
g(q) = −log(1−q) instead. Then success is at most one minus
the exponential of the negative of that sum. Concavity gives
the same upper bound with the sum replaced by its expectation.

For a nonnegative threshold t, the top J sum is bounded by
Jt + Σₛ(g(Qₛ)−t)₊, where z₊ = max(z,0). The function
(g(q)−t)₊ is convex and zero at zero. Its chord on [0,mₛp]
bounds its expectation by α(g(mₛp)−t)₊, with α = 32/63
using both caps and α = 1 using only the posterior cap.
If nₘ groups have size m, define

~~~text
U(J) = min over t ≥ 0 of Jt + α Σₘ nₘ (g(mp)−t)₊ .
~~~

A piecewise linear minimum occurs at t = 0 or a tier value
g(mp). Equivalently, buy the largest g(mp) first with an
allowance of α nₘ groups at that rate. The necessary threshold
is 1/2 for arbitrary dependence or log 2 under conditional
independence. The two implementations use these two different
descriptions. No assumption that the groups have independent
scores enters either argument.

### Why the integer cutoffs are sharp in this model

For each group in decreasing size order give it 32 consecutive
positions with both caps, or 63 with only the posterior cap.
Truncate at 63J positions. Draw one offset uniformly from
0 through 62 and take that residue class. It contains J distinct
groups, since a group has at most 63 consecutive positions.
Assign a chosen group conditional probability mp on just one
test, and every other group zero. The prior cap holds because
each group appears at most 32 times in 63 offsets when required.

For arbitrary dependence make winning events disjoint on each
offset. This is feasible at the reported crossings since their
sum is below one. For independence use ordinary independent
Bernoulli trials given the offset. Averaging their actual
success probabilities across the 63 offsets checks attainability
directly, including any gap in the concavity step. On the full
list with both caps the upper chance at 255,035 is .49999985903.
The construction at 255,036 achieves .50000052203. The adjacent
integer checks passed in all eight cases. This synthetic
distribution proves sharpness for the inequalities. Finding
a physical feature that realizes it is a separate problem.

## How large a signal would 14 tests require?

Keep the original prior on every S. Allow its posterior cap
to rise to Rmp for a positive integer R. The same calculation
uses α = 32/(63R) and tier value g(Rmp). Thus a higher cap
also reduces the fraction of groups that can simultaneously
attain that cap on average. Scaling both prior and posterior
would answer a different question.

| List | Smallest R, arbitrary dependence | Smallest R, conditional independence |
| --- | ---: | ---: |
| Prefix | 11,131 | 19,198 |
| Full | 9,932 | 17,044 |

At J = 14 the union calculation is equivalent to the original
one with 14R jobs. For example, 14 × 9,931 = 139,034 falls
short of 139,045. For independent groups use the same fractional
histogram with budget 14R and value −log(1−Rmp)/R per unit.
The value is increasing by convexity. The full-list upper
exposures at R = 17,043 and 17,044 are .6931312533 and
.6931513828, on opposite sides of log 2.

These thresholds also have explicit probability constructions.
Give each group up to 32 positions over 63R equally likely
observations. Retain 14 × 63R positions starting from the
largest groups. Allocate one position per observation in
each of 14 rounds, placing higher remaining rates with lower
current sums. For the independent case adjust the assignment
by exchanging two group sizes at a time between observations
to reduce the dispersion of total log failure. Identical
patterns of 14 sizes are stored together.

For each size m, assign actual group IDs cyclically over its
positions, completing one observation before the next. Each
observation requests no more than nₘ IDs of that size and all
positions together request at most 32 nₘ. Thus there are
no duplicates within an observation and no group is used
more than 32 times. This certifies the prior cap. Apply the
same disjoint or independent laws as before. Exact products
of rational failure probabilities confirmed the following
attained values, rounded down.

| List | Dependence | R | Different patterns | Achieved in 14 tests |
| --- | --- | ---: | ---: | ---: |
| Prefix | Arbitrary | 11,131 | 18 | .5000020197 |
| Prefix | Independent | 19,198 | 35 | .5000004911 |
| Full | Arbitrary | 9,932 | 23 | .5000078570 |
| Full | Independent | 17,044 | 45 | .5000010084 |

The cutoffs specify how far the conditional probability of
**some groups** must be allowed to move above the nominal
deep rate times their multiplicity. They are not measured
enrichment factors. They grant free selection, no failures of
execution and no proof cost.

### If a posterior cap fails occasionally

Keep only the prior cap. Let B = E Σₛ(Qₛ−mₛp)₊. For the union
calculation clip Qₛ to mₛp before summing the largest J values.
The clipped quantities satisfy both caps, and the loss in
the sum cannot exceed the total amount clipped. Consequently
the upper bound becomes U(J)+B. To succeed half the time in
14 tests on the full list requires B ≥ .49984350. Thus a
small average excess over the caps, summed over all groups,
cannot rescue a rule even if a rare individual score is
extremely strong.

## Reproduction

Prepare the [public records](gfn_family_repartition.md#reproduction)
and the [pinned run13 function](prime_thirteen_survival.md#reproduction).
The [primary calculation](gfn_family_oracle.py) uses five-set
signatures, affine bounds at every tier and 224-bit Arb
intervals. The [independent check](gfn_family_oracle_check.py)
indexes sets by combinatorial rank, tracks distinct multipliers,
checks both digests and accumulates fractional widths with
rational log and exponential bounds. Both checked adjacent
integers for all four scaled thresholds and eight job floors.

~~~sh
run13 gfn_family_oracle.py "$my_tmp/rows.bin"
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_oracle_check.py "$my_tmp/rows.bin"
~~~

The final primary and independent passes took .44 and 1.54
CPU seconds on a low-priority M4 thread and .47 and 1.59
seconds elapsed. Peak resident 198,410,240 and 65,372,160 bytes.
A separate exact rational replay of the constructed patterns
took 1.07 CPU seconds and 87,769,088 peak resident bytes.
No new outcomes or device work.
