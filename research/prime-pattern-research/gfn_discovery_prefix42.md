# Sorting by power cost with separate survivor bounds for each prefix

## Protocol before the prefix sample · December 22, 2026

The [42-bit census](gfn_discovery_field_forecast.md) removes 88,796
more candidates. Rebuild the projection conditional on the observed
42-bit outcomes. The [old block policy](gfn_discovery_height_blocks.md)
charges the entire remaining log hazard to each prefix, even the
smallest. A separate sign sample at each needed rank can give an
earlier cutoff for every 100,000 slots. Use the exact prices of the
mixed and plain phases to order the 3,603,715 cells, breaking ties
in row-major order. Use every field and multiplier. Keep 43-bit
outcomes for a separate test.

* For every quota ending at t, including each block boundary, admit
  j = ceil((t+50,000)/.48) initial cells. Before sampling, fix the
  needed t from both the existing 322,930,246,719-window policy and
  the maximum 343,597,383,679-window policy, at relative prime rates
  1, .99, .95. Match each original delivery score before rounding.
  Retain the full 41-bit shortage bound, retry plan and verification
  price. Charge the two 25% screen reserves, setup and all existing
  costs plus a day for sampling. Test also 25% higher late window
  time and the joint stress with 5% slower arithmetic.
* On 2²⁰ independent proposals, use Python Random seed 20261222421.
  Share one progression position across all prefixes per proposal.
  Draw the binary band uniformly over 20 through 60, then k uniformly
  in that band. Skip k ≥ 5 × 2⁵⁸. With probability 2^band/k, test
  q = 1 + 2²² k for probable primality. On each pass, in ascending j
  order, draw a uniform rank in each prefix and test its base sign
  against (−1)^k. Use the upper Poisson Chernoff count with exponent
  32. Require every prefix's lower bound on expected survival to
  reach 48%. Compare the new fourth moment with the old bound and
  check the combined sampling debit. Check ranks, signs, costs and
  score crossings independently.
* Compare with the archived 41-bit budget at the same odds. Prefer
  the larger window count only if it also beats the new fixed-depth
  ordering at each density under the higher screen price. Otherwise
  choose the fixed depth if it improves all three old prices, including
  under both common stresses. For a planning change require separate
  agreement on the conditional charges. Distinguish saved allowances
  from measured performance and changed order from changed quota.
  Work offline on one low-priority thread.

## Result at matched odds

Keep the current 322,930,246,719 windows. The estimated budget
falls from 95,767.681020 to **95,750.485438 T4-years** at the same
1,591,069 primary tests, 3,169,437 retry grants and .500088989126348
modeled delivery. This revises the allowance by 17.195582 years,
or .017956% (1.000180×). The projection assumes the existing prime
rate, deep survival model, sustained throughput and recovery model.
The latest physical observations cover screening through 42 bits and
[6,364 connected steps](gfn_discovery_signed_middle.md#connected-t4-result-and-sanity-check)
on a known composite. Full screening would go to 82.232432 bits.

| Relative prime rate | Windows | Primary tests | Retry grants | Last eligible rank | T4-years | 25% higher screen price | 5% slower powers | Both |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | Current | 1,591,069 | 3,169,437 | 3,418,894 | 95,750.485 | 96,096.365 | 100,296.235 | 100,642.115 |
| 1 | Maximum | 1,589,340 | 3,166,001 | 3,415,292 | 95,740.316 | 96,108.336 | 100,281.122 | 100,649.143 |
| .99 | Current | 1,607,141 | 3,201,376 | 3,452,378 | 96,701.899 | 97,047.779 | 101,293.603 | 101,639.483 |
| .99 | Maximum | 1,605,394 | 3,197,905 | 3,448,738 | 96,690.669 | 97,058.690 | 101,277.378 | 101,645.399 |
| .95 | Current | 1,675,575 | 3,337,370 | 3,594,948 | 100,753.859 | 101,099.739 | 105,541.277 | 105,887.157 |
| .95 | Maximum | 1,673,754 | 3,333,752 | 3,591,155 | 100,738.174 | 101,106.194 | 105,520.382 | 105,888.402 |

At the nominal rate the maximum depth saves 1,729 tests and
10.169674 years at the quoted price. It costs 11.970822 extra
years under the higher screen price. The crossover occurs at
an 11.4831% increase in the late timed work with setup held fixed.
The current depth wins that stress comparison at all three rates.
At fixed depth a 1% reduction in assumed prime yield adds 951.41
years to regain comparable odds. The estimate includes the
[original reserves, proof and replays](gfn_discovery_grid_t4.md#price-and-supply)
and another day for sampling. The integration cost exceeds the
pilot cost in all six comparisons.

## Limit on savings from changing the order

The 17.20-year reduction is mainly a tighter bound on how expensive
the selected tests could be. We can bound the work saved by sorting
alone **for every possible outcome of the deeper screen** at equal
filled count and fixed prices.

Let H(i) be the sum of the first i job prices in increasing order
of physical bit length, and P(i) the sum of the i cheapest prices.
Use all 3,603,715 shallow survivors, breaking ties in row-major order.
For any common subset of deeper survivors, take its first m jobs by
height. Let i be the original height rank of the last of these jobs.
The first i jobs consist of those m jobs and i−m skipped jobs.
Combine those same skipped jobs with the cheapest m deep survivors.
They are disjoint, so the combined cost is at least P(i). Subtract
the two costs to cancel the skipped jobs. The savings on the m jobs
are at most H(i)−P(i). Empty selections give zero.

The largest gap over **every** i is 7,071,159,403.354516313544 ms
at i = 1,207,402. That is **0.224072 T4-years, or 81.85 T4-days**
rounded upward. At the nominal count on the full shallow set the
gap is 0.216205 T4-years. This second value describes a specific
list before further screening. The first is a uniform upper bound.
These comparisons use the same number of primary tests, rates,
per-job discounts and retry allowances. Differences in quota, block
shortages, reserve estimates or prime yield require separate checks.

## Survival calculation

There are 815,023 distinct five-sets with multiplicity at most 27.
The sums of squared and fourth multiplicities are 25,642,389 and
3,330,926,325. Restricting to any fixed prefix can only lower these
sums. The [fourth-moment upper bound](gfn_discovery_parity_grid.md#dependence-on-repeated-five-sets)
is 123,287,480,879,019.77 for the entire new pool, below the old
134,917,646,847,329.08 used for all prefixes.

Each in-range k is proposed with probability 1/(41k) after thinning.
Of 1,048,576 draws, 34,049 passed the probable-prime gate. For U
the Chernoff upper count at one rank, the harmonic estimate,
−log(1−1/k) ≤ 1/(k−1), k ≥ 2²⁰ and Jensen's inequality give a
conditional mean surviving fraction of at least exp(−41U/(2²⁰−1)).
The weakest of 22 bounds was .489347549 at rank 1,354,167 with
17,207 compatible signs and upper count 18,278. Using .48 leaves
50,000 expected spare positions at every cutoff. The previous
[shortage calculation](gfn_discovery_height_blocks.md#which-candidates-fit)
gives at most 1.821389 expected missing slots for 16 blocks and
1.935225 for 17. The .95 policy has only 8,767 shallow cells beyond
its last eligible rank.

Sharing the same proposals across ranks permits a union bound.
The combined sampling debit is 4 exp(−27) + exp(−25) + 22 exp(−32)
< 2.169 × 10⁻¹¹ assuming independent draws across proposals.
This concerns sampling error only. Survival assumes independent,
uniform higher coordinates after conditioning on the signs and
multiplier translations. The observed 42-bit mask supplies neither
deep outcomes nor prime frequencies.

## Reproduction

Run the [prefix calculation](gfn_discovery_prefix42.py) in the
project directory. The final M4 replay used 10.84 wall seconds,
10.53 CPU seconds and 366,100,480 peak resident bytes. The original
sample and price pass took 12.43 CPU seconds. All work was offline
on low-priority CPU threads with zero GPU use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_prefix42.py
~~~

A separate in-memory replay used the [reverse census](gfn_discovery_field_reverse.py),
34 fractional bits for the direct total-step logarithm of
C^(N−2)d²/(2 product(extra)), full-base Euler powers for all
34,049 × 22 signs and independent billing. It matched the ordered
cell digest, sign counts, six quotas and prices. Another pass
summed high and low 32-bit limbs separately and checked the two
reported prefix gaps using mixed and plain step counts. The two
checks used 11.95 and 9.28 CPU seconds, peaking below 347 MB.
The independent calculations ran from standard input. The saved
script checks the verified sorted cell digest and recomputes both
gaps by integer accumulation and limb sums.

## Equal-odds supply audit · December 22, 2026

The archived density comparisons preserve each density's own
earlier target. A separate check will use the nominal unrounded
delivery score for **all** rates. Test 1, .99, .95 and .94 at
322,930,246,719 windows. Report the two adjacent scores around
each crossing and reprice the selected counts. Keep the same
17 blocks or fewer, the 50,000 expected margin per prefix and
the previous moment and incident allowances.

At .94 the original rank formula allows at most 1,679,783 jobs,
which gives .4974440153 modeled delivery. Test whether the already
sampled final prefix of 3,594,948 rows can support a larger final
block. Use .489 as a conservative floor from the existing 22
simultaneous bounds. Reuse only those ranks, with no added draws.
Use one test count per 100,000-slot block, keeping earlier block
limits intact. For the last partial block take the smallest sampled
rank that fits the margin and follows all prior ranks. Compare
with the historical quotas at their original limits. Treat these
as stress cases only. All calculations end at the 42-bit mask.

### Results at one common delivery target

The modeled post-screen prime frequency at nominal yield is about
1 in 2,274,945. At 1,591,069 primaries, the independent gross
probability is .503110681. Supply, recovery and delivery allowances
bring the modeled score to .500088989126348. The [audit](gfn_discovery_headroom42.py)
uses that unrounded score as its target. Probabilities concern
discovery and proof under the model. Publication time and competition
for priority fall outside the calculation.

| Relative yield | Fixed-quota odds | Matched primaries | Retry grants | Final rank | T4-years |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 50.008899% | 1,591,069 | 3,169,437 | 3,415,292 | 95,750.464 |
| .99 | 49.660167% | 1,607,142 | 3,201,378 | 3,448,738 | 96,701.956 |
| .95 | 48.240593% | 1,674,815 | 3,335,860 | 3,591,155 | 100,708.803 |
| .94 | 47.879451% | 1,692,633 | 3,371,268 | 3,591,155 | 101,763.626 |

The prior .95 schedule delivered .500246837910491. Its 1,675,575
jobs exceed this target's crossing by 760. The previous .99 schedule
falls one test short. The .95 matched cost falls by 45.056812
T4-years including the tighter final rank. At nominal density the
0.020993-year change tightens the accounting for the same quota.
Keep the established nominal projection of **95,750.485438**
T4-years for timing decisions.

At rank 3,591,155, using the joint lower mean .489 gives 1,756,074.795
expected survivors under the screen model. Subtracting 50,000
leaves enough mean capacity for both larger quotas. The earlier
rank 3,452,378 falls short. At .94 this changes the conclusion
drawn from the .48 rank formula. Actual capacity still depends on
the deeper screen. The per-prefix fourth-moment and incident
allowances are included throughout.

The .95 scores just below and at the crossing are .500088973969809
and .500089181445578. For .94 they are .500088787160978 and
.500088992448089. A separate calculation with backward recovery
weights recovered both crossings and bounded the prices from the
previous final-block sums to 100,708.64–100,708.89 and
101,762.63–101,763.88. Run `python -B gfn_discovery_headroom42.py`
in the offline environment above. The low-priority M4 run took
9.21 CPU seconds and 365,903,872 bytes peak RSS.

## Dependence on sustained throughput · December 22, 2026

### Check before repricing the intervals

The existing price assigns 88.49% of the total to full mixed
intervals. After checking that a tie against the historical
generalized Fermat bill is near 6.45 ms per mixed step, check
how much of the cumulative saving survives weaker transfer of
the measured arithmetic advantage. Vary just the time for
the same 196,978 intervals of 1,584 steps per primary. Leave
all other prices, supply assumptions and quotas fixed. Test
the historical mixed rate, the midpoint between that rate and
the current allowance, and the current allowance. Require a
direct rebuild of both bills and agreement with the aggregate
change to six decimal places in years. Check the zero and
10% saving crossings. Also use a 1% yield shortfall at fixed
quota as a distinct probability sensitivity.

Compare the two archived short K timings at the same offsets.
Check whether the files record equal work. A comparison between
assignments cannot establish relative performance of different
algorithms. Keep the published rates for planning. Use a single
low-priority offline thread and the 42-bit inventory only.

### Result of the throughput check

The [earlier schedule](gfn_discovery_survival.md#joint-support-and-revised-50-price)
used 1,562,267 primaries and scored .500088382620094.
The present schedule uses **28,802 more primaries** (+1.84%)
and scores .500088989126348. The [model](gfn_discovery_height_blocks.py)
gives .500088333898436 at 1,591,066 and .500088552307836
at 1,591,067, so the current allowance includes two jobs beyond
that earlier target's crossing. With a 1% relative reduction in
yield the full quota scores .496601673629586.

At fixed quota there are 1,591,069 × 196,978 × 1,584 =
496,434,453,739,488 affected steps. The estimated T4-years
at t milliseconds per eligible step are

~~~text
95,750.48543820692 + 15,731.05856400639 × (t − 5.386190571241010).
~~~

Each primary carries the same step count. Changing this one
rate leaves all rank differences and the difference between
the two bills invariant. The retry costs use their own rates.
The [old V rate](gfn_aligned_octet_price.py) supplies the slow
endpoint of this sensitivity test. Keep the earlier V budget
at 112,524.691365 years throughout.

| Assumed mixed ms per step | Modeled T4-years | Reduction vs V |
| ---: | ---: | ---: |
| 5.386190571 | 95,750.485438 | 14.907133% |
| 5.933139635 | 104,354.573194 | 7.260734% |
| 6.480088699 | 112,958.660949 | −0.385666% |

A 10% total reduction needs t at most 5.737199168 ms.
The tie is at 6.452501898 ms. The slow endpoint gives an
overrun of about 434 T4-years even with the newer prices
retained on all other work. These are one-variable scenarios.
Actual [paired arithmetic trials](gfn_discovery_ordinary.md#combined-estimate-at-modeled-50-discovery-odds)
favored the newer design on short intervals.

I checked both report digests and matched the logged device type,
initial state identifiers, K register limits, interval offsets,
step counts, triple counts, restart points and endpoint checks.
For each report sum the GPU field of the six `TIMED r K` lines
for r from 2 through 7. Divide by 9,504 steps. The
[first trial](gfn_discovery_signed_middle.md#receipt-and-reproduction)
gives 37,810.289062 ms, or 3.978355331 ms/step. The
[second trial](gfn_discovery_resident.md#receipt-and-replay)
gives 32,753.883301 ms, or 3.446326105 ms/step. The differences
by group ranged from 12.71% to 14.69% lower in the second
assignment, 13.373095% lower overall. Each trial used two draws
per scored block. The trial partners differed. This variation
in absolute times cannot be deducted from a paired speedup.

For reproduction in the [offline environment](gfn_discovery_full_trits.md#reproduction),
the following recalculates the charges at the three rates.
The full check also rebuilt both bills at ±0.0000000001 ms
around each crossing, and verified the direction in every case.

~~~python
from decimal import Decimal as D, getcontext
from unittest.mock import patch
from gfn_discovery_resident_price import (
    PREFIXES, STEPS, WINDOWS, baseline, blocks, prefix,
)

getcontext().prec = 60
case, bills = baseline(D(1))
score, grants = blocks.delivery(case.jobs, D(1), WINDOWS)
assert grants == case.starts
work = [blocks.amount(key, case.jobs) for key in PREFIXES[D(1)][:2]]
k, plain = blocks.K_RATES
v = blocks.parity.MIXED
for rate in (k, (v+k)/2, v):
    with patch.object(blocks, "K_RATES", (rate, plain)):
        total = prefix.costs(D(1), WINDOWS, case.jobs, grants, score, work, True)[0]
    change = case.jobs * STEPS[0] * (rate-k) / 31557600000
    assert abs(total-max(bills)-change) < D("1e-40")
    print(rate, round(total, 6))
~~~

The yield replay, full rate check and raw receipt comparison
used 1.97 M4 CPU seconds combined, peak RSS 78,495,744 bytes.
Keep the historical throughput allowance and conditional budget.
