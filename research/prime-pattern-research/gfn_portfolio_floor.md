# What could merging the two screened candidate lists save?

## Question before the combined calculation · December 21, 2026

Use the December 20 Mersenne archive and the [shift-four
generalized Fermat campaign](gfn_joint_exposure.md#matching-the-earlier-scores).
Test whether changing the mix alone could save 5% against
either of the [two corresponding budgets](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds).
This cutoff is for assessing this route. Record smaller savings too.

For a fixed budget, compare independent-model exposures
h = −log(1 − p). For a price r in years per unit exposure, even
a fractional selection of arbitrarily many Mersenne rows can
reduce a straight-line bill by at most the sum of positive
differences r h minus row cost. Give the first fourteen by the
archived GIMPS ordering away for free, then use their total
probability and minimum steps to bound the rest. Extend to
the alternate Mertens model. Check the exceptional high-depth
and extra-effort subsets from the archived December 20
archive. Grant the faster measured time to every Mersenne
step and omit its setup, proof and verification.

Compare two GFN assumptions. First, keep the current price for
the whole target and prorate it exactly by exposure. Then grant
an unlimited supply at the most favorable nominal 83.322-bit
probability across the strip, the shortest core and cheapest
shift, with the per-job overhead of the quoted plan. Omit
screening, retry and fixed charges in this second case. Check
sensitivity to dropping the per-job overhead too. Compare both
models at the matched score and at 50%. Check the positive-part
inequality against exhaustive small menus. All conclusions
are conditional on the probability and price models.

## A bound for all mixtures at once

For target probability P let H = −log(1 − P). Give the GFN
pool unlimited supply at price r per unit of exposure. A
Mersenne job i costs cᵢ and contributes hᵢ. For any fractional
selection 0 ≤ xᵢ ≤ 1, the total price is at least

\[
 rH-\sum_i x_i(rh_i-c_i) \ \ge\
 rH-\sum_i\max(0,rh_i-c_i).
\]

If the Mersenne selection already overshoots H, the first
expression still underprices the actual work. A free block
of exposure A subtracts at most rA. The bound also applies to
adaptive choices on a path of misses under the same conditional
odds and a fixed budget. Expected compute with early stopping
is a different quantity.

Use the [December 20 replay](<../experiments/short-transform-332268407/race/common-power/folded-lucas/grid_inspector.md#projected-time>)
with the [two archived probability laws](<../experiments/short-transform-332268407/race/common-power/folded-lucas/grid_census.md#costs-and-assumptions>).
Use a common 31,557,600-second T4-year for both families. Round
the time per 4,096 Mersenne steps down to 27.401922130 seconds,
including on larger transforms. The first fourteen by GIMPS
exposure per remaining step have aggregate modeled probability
0.0006233%. Round up to u = 0.000006234 as a fraction.
Their aggregate exposure is at most A = u/(1 − u).
They require at least 14 × 332,192,807 − 19,575 steps. The
last selected efficiency cannot exceed their cost-weighted
average. Thus for every later row the years per unit exposure
under this law are at least **158,148.12**.

For the 4,880 entries with extra reported public effort the
lowest depth b is 76. The alternate probability multiplier
is at most exp(γ) γ · 76/75. Every GIMPS exposure is at most A
because even the largest later cost divided by 158,148.12 is
smaller. Applying p ≤ −log(1 − p) ≤ p/(1 − p) bounds the
exposure multiplier by 1.042. Grant the extra-effort members
of the first fourteen the entire free allowance A or 1.042A.
Also apply the later-row positive-part sum to all extra-effort
entries, which can only overcredit them.

For ordinary rows, use the archived depth directly under each
law. Even at 164,000 years per unit exposure, a depth up to
80 at the smallest exponent, or 99 from 450 million upward,
cannot save time. These checks grant the 19,575-step head start
to each extreme. The 6,377 remaining ordinary rows are a subset
of the 92,114 entries in the refreshed depth-77-and-up export.
The [calculation](gfn_portfolio_floor.py) verifies both export
digests and tests the bound by exhaustive half allocations
on 768 small menus.

## Results

The proportional model charges a fraction of each full
benchmark bill equal to the fraction of target exposure
assigned to the GFN family. This assumes linear scaling of
all reserves. The table gives upper bounds on the credit
from adding Mersenne tests at P = .500088250030704.

| GFN rate source | GIMPS credit, T4-years | Mertens credit, T4-years | Largest percentage |
| --- | ---: | ---: | ---: |
| Earlier paired | 11.087 | 28.769 | 0.02561% |
| Replicated ring | 14.477 | 33.896 | 0.02993% |

For a second calculation grant every GFN job the
[shortest core](gfn_symmetric_carry.md) of 332,192,433 steps
with the most favorable permitted plain suffix. Use shift
ten at the earlier paired rates and four at the replicated
rates. Give each job the [nominal short-width probability](gfn_aligned_supply.md#supply-and-cost-sensitivity)
rounded up using 1.781072418 × (83 + log₂ 1.25) / 332,192,806.
This is a specified density model for the observed screen.
Recompute the [per-job overhead](gfn_cell_budget.py) and round
it down to 51,851.49 seconds. Grant all GFN screening, retry
and fixed work for free. The following lower bills round
down to whole T4-years under the more favorable Mertens model.

| Core prices | Matched probability | 50% | 50% with per-job overhead also free |
| --- | ---: | ---: | ---: |
| Earlier paired | 107,349 | 107,322 | 104,781 |
| Replicated ring | 108,467 | 108,439 | 105,899 |

At exactly 50%, the modeled reduction is capped at 4.479%
and 4.258% respectively with the stated per-job charge.
Waiving that charge lets the bound cross 5%. Most of the
room comes from idealizing the GFN jobs. At the matched
target, changing the mix contributes at most 9.274 and
13.638 years in the second calculation. A change to measured
step costs, conditional yield, required proof or assumptions
about dependence would need a fresh comparison.

### Overhead sensitivity

At 50%, a per-job charge over 39,881.75 seconds for paired
or 34,681.30 seconds for ring suffices for this calculation
to exclude a 5% saving under the alternate Mersenne model.
At the matched score the crossings are 39,326.856 and
34,121.901 seconds. To invert the bound, hold the active set
of positive differences fixed and solve its linear equation,
then recompute that set. The recomputed bill was within
10⁻³⁰ year of the target in each case. The two prices a
hundredth of a second to either side bracketed the target.
The [4,625 seconds of setup](gfn_doubled_order.py) alone
cannot close the gap even if completely removed.

## Reproduction

Use the [project environment](gfn_joint_exposure.md#checks-and-reproduction)
and run `python -B gfn_portfolio_floor.py`. The archive reader uses
the saved PrimeNet reports and the prior top-fourteen summary.
The two-cohort calculation used 1.17 M4 CPU / 1.25 wall seconds,
peak RSS 115,474,432 bytes. A separate CSV reconstruction
and grouped arithmetic check used .18 CPU / .23 wall seconds,
peak 50,380,800 bytes. It agreed on the exception counts,
the 158,148.122176 rank bound, the 1.041777172 upper ratio
and the quoted credits and floors. The extended calculation
with the four threshold inversions took 1.11 CPU / 1.22
wall seconds and the independent threshold check .12 CPU /
.15 wall seconds. No GPU work or new labels.
