# Exact nominal prices across the 14 screening depths

[The replay](gfn_family_column_forty_cutoffs.py) uses the public
[42-bit prefix policy](gfn_discovery_prefix42.md) and the eligible
[complete spans](gfn_family_column_coverage.md). It retains K on
plain spans, the original retry rate and the original rank order.
Use the five-tuples returned by the sustained trial verifier as
`evaluate_runs(*samples)`. A run without arguments reproduces the
historical prices. For a sensitivity test supply an exact mixed rate
in milliseconds per step with `--rate` and optionally the four
setup, publication, restoration and redraw tariffs with `--fees`.

## Recovering the phase from the price

Let L = 2²⁰, t be the total step count and s the exponent of two in
the multiplier. For the old rates m and p in 10⁻¹² ms ticks, each
stored key equals

    k = (t − 332,000,000)m + (2sL − 1)(p − m).

The six shifts 1, 2, 3, 4, 5 and 9 give distinct residues modulo m.
Within each residue a single threshold at t = 317L separates the
two possible whole-span counts b. The replay checks all 12 counts
against the separate log-based calculation. At every deadline it
keeps the last eligible key in each class because all members of
that class receive exactly the same discount. Each class peak is
affine in the proposed mixed rate. Taking the maximum of up to
12 rational values gives the exact pilot price for each block.

## Why the distinct branch stays below the pilot

At the original staged rate, round each price upward by less than
one tick. At each increasing deadline select the most expensive
available unused jobs and remove them. An optimal list can take
those choices first. A missing choice can replace a lower-price
job, or swap with its position in a later block whose deadline
also admits the displaced job. The first 15 blocks are common to
all cutoffs. A single final partition evaluates all 14 remaining
counts at the same rank of 3,418,894.

The replay checks that the pilot exceeds the rounded distinct
ceiling at every depth, with its different setup and boundary fees.
Every historical pilot maximizer in this check has 298 or 299
mixed spans. Keeping that choice gives a feasible pilot witness
at any faster rate. Only 37,368 jobs in the final prefix can have
fewer than 306 such spans. Every distinct list of n jobs has at
least 306n − 8 × 37,368 mixed spans, strictly more than 299n.
The distinct ceiling therefore falls faster than the pilot
witness. Raising a common fee cannot increase the difference
max(5, x) − max(1, x) between the two boundary reserves.
These inequalities cover all positive faster mixed rates with
nondecreasing tariffs, including changes in the maximizing lists.

## Selecting the cutoff

For any two depths, the first 15 pilot blocks cancel. With fixed
tariffs, a rival with more jobs overtakes the winner precisely
when the final block's per-job maximum falls below the difference
in other charges divided by the extra jobs. Solve this inequality
for every class line. The smallest crossing rate among the lines
sets that rival's threshold. The largest rival threshold is the
first tie as the mixed rate falls. The comparison covers the 14
frozen quota and depth choices at nominal yield.

## Independent prediction at historical tariffs

The historical winner at 82.6875 bits has 1,582,313 primaries.
The 82.625-bit runner-up has 1,197 more. Subtracting the fixed
charges and dividing the price difference by 1,197 gives the
final per-job peak. The runner-up's published total of 93,924.768985
T4-years has a rounding allowance of half a millionth of a year.
This places the final job's length at 332,661,989.751 ± 2.419 steps.

The historical pilot winners all had s = 9, with nine blocks at
b = 316 and seven at b = 317. Subtracting these known terms from
the exact aggregate reveals the sum of step counts. Each block
except the last contributes a multiple of 100,000. Of the allowed
integer lengths only **332,661,989** gives the necessary residue
when multiplied by 82,313. The exact per-job peak predicts a tie
with 82.625 bits at **5.206467942268 ms** per mixed step, a
**1.648883248394%** reduction at historical fees. Even the largest
possible b = 316 job at s = 9 trails by over 1,179,450 ms at that
rate. The other shifts lose ground faster as the rate falls.

The small prediction uses only the published aggregates. The
full replay checks it against the phase keys and all class lines.

The replay computes screening, setup, recovery, proof and
verification charges directly. It checks its fixed-depth total
and any benefit from changing depths against the [separate
interval calculation](gfn_family_column_forty_price.py).

## Rate sweep · December 22, 2026

The 42-bit inventory replay with 3,603,715 keys reproduced
the earlier 93,923.732478852068 T4-year pilot and 93,913.879761904752
distinct branches. The smallest excess of pilot over the rounded
distinct ceiling across the 14 options was 9.747524402 years.
The 332,661,989-step prediction and first tie agreed exactly
with the full class calculation.

Hold fees, retry rates, plain arithmetic and candidate assumptions
at historical levels. The mixed rate applies only in eligible
intervals. For this sensitivity study move it from the validated
rate to zero. At each crossing solve the remaining line envelopes
again and require exact equality of winning costs. A plan with
fewer jobs cannot overtake the winner as the per-job rate falls,
since the common prefixes cancel and each final peak increases
strictly with the per-step rate. Equal job counts have a constant
cost difference. The following list therefore exhausts the depth
switches within this finite menu.

| Reduction in mixed time at tie | Next depth in bits | Primary quota |
| ---: | ---: | ---: |
| 1.648883% | 82.625 | 1,583,510 |
| 6.455431% | 82.5625 | 1,584,709 |
| 10.968071% | 82.5 | 1,585,909 |
| 15.444206% | 82.4375 | 1,587,112 |
| 19.567272% | 82.375 | 1,588,316 |
| 23.583593% | 82.3125 | 1,589,522 |
| 27.441780% | 82.25 | 1,590,730 |
| 29.603744% | 82.232432 | 1,591,069 |

| Hypothetical mixed time saved | Optimal T4-years | Extra T4-years saved by adjusting depth |
| ---: | ---: | ---: |
| 1% | 93,094.353140 | 0 |
| 2% | 92,264.833513 | 0.220716 |
| 5% | 89,775.634151 | 2.106549 |
| 10% | 85,626.246390 | 7.481481 |
| 25% | 73,162.132458 | 45.542546 |
| 50% | 52,345.397557 | 157.753867 |
| 90% | 19,034.844584 | 341.069111 |
| 100% | 10,707.206341 | 386.897922 |

Even free eligible mixed arithmetic leaves the plain steps, other
intervals, recovery, screening and verification in the model. The
last row is the minimum over the 14 policies if only that one cost
can decrease. It excludes changes to the prime yield, algorithm,
retry work, or any cost outside eligible mixed steps. This makes
a further standalone search for depth adjustments low priority.

Reproduce with the [single-thread setup](gfn_discovery_prefix42.md#reproduction)
and `python -B gfn_family_column_forty_cutoffs.py --sweep`. This run
used 10.97 user and .58 system seconds, 12.72 elapsed seconds and
370,524,160 bytes peak resident memory. The checks use the existing
42-bit inventory only.
