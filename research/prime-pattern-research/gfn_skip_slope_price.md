# Transferring paired interval times to the 32-way search

## Protocol · December 21, 2026

Keep the [compact row trial](gfn_skip_slope.md#build-and-timing-commands)
and its predeclared source, order, drift, replication and price gates.
Before collecting a row timing, add a second calculation with the
[inherited verifier](gfn_wave_dispatch.md#repricing-on-the-same-valuations).
Use the same inputs, order, width limits, original slow quota, recovery
law, scores and independent replay. Count a conversion on every revised
draw, including retries. Require the revised price to beat both frozen
and matched controls at both densities on each input and pooled. Show
the adjacent-pair stress separately.

* Recover both serial prices to six decimals. Test the earlier single
  [split receipt](gfn_ring_interval.md#first-uninterrupted-comparison-shift-one)
  as a positive control. Report it separately from the new worker.
* Cover both step-rate orders, both check-price orders, reversals of
  the combined price slope and both sides of the retained-length
  breakpoints. Compare against exhaustive short schedules. Check
  actual interval geometry, including both sides of span boundaries,
  short final pieces, rebalancing and shifts four through ten.
* Measure how much extra conversion time consumes the modeled saving,
  including at a uniform 1% rate reduction. Compare phase-specific
  improvements with identical paired time gains. These are sensitivities.
  Keep the previously measured step and boundary prices unless the
  full device and independent replication tests succeed.
* Evaluate a smaller slow-retry allowance separately only if it
  preserves all 26 delivery checkpoints under both alarm ceilings.
  Retain the existing allowance for all primary comparisons.

## Relative value of the two phases

At the reference rates, shaving a microsecond off a mixed step
saves 14.025751 nominal T4-years. A microsecond off plain saves
2.631238, a factor of 5.33 less. These local sensitivities include
the retries. The benchmark weights are nearly equal. The search
spends most of its steps in the mixed phase.

The following three hypothetical trials all save exactly 1% across
the 1,584 mixed and 1,537 plain steps at reference prices. Allocate
99%, a proportional share, or 1% of the saved time to mixed. Each
cell with two numbers gives nominal and .99 density. The last column
charges an illustrative 30 ms conversion on every new draw. A
negative saving means higher total cost.

| Reduction in mixed / plain step time | T4-years saved | Break-even conversion ms | T4-years saved at 30 ms |
| --- | ---: | ---: | ---: |
| 1.956532% / .020243% | 1,781.727 / 1,800.876 | 168.194 / 168.304 | 1,463.929 / 1,479.871 |
| 1% / 1% | 1,080.436 / 1,091.361 | 101.993 / 101.995 | 762.637 / 770.357 |
| .019763% / 2.004038% | 270.974 / 273.401 | 25.626 / 25.597 | −46.247 / −47.025 |

The 30 ms example shows why a 1% timing pass alone can reverse
after conversion. Keep the phase-specific rate and cost tests.
The local slopes per extra millisecond of draw or export are
10.593288 / 10.700162 and 10.609210 / 10.716245 T4-years.

## Archived shift-one split

The [independent rational parser](gfn_skip_slope_timing.py)
recovered 115,751.8629402 and 113,760.0233220 ms, 16/16 wins
and 1.720784% elapsed saving over 24,968 steps on each arm.
The original conservative tariff reproduced all six published
prices. The [inherited calculation](gfn_skip_slope_price.py)
then gives the following single-input projections in T4-years.

| Price | Nominal | .99 |
| --- | ---: | ---: |
| Serial control | 112,704.968230 | 113,828.111210 |
| Earlier split | 110,826.055613 | 111,929.631254 |
| Adjacent-pair stress | 111,156.571048 | 112,263.191137 |
| T4-years saved before stress | 1,878.912617 | 1,898.479956 |
| Percent saved | 1.667107 | 1.667848 |
| Speedup | 1.016954× | 1.016961× |

An independent 62-digit Decimal calculation extracted the same
phase rates from the pinned transcript and reproduced the revised
and stressed prices to nine decimal places. It also reproduced
the 1% sensitivities and break-even times by bisection. The split
engine has no input conversion. Its second shape is pending.
The compact parity row engine has no elapsed sample.

Both density assumptions keep the [32-way population](gfn_wave_quantile.md),
3.6 million initial survivors and 3,129,803 measured at 46 bits.
The modeled discovery-and-proof scores are .50008825006663 and
.50008846332360. They depend on deeper screening, the conditional
79-bit hazard and the incident model. The price extrapolates long
interval timings to shorter opening pieces, mixed-to-plain crossings,
tails and sustained execution. Those assumptions still need device
coverage.

## Pricing both orders

For length \(T\le C\), use the shared width guarantee
\(W=\max(0,G-(C-T)P)\) with \(P=320000000\). Let B be the sum of
shift minus one, \(3T\le B\le \min(9T,H)\). Initial mixed and
plain steps are \(324804230T-W-2^{23}B\) and
\(8388607T+2^{23}B\). No charge is reduced for the possibility
of finding a winner earlier than the paid quota.

Put \(Z=2^{20}\). For one job of length N and shift s,
the pure suffix has \(8sZ-1\) steps. The first 316 intervals
have Z steps and the mixed prefix ends within them. Rebalancing
can affect only the two pure tails. Thus the count of intervals
touching mixed arithmetic is
\(\lceil(N+1)/Z\rceil-8s\). Here \(316Z<N<318Z-1\).
Summing places the mixed count n between \(309T-8B\) and
\(310T-8B\). A straddling check always uses the mixed schedule.

With d and e in seconds for preparation including any conversion
and for export, the mixed, pure and tail charges are
\[
 m=57.710212359+662d+663e,\quad p=51.766796169+683d+684e,
 \quad t=58.055970836+683d+684e.
\]
The initial check charge is \(nm+(316T-n)p+2Tt\). Replace
24,906.123926344 seconds plus twice 79.275456026 per job,
retaining the old rounding allowance, setup and terminal work.
For step seconds x and y, the slope in B after maximizing over n
is \(2^{23}(y-x)-8(m-p)\). This can change sign while y still
exceeds x. Both check orders are needed since \(m-p\) also changes
sign as fees rise.

The retry pool J has a cap S on retries outside full mixed spans.
Charge the higher of all J at \(Zx+m\) and S at \(Zy+t\)
with the rest at \(Zx+m\), with the original 1.05 premium. This
covers a straddling interval since \(t\ge m,p\) and its arithmetic
is bounded by the slower full span. Replace the old 79.275456026
seconds inside the premium, retaining retry setup and slack.
Keep fixed, screening, four extra days, proof, audit and replay.

For each combination of endpoint choices the bill is affine in T
between \(C-G/P\) and \(H/9\) and on both outer pieces. Take
zero, C and the adjacent integers of both breakpoints. Represent
each resulting bill as its fixed cost plus four exact rational
coefficients times the measured fees. The maximum bounds all
retained lengths. For target seconds A, bill b at zero conversion
and charged draws D including the retry premium, the break-even
conversion is the minimum of \(1000(A-b)/D\) over the bills.
A nonpositive limit rules out a strict saving.

## Slow retry sensitivity

Only intervals outside the full mixed prefix need a slow ticket.
Their count is
\(\lceil N/Z\rceil-\lfloor(N+1)/Z\rfloor+8s\le1+8s\).
Tail rebalancing preserves the interval count. For a protected
prefix of at most k rows use \(9k+8B(k)\) with the already
[charged upper counts](gfn_wave_final.md#delivery-at-a-short-checkpoint)
\(B(k)=3k+\sum_a\min(k,U_a)\). At full length this gives
79,698,324 / 80,235,948 slow originals. Keep 287 reserved
starts, the 12,000 terminal pool, J and all fixed charges.
Use the earlier ceiling of slow originals times
\(\exp(.00622298)-1\), plus 10,000. S becomes 507,508 / 510,864.

The [256-bit replay](gfn_skip_slope_price_check.py) reran
the original margin test at both alarm ceilings. Even adding
the entire new slow Bernstein tail under an incident probability
raised by the full cubic overload cap uses less than \(10^{-39}\)
of the spare probability above \(2\cdot10^{-13}\) at all 26
checkpoints. Independent Decimal checks agree. The reduced S
saves only .714978 / .722747 T4-years at reference prices.
Keep the inherited S for primary comparisons.

## Reproduction

Use the same low-priority Python 3.12 environment as
[the 32-way price](gfn_wave_shared.md). The substantive checks
on a single M4 thread were as follows.

| Command suffix | CPU seconds | Wall seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| gfn_skip_slope_timing.py | .86 | .87 | 74,448,896 |
| gfn_skip_slope_price.py | 1.94 | 1.99 | 79,085,568 |
| gfn_skip_slope_price_check.py | 2.23 | 2.26 | 79,626,240 |

Both 194-line synthetic receipts rejected every single-line
replacement and the five field or elapsed corruptions per input.
The controls tested the 1% and 2% boundaries, order, slot and
half reversals, occupancy, cross-input maxima and high conversion
cost. The combined tests caught both a mismatched and an excessive
conversion charge. All 10,801 geometry cases passed. Direct sums
at every retained length, valuation, long-job count and retry
split on 17-job inputs matched the extreme bills for 120 price
and width combinations. Separate seeded differential checks of 24
timing schedules and 36 single or pooled prices used 2.17 M4 CPU
seconds. Pilots and independent review are additional. No GPU used.

For closed compact-row receipts run gfn_skip_slope_price.py with
the shift-one identifier, then with the same identifier followed
by --replication and the shift-four identifier. It requires the
supervised replay, checks the report digest again, compares the
independent rate calculations within \(10^{-45}\) ms and applies
both pricing tests individually and pooled.
