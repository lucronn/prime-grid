# Transfer of rounded signed arithmetic to search-list bases

## Protocol · December 21, 2026

The [rounded T4 pilot](gfn_rounded.md) gave a 1.557% time
reduction at two inputs of the form \(256D\). Test the
assumption that this gain holds for the actual odd products
on the first [shift-one cut](gfn_disjoint_grid.md) and the
seventh [shift-four cut](gfn_shift_four.md). Both have passed
the host transform check. Select them by list position before
any device timing or deep screening.

Test four first since it underlies the current lowest recent
price estimate. Use one free T4, a 285 s supervised cutoff
and the existing lease and release mechanism. Require a
successful first comparison before using the same allowance
on one. Benchmark a 1,584-step mixed transition and the
1,537-step plain control with the previous ABBA/BAAB slice
ordering. Start them at the common verified 28th step. Then
draw a new table, refresh, and advance the first trajectory
through the next 1,584 mixed steps with orders reversed.
This gives 4,705 timed steps per engine. The plain control
measures a separate path from the fork. Only the two mixed
transitions follow the actual exponent prefix.

Check both representations against the separate six-field
engine after each block and the initial verified powers
against GMP. Require all damage controls, no local storage
or spills, correctly weighted timings, identical schedules
and complete zero-balance receipts. Validate all 3,197
prefix bits by independent interval arithmetic. Require the
previous two-phase gates including over 1% saving under
actual and common peak preparation, and positive arithmetic
gain for both phases, halves and both execution orders.
Require the follow-on mixed transition to save time under
both charging rules, and over 1% overall under both rules.
Report all results including any failure.

Retain the worst absolute and relative phase prices from
the two earlier runs and the new measurements, treating
each new mixed transition separately. Keep the larger
preparation and export maxima, and use the same full price
calculation with unchanged probability and proof assumptions.
Check price sensitivity to individual blocks and slices.
A failed transfer test removes any validated claim for
the full search estimate. The short test can establish
checkpoint behavior and relative timings. Sustained
performance over a full job requires further evidence.

## Inputs and independent controls

For \(B=2^s d\), the [driver](gfn_grid_t4.py) advances
the leading bits of \(B^{2^{23}}/(2W)\) with witness three.
Each retained distinct prime r contributes its least power
at least \(2^{37}\) to W. At shift one retain every prime.
At shift four omit 11. These choices satisfy the elementary
order bound in the [certificate](gfn_order_remainders.md).
Use 3,712-bit outward integer bounds for the repeated
squares and division. The [replay](gfn_grid_timing.py)
uses directed MPFR at 3,328 bits. The seed consumes the
first one. Steps 1–28 consume the rest of the first
29-bit word. Both step-28 multipliers are one.

| Shift | Odd product | First 29 bits in hex | SHA-256 of all 3,197 bits as 800 lowercase hex characters |
| ---: | ---: | --- | --- |
| 4 | 55,826,137,939 | 1384FA3E | ffa0ae35f9f50092d3939f9ec71856b4b07f648760b749603eeaa2fd8c6d528d |
| 1 | 425,666,959,249 | 1113F088 | 61bcca9603813fbc40dd6dafc619ed21340b087316e809a23157514a566e2bec |

The [six-field reference](gfn_grid_quartet.py) divides by
the full 80-bit \(C=B^2\), carrying the low 16 bits across
five quotient pieces. The host validator constructs d² in
GMP, rebuilds the full modulus and checks divisibility
directly. The [divider tests](gfn_grid_quartet_test.py)
covered 42 quotient edges, 12,312 splits and 73,728 residue
comparisons including 1,155 corrections. Small GMP controls
use 32 digits. This run took 2.87 CPU / 3.30 wall seconds.

The two [host checks](gfn_grid_check.py) compiled the actual
generated headers with UBSan. Per input, 8,192 original lift
cases, 8,192 signed cases and 216 original repeated steps
passed. Each input also passed six exact exports covering
18,432 wide words and rejected 35 damaged images. M4 total
7.85 CPU / 9.89 wall seconds, peak RSS 175,456,256 bytes.
Both CUDA payloads passed a local Clang syntax check using
temporary CUDA declarations. Each payload contains 39 files.

The SHA-256 hashes of the sorted JSON source manifests were
`37ac2a61e18b88ece182440404af04d91fffc9244a84138cd4a0a3666c2ae38a`
for four and
`3e7469a56c92d63b23c62bf54c33596040ccb65e4d73a1619819ecd6cbcc7e60`
for one.

## Observed T4 results

Both physical trials passed the block, slice and continuation
criteria above. The opening column includes the first mixed
interval and the plain control. Each combined time includes
three preparations and the final export of each interval.
The check engine and additional inspection exports enter
the wall time only.

| Shift | Original ms | Rounded ms | Opening saved | Second mixed saved | Overall saved | Common peak saved | Block and slice wins |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 4 | 25,821.940461 | 25,551.892851 | 1.316293% | .576367% | 1.045807% | 1.044924% | 11/12 and 46/48 |
| 1 | 25,816.553866 | 25,516.493071 | 1.670682% | .306209% | 1.162281% | 1.161205% | 11/12 and 43/48 |
| Both | 51,638.494327 | 51,068.385922 | 1.492480% | .440014% | **1.104038%** | | 22/24 and 89/96 |

On the two mixed transitions alone the paired totals
were 35,593.448041 and 35,245.982888 ms, a .976205%
reduction. The two inputs had 796 and 789, then 784
and 800 tripled steps respectively. The real-list
timings including the plain control give 1.011164×.
Including the two earlier pilots gives 15,652 steps
per engine, 83,520.297794 vs 82,453.794485 ms,
1.276939% saved, 38/40 block and 152/160 slice wins.
These observations share four assignments. The slices
within a run are correlated.

The final shift-one mixed block took 6.4009265 ms per
original step and 6.4169822 per rounded step. Its rounded
time exceeded the control by .250834%. Across that
second mixed interval the original-first subset lost
.248996%, while the rounded-first subset saved .815400%.
For shift four the corresponding savings were .23721%
and .93177%. The first eight blocks passed both order
checks. The continuation criterion was the aggregate
under each of the two charging rules.

First to last mixed block times rose 26.64% and 27.83%
for the original and rounded paths at shift four, and
29.69% and 33.05% at shift one. The separate reference
also rose 21.30% and 24.19%. The runs measured a common
slowdown with an additional loss of relative advantage.
There was one assignment per input. These data cannot
identify a device cause or distinguish a steady-state
rate from a transient peak.

The [offline check](gfn_grid_timing.py) recovered the
prefix and tripling counts, checked the source manifests,
and reproduced all printed weighted means. A separate
calculation from the raw reports agreed with the timings.
Before the device comparisons, the extended parser
rejected 162 damaged continuations in addition to the
370 malformed cases tested on the shorter format.

## Receipts

| Shift | Build s | Trial s | Receipt s | Confirmed idle s | Meter checks | Estimated CU | Metered CU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 16.300 | 173.618 | 208.201 | 208.768 | 54 | .076548 | 0 |
| 1 | 17.481 | 177.469 | 206.045 | 426.723 | 67 | .156465 | 0 |

Both leases started and ended at zero balance. Peak
reported rate was 1.32 CU/hour. On shift one the runtime
was gone before the account meter went idle. The standard
release procedure closed the saved receipt after the
meter caught up. The upper cost estimate includes that
delay. The reports arrived within the 285 s limit.

* Four report SHA-256
  `602bc9e93ec99ec0bf560fa6edd99277c644e63138ebdafca6fa91d6c6cf6605`.
* One report SHA-256
  `023cb6aaccbbb08f4a4ee5da9bea5c2eeef8f3f2be42ec4b602bc8d04161c7ee`.

## Updated 50% cost projection

The [budget replay](gfn_rounded_budget.py) uses the
larger absolute peak or transferred rate in each phase
across all four inputs. Keep each four-block interval
separate. The final block of shift one sets the mixed
rate at **6.4169822 ms**. The plain rate is 6.07475039
ms. Retain 683 draws at 23.203218 ms plus 684 exports
at 7.853344 ms per interval, or 21.21948519 seconds.
This includes the maximum combined startup publication
as the ceiling for a single export.

| Scenario | Jobs | Historical T4-years | New T4-years |
| --- | ---: | ---: | ---: |
| Shift four, nominal | 1,653,856 | 114,396.698 | 117,292.666 |
| Shift four, adverse | 1,653,856 | 115,810.690 | 117,292.666 |
| Shift four, 99% of density | 1,670,641 | 115,537.094 | 118,461.854 |
| Shift one, nominal | 1,653,816 | 114,490.560 | 117,788.618 |
| Shift one, 99% of density | 1,670,546 | 115,628.859 | 118,960.321 |

Here a year is 31,557,600 seconds of T4 use. These
projections use the same distinct inventories of 3,717,087
and 3,814,565 shallow survivors respectively. They assume
adequate 79-bit supply, prime density, dependence and
incident laws, and sustained rates. Retain all screening,
terminal work, proof, independent verification, recovery
and audit costs. Shift four nominal includes 3,289,210
retries. The arithmetic changes have no estimated effect
on prime density.

Against the historical nominal shift-four tariff the
new estimate rises 2,895.968 years, 2.531514%, a
speed ratio of .975310×. The [pilot projection](gfn_rounded.md)
of 113,223.428 years therefore loses support. Adding the
worst second-half mean ratios, worst paired blocks or
worst individual slices gives 117,305.071, 117,351.122
and 117,487.188 years respectively. The earlier
[rectangular projections](gfn_rectangular_stream.md)
use the pilot calibration. No combined measurement has
established those prices.

A separate sensitivity raises the original mixed price
too, from 6.2248931 to 6.4009265 ms, retaining 6.1468673
ms for plain. This isolates the effect of both engines
slowing down. At historical boundary charges the original
then costs 117,141.344 years. The rounded path costs
151.322 years more. Using the same higher boundary charge
on both gives **117,183.784 vs 117,292.666** years,
an increase of 108.882 years or .092916%. The comparison
changes by 11.45735 years for every millisecond saved
in preparation on one path alone. These two gaps require
13.20740 and 9.50324 ms respectively. Both engines can
use [shorter random tables](gfn_grouped_draw.md), so
an equal saving on each leaves the comparison unchanged.

An independent calculation reproduced the nominal rates
and costs. These are peak-price stress calculations.
They show why the observed 1.104% does not establish a
sustained advantage. The next discriminating experiment
is a matched comparison after throughput stabilizes,
with the same table method in both engines, protected
boundaries and repeated timing orders.

## Offline reproduction

The last command checks all four receipts and reruns
the price and stress scenarios. The joint run took
1.10 CPU / 1.19 wall seconds, peak RSS 76,824,576 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_grid_quartet_test.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_grid_check.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rounded_budget.py --attempts 068a4f8c2f9a480fab1c01fbce3f509b 974d89758c774b3aab3c356c9d25d9b6 --grid ee5863cbe981492982b8a4ef570c8b1e 45b168fcaec44ff0902f03bc5f7c1d2b
~~~
