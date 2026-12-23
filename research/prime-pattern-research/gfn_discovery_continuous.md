# Continuous parity steps with live checkpoints

## Protocol before allocation · December 21, 2026

The [second T4 base](gfn_discovery_ordinary.md#grouped-t4-result--december-21-2026)
reached 424 consecutive steps. The [checkpoint pilot](gfn_discovery_boundary.md)
exercised synthetic inputs. Test the new arithmetic and protected
transitions together on the same 100,157,849-digit d = 538 candidate.
Removing short exits saves 47 per full mixed interval. At the
[older additive estimates](gfn_ring_materialization.md) of .319–.707
ms per exit this alone would reduce mixed time by .17–.39% at
5.4514 ms/step. A larger balance or launch effect would be valuable.
At nominal fixed costs each .01 ms per mixed step is worth about
169 T4-years in the [current projection](gfn_discovery_parity_siblings.md#budget-sanity-check).

* Start with the exact 28-step witness warmup from 3, deliberately
  publish it early, then run three full 1,584-step mixed intervals
  in sequence. This placement tests the dominant complete interval,
  whereas the proposed production span opens with a 1,552-step
  interval. Use positions 29 through 4,780 inclusive of the proof
  exponent with the leading bit at index 0. Check its 4,781 ASCII
  digits against outward integer and independent real arithmetic,
  the existing 1,217-bit prefix and the independently calculated
  digest 2713d42ec295211a9a2cdd56072e6af1434fcdde0d12d3f4869e53ba22398e13.
  The three intervals contain 799, 791 and 810 triples.
* Run the [ordinary twelve-plane transform](gfn_discovery_ordinary_check.cuh)
  from literal 3 before timing. Save reference states after steps
  28, 1,612, 3,196 and 4,780. Preserve one independent trajectory.
  Test two opposite initial wrap draws, all seven isolated damage
  controls and both kernel resource checks. Use the same 11-field
  transforms and checked conversions as before. Any arithmetic
  mismatch invalidates all timings.
* Compare the standard cadence S (48 connected calls of 33 steps)
  to F (one call of 1,584 steps). Each interval has a common
  outer CUDA event pair and a synchronized host clock. Avoid
  waiting for the host at short exits. Preserve four 396-step
  event measurements within S for sensitivity. Use S,F,F,S
  over four complete prefixes. Generate a fresh independent
  midpoint table per interval and pair. Both arms of a pair
  use that same table for the initial redraw and every step.
  Publish and check from all planes at warmup and each protected
  endpoint. Check a cold restore at the end of each prefix.
  The two later intervals start from the preceding computed state.
* Save the compact state including parity at every protected
  endpoint. Check every word and parity byte against its paired
  counterpart. After timing, compare both warmups, every distinct
  paired endpoint and the final cold states by GMP to the unscaled
  references at 2,097,152 positions. Include all measured intervals,
  log SM clocks and temperature at each boundary, charge fresh
  random generation once per redraw in both price scenarios,
  and separate diagnostic snapshot copies from runtime costs.
* For an exploratory fusion win require ≥1% lower pooled event
  time and positive event and wall savings in both orders. Require
  ≤2% first-to-second pair drift per arm and all timing-boundary
  temperatures at least 74 °C for stable hot timing. The six
  interval comparisons share two sets of draws on one device.
  A favorable result requires a new matched replication.
* Stress the existing nominal, .99 and .95 schedules with the
  maximum of historical and observed S peaks for export, import
  and redraw. Also show a separate adverse case raising the mixed
  rate to at least the slowest S 396-step event rate or S full
  interval host rate. Preserve the priced plain rate, billing
  floors, retry and incident assumptions, proof and all other
  charges. Report savings vs fixed nominal V and whether 10%
  survives. This single-base mixed experiment can challenge the
  budget. It earns zero downward adjustment without controls
  for V and both phases.
* Use one low-priority Mac thread and one free T4 when idle,
  with existing meter, watchdog, release and 720-second work
  guards. The ordinary trajectory alone moves roughly 53 TB.
  At 100 GB/s this takes about 526 s. The four timed prefixes
  require about 104 s at budgeted rates. Preserve failed runs.
  The 42-bit screening band stays reserved.

### Additional verification-cost sensitivity fixed before receipt

The [budget](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold)
funds 164 independent ordinary replays. Its implementation uses
precomputed powers and a 12-bit window. The independent engine
in this trial instead folds the optional multiplication by 3
into every digit split. It uses simpler transforms and needs
no window products. Check the cost if all 164 replays used that
specific implementation, taking the slowest full 1,584-step
reference wall mean r (ms/step) and retaining 8,225 seconds
setup, 1.10 loading and three terminal copies at 23.362664 s.
Report the extra charge in all three adverse cases as

~~~text
164 max(0, 8225 + 1.10 (332824911 r / 1000 + 3 × 23.362664)
           − 2915382.957011) / 31557600 T4-years.
~~~

This sensitivity was added after launch during the first
trial stage, before receiving any timings. Keep the original
timing gate and primary historical comparison. The short
reference workload covers one base and one phase.

## Implementation and offline checks

Let C = 538 S, n = 2²¹, D = 2 S² 269⁵. For the exponent
Cⁿ/D the leading bit is at offset 332,716,829 from the right.
The [generator](gfn_discovery_continuous_t4.py) encloses Cⁿ by
squaring C 21 times, retaining 4,909 significant binary places
and rounding outwards after every square. Applying the final
power of two and dividing by D gives the same leading integer
at both ends. The [reader](gfn_discovery_continuous_receipt.py)
repeats the calculation with two MPFR roundings of the full
power at 4,973 bits. A separate integer enclosure carried
9,660 bits and independently checked the expansion
2^(n−1) (269 S)^(n−5) S³ by directed decimal arithmetic.
All three methods agree.

The [CUDA unit](gfn_discovery_continuous.cu) uses the registered
ordinary and protected payloads. It keeps their square kernels,
signed CRT weights, parity mapping, reverse checks, witness
and negative controls. Preparation reads the extended exponent.
The two implementations consume it independently. One reads
bits during the reference steps. The other converts each
1,584-bit substring to a sequence of multipliers by 1 or 3.
There are 18 triples before the first protected transition
and 2,400 across the next three.

For each prefix the initial signed warm state is published
to all twelve ordinary planes. A fresh table of 2,097,152
13-bit midpoints is used to redraw the last verified state
into disjoint memory. Each step transfers ownership of the
parity bytes. The even interval length must return ownership
to the original plane. Swapping the completed and preceding
image pointers allows the publisher to check the completed
arithmetic before another draw. The next interval takes its
data directly from that checked state. The two arms of a
pair share draw values. The two pairs start from the opposite
warm wraps and use independently generated tables.

The complete [26-source manifest](gfn_discovery_continuous_t4.py)
is `7fa3974f55a315f6c54805e2d3a65a3d1a81cee1367495b1c494675a47d6af1b`.
The isolated worker reconstructed its file list, identity and
build command. Clang compiled all 20 device entries for sm_75,
including the two cooperative kernels at 2,608 PTX instructions
each. The receipt fixture accepted the expected schedule,
rejected eleven damaged transcripts, and rejected a cold run
and a loss on timing. The [cost audit](gfn_discovery_continuous_cost.py)
reproduced the prior budgets and synthetic adverse charges.

While the T4 ran, a small-ring check used the archived header
and [GMP host harness](gfn_discovery_ordinary_host.cpp) at
n = 32. After the warmup continue the same chain for i = 29
through 4,780 using the archived exponent character at i. At
every i = 28+1,584b check against a direct GMP power whose
exponent consists of the first i+1 characters. All 1,835,520
residues agreed with direct convolution and all four direct
powers matched. The 8,192 prior carry controls passed under
undefined-behavior sanitization.

## Connected T4 result

**4,780 consecutive steps verified.** The ordinary engine ran
from 3 through every scheduled multiplier, taking 202.399398 s.
Both warm images, all six paired endpoints and all four cold
restores agreed with the corresponding full-width GMP comparison.
For both sets of draws, the two exit schedules agreed in every
one of the 23,068,672 signed words and 2,097,152 parity bytes at
each endpoint. This checks 11.27 times the previous consecutive
prefix and .00143666% of the 332,716,829 steps on this input.
The four timed paths repeat the same exponent prefix. The
candidate remains unresolved.

### Timing

The two arms ran 9,504 timed mixed steps each. F won six of
six interval comparisons. The event saving was **1.051211%**.
Including host wall time, checked warm publication, random
generation, redraws, all three checked exports and a final
cold import per pass, F saved **1.044151%**. These totals
exclude snapshot copies, warmup computation and the reference
audits. Each pair pays the same generation charge for each
shared table.

| Timing | S ms/step | F ms/step | Time saved |
| --- | ---: | ---: | ---: |
| GPU, S then F | 3.463273277 | 3.427570176 | 1.030906% |
| GPU, F then S | 3.445861406 | 3.408934930 | 1.071618% |
| GPU, pooled | 3.454567341 | 3.418252553 | 1.051211% |
| Host, S then F | 3.463198480 | 3.427497602 | 1.030864% |
| Host, F then S | 3.445786718 | 3.408860363 | 1.071638% |
| Host plus checks, pooled | 3.472615696 | 3.436356334 | 1.044151% |

Every boundary read 77 °C. The recorded SM clocks ranged from
765 to 1,440 MHz. Two readings above 795 MHz came at entry after
the per-pair draw preparation. Absolute event drift was .502758%
for S and .543687% for F. Host drift was .502765% and .543756%.
The [independent audit](#receipt-and-reproduction) confirmed
the exploratory decision.

The GPU totals were 32,832.208009 and 32,487.072266 ms. Their
difference divided by the 282 fewer intermediate exits gives
1.223886 ms per removed exit, including rewiring the launches.
This exceeds the simple additive expectation. The 1% gate has
only .051211 percentage points of margin. S alone recorded
three extra intermediate event markers per interval. A mean
effect of (32832.208009 − 32487.072266/.99)/18 = .943528 ms
per marker would put the observed saving exactly at 1%.
A direct control with identical event counts on both paths
can resolve this. Clock changes, correlated intervals, the
single base and single device also limit transfer.

## Conditional 50% budget

The maximum S export, import and redraw times were 6.677260,
8.737077 and 26.891851 ms. The redraw includes 23.050214 ms
of host generation plus 3.841637 ms of checked device work.
F peaked at 6.824372, 8.842411 and 27.069290 ms. Retain S
for pricing and combine its peaks with the [historical maxima](gfn_discovery_boundary.md#cost-at-fixed-nominal-v).
The charged pilot export still has .076746 ms excess.
The new redraw excess is 26.891851 − 23.203218 − 1 =
2.688633 ms. Charge this 683 times per span, using
318 J + 1.05 A spans for J primary tests and A retry grants.
This raises the nominal cost by 29.801875 T4-years. No
additional charge applies to the 5 ms integration allowance.

The maximum S quarter and full-interval host readings were
3.476603806 and 3.466867678 ms per step respectively. The
historical mixed rate of 5.451383687508 ms exceeds both, so the
adverse rate calculation returns the same cost as the checkpoint
adjustment alone. Plain time remains 5.423939039535 ms.
The [cost reader](gfn_discovery_continuous_cost.py) charges the
largest primary mixed count 330,727,760, minimum plain count
2,097,151 and slower phase for retries. The pilot starts higher
than the distinct integration bill and its slope bounds any
distinct list as the mixed rate increases.

| Assumed R density | T4-years | Saving vs fixed V | Speedup | Mixed ms at 10% saving | Mixed ms at tie |
| --- | ---: | ---: | ---: | ---: | ---: |
| Nominal | 99,215.691838 | 11.827626% | 1.134142× | 5.573220 | 6.239857 |
| .99 | 100,183.012247 | 10.967974% | 1.123191× | 5.515267 | 6.175237 |
| .95 with greater supply | 104,302.202337 | 7.307275% | 1.078833× | Below 10% at floor | 5.913942 |

The V baseline costs 112,524.691365 T4-years. The [.95 case](gfn_discovery_parity_inventory.md#conditional-supply-after-the-measured-cut)
requires the 1,700,000 conditional deep mean and 1,685,000 funded
positions. The budgets include screening, checks, retries, recovery,
proof and independent verification. Actual prime density, deep
survival, incident rates, durable storage and sustained throughput
remain open. The experiment awards zero price reduction to F.

### Independent verification sensitivity

The slowest of the three full ordinary intervals took 67,118.961061
ms, or 42.373081478 ms/step. Each complete independent replay
would cost 15,521,400.875638 s with this implementation at that
rate. Replacing all 164 planned windowed replays at that price
adds 65.511539 T4-years. These are alternate budgets.

| R density | T4-years with tested verifier | Saving vs V |
| --- | ---: | ---: |
| Nominal | 99,281.203377 | 11.769406% |
| .99 | 100,248.523785 | 10.909754% |
| .95 with greater supply | 104,367.713876 | 7.249056% |

## Receipt and reproduction

The [report](<../experiments/short-transform-332268407/race/cuda-gfn-discovery-continuous-538/4e517655dac9435b94958a3de5499e53/report.json>)
has SHA-256 `aaebf2670df721f8f27767d5bebc8ef6e6e77cba1c299d09dca368c7e90f946c`.
The independent reader verified all 26 file hashes, reconstructed
the exponent by factored integer intervals, read all 79 records
and reproduced timings, selection of maxima and charges. Repricing
from the printed prior totals agreed within one unit of the last
decimal place. The tables use unrounded underlying prices.

A single free T4 built in 14.256 s and ran for 313.761 s.
The receipt arrived at 340.317 s. The first release loop timed
out while account usage lagged. The assignment listing reached
zero before the aggregate count. Reconciliation under the same
run lock completed at 472.607 s. All 112 meter checks (local file `budget.json`)
passed, peak 1.32 CU/hour, .173289 CU elapsed equivalent and
zero metered units. A fresh read confirmed zero assignments
and zero rate.

| Single-thread low-priority M4 activity | CPU s | Wall s | Peak bytes |
| --- | ---: | ---: | ---: |
| Worker and Clang preflight | 3.06 | 3.51 | 194,281,472 |
| Original fixture and negative controls | 1.10 | 1.36 | 82,018,304 |
| Cost stress self-check | 4.79 | 5.04 | 172,392,448 |
| Supervised controller including first release | 44.06 | 411.62 | 130,564,096 |
| Additional release reconciliation | .79 | 52.58 | 85,753,856 |
| Short-ring GMP check | 1.81 | 2.35 | 145,326,080 |
| Fixture including verifier sensitivity | .88 | 1.00 | 81,657,856 |
| Independent raw timing read | .07 | .09 | 18,415,616 |
| Offline receipt verification | 4.96 | 5.15 | 176,701,440 |

Use the [low-priority prefix](gfn_discovery_survival.md#reproduction-and-resources)
with these offline commands.

~~~text
gfn_discovery_continuous_t4.py
gfn_discovery_continuous_receipt.py
gfn_discovery_continuous_cost.py
gfn_discovery_continuous_t4.py --verify 4e517655dac9435b94958a3de5499e53
~~~

The next test should equalize event markers and reverse which
arm runs first, while keeping checked draws and paired inputs.
A campaign adjustment would additionally require the plain
phase and a matched V measurement.
