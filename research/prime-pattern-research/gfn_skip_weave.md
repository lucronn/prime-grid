# A common scratch-row permutation for the two column passes

## Protocol · December 21, 2026

The [original address lower bound](gfn_skip_wings_address.md#global-memory-and-address-cost)
for fixed logical storage requires four bases on inverse
stores and two on forward loads. Test a single 512-row
permutation of each narrow field in the [separate wait
schedule](gfn_skip_signal.md). Keep the wide image, parity,
draws, roots, signed values, ownership and slot order.
Charge all address calculations in the carry and held tile.

* For a four-bit digit i let g(i) be i XOR 5 when bit one is
  set, i otherwise. Apply g to the high four bits of a row.
  If row bit 4 is set, XOR the result's high four bits with
  5 for the inverse design or 7 for the forward design.
  Predict one base on the named side and two on the other,
  saving three in total. Verify both physical sides, held
  predecessors, wrap, in-place writes and request sectors.
* Compile both designs on sm_75 at the two benchmark bases
  and multipliers. Count first-poll direct visits including
  carry, boot, controls, middle and intervals. Three fewer
  pointer calculations worth three to six sites apiece at
  45,056 warp visits would give 0.26–0.51% gross per square.
  Require lower aggregate than 157,761,960 visits, zero
  spills and the previous occupancy for promotion. Check
  instruction order and retry costs. Test the best passing
  layout against the signed full-pitch GMP oracle, including
  delayed release and nonuniform progress. Keep separate
  hardware timing and transfer gates.

## Selected layout

Choose the inverse-aligned design for the next free T4 pair.
The [permutation and lower bound](gfn_skip_weave_map.md)
halve the number of distinct base-address patterns from
six to three. The lower bound assumes an injective common
row map, the existing assignment of registers to instructions,
both halves active and one vector base plus scalar offsets.
It applies even if both directions can share a base.

Let h be bit 4 of the row. For inverse bias 5, XOR row
bits 5 and 7 with the XOR of bits 4 and 6. That operation
permutes the 32 groups of 16 rows and leaves the position
inside each group intact. The inverse high digit becomes
g(i) for both halves. The forward high digit is g(i) XOR
2h. The [generator](gfn_skip_weave.py) also implements the
opposite choice by applying a further XOR of h into bit 6.

The carry reads and writes the same permuted row within
each slot, retaining its logical indices for the roots,
edge, draws and parity. Determine each wrapped predecessor
in logical order before mapping the row. Applying the
permutation before subtracting the predecessor changes 56
reads per field. The [address replay](gfn_skip_weave_map.py)
checked both layouts, all 11,264 bootstrap words and five
damaged maps per layout. The 11,539,968 modeled narrow
sector requests per step agree across the three layouts.

## Arithmetic and instruction counts

The [joined replay](gfn_skip_signal_join.py) tested the
inverse design with shifts one and four, multipliers one
and three and the fixed roles' withheld release and variable
block scheduling. All 92,274,688 signed words and 8,388,608
parities matched the full-pitch and GMP reference. No floors
were adjacent. Per grid there were 9,640 releases and 182,600
acquired words. The host polls, later generations and recovery
matched the [prior separate cases](gfn_skip_signal.md#correctness-and-counterexamples).

The [native counts](gfn_skip_weave_counts.md) on both
radices and multipliers include initialization, dispatch
and the middle. Under immediate success, the inverse map
reduces aggregate direct warp instruction visits from
157,761,960 to **156,153,352** per internal step, down
1.01964%. The forward map gives 156,908,744, down 0.54082%.
The largest change comes from saving 34 visits on each
regular inverse. The compiler moves the carry's row
selection out of its inner loop. Both layouts retained
64 registers, 32 KiB shared per 512-thread pipeline block
and zero spills. A uniform additional failed poll adds
145,896 visits. Twelve such extra rounds erase the inverse
design's advantage over a first-success fixed schedule.

For an interval of n steps use (n−1) times the internal
price plus 158,038,725 ordinary exit visits. The comparison
to V includes all earlier revisions. It omits grid-sync
bodies, launches, memory latency and unsuccessful polls.

| Interval | Original V | Fixed separate | Inverse map | Saved vs V |
| --- | ---: | ---: | ---: | ---: |
| 1,584 mixed one | 375,056,038,618 | 249,895,221,405 | 247,348,794,941 | 34.050177% |
| 1,584 mixed four | 375,055,906,512 | 249,895,221,405 | 247,348,794,941 | 34.050153% |
| 1,537 plain | 363,927,242,000 | 242,480,409,285 | 240,009,587,397 | 34.050118% |

The [critical-path check](gfn_skip_weave_critical.md) found
a 3.73494% shorter path under equal instruction prices and
0.92654–1.94052% lower maximum assigned work across 352
matched two-block placements. These measures use different
denominators. The carry becomes the slowest ordinary block.
At a 5% carry surcharge the path benefit drops to 0.0131%
and 254 placements lose. Eight additional uniform failed
polls give the first placement losses against the old
first-success path. Timing under load is decisive.

## Worker and allocation

The prior [fixed-role comparison](gfn_skip_signal_t4.py)
was requested on December 21 at 20:25:26 UTC. Attempt
413b792aa5544f46be1c72a645d1907e matched all 73 archived
sources. Colab returned Service Unavailable before assignment.
The supervisor closed at 20:26:30 UTC after 64.34 seconds.
Initial, release and subsequent meters each showed zero
assignments, hourly rate and balance. Metered charge was
zero CU. The elapsed ceiling estimate of 0.02359229 CU
covers the request and reconciliation. It produced no timing
report. This request used the prior algorithm.

The [new paired worker](gfn_skip_weave_t4.py) uses the
inverse-aligned map against V. Its [reader](gfn_skip_weave_replay.py)
requires the [existing timing and price tests](gfn_skip_held.md#t4-timing-and-release).
It pins 74 files per shift, with the following digests in
order one and four.

~~~text
876c0ba0a7615f7196499a68b749d46e83e562083cad0e98a2312516dae8ebd2
4c0037ae43bd377d5d17ff604d790c01a562ec03034aa6994443a52e2f880e35
~~~

The integrated builds matched the 11,568 control and 9,232
revised sites, including exact comparison of all seven
revised kernels with their standalone bodies. All 23 audited
kernels were spill-free. Three other kernels in each 54-kernel
binary reported spills. For each shift the replay checked 48
restores, 24 parity restores, seven restart mutations, conversion
and refresh of 2,097,152 digits, 18 launch traces and seven
launch mutations. The synthetic timing tests rejected 248
changed reports per shift, including use of the prior marker.

## Campaign sensitivity

Reconstruct both [wider lists](gfn_wave_late_signs.md#results-at-the-same-modeled-odds)
and the [serial prices with scale and receipt I/O](gfn_skip_signal_scale.md#combined-sensitivity-with-protected-recovery-records).
The 1,562,424 and 1,578,221 jobs give conditional discovery
and proof scores of 50.008836246% and 50.008867697%. The
3.6 million products have 3,129,803 observed 46-bit survivors.
At least 1,673,666.78 survivors are expected at the wider cut
under the model. Later survival, the 79-bit prime hazard,
fresh columns, thinning, loss and incident ceilings and
delivery remain assumptions. Retain proof, independent
replay, audit, terminal corrections, all screen, dispatch,
conversion and recovery charges. Keep serial host setup.

Change both step prices by a common factor and recompute
the maximum over every [admissible price vertex](gfn_skip_slope_price.py).
Adjust the credit for short attempts by the same factor.
For the tested range the result is affine in the factor.
The nominal step component is 107,220.353782 T4-years,
leaving 5,304.525818 years of other charges. Locally one
microsecond saved on the mixed steps is worth 13.908677
T4-years and on plain steps 2.621330. The reference
comparison is 112,704.968230 / 113,828.111210 T4-years.

| Relative step time | Nominal T4-years | .99 T4-years | Nominal saved vs reference |
| --- | ---: | ---: | ---: |
| 1.01 | 113597.083138 | 114725.256598 | −0.791549% |
| 1 | 112524.879600 | 113642.206628 | 0.159788% |
| .99 | 111452.676062 | 112559.156657 | 1.111124% |
| .95 | 107163.861911 | 108226.956774 | 4.916470% |
| .90 | 101802.844222 | 102811.706921 | 9.673153% |

A slowdown of 0.167961% / 0.171649% uses the entire
margin over the respective controls. A 1% time saving
on both step types would remove 1,072.203538 / 1,083.049971
T4-years from the current serial scenarios. These are
sensitivity calculations. The new layout receives zero
elapsed credit. The paired worker's original campaign
gate and this wider-price sensitivity have separate lists.

## Reproduction

Use the [single-thread host prefix and guest workflow](gfn_skip_signal.md#reproduction-and-costs).
Create a fresh /tmp/workers and stage /tmp/weave.

~~~text
gfn_skip_weave_map.py
gfn_skip_weave.py --stage /tmp/weave
gfn_skip_weave.py --join inverse
gfn_skip_weave_replay.py --stage /tmp/workers
~~~

In the one-CPU Debian 13 ARM64 guest, unpack the seven
CUDA archives verified against the [pinned manifest](gfn_direct_sass.md#reproduction).
Use the following standalone build.

~~~python
from pathlib import Path
from gfn_skip_scale_sass import compile_all

names = [f"{arm}_{p}" for arm in ("inverse", "forward") for p in ("one", "four")]
compile_all(Path("/tmp/weave"), Path("/tmp/gfn-cuda"), expected=names)
~~~

Build both [integrated packages](gfn_skip_interval.md#reproduction-and-resources)
and bring both trees back to the host. The standalone
source and binary digest is
109440f197cc251d31030ba7e9fa168c0af95363f9f1cdb86fd929a17cba014b.

~~~text
gfn_skip_weave.py --check /tmp/weave
gfn_skip_weave_counts.py /tmp/weave
gfn_skip_weave_critical.py
gfn_skip_weave_replay.py --audit /tmp/workers /tmp/weave
gfn_skip_weave_replay.py --replay /tmp/workers
gfn_skip_weave_replay.py --controls /tmp/workers
~~~

For the fixed-list price check use the same host prefix.

~~~python
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from flint import ctx

import gfn_wave_late_signs as late
import gfn_wave_bisect_price as split
from gfn_wave_sum import extra, fifth, shared, coefficients, pair_bound, Combined, POINTS

getcontext().prec = 60
ctx.prec = 224
exact = fifth.exact
mixed, plain, draw, export = exact.REFERENCE
assert F(split.FAST)*1000 == mixed and F(split.SLOW)*1000 == plain
with redirect_stdout(None):
    band, upper = extra.certificate()
    matched, _, batches = extra.tariff()
    counts, widths, _, revised = extra.panel(upper)
    groups = [late.final.limits(n) for n in extra.OLD_VAL]
    bill = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
for i, (offset, loaded) in enumerate((("-.5", "112524.879600041"), ("-.25", "113642.206627785"))):
    control = split.PLANS[2+i]
    with redirect_stdout(None):
        old = fifth.continuation(fifth.WIDE_CAPS[i], band, True, 16)
        intercept, slope = coefficients(POINTS[2+i], pair_bound())
        updated = replace(old, intercept=intercept, slope=slope)
        _, _, offer = late.refine(2+i, late.noise.Noise(Combined(old, updated)))
        plan, slow = fifth.plan_at(extra.OLD[i], bill, groups, (counts, widths, revised),
                                    control.jobs, offset, offer)
        prior = fifth.price(plan, slow, matched, 4)
        bills = tuple(exact.envelopes(plan, slow))
    assert abs(prior-D(control.years)) < D("1e-9")
    assert abs(plan.score-D(control.score)) < D("1e-18")
    assert (plan.high, plan.retries, slow) == (control.blocks, control.retries, control.slow)
    m = plan.jobs*shared.carry.MIXED-plan.width-plan.high*shared.carry.L
    p = plan.jobs*shared.carry.PLAIN+plan.high*shared.carry.L
    m += exact.PREMIUM*(plan.retries-slow)*split.SPAN
    p += exact.PREMIUM*slow*split.SPAN
    credit = (plan.retries-split.TAILS-split.EXCEPTIONS)*(split.SPAN-524801)
    work = ((m-credit)*mixed+p*plain)/(1000*split.YEAR)
    fixed = F(loaded)-work
    assert fixed > 0
    print("Jobs, score, width, step years, other years, mixed/plain years per microsecond",
          plan.jobs, round(plan.score, 12), plan.width, float(work), float(fixed),
          float((m-credit)/(10**6*split.YEAR)), float(p/(10**6*split.YEAR)))
    for factor in (F(9,10), F(19,20), F(99,100), F(1), F(101,100)):
        assert shared.carry.L*(plain-mixed)*factor > 8*5808
        fees = (mixed*factor, plain*factor, draw, export)
        changed = exact.years(bills, fees)-exact.years(bills, exact.REFERENCE)
        assert changed == (factor-1)*(m*mixed+p*plain)/(1000*split.YEAR)
        total = F(loaded)+changed+(1-factor)*credit*mixed/(1000*split.YEAR)
        assert total == fixed+factor*work
        print("factor, years, saving vs matched, % saved vs matched", float(factor), float(total),
              float(exact.SERIAL[i]-total), float(100*(1-total/exact.SERIAL[i])))
    print("Extra step cost as % vs matched at break-even", float(100*(exact.SERIAL[i]-F(loaded))/work))
~~~

| Main replay | CPU seconds | Wall seconds | Peak RSS |
| --- | ---: | ---: | ---: |
| ARM64 guest standalone builds | 14.81 | 14.87 | 255,988 KiB |
| M4 standalone audit | 2.21 | 2.81 | 89,931,776 B |
| M4 joined inverse map | 26.81 | 29.72 | 367,886,336 B |
| M4 two packages | 2.44 | 2.89 | 85,229,568 B |
| ARM64 guest integrated builds | 33.45 | 33.78 | 374,540 KiB |
| M4 integrated audit | 2.30 | 2.67 | 185,663,488 B |
| M4 restarts and refresh | 7.38 | 8.64 | 308,822,016 B |
| M4 receipt and launch controls | 6.89 | 8.00 | 122,077,184 B |
| M4 fixed-list price replay | 5.22 | 5.54 | 94,142,464 B |
| M4 prior allocation and release | 2.59 | 67.64 | 129,892,352 B |

The disposable guest used nvcc 13.0.88 and g++-13 13.3.0.
It was shut down and removed. Staging pilots, duplicate
audits and independent checks are additional. When free
T4 capacity is available, check gfn_skip_weave_t4.py
--point one --status and use --point one --run for one
idle allocation. Check the closed report with
gfn_skip_weave_replay.py --one ID. A timing and price
pass calls for an independent shift-four allocation and
--one ID --replication ID2. Keep the measured interval
rates and the estimated campaign costs distinct.
