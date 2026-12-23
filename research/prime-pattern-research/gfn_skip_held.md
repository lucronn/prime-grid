# Raw inverse at the held boundary

## Protocol · December 21, 2026

In the [two-sided transfer](gfn_skip_both.md), the carry frequently
loads both the five inverse weights for the last group of fields and
the five corresponding identities. Test two ways to make all tiles
use the same single weight table. Keep the original 76 blocks, both
radices, both multipliers and the original entry and exit.

* Emit raw sums and oriented differences on the held tile too. Let
  the first carry warp multiply the 1,024 bootstrap predecessors by
  the roots of the actual source row. Compare against the wide
  weighted inverse, including source rows 511 and 255.
* Test both the existing full-pitch held storage and a dedicated
  fourth 704 KiB slot. The extra slot could remove the per-field
  pitch selection while increasing cache pressure. Check all live
  tile lifetimes across the full 130 epochs.
* Test a single indexed table retaining the old weighted held
  tile as a lower-risk comparison. Reproduce the former compiled
  counts before comparing the new variants.

One fewer instruction per regular carry warp clears the previous
worst-placement deficit at fixed other costs. Charge any changed
prologue, dispatch, initialization, column, carry and boundary costs.
Reject spills, mismatched outputs and any increase on a matched direct
placement. Prefer a direct advantage even from best old to worst new.
Check the alternate helper paths separately. Require actual paired and
replicated T4 timing with conversion and proof costs for repricing.

## Selection and correctness

Choose the raw inverse in the original three scratch slots. The
[generator](gfn_skip_held.py) emits the same unweighted sum and
oriented difference on every tile. Each carry applies the inverse
roots before lifting. Startup reads the preceding row, including
rows 511 and 255 at the two arm transitions. This removes one
53-entry identity table and reduces the carry union member from
14,008 to 13,584 bytes. The column member still sets the block
allocation at 32 KiB.

* The [independent mapping check](gfn_skip_held_map.md) found
  34 exceptional lanes out of 1,024. Using the current row for
  every predecessor changes 374 roots. The fourth-slot trace
  matched all 9,760 port records per input and detected five
  address and lifetime errors.
* Row tests covered all three variants, two radices and two
  multipliers. All 276,824,064 words and 25,165,824 parities
  matched. All 9,216 injected seam faults changed outputs.
  The [joined replay](gfn_skip_both_join.py) ran all 76 blocks
  over 130 epochs with the raw variant. The four cases matched
  92,274,688 words and 8,388,608 parity bits with zero adjacent
  floors. GMP validated the ordinary reference.
* The [scaled host validator](gfn_skip_held_equivalence.md)
  checks Y = SX modulo the candidate, preserving the ordinary
  output for a separate GMP comparison. S is the product of
  the first six new transform primes. It passed 280 short
  matches, rejected 44 faults and checked both full images.
  The [generated-worker replay](gfn_skip_held_seed.md) checked
  3S, refreshed 3S, 27S and 729S at both radices. All 112
  injected parity, seam and signed-plane errors were detected.
  The host simulator imposes synchronization. Device races,
  throughput and timing still require hardware.

## Native comparison against Wings

The [six-build audit](gfn_skip_held_sass.py) verifies the generated
sources, standalone cubins, two assembly listings and resource
reports. CUDA 13.0.88 targeting sm_75 emitted zero spills. The
combined source and cubin SHA-256 is
`7b774ab920d9de2f47e958a6013476408508e5fad070c32c864ea6cf9609e19c`.

Apply the [same control accounting](gfn_skip_both.md#native-costs)
to the three intervals. Each row reports the range across mixed
one, mixed four and plain. The last column compares the best old
and worst new peak, allowing the block placements to differ.

| Direct path relative to Wings | Aggregate saved | Matched peak wins per interval | Adverse peak saved |
| --- | ---: | ---: | ---: |
| Indexed table with weighted held tile | 1.573–1.630% | 352/352 | .718–.722% |
| Raw held tile in place | 2.279–2.336% | 352/352 | 1.776–1.779% |
| Raw held tile in fourth slot | 1.144–1.202% | 260/352 | −.822 to −.819% |

The chosen path costs 617 visits per carry warp, 596 per
forward, 588 per held and 604 per other inverse warp. Dispatch
adds 15, 13 and 10 respectively to the column roles. Including
the common controls gives 165,281,600 internal visits. The peak
proxy ranges from 171,862,536 to 172,930,576. The boundary has
158,038,725 visits. Both multipliers agree. The alternate helper
routes on both sides save 2.213–2.250% in aggregate. Charging
them only to the replacement costs 2.333–2.392% more than Wings.

## Direct comparison with the timed implementation

The [interval replay](gfn_skip_held_interval.py) uses the source
of the [original timed cooperative ring](gfn_ring_sustained.md),
called V. It checks both integrated builds against pinned sources
and instruction sequences, expands the four middle loops and
walks the original prologue, idle and active epochs, first-warp
initialization, branch paths and loop controls. The restored
2,246,976 visits above the [earlier abbreviated count](gfn_skip_wings.md#comparison-against-the-measured-cooperative-implementation)
give V 236,780,096 visits per internal step. Exclude the grid
synchronization body, polling, launch and host work on each side.
Price n−1 internal steps and one ordinary boundary per interval.

| Interval | V visits | Raw visits | Direct saving | Stressed saving |
| --- | ---: | ---: | ---: | ---: |
| Mixed one, 1,584 steps | 375,056,038,618 | 261,798,811,525 | 30.197415% | 21.030201% |
| Mixed four, 1,584 steps | 375,055,906,512 | 261,798,811,525 | 30.197390% | 21.030171% |
| Plain, 1,537 steps | 363,927,242,000 | 254,030,576,325 | 30.197428% | 21.030278% |

Stress gives the original [388 disabled or untaken sites](gfn_direct_sass.md#check-after-removing-disabled-instructions)
per middle warp zero cost and charges every alternate regular
helper to raw. The peak advantage under adverse placement is
31.683% direct and 21.614–21.615% stressed. Independent enumeration
of the 352 placement types and instruction spans reproduced
the totals and extremes. The Wings comparison is included here.

On the regular path, including the middle, wide multiply-add
visits fall from 14,032,896 to 10,743,808. Logical global reads
increase from 1,731 to 1,768.5 MiB and shared reads from 648 to
928 MiB per internal step. These count bytes per lane before
broadcast, coalescing and caching. The [historical T4 pairs](gfn_skip_wings_history.md)
show that elapsed savings can differ even in sign from a change
in visit counts. Device-time credit remains zero.

## T4 timing and release

The [worker](gfn_skip_held_t4.py) starts with the two signed digits
of 3S and preserves scaling across refresh and restart. The
[replay](gfn_skip_held_replay.py) pins each 71-file worker. Its
SHA-256 source map digests in order of shift one and four are

~~~text
08692b1531952cb3ed1a60d3d77270ae632aa8aadf519bbffce8f7119b821ff6
441e48686c2dd734cbcf9670174cd264535e463f3675e3fc33236185cae8cd9a
~~~

Each build contains 54 kernels. The 23 kernels in the timing
and boundary audit all have zero spills. Three additional
tail_trial and lazy middle kernels have 12–20 bytes of spill
stores and loads each. All seven revised bodies matched the
standalone builds. The original control
matched 11,568 instruction sites. Independent checks recovered
all 3,197 schedule bits, starting residues and parities.
For each radix, replay checked 48 restarts, 24 parity restores,
seven restart faults, 18 launch traces and seven launch faults.
Two timing readers rejected 245 altered synthetic reports per
radix. The [timing test](gfn_skip_held_timing.py) scores eight
rounds after four warmups, 24,968 steps per arm. Require 1%
overall savings, positive gains by half, order and matched
slot in both phases, and at most 2% drift. Check pricing under
both tariffs at each density on each allocation and pooled.

The [additional scaled arithmetic](gfn_skip_scale_checkpoint.md)
costs 1.321745 / 1.335101 projected T4-years. A hypothetical
uniform 1% decrease in both sustained step times would save
1,079.114328 / 1,090.026395 years after those fees at the frozen
tariff. This holds the draw and export charges fixed. Protected
storage, host setup, transfer and production checkpoint costs
still require verification.

At 19:56:37 UTC on December 21, the supervisor closed attempt
`f8b2cd4b1f5749cdb740b541a2d370a3` after 64.56 seconds. Colab
returned HTTP 503 before assigning a T4. The archived shift-one
sources matched the pin. No device report was created. Initial,
release and subsequent account readings were idle with zero
balance, hourly rate, assignments and metered CU.

## Discovery estimate sensitivity

The matched hardware control still projects 112,704.968230 /
113,828.111210 T4-years on 1,569,772 / 1,585,636 jobs at nominal
and .99 relative density, including deterministic proof and
independent replay. The separate [screening forecast](gfn_wave_noise.md#matched-campaign-results)
projects 112,684.159294 at the original depth and 112,630.610010
at wider depth at nominal density. The 74.358220-year difference
from the matched control is .065976%. Of that, 53.549284 years
relies on extrapolating the added screening tariff. Across
805,306,368 extra batches, another 2.098440 seconds per batch
erases the deeper screen's incremental advantage.

With the nominal wider list fixed at 1,562,525 jobs, recompute
the score with only the assumed conditional prime rate changed.
Use the depth-83 noise correction with the wide offer, offset
−.25 and all previous risk charges. A .02541933% relative rate
decline takes this score through 50%. The score is conditional
on deeper survival, prime density, delivery and recovery. The
observed count is 3,129,803 survivors at 46 bits from 3.6 million
inputs. The deeper supply of at least 1,673,666.78 in expectation
is a model input to the forecast.

| Relative prime rate | Fixed-list discovery and proof score |
| ---: | ---: |
| 1 | 50.00883432% |
| .999 | 49.97407091% |
| .99 | 49.66010366% |
| .90 | 46.40930159% |

## Reproduction

Use the [offline one-thread prefix](gfn_skip_held_seed.md) for
the following host commands. Use fresh staging directories and
reproduce the [Wings controls](gfn_skip_scale_native.md#reproduction-and-resources)
in /tmp/kernels.

~~~text
gfn_skip_held.py rows
gfn_skip_held.py join --arm raw
gfn_skip_held_map.py
gfn_skip_held_seed.py --point one
gfn_skip_held_seed.py --point four
gfn_skip_held_equivalence.py --full
gfn_skip_held.py stage --dir /tmp/held
gfn_skip_held_replay.py --stage /tmp/workers
~~~

In the [standalone compiler guest](gfn_skip_both.md#reproduction)
with the staged /tmp/held directory run

~~~python
from pathlib import Path
from gfn_skip_scale_sass import compile_all

names = [f"{arm}_{point}" for arm in ("tap", "raw", "slot") for point in ("one", "four")]
compile_all(Path("/tmp/held"), Path("/tmp/gfn-cuda"), expected=names)
~~~

Compile both /tmp/workers packages via the [integrated build](gfn_skip_interval.md#reproduction-and-resources).
Return both compiled trees to the host at the same paths and run

~~~text
gfn_skip_held_sass.py /tmp/held /tmp/kernels
gfn_skip_held_replay.py --audit /tmp/workers /tmp/held
gfn_skip_held_replay.py --replay /tmp/workers
gfn_skip_held_replay.py --controls /tmp/workers
gfn_skip_held_interval.py /tmp/workers /tmp/held
~~~

Reproduce the rate and cost sensitivities with the same prefix
and the following Python code.

~~~python
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, getcontext
from flint import ctx
from fractions import Fraction as F

import gfn_wave_noise as noise
from gfn_wave_sum import extra, fifth, shared, coefficients, pair_bound, Combined, POINTS
from gfn_skip_held_replay import checkpoint, price

getcontext().prec = 60
ctx.prec = 224
with redirect_stdout(None):
    band, upper = extra.certificate()
    matched, _, batches = extra.tariff()
    counts, widths, _, revised = extra.panel(upper)
    ref = extra.OLD[0]
    old = fifth.continuation(fifth.WIDE_CAPS[0], band, True, 16)
    intercept, slope = coefficients(POINTS[2], pair_bound())
    new = replace(old, intercept=intercept, slope=slope)
    offer = noise.Noise(Combined(old, new))
    groups = [noise.final.limits(n) for n in extra.OLD_VAL]
    bill = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
    plan, slow = fifth.plan_at(ref, bill, groups, (counts, widths, revised),
                               1562525, "-.25", offer)
    total = fifth.price(plan, slow, matched, 3)
    fees = tuple(map(F, checkpoint.prices()))
    base = price.prices(*price.REFERENCE)
    x, y, draw, export = price.REFERENCE
    trial = price.prices(x*F(99, 100), y*F(99, 100), draw, export)

def score(rate):
    return shared.score(plan.jobs, revised, D(rate), D("-.25"), counts, widths, band=offer)[0]

assert score("1") == plan.score
assert round(total, 6) == D("112630.610010")
print("Years, jobs and break-even extra seconds per batch", total, plan.jobs,
      shared.YEAR*(D("112684.159294")-total)/batches)
print("Fixed-list scores", [(p, round(100*score(p), 9)) for p in ("1", ".999", ".99", ".9")])
lo, hi = D(".999"), D(1)
for _ in range(32):
    mid = (lo+hi)/2
    if score(mid) < D(".5"):
        lo = mid
    else:
        hi = mid
assert score(lo) < D(".5") <= score(hi)
print("Threshold decrease percent", 100*(1-hi), 100*(1-lo))
for prior, revised_cost, fee in zip(base, trial, fees, strict=True):
    print("Projected savings for 1% cheaper steps", float(prior-revised_cost-fee))
~~~

| Selected measurements | CPU seconds | Wall seconds | Peak memory |
| --- | ---: | ---: | ---: |
| M4 row checks | 20.47 | 22.40 | 258,834,432 B |
| M4 joined four cases | 18.12 | 18.99 | 355,270,656 B |
| Guest standalone builds | 14.67 | 14.78 | 255,676 KiB |
| Guest integrated builds | 25.04 | 25.28 | 374,416 KiB |
| M4 restart and refresh | 5.22 | 6.37 | 308,822,016 B |
| M4 synthetic controls | 3.58 | 4.06 | 122,568,704 B |
| M4 paired visit and memory audit | 2.34 | 2.43 | 197,623,808 B |
| M4 sensitivity replay | 5.27 | 5.35 | 95,911,936 B |
| M4 free request and reconciliation | 1.90 | 67.05 | 129,449,984 B |

The compiler guest was removed. Independent replays, staging and
pilots are additional. The next test is a free paired T4 run
with `gfn_skip_held_t4.py --point one --run` after idle status.
The supervisor allows 780 seconds including its 12-second
reserve. Check the closed report with `gfn_skip_held_replay.py
--one ID`. A pass leads to a fresh shift-four allocation and
`--one ID --replication ID2` for the two-receipt replay.
