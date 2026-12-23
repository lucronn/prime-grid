# Selecting the last tile with one modular multiply

## Protocol · December 21, 2026

The [raw carry](gfn_skip_held.md) takes 617 direct warp instruction
visits on sm_75. The nominally simpler fixed-pitch fourth slot
lost on 92 of 352 matched placements against Wings. Its final-tile
branch and repeated pointer expansions appear in the native carry.
Test an exact branchless mapping and one shared field address
origin on the same 128 tiles, 76 blocks and 130 epochs. Keep the
three-slot version as a second candidate.

* The three-slot mapping uses the upper two bits of the low 32
  bits of t times 0x55555556 for t from 0 through 127. Retain the
  held tile in the wide array. Try also advancing the output
  pointer to the current position before the unrolled stores.
* For the four-slot designs use 0xaad60000. This assigns the
  repeating slots 0, 2, 1 for 0 through 126, then 3 for 127.
  Keep the current field pitch fixed at 16,384 words. Try the
  original carry expression and a common address for all 22
  loads and stores. Verify the actual generated schedule against
  the independent four-slot model after permuting slot labels.
* On 65,536 carry warp visits, removing 30 sites is worth 1.19%
  of a raw step at fixed other costs. Removing six sites from
  each active forward and inverse adds another .33 percentage
  points. Count prologue, dispatch, bootstrap, old and new
  exits and every epoch. Compare both direct and helper routes
  under all 352 fixed placement types, measuring adverse
  reassignment separately. Reject spills or a direct aggregate
  loss. Prefer the smallest peak with the same resident set.
  Require agreement at both timing bases and multipliers.
* Exercise the selected implementation on the full joined
  76-block host grid with GMP and the row fault tests. Preserve
  the signed scaled state, conversion, midpoint and proof checks.
  Charge any extra scratch, including cache effects, in a later
  device test. Assign zero elapsed credit to static results.

## Layout and arithmetic checks

For integer t from 0 to 127, the unsigned multiply followed by
the shift gives the integer part of four times the fractional
part of t times the coefficient divided by 2³². For three slots,
the ratio for `0x55555556` is 1/3 + 2/(3·2³²). The largest
accumulated correction is below 1/12, so the top bits give
t modulo three. For four slots,

    0xaad60000 / 2³² = 21867 / 32768 = 2/3 + 65 / 98304.

The classes 0 and 2 modulo three stay inside the quarters
starting at 0 and 1/4 respectively. In class 1 the uncorrected
value is 2/3. At t = 124 the correction 8060/98304 is below
1/12. At t = 127 the correction 8255/98304 crosses that
threshold. The resulting slots are 0, 2, 1 repeated up to
tile 126, then 3. This is a finite-domain construction for the
128-tile schedule.

The [generator and trace](gfn_skip_rotor.py) reproduced the
[independent lifetime model](gfn_skip_held_map.md) after swapping
slot labels 1 and 2. All 9,760 emitted port records matched at
each radix. Three deliberately wrong constants first failed at
tiles 127, 121 and 1. Recompiling the first damaged mapping
also failed the address comparison. A second enumeration checked
the 11,264 bootstrap words, 130 epochs and allocation bounds.

The flat layout advanced the base pointer once, then used constant
field offsets for the 11 loads and 11 stores. Its row replay
checked 92,274,688 words and 8,388,608 parities, detecting all
3,072 injected seam errors. The [joined host replay](gfn_skip_both_join.py)
covered the actual 76-block, 130-epoch schedule, both multipliers
and both bases. The separate GMP comparison matched 92,274,688
signed words and 8,388,608 parities. Zero floors were adjacent.

## Compiled paths

The [native audit](gfn_skip_rotor_sass.py) binds the eight standalone
sm_75 builds and their exits to the generated sources. The combined
source and cubin SHA-256 is
`91e6483c3f80637ff937506ec51fc038d9f3d40ff29590734d604b830eea02eb`.
Both radices and both multipliers gave the same counts. The
cooperative kernels used 64 registers per thread and 32 KiB of
shared memory per 512-thread block. The standalone builds had
zero spills.

In the flat carry the address operands all use one register base
and displacements 65,536·j bytes for j from 0 through 10. Direct
carry visits fell from 617 to 566, unsigned wide multiply-adds
from 35 to 12, encoded issue distance from 1,168 to 1,090 and
dependency wait sites from 38 to 29. The full regular direct
step, including the middle transform, takes 9,236,480 wide
multiply-add visits against 10,743,808 for raw and 14,032,896
for the original V.

| Versus raw on mixed shift one | Direct aggregate saved | Matched peak wins | Adverse peak saved |
| --- | ---: | ---: | ---: |
| Three slots, multiply only | 0.441414% | 352/352 | −0.138007% |
| Three slots, advance stores | 1.233957% | 352/352 | 0.444074% |
| Four slots, multiply only | 0.203186% | 98/352 | −0.709248% |
| Four slots, common base | 2.263799% | 352/352 | 0.460310% |

Across both mixed schedules and the plain schedule, flat saves
2.26376–2.26380% of the direct visits against raw. The matched
peak reduction ranges from 0.67832% to 1.66287%. Charging every
regular helper to both saves 2.13469–2.13472% overall, with
312 of 352 matched peak wins. The worst matched peak grows
0.06926% and adverse reassignment costs up to 0.28333%.
Thus the direct placement result depends on which paths run.

## Comparison with the timed control

The [integrated comparison](gfn_skip_held_interval.py) counts
n−1 internal steps and one ordinary exit. For each internal step
it includes startup, dispatch, the middle pass, arithmetic and
loop controls. Exclude grid synchronization bodies, polling,
kernel launches and host costs on both sides. The original takes
236,780,096 direct visits, raw 165,281,600 and flat 161,537,696.
Flat takes 169,488,032 with helpers and 158,038,725 on an
ordinary exit. The stress column gives V 388 free sites per
middle warp per step and charges flat all regular helpers.

| Interval | Original V | Flat direct | Flat with helpers | Direct saved | Stressed saved |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed one, 1,584 steps | 375,056,038,618 | 255,872,211,493 | 268,457,593,381 | 31.777605% | 22.715988% |
| Mixed four, 1,584 steps | 375,055,906,512 | 255,872,211,493 | 268,457,593,381 | 31.777581% | 22.715959% |
| Plain, 1,537 steps | 363,927,242,000 | 248,279,939,781 | 260,491,655,877 | 31.777589% | 22.716034% |

All earlier changes are already included in each comparison with V.
These are modeled warp instruction visits. [Earlier paired device
timings](gfn_skip_wings_history.md) showed that time and visits
can move in opposite directions.

## Memory and scheduling sensitivity

* [Shared memory](gfn_skip_held_banks.md) showed 12,259,328
  versus 12,320,768 modeled regular wavefronts for V versus raw,
  up 0.5012% under 128-byte subdivision. Raw removes the regular
  carry's modeled bank conflicts and broadcasts many root reads.
  The lane-requested shared reads go from 648 to 928 MiB per step.
* [Global traffic](gfn_skip_held_traffic.md) goes from 1,731
  to 1,768.5 MiB of logical reads for V versus raw, matching
  the V versus flat totals. Sector coverage in the raw study
  moves by −60.125 to +10.34375 MiB depending on reuse. There
  are an additional 2 MiB of parity stores.
* [Flat scratch](gfn_skip_rotor_cache.md) grows 704 KiB per phase
  relative to raw. Both request 538.21875 MiB of modeled sectors
  in the cooperative kernel including bootstrap, draws and parity,
  excluding roots and the middle kernel. Six fully associative
  3–4 MiB cases gave equal traffic. Twelve alternative cache maps
  and orders changed transfers by −243.469 to +501.125 KiB.
  The 4.5 MiB positive control exposed the full 704 KiB penalty.
* A [separate schedule experiment](gfn_skip_held_flags.md)
  checked 653,184 dependencies and rejected ten broken schedules
  on the three-slot layout. It requires device ordering and
  progress checks. The paired flat worker retains the grid barriers.

## Paired worker

The [driver](gfn_skip_rotor_t4.py) allocates 720,896 32-bit words
per phase for the two serialized arms. Compile-time checks require
540,672 words for V and 720,896 for flat. Only the ring header,
allocation and assertion, success marker and driver differ from
the raw trial. The [replay](gfn_skip_rotor_replay.py) pins both
72-file packages. In shift order one and four their digests are

~~~text
0e521a067ce0a727e2db3a2277fe5ec6e203426e74be23257cc52da439a47610
37655dd53480c661c7472a0cf49e6e261129b5d17f320eb01c14d5a8bf03f4cf
~~~

Both integrated builds matched all seven standalone revised
bodies and the original control. The main groups had 8,896
and 11,568 sites respectively. The 23 audited kernels out of
54 had zero spills in each build. The same three other middle
kernels as in raw spilled 12–20 bytes each. Per radix the host
replay checked 48 input restores, 24 parity restores, all seven
restart faults, 2,097,152 refreshed digits, 18 launch traces and
seven launch faults. The two timing readers rejected 246 altered
reports including an old worker marker. The previous worker
still rejected all 245 original controls. The [timing and price
requirements](gfn_skip_held.md#t4-timing-and-release) cover
24,968 scored steps per arm and an independent second allocation.

## Allocation and campaign sanity check

The shift-one archive for attempt
`0da216c6b85b40c29cfc6dd1978e1ffd` matched the 72-file pin.
Colab returned Service Unavailable before assigning a T4.
The supervisor closed the attempt on December 21 at 20:07:06
UTC after 64.70 seconds. The initial, release and fresh readings
showed zero assignments, balance and rate. The budget records
zero metered CU. Its 0.0237223 CU ceiling-rate estimate covers
the request and reconciliation interval. There is no timing report.

The [latest signed-screen calculation](gfn_wave_late_signs.md#results-at-the-same-modeled-odds)
updated the [earlier forecast](gfn_skip_held.md#discovery-estimate-sensitivity)
during this audit. With the same timing inputs the nominal
comparison with 112,704.968230 T4-years now gives 112,680.937743
at the original depth and **112,623.480312** at the wider depth.
The total modeled saving of 81.487918 T4-years is 0.072302%
or 1.000724×. The last 57.457431 T4-years depend on the
additional screen. Another 2.251589 seconds per 64-window
batch erases this incremental saving. No hardware improvement
has been applied. These budgets preserve the original score
margin above 50% and include proof and independent replay.

The measured 46-bit survivor count is 3,129,803 of 3.6 million.
The wider supply estimate of at least 1,673,666.78 in expectation,
conditional prime rate on each eligible row at 79 bits, subsequent
independent screening draws, thinning and delivery remain model
assumptions. I held the 1,562,424-job plan fixed and changed only
its assumed prime rate. A relative decline of **0.025424855%**
takes the modeled score through 50%. The separate plan for .99
density raises the job count to 1,578,221 and the budget to
113,741.961589 T4-years to recover the target score.

| Relative density | Fixed-list discovery and proof score |
| --- | ---: |
| 1 | 50.008836246% |
| .999 | 49.974072819% |
| .99 | 49.660105451% |
| .9 | 46.409302252% |

## Reproduction and costs

Use the [offline single-thread environment](gfn_skip_held_seed.md)
and [prior builds](gfn_skip_held.md#reproduction) with /tmp/held
for raw. Create a fresh /tmp/workers directory and use the following
commands after the Python prefix.

~~~text
gfn_skip_rotor.py trace
gfn_skip_rotor.py rows --arm flat
gfn_skip_rotor.py join --arm flat
gfn_skip_rotor.py stage --dir /tmp/rotor
gfn_skip_rotor_replay.py --stage /tmp/workers
~~~

In the [standalone guest](gfn_skip_both.md#reproduction)
use the staged /tmp/rotor tree and the verified toolkit.

~~~python
from pathlib import Path
from gfn_skip_scale_sass import compile_all

names = [f"{arm}_{p}" for arm in ("three", "tip", "cycle", "flat") for p in ("one", "four")]
compile_all(Path("/tmp/rotor"), Path("/tmp/gfn-cuda"), expected=names)
~~~

Use the [integrated build](gfn_skip_interval.md#reproduction-and-resources)
on /tmp/workers, then bring the compiled trees back to the host.
The interval command repeats the binary audit.

~~~text
gfn_skip_rotor_sass.py /tmp/rotor /tmp/held
gfn_skip_rotor_replay.py --audit /tmp/workers /tmp/rotor
gfn_skip_rotor_replay.py --replay /tmp/workers
gfn_skip_rotor_replay.py --controls /tmp/workers
gfn_skip_held_interval.py /tmp/workers /tmp/rotor --flat
gfn_skip_rotor_cache.py
gfn_skip_held_flags.py --flat
~~~

For the fixed-list check use this code with the same Python prefix.

~~~python
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, getcontext
from flint import ctx

import gfn_wave_late_signs as late
from gfn_wave_sum import extra, fifth, shared, coefficients, pair_bound, Combined, POINTS

getcontext().prec = 60
ctx.prec = 224
with redirect_stdout(None):
    band, upper = extra.certificate()
    matched, _, batches = extra.tariff()
    counts, widths, _, revised = extra.panel(upper)
    old = fifth.continuation(fifth.WIDE_CAPS[0], band, True, 16)
    intercept, slope = coefficients(POINTS[2], pair_bound())
    current = replace(old, intercept=intercept, slope=slope)
    _, _, offer = late.refine(2, late.noise.Noise(Combined(old, current)))
    groups = [late.final.limits(n) for n in extra.OLD_VAL]
    bill = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
    plan, slow = fifth.plan_at(extra.OLD[0], bill, groups, (counts, widths, revised),
                               1562424, "-.5", offer)
    total = fifth.price(plan, slow, matched, 4)

def score(rate):
    return shared.score(plan.jobs, revised, D(rate), D("-.5"), counts, widths, band=offer)[0]

assert score("1") == plan.score
assert round(total, 6) == D("112623.480312")
print("Years, jobs, extra seconds per batch", total, plan.jobs,
      shared.YEAR*(D("112680.937743")-total)/batches)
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
~~~

| Main check | CPU seconds | Elapsed seconds | Peak RSS |
| --- | ---: | ---: | ---: |
| M4 physical trace rerun | 1.26 | 1.35 | 80,658,432 B |
| M4 rows | 7.45 | 8.37 | 255,721,472 B |
| M4 joined arithmetic | 17.53 | 18.23 | 354,467,840 B |
| ARM64 guest standalone builds | 18.37 | 18.50 | 255,804 KiB |
| M4 standalone audit | 1.49 | 1.53 | 84,180,992 B |
| M4 worker staging | 1.44 | 1.69 | 84,279,296 B |
| ARM64 guest integrated builds | 20.58 | 20.70 | 374,424 KiB |
| M4 host restart and conversion | 5.11 | 6.29 | 308,822,016 B |
| M4 pricing and launch controls | 3.90 | 4.43 | 122,224,640 B |
| M4 integrated interval audit | 2.01 | 2.08 | 180,256,768 B |
| M4 fixed-list repricing | 3.42 | 3.67 | 92,553,216 B |

The one-CPU guest used CUDA 13.0.88 and g++ 13.3.0. It was
stopped and removed after build verification. The table excludes
staging probes, duplicate audits, the separate memory and ordering
checks and cloud supervision. The [four-slot order check](gfn_skip_held_flags.md#four-slot-order-check)
permits 704 fewer final waits if grid barriers are replaced.

The next decisive measurement is a fresh free T4 comparison
using `gfn_skip_rotor_t4.py --point one --run` after idle status.
Check the receipt using `gfn_skip_rotor_replay.py --one ID`.
After a timing and pricing pass, repeat on a separate allocation
at shift four and check `--one ID --replication ID2`. Price host
setup, transfers and protected checkpoints before applying savings
to the full discovery and proof budget.
