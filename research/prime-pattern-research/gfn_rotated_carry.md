# Aligning a two-predecessor carry by rotating the lanes

## Protocol · December 21, 2026

The [four-digit layout analysis](gfn_byte_quad.md) raises a
control question. Can the existing [scalar carry](gfn_dither_carry.cuh)
avoid misaligned loads and stores while retaining all 254 valid
positions per 256 lanes? Assign each position i to physical lane
i mod 256 within its block. Rotate the two halo positions with
the other lanes. Keep the original field representation, shared
arrays, two barriers, arithmetic and all transition rules.

* Count distinct 32-byte sectors on every warp instruction for
  fields, conditional parity reads, parity stores and 16-bit
  draws. Compare the original and rotated 254 layouts to aligned
  248, and to a lower bound formed from the union per block.
  Check coverage, wraps, partial masks and shared banks. Require
  an independent count.
* Check the actual rotated index code through the same paired
  mathematical functions as the device. Compare against the
  original dense control and direct integers at small sizes.
  Check two connected full-size steps at both benchmark inputs,
  including parity, refresh and export. Require wrong rotations,
  previous lanes or write masks to be detected.
* Require a reduction above 10% in total modeled global sectors
  versus the paired 254 layout without more carry lanes. Compare
  Clang virtual instructions and barriers at both inputs and
  both multipliers. Check for excessive overhead, storage or
  calls. A device comparison needs evidence that the resource
  limits and actual transition time can improve. Require complete
  matched trials before changing the campaign cost. Keep this
  screening stage local.

## Local result and T4 protocol before device timing

The [emulator](gfn_rotated_carry.py) ran in 14.28 CPU / 15.71
wall seconds, peak RSS 417,284,096 bytes on the M4. It checked all
output positions and their first two predecessors, compared the
paired rotated schedule with dense in 16,384 GMP lift cases and
432 short-ring steps, then checked both connected full-width
squares and wide exports at both inputs. The three layout
mutations were detected. PTX grew by four instructions in each
case, from 908/899 and 906/902 to 912/903 and 910/906.
No new barrier, local access or call. The warp count decreased
from 7,391,384 to 6,286,490 requests. The 35,356,608-byte
difference corresponds to .1104894 ms at nominal 320 GB/s.
A separate check reproduced both counts, CPU .06 seconds.

### Optimality for a common permutation

For block start \(s=254b\), assign physical lane l the slot
\(u=(l+2-s)\bmod256\) and index \(s+u-2\bmod n\).
Only slots at least two and positions below n emit. Their
previous two indices are located at lanes l−1 and l−2 modulo
256. Lane zero must read lane 255. The first halo's own
quotient is discarded. The extra wrap there is harmless.
The mask covers each output once even on the final 128 outputs.
The cyclic shared addresses visit all 32 banks once per
128-byte wave for single and double words.

| Layout | Field reads | Field writes | Draws | Each parity read | Parity writes | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original 254 | 3,451,448 | 3,428,524 | 189,912 | 97,020 | 127,460 | 7,391,384 |
| Rotated 254 | 2,974,587 | 2,951,696 | 139,337 | 73,797 | 73,276 | 6,286,490 |
| Block union 254 | 2,974,587 | 2,951,696 | 139,337 | 41,027 | 73,276 | 6,220,950 |
| Contiguous 248 | 2,976,864 | 2,883,584 | 169,144 | 93,028 | 116,274 | 6,331,922 |

Within each block, all words of one field sector share a warp
since physical lane equals digit mod 256. The same property
holds for draws and parity writes. Consider any permutation
using the same lanes for every field, a scalar instruction
per field and separate loads of both parity halves on even
digits. Without splitting a field sector across warps, the
even-aligned fragments all have even lengths. Every warp then
has exactly sixteen even positions. A parity sector with c
required bytes takes at least \(\lceil c/16\rceil\) warp reads.
Across each half this gives eight for origin divisible by 32
and nine otherwise. Rotation attains it. Splitting even one
field sector costs at least eleven extra requests, while the
absolute minimum of four sectors per parity half can save at
most ten. Thus the rotated count minimizes this specific
request metric. Actual cache and timing effects are open.

### Matched device decision

Use the [supervised driver](gfn_rotated_t4.py) on high D first.
Use the 210-second work window, separate 150-second release
reserve, 1.32 CU/hour ceiling, zero-balance supervision and
existing watchdog. The [two-branch trial](gfn_scalar_transition.cu)
provides the same prefix and export checks, mixed and plain
trajectories, durations and order reversal. Require exact field
and parity agreement at every block, independent six-field
checks, GMP prefix, all damage alarms and successful release.
After timing, compare eight repeats of each carry on a fixed
inverse per block in four balanced blocks per multiplier.
These isolated probes are diagnostics only. Reject any mismatch.

Charge the peak refresh to each branch per phase and its own
last publication. Require at least 1% pooled savings, each
phase positive, and positive raw savings in both halves and
both timing orders. Require zero local bytes on the new
kernels. Only a passing high run advances to low D, with
orders reversed and the same gate. An accepted timing result
requires a matched recalculation of the full discovery budgets,
supply and uncertainty. The dry-run manifests over 28 files
were pinned before timing.

* High 7216dc95eaa7b13d18383e30a2da004d8325544c50388b1848dfee2335267326
* Low ef69bb745fe7989b589b1d4fe6fadc5f42f426305953d47c9ab4b332375f46f6

## Measured high-D comparison

The T4 completed 1,584 mixed and 1,537 plain steps per branch
from the verified step-28 input. All eight blocks matched
word for word (23,068,672 field words plus 2,097,152 parity
bytes each), passed both mathematical checks and exported
successfully. The six damage alarms fired. The four carry
kernels each used 62 registers per thread, 16 KiB shared,
zero local bytes and four active blocks per SM.

| Timing | Original | Rotated | Saving |
| --- | ---: | ---: | ---: |
| Arithmetic alone, ms | 17,326.09985 | 17,185.59836 | 0.81092% |
| Actual draws and last publications, ms | 17,371.89717 | 17,231.23973 | 0.80968% |
| Shared peak draw and last publications, ms | 17,372.59499 | 17,231.93756 | **0.80965%** |
| Isolated plain carry, ms per step | 1.137730 | 1.175518 | −3.32135% |
| Isolated tripled carry, ms per step | 1.184664 | 1.170538 | 1.19241% |

The pooled charged ratio is 1.00816×. Mixed and plain
charged savings were .761695% and .859210%. The two halves
gave raw savings of .640913% and .961078%. Removing any
one pair gives .538976% to 1.030679%. The six-field control
slowed 18.98% from first to last within mixed and 11.83%
within plain. All four pairs with rotation first favored
rotation, by 2.121206% in aggregate. All four original-first
pairs favored the original, by .512001% of original time
in aggregate. The fixed-input [carry diagnostic](gfn_rotated_probe.cuh)
also showed order dependence. It compared the final arrays
of each eight-repeat batch. Its pooled time increased 1.018862%.

### What timing order can explain

For a sensitivity after timing, take the true rotated/original
ratio r constant across pairs and let running second multiply
the duration by a pair-specific factor at least one. The
observed ratio is r divided by that factor with rotation
first, or r times it otherwise. Thus any r from the largest
rotation-first ratio to the smallest original-first ratio
fits exactly. Applying this inequality gives a saving range
of **−.050221% to 1.799130%**. A zero saving fits with a
maximum slowdown of 2.626799%. A 1% saving fits with a
maximum slowdown of 1.895560%. Assuming equal geometric
mean penalties across orders gives .795731% savings. These
are model sensitivities. The order effect can vary within
each phase and the experiment measures only one high input.

Both the 1% and order gates failed. Close this standalone
layout experiment. The [phase pricing](gfn_phase_transfer.md)
keeps the earlier budgets. Applying a hypothetical uniform
1 microsecond per step reduction to both peak prices in
the shift-four nominal calculation would save 17.5531
T4-years. The entire .1104894 ms sector equivalence would
save 1,939.43 of 114,398.42 T4-years in that scenario.
A cache hit on a repeated read can already serve it without
another device-memory transaction. The sector calculation
and these sensitivities earn zero discovery-time credit.

For a future arithmetic change, subdivide equal-length
trajectory portions across both timing orders within each
checkpoint. For example, assigning equal subblocks to the
two arms in order ABBA BAAB matches the counts, sums of
slot indices (14 each, starting at zero) and sums of their
squares (70 each). This cancels an additive quadratic drift
in equal slot indices. Price the extra event boundaries,
tail and publication independently.

### Verification and reproduction

The [replay](gfn_rotated_replay.py) checked the source
manifest, command, step words, timing order, charges and
idle release. A separate implementation reproduced prices,
resources, the manifest and report digest. Replacing each
report token individually with −99 rejected 189 mutations.
The prior scalar comparison also reproduced its 1.1050753%
charged increase after sharing the block reader.

Attempt 6b0f87090e194abd92b1eaa1bf83aba9, report
fcca0ccf780703c76216c51bacb01a60bffe21cf9fc07d50de38092606fa3505.
The worker built in 15.388 s and ran in 122.827 s. Three
poll timeouts were reconciled on that assignment. Receipt at
164.593 s and idle release at 165.366 s. Fifteen live meter
checks, 1.32 CU/hour peak, .060634 CU elapsed equivalent,
**zero metered CU**. A fresh status check returned no active
assignment and zero rate. The controller used 7.43 local CPU
seconds. Final offline replay .58 CPU / .59 wall seconds,
peak 70,352,896 bytes. Separate source and pricing checks
used .02 and .57 CPU seconds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rotated_carry.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_rotated_replay.py 6b0f87090e194abd92b1eaa1bf83aba9
~~~
