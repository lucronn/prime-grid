# Full-width test of the two-way conversion

## Protocol · December 21, 2026

Test the [two-way conversion](gfn_skip_scale_split.md) in the
existing [cooperative ring](gfn_skip_wings.md) at both shifts.
Use the same fields, 14-bit midpoint draws, multipliers 1 and 3,
and signed field representation. Charge the terminal division
and normalizations inside the transform. Keep the original
unconditional exchange as a pinned comparison.

* Put the five small-field projections and preceding parity
  in per-warp rows with two alternating edges. Pass the short
  correction by a single indexed shuffle. Compare the actual
  staged lane bodies against dense full-pitch arithmetic across
  every tile including the held tile, the wrap and both edge
  parities. Inject faults into both exchanges.
* Use the actual scaled terminals and final roots. Compare all
  23,068,672 output words and 2,097,152 parities with an exact
  independent integer oracle on a nontrivial full-width square.
  Validate signed exit, scale conversion, refresh and restart
  separately. Require defined arithmetic on damaged inputs.
* Compare compiler resources and arithmetic at fixed occupancy
  before any new device test. Reject a layout with spills or
  failed arithmetic. Include column work, middle, carry, entry
  overhead, new table loads and worker synchronization. Check
  both multipliers. Maintain independent paired device timing,
  cost and validation gates for any campaign change.
* In parallel retry the earlier paired ring versus unconditional
  exchange timing on one free supervised allocation. Keep its
  original receipt and release checks, price tests and shift-four
  replication gate. Its result concerns that earlier device pair.

## Result · December 21, 2026

Both full-width CPU replays passed. The scaled square reduces
total arithmetic warp visits by 1.796–1.854% on the direct
interval schedules. The busiest pair of blocks in each epoch
gives a different result. Even allowing the most favorable
reassignment at each internal launch, the direct interval
estimate increases by at least 1.218%. This is a sensitivity
to synchronization and load balance. GPU time is unmeasured.

### Arithmetic and fault controls

The [host driver](gfn_skip_scale_native.py) staged the same
seven sources used for compilation. At each of the two physical
radices run both multipliers, 1 and 3, with n = 2,097,152.

* The [connected replay](gfn_skip_scale_native.cpp) used the
  [full transform](gfn_skip_divide8_native.md) and the body of
  the [ordinary carry](gfn_skip_scale_carry.cuh). Each group of
  256 lanes shared one block of scratch. C++20 coroutines stopped
  every lane at both barriers before continuing, including the
  two preceding inputs in every block, the negative wrap and
  the partial final block. The [independent GMP calculation](gfn_skip_scale_oracle.md)
  checked 92,274,688 saved inverse words, as many output words
  and 8,388,608 parity bits. It used zero adjacent floors. The
  verifier rejected 432 damaged cases at positions 0, 253, 254,
  255 and the two final input positions. A preceding streamed
  calculation using the same arithmetic also passed.
* The [cooperative replay](gfn_skip_scale_rows.cpp) ran the
  [staged lane bodies](gfn_skip_scale_rows.cuh) against dense
  arithmetic on randomized signed representatives with independent
  inputs for each block. It covered all 512 rows × 128 tiles,
  alternating warp order and checking the held tile, bootstrap
  and both edge slots. Across four runs all 92,274,688 words
  and 8,388,608 parities matched. All 3,072 injected projection,
  parity or correction faults caused a mismatch. Both replays
  used the undefined-behavior sanitizer. The damaged cases test
  the comparison harness. They supply no physical device fault rate.
* The [signed bridge](gfn_skip_scale_bridge.md) passed full
  import and export at both shifts. Its measured host export
  at 2.02–2.13 seconds each exceeds the roughly 102 ms per export
  available from a hypothetical 1% uniform timing improvement.
  [Scaled checkpoints](gfn_skip_scale_checkpoint.md) retain the
  ordinary exports and checks and add seven products per attempted
  span. The reduced-modulus controls covered 42,564 arbitrary
  transcripts, 28 physical schedules and 5,805 terminal copies.
  Each terminal copy must remove the scale independently before
  powering. At the inherited prices the incremental arithmetic
  costs 1.321745 / 1.335101 T4-years across the two campaigns.
  Physical-length recovery and protection, host preparation,
  storage, transfer and device timing still need validation.

### Machine code and intervals

The [native audit](gfn_skip_scale_sass.py) binds both compiler
listings to the pinned binaries at each radix. The cooperative
and ordinary column kernels use 64 registers per thread and
32 KiB of shared storage per block. The middle grows from 78 to
80 registers with room for three blocks. The initial scaled
exit used 70–72 registers. Setting the launch bound to four
256-thread blocks lowered it to 61, compared with 60 in the
control. The scaled exit uses 7,168 shared bytes against 13,312.
All final kernels have zero spill, stack and local bytes. These
are resource ceilings. Cooperative residency needs device checks.

The [standalone transform](gfn_skip_divide8_sass.md) adds
2,588,672 visits, including 1,470,464 in the middle. The root
bank grows by 11 MiB, with 6 MiB of logical correction reads
per square and more distinct sectors for the outer weights.
Count the cooperative columns separately. The following paths
exclude dispatch, startup and common controls.

| Direct path per warp | Control | Scaled |
| --- | ---: | ---: |
| Carry ×1 / ×3 | 644 / 647 | 536 / 536 |
| Forward S / T | 623 / 623 | 688 / 662 |
| Held inverse / regular inverse | 640 / 656 | 650 / 665 |
| Dispatch forward / held / inverse | 15 / 13 / 10 | 13 / 11 / 8 |

Follow the [earlier interval counting convention](gfn_skip_wings.md#comparison-against-the-measured-cooperative-implementation).
Include the initial forward and last inverse, a middle on every
step and the final-bit exit with 66,056 launched and 66,053
emitting warps. Price dispatch including idle epochs, the extra
role controls and converged startup on both routes. The alternate
route uses compiled helpers throughout the regular loop. The
adverse case gives helpers only to the scaled loop. Common grid
controls, polling, runtime synchronization delays, launch time
and conversion lie outside these counts.

| Direct warp visits | Control | Scaled | Reduction |
| --- | ---: | ---: | ---: |
| Internal ×1 | 166,887,744 | 163,892,640 | |
| Internal ×3 | 167,084,448 | 163,892,640 | |
| Boundary ×1 | 163,641,204 | 158,038,725 | |
| Boundary ×3 | 163,839,372 | 158,038,725 | |
| Shift one, 1,584 mixed | 264,501,157,356 | 259,600,087,845 | 1.852948% |
| Shift four, 1,584 mixed | 264,503,516,340 | 259,600,087,845 | 1.853824% |
| Both, 1,537 plain | 256,503,215,988 | 251,897,133,765 | 1.795721% |

The alternate interval reductions are 3.7342–3.7705%.
The adverse case increases work by .8010–.8606%.
The earlier 2.515–2.592% estimate counted source products.
Both models describe the same change and overlap.

### Why the columns dominate

The 44 column blocks must share 40 multiprocessors. At least
one pair of columns runs together. In the 125 steady epochs
the control's longest direct column costs 666 sites with dispatch.
The revised shortest column costs 673. Saving more on the
32 carry blocks has limited effect on this pair.

For each epoch charge 40 times the largest sum on any one
multiprocessor, plus the middle once per internal square.
The [placement enumeration](gfn_floor_placement.py) gives
20,952 role histograms and 352 distinct sets of occupied
pair and singleton types. Keep the same placement for all
130 epochs of a launch. Enforce 12 S and 10 T forward blocks.
For each present type with forward slots let its cap be the
maximum S count in one instance. A cap vector is attainable
exactly when the sum of its caps is at most 12 and the sum
weighted by type multiplicity is at least 12. Fill one instance
of each type to its cap, then distribute the remaining S blocks
in the other instances. This gives 1,981 feasible combinations
of a type set and caps. All forward epochs use the same caps.

| Internal step | Fixed placement savings range | Type sets winning for every / some assignment |
| --- | ---: | ---: |
| Direct ×1 | −5.384677% to −1.458686% | 0 / 0 |
| Direct ×3 | −5.377572% to −1.451917% | 0 / 0 |
| Helpers ×1 | −6.426478% to +5.415461% | 88 / 116 |
| Helpers ×3 | −6.425674% to +5.416741% | 88 / 116 |

Giving the revised loop its cheapest placement and the control
its costliest on every internal step, then including the boundary,
increases direct work by 1.218067% and 1.218083% on mixed inputs
and 1.221386% on plain. Even charging zero for the scaled carry
body, bootstrap and edge load leaves a .676–.683% internal
disadvantage with free reassignment. This model assumes equally
priced instructions. The device determines actual issue rates,
helper use, memory delays and waiting.

With the actual carry and all other costs fixed, reducing both
scaled forward paths equally first wins on any fixed placement
at 29 sites for ×1 and 28 for ×3. At 28 and 29 the best ×1
savings are −.080477% and +.013206%. For ×3 at 27 and 28
they are −.030161% and +.063387%. Retire further carry-only
tuning on this layout. Next test moving the first forward
weights into the preceding output or changing the column
schedule. Account for any added carry work, table traffic,
signed bounds, launch boundaries and checked exports.

### Reproduction and resources

Use the [single-thread Python prefix](gfn_skip_divide8_native.md#reproduction)
in the project directory with these arguments.

~~~text
gfn_skip_scale_native.py connected
gfn_skip_scale_native.py rows
gfn_skip_scale_native.py virtual
gfn_skip_scale_native.py stage --dir /tmp/kernels
~~~

Copy the staged tree, gfn_skip_scale_sass.py and gfn_direct_sass.py
to the [one-core Debian 13 ARM64 guest](gfn_skip_root_lift.md#reproduction-and-resources)
with g++-13 13.3.0 and the verified CUDA 13.0.2 toolkit.
Compile with NVCC 13.0.88 for sm_75.

~~~sh
nice -n 19 python3 gfn_skip_scale_sass.py --build /tmp/gfn-cuda /tmp/kernels
~~~

Copy the builds back and use the host prefix again.

~~~text
gfn_skip_scale_sass.py /tmp/kernels
gfn_skip_divide8_sass.py /tmp/kernels
gfn_skip_slope_price.py
~~~

Combined source and binary manifest
cb1dccb2e52becf287f98db84336758e2be6aec70d9eea2273562a7a7eb3f1bd.
Both control builds reproduced the preceding interval counts.
The [earlier interval replay](gfn_skip_wings_interval.py) also
passed on the integrated workers. Virtual PTX confirmed five
block barriers, two warp syncs and 24 butterfly plus one indexed
shuffle per cooperative body. The ordinary exit has two barriers.

| Selected M4 replay | CPU s | Elapsed s | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Connected including block boundaries | 13.63 | 14.61 | 213,647,360 |
| All cooperative rows | 4.93 | 5.69 | 208,502,784 |
| Virtual PTX | 5.21 | 5.61 | 205,914,112 |
| Native intervals and placement | 1.66 | 1.93 | 87,703,552 |
| Transform regression | 1.04 | 1.07 | 83,263,488 |
| Previous interval regression | 1.82 | 1.95 | 146,800,640 |
| Price replay | 1.87 | 1.90 | 80,379,904 |

The four initial pipeline builds used 9.61 CPU / 9.68 elapsed
guest seconds and four exits used 2.34 / 2.36. The two revised
scaled pipelines used 5.83 / 5.86 and exits 1.45 / 1.47, peak
255,828 KiB. The launch-bound change left the pipeline binaries
identical. The guest was removed. Pilots, file transfer and
independent checks are additional.

### Device and campaign status

The [earlier paired trial](gfn_skip_wings.md#first-allocation-result--december-21-2026)
had a second HTTP 503 before assignment, attempt
8551f61f008a4299afdfe00f079a3dee. Both receipts closed at
64.31 seconds, matched the 70-file shift-one source map and
recorded idle initial and release meters, zero CU and no report.
That trial compares the unconditional exchange to the original
cooperative ring. The two-way square has CPU and offline compiler
results only.

The [matched price replay](gfn_skip_slope_price.md) recovers
112,704.968230 / 113,828.111210 T4-years for modeled .50008825 /
.50008846 discovery with proof at nominal / .99 density. It
includes the independent replay. Candidate supply after deeper
screening, the conditional prime rates and timing transfer
remain assumptions. Assign zero elapsed savings for this revision.
