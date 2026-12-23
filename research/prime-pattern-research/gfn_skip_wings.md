# Removing the conditional selections around the column shuffles

## Protocol · December 21, 2026

Start with the [scaled inverse and parity shift](gfn_skip_root_lift.md)
at shifts one and four. Two columns each use eight shuffle
instructions with three selects per shuffle. The gross target is
48 fewer selects times 45,056 warp visits per internal square.
Include the cost of changed addresses, root loads and scheduling.
Preserve the old source packages. Test the following before taking
any elapsed time credit.

* Flip the inverse orientation at tree depths 3 and 4 for the high
  half. Compensate in the children's forward roots. Use physical
  input and output XORs 5 and 11 for the upper half of the four
  layers starting at depth 1. Each lane keeps one register of every
  pair and sends the other unconditionally.
* Compare against direct negacyclic convolution for every basis
  vector and pair at lengths 32 and 64 and dense signed inputs
  in three fields. Require every deliberately incorrect phase,
  address, root sign and shuffle to change a result.
* Verify signed bounds, address coverage, bank conflicts and
  normalized outputs at full size across the eleven fields.
  Check the two carry shapes and the generated column code.
* Compare matched builds, including registers, spills, direct
  path totals, alternate paths, loads, synchronization and
  encoded delays. Require a reduction on both shapes after
  overhead. Keep the established independent device timing
  and full search price tests for any campaign claim.

## Result · December 21, 2026

The [generator](gfn_skip_wings.py) makes both shuffles unconditional
and removes all 48 data selects. On the direct path in four native
sm_75 builds the net saving against the scaled inverse plus parity
shift is 1,716,480 warp instructions per internal square. The
elapsed difference requires actual hardware.

### Algebra and independent controls

Write h for bit 4 of the physical lane. Use [opposite logical
orientations](gfn_skip_wings_range.md) within each sibling pair.
Initially the inverse orientation at depth r is the low bit of
the zero-based node g. Flip it at depths 3 and 4 for the upper
half of the tree. The forward children use the new parent flag
P, so the changes extend to depth 5. For natural root w and
logical inverse flag S the weights in the fixed templates are

\[
 f=(-1)^{\mathrm{reverse}}w^{1-2P},\qquad
 b=(-1)^{[\neg\mathrm{direct}\,\wedge\,\neg\mathrm{swap}]}w^{2S-1}.
\]

If P differs from the forward template's reverse bit, exchange
the inputs at that register bit. The result is the usual split
times \(w^{-P}\) and a possible sign on the second branch.
Each whole branch squares, removing that sign. When S differs
from the template's swap bit, exchange the output register bit.
These exchanges combine into one fixed XOR per half-warp at
each end of a run. Depth zero uses the signed fourth root
\((-1)^h w\) at both ends and the original common inverse scale.
The two final signed operands negate together at h = 1,
preserving even half-integer rounding ties.

The [address derivation](gfn_skip_wings_address.md) gives the
forward XOR 5h, inverse XOR 11h, second-run correction and
external indices. The extra 20 pairs of roots and duplicate
signed final root use slack before the twin planes. Each bank
still takes 2,831,232 bytes. The shift-one timing base is a
separate benchmark shape. The shift-four family uses multiples
of 16.

* The [small replay](gfn_skip_wings_small.py) compares direct
  negacyclic convolution at lengths 32 and 64 in three fields.
  Early checks caught a leading span bit in the parent index,
  a leaf using the branch bit instead of its parent and the
  missing depth-one inverse XOR. After correction all 8,016
  squares agreed including every singleton and basis pair.
  All 45 changed-sign, phase, peer and addressing controls failed
  as intended. An [independent recurrence](gfn_skip_wings_range.py)
  matched 2,816 outputs at length 128 and retained the original
  signed limits. Ten fields have in-range ties where negating
  a rounded result alone would change a signed representative.
* The independent tag model verified 16,384 exchange positions,
  1,024 conflict-free shared requests and 2,560 global requests
  at four sectors each. Omitting the depth-five correction
  silently misroutes 4,096 words even with perfect bank counts.
  A [second replay](gfn_skip_wings_io.py) compiled the actual
  generated GPU input and output expressions for the host.
  All 81,920 transfers across five modes agreed with independent
  row formulas. Half-warp address spacing grows, so locality
  still needs timing.
* The full geometric square on the CPU matched all 23,068,672
  outputs. A wrong scale and a wrong root each changed 11,534,336
  outputs. Connected squares with ×3 then ×1 passed on each
  timing base, detecting 9 of 9 positive wrap controls. Peak
  sampled projection error was .000010849908. These host checks
  use undefined-behavior sanitization.

### Native comparison

The first direct XOR implementation increased Clang virtual
instruction counts from 906 to 911 forward and 953 to 976
inverse. Factoring the external offsets into two forward and
four inverse bases lowered the results to 883 and 932.
The [native audit](gfn_skip_wings_native.py) compares this final
variant to the identical previous combined source and binary at
both timing points. All four builds use 64 registers per thread
in columns and pipeline, 78 in the middle and zero stack, spill
and local bytes. Both disassemblers agree. Synchronization counts
match in all five kernels. Standalone forward and inverse code
through EXIT fell from 633 and 654 to 614 and 635, keeping all
eight shuffles per direction.

The new alternate column helper uses a different register
assignment. A separate checker follows immediate values,
moves and shuffle inputs through all eight calls and compares
their outputs with the direct locations. The carry helper
clears the high return register via MOV. Its guard checks the
exact opcode before reusing the old register tests. Original
packages and guards retain their pins. In a separate fault run,
changing each direct XOR from 16 to 8 rejected 96 cases and
overwriting the mask before each alternate call rejected 96.

Both timing bases yield the following direct counts. Use the
[same scope](gfn_skip_root_lift.md) including idle dispatch,
middle and carry, excluding common grid controls, polling,
bootstrap, startup and interval boundaries.

| Per internal square | Combined ×1 | New ×1 | Combined ×3 | New ×3 |
| --- | ---: | ---: | ---: | ---: |
| Warp instructions | 168,112,544 | 166,396,064 | 168,309,152 | 166,592,672 |
| Encoded stall sums | 349,635,520 | 341,757,792 | 349,460,704 | 341,359,104 |
| Dependency wait sites | 9,708,576 | 8,855,904 | 9,663,872 | 8,725,184 |
| Global load sites | 6,774,784 | 6,774,784 | 6,774,784 | 6,774,784 |

Direct issues fall 1.019838–1.021030% and encoded stall sums
2.253126–2.318315%. Relative to the original compact row
the measured combined instruction count difference is
2.275548–2.353340% across both builds and multipliers.
Both-helper savings against the combined predecessor drop to
.311366–.311599% of issues. Each matched route and placement
reduces the static peak on 352/352 supports. Allowing placement
changes on the direct path can instead increase the peak .250742%.
Independent route and placement changes can increase it 7.709094%.

Timing must include the real interval and all conversion work.
The next test is the paired trial with independent shift-four
replication, subject to the existing price and incident checks.
The earlier scaled-root trial received HTTP 503 before GPU
assignment. These static results carry zero campaign credit.

### Reproduction and resources

On the M4 use the [one-thread Python prefix](gfn_skip_wings_range.md)
with the following arguments.

~~~text
gfn_skip_wings_small.py
gfn_skip_wings_range.py
gfn_skip_wings_address.py
gfn_skip_wings_io.py
gfn_skip_wings.py geometric
gfn_skip_wings.py connected
gfn_skip_wings.py compiler
gfn_skip_wings.py stage --dir /tmp/all
~~~

In the [same disposable Debian 13 ARM64 setup](gfn_skip_root_lift.md#reproduction-and-resources)
with one CPU, 1 GiB RAM, no host mounts, g++-13 13.3.0 and the seven
verified CUDA 13.0.2 archives, compile at nice 19.

~~~python
from pathlib import Path
from gfn_direct_sass import build

folder = Path("/tmp/all")
arms = sorted(p.name for p in folder.iterdir() if p.is_dir())
assert len(arms) == 4
build(folder, Path("/tmp/cuda-tools"), arms)
~~~

Run `gfn_skip_wings_native.py /tmp/all` on the copied build
tree with both disassemblies. The four-build source map is
`24760a9a0532c671991b5aae8760fdfc1075f845b122a3b34398a883de04d2ef`.
The temporary guest used 8.58 CPU / 8.67 elapsed seconds for
the four builds and disassemblies at 255,752 KiB peak. Guest
stopped and deleted. Host timings exclude package preparation,
exploratory work and independent checks documented separately.

| M4 final test | CPU s | Wall s | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Small | .43 | .44 | 45,219,840 |
| Endpoints | 1.61 | 2.20 | 127,385,600 |
| Geometric | 5.71 | 6.81 | 188,268,544 |
| Connected | 15.26 | 16.53 | 354,123,776 |
| Factored Clang | 2.01 | 2.13 | 158,138,368 |
| Native audit | 1.54 | 1.58 | 89,309,184 |

### Search estimate sanity check

A separate 55-digit recomputation of the [budget](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
reproduced 112,704.968230 and 113,828.111210 T4-years. The
caps are 1,569,772 and 1,585,636 full candidate jobs. Retry
tickets pay for individual spans. The 32 subdivisions are
candidate width groups. Screening accounts for 1,517.543111
T4-years before four extra days. Nominal initial work accounts
for 109,893.420447, retries for 1,174.868095 and fixed costs
including proof and audit for 119.125625. The [timing rate](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
extrapolates 9,360 scored steps per implementation across two
allocations to roughly 332 million steps per job.

For the [fixed lists](gfn_wave_shared.py), recompute score
with 256 endpoints and offsets −.5 and −.25 respectively.
The following percentages vary only the conditional prime rate.
The measured 46-bit count is 3,129,803. The full deeper
survival and [79-bit prime marginal](gfn_wave_final.md#conditioning-on-the-final-screen)
are assumptions.

| Relative rate | 1,569,772 cap | 1,585,636 cap |
| --- | ---: | ---: |
| 1 | 50.00882501% | 50.35863215% |
| .999 | 49.97406158% | 50.32376466% |
| .99 | 49.66009425% | 50.00884633% |
| .90 | 46.40929145% | 46.74704547% |

Bisection puts the nominal list's 50% crossing at a relative
rate decline of .02539252%. This is a sensitivity of the model
score. The true discovery probability is unknown. Repricing
used 1.05 independent CPU seconds and the separate fixed-list
sweep took 2.42 CPU / 2.50 elapsed seconds, 78,462,976 bytes peak.

## Integrated timing protocol · December 21, 2026

Choose the unconditional exchange at both points for the
[supervised T4 run](gfn_skip_wings_t4.py). The [odd-row
experiments](gfn_skip_odd.md) reduce direct issues further
but give mixed peak and alternate path results. Use the
original cooperative ring as the paired device control.
Keep the [phase and order checks](gfn_ring_interval.md#timing-gates)
including a 1% overall elapsed saving across 24,968 scored
steps per arm per allocation, positive savings within each
phase, half, order and matched slot, and the 2% drift cap.
Require the independent [timing and two cost calculations](gfn_skip_slope_price.md)
at both densities on each input and pooled. Include the
conversion in every revised draw and preserve all screening,
recovery, proof, audit and independent replay costs.

Use the one-thread prefix above. First check idle status with
gfn_skip_wings_t4.py --point one --status. Request one free
zero-balance T4 via --point one --run with a 780 s work
cutoff. After release run gfn_skip_wings_replay.py --one ID.
Only on a pass use a separate --point four --run and feed
both closed IDs to --one ID --replication SECOND_ID. A first
timing alone receives zero credit. Keep all raw timings.

## Offline validation of the paired workers

The [replay](gfn_skip_wings_replay.py) pins both 70-file
packages, including the old arithmetic control, the new
header, driver and distinct success marker. Isolated imports
and both build choices agreed. The 3,197 exponent bits agreed
with the independent schedule. Source map digests follow.

~~~text
one  86b6a937fbb887c26c61c0dbc1adc75eb75b61934b403c2797da78d8bcb32b2a
four cbd0aeeda681102f0ad086a437ec5ec398bcc1ed1b23c6f3a405ed3fbe691ec3
~~~

Each native sm_75 build matched all 11,568 control and 9,344
revised assembly sites and operands against independent builds.
The 19 timed and four conversion and validation kernels on each
input have zero local, stack and spill bytes. Registers per
thread, in replay order, are 63, 62, 80, 59, 59, 63, 63, 80,
59, 59, 64, 64, 64, 64, 78, 60, 60, 64, 64, 64, 30, 60 and 36.
Runtime residency still requires a device check.

Host controller replays restored 96 field images and 48 parity
images and caught seven injected restart errors per shape.
Each shape converted and refreshed 23,068,672 words in separate
full-size checks. Using stale parity changed 1,053,988 / 1,052,738
positions. Per shape the two receipt readers rejected 353 and 201
damaged or mislabeled cases, including confused success markers.
Both single and pooled synthetic price checks passed. The launch
tests exercised 18 traces and seven faults per shape. Synthetic
durations exercise the acceptance logic only.

### Comparison against the measured cooperative implementation

The [paired instruction replay](gfn_skip_wings_interval.py)
checks the two original [T4 source manifests](gfn_ring_sustained_replay.py)
and matches the ring kernel, transform, carry, carry plan and
original timing routine to the proposed control. The earlier
measurements used shorter slices. Replaying those two archived
receipts passed the device and price checks. The new comparison
counts the two arms compiled together offline for the longer
intervals. It makes no assumption about binary identity across
different CUDA toolchains.

Count one visit per warp instruction, expanding all four original
two-iteration loops. Follow the direct routes, weight the 128
carry tiles and both active and idle column roles, and charge
the first warp of each carry block for initialization. Include
the new entry move, two reconvergence setup instructions and
one join per epoch. Common control, grid synchronization and
polling, launch overhead and conversion are outside these
counts. Model startup with the converged warp sync in both
arms. The alternate route charges both extra arithmetic helpers
throughout the revised regular loop.

| Component | Original ×1 | Revised ×1 | Original ×3 | Revised ×3 |
| --- | ---: | ---: | ---: | ---: |
| Internal visits | 234,533,120 | 166,887,744 | 234,533,120 | 167,084,448 |
| Boundary visits | 233,014,544 | 163,641,204 | 233,146,650 | 163,839,372 |
| Regular low, high and wide IMAD sites | 68,893,664 | 68,934,624 | 68,914,144 | 68,819,584 |
| Regular global load sites | 8,716,288 | 6,774,784 | 8,716,288 | 6,774,784 |

Regular counts include the middle, columns and carry before
initialization and dispatch. Multiply instruction counts differ
by less than .14%. Load instruction counts fall 22.2744%.
Transaction counts and memory latency depend on the hardware.

In each n-step interval use n−1 internal launches and one
boundary comprising the initial column, one middle, final
column and the final ordinary carry. The latter has 66,056
warps through the early exit and 66,053 emitting warps.
The mixed schedules have 784 and 796 triples, ending in ×3
and ×1 respectively. The plain schedule has 1,537 ×1 steps.
An independent integer sum from role lengths reproduced all
nine distinct original, direct and alternate totals.

| Interval | Original visits | Revised visits | Revised with helpers | Direct reduction | Discount original | Discount and helpers |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Mixed one | 371,499,075,610 | 264,501,157,356 | 277,067,644,396 | 28.801665% | 23.067194% | 19.412105% |
| Mixed four | 371,498,943,504 | 264,503,516,340 | 277,069,151,412 | 28.801004% | 23.066478% | 19.411636% |
| Plain both | 360,475,886,864 | 256,503,215,988 | 268,746,389,364 | 28.843169% | 23.112038% | 19.442093% |

The discount gives the [388 disabled or untaken sites](gfn_direct_sass.md#check-after-removing-disabled-instructions)
per original middle warp zero cost. These are alternative
instruction counts. Even the last column supplies no lower
bound on time saved. The earlier 2.28–2.35% figure uses a
different control, the already optimized compact row, and
overlaps this comparison.

### Worker reproduction and resources

Start with an empty directory. Use the pinned Python prefix
above for the first two commands, then the [integrated CUDA
compilation procedure](gfn_skip_interval.md#reproduction-and-resources)
for both compile.json files, then the remaining three commands.

~~~text
gfn_skip_wings_replay.py --stage /tmp/wing-workers
gfn_skip_wings_replay.py --replay /tmp/wing-workers
gfn_skip_wings_replay.py --audit /tmp/wing-workers
gfn_skip_wings_replay.py --controls /tmp/wing-workers
gfn_skip_wings_interval.py /tmp/wing-workers
~~~

| Selected M4 checks | CPU s | Wall s | Peak bytes |
| --- | ---: | ---: | ---: |
| Worker staging | 1.66 | 1.72 | 82,935,808 |
| Conversion, refresh, restart | 7.88 | 9.79 | 308,838,400 |
| Integrated audit | 1.54 | 1.65 | 158,400,512 |
| Receipt and launch checks | 5.03 | 5.63 | 122,634,240 |
| Paired interval counts | 2.02 | 2.20 | 142,524,416 |
| Archived sustained receipt replay | 4.10 | 4.65 | 81,756,160 |
| Current serial price replay | 2.54 | 2.60 | 79,970,304 |

The two complete CUDA 13.0.88 builds used 27.47 guest CPU /
27.68 wall seconds, peak 374,404 KiB. The one-core 1 GiB
compiler guest was removed. Pilots and additional checks
are separate.

### First allocation result · December 21, 2026

Attempt 5019e0201c244e438ab1f7c6b7c302b1 returned HTTP 503
before assignment. The supervisor checked for delayed allocation
and closed at 64.31 seconds. The archived 70-file source map
matched the shift-one pin. No endpoint or report was created.
The initial, release and subsequent meters showed an idle
account with zero balance, zero hourly rate and zero CU
charged. The M4 controller used 2.64 CPU / 67.63 elapsed
seconds, peak 127,844,352 bytes.

The [cost replay](gfn_skip_slope_price.py) reproduced the
nominal and .99 density budgets of 112,704.968230 and
113,828.111210 T4-years. A hypothetical uniform 1% reduction
in sustained arithmetic would save 1,080.436073 / 1,091.361496
T4-years before conversion at the current prices. This
sensitivity is separate from all compiled counts. The
shift-one measurement and independent shift-four timing
remain outstanding.
