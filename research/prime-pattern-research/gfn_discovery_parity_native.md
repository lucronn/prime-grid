# Native comparison of complete parity and shifted trials

## Protocol before the first NVIDIA build · December 21, 2026

Compile both complete payloads with their original sm_75 commands.
Pin the [shifted](gfn_discovery_shift_slice.md#t4-pilot-protocol-before-allocation)
and [parity](gfn_discovery_parity_chain.md#joined-cpu-results-and-extra-checks-before-allocation)
source manifests. Recover the embedded device code from each
linked executable. Verify two disassemblies against each other
and the raw instruction bytes. Require eight expected kernels per
arm, zero spills, stack and local memory, at most 64 registers
per cooperative thread, and room for the requested blocks at
each standalone launch. Check both multipliers. Fix any build
defect before another hardware request.

Use one temporary Debian 13 ARM64 guest with one core, 1 GiB
and the previously verified CUDA 13.0.2 toolkit. Compile at low
priority. Do not execute a prime search. First compare the
cooperative roles on the same 142-epoch dispatch, then include
the complete middle, forward, inverse and standalone carry paths
for slices of length 33 and 32. Track visits, encoded issue
distance and nonempty dependency wait masks. Keep polling outside
the comparison, count the initial partial warp and retain any
adverse metric. Compare the parity bytes against a packed plane
including the bootstrap and two halo positions.

The arms use different candidate populations and draw state.
Require the same [conditional campaign comparison](gfn_discovery_parity_chain.md#comparison-with-the-revised-survival-estimate)
before applying any improvement. The prior V timing reference
uses a different schedule. These two trials isolate the incremental
change between proposals and can reject a build or prioritize a
measurement. Neither instruction counts nor peak bandwidth
establish elapsed savings.

## Schedule hypothesis before solving

The parity inverse column exceeds the forward by 22 visits, 21
spacing units and three wait sites. Each exceeds the idle column.
The first eight blocks have idle upper halves. Assign the first eight
inverses to these blocks instead of forwards on carry waves. This can
keep an inverse off the busiest block whenever there are at most eight.
Use the same lane geometry, 128 ordered carries and half-field work.

Try to reach 54 inverse peaks in the minimum 141 epochs, with the
existing 108-image live limit first, then a relaxed limit. Count
an inverse peak for any inverse on an epoch without carry and for
more than eight inverses on an epoch with carry. Check a counting
lower bound independent of the live limit and schedule widths. Try a
142-epoch alternative if an empty column wave can compensate for
the extra barrier. Require all three modeled peak prices to improve
over the 142-epoch reference, and check the new dispatch words with
the independent physical ownership checker. Compare against the
unchanged carry dependencies and account for live images before
interpreting a potential saving. Do not multiply the instruction
and placement effects.

## Compiled 142-epoch trials

The [offline build](gfn_discovery_parity_native.py) checked both
source manifests, extracted the eight-kernel module from each linked
executable and matched cuobjdump, nvdisasm and the instruction control
bytes. The other embedded module had zero kernels. All eight kernels
in both builds passed the register, stack, spill, local memory and
capacity checks. The parity pipeline uses 64 registers per thread
and 65,536 dynamic shared bytes per block. Each column uses 64
registers and 32 KiB, the middle 80 and 17 KiB, each exit 43 and
7 KiB. Both multipliers agree on each role.

| sm_75 module | Static sites | SHA256 |
| --- | ---: | --- |
| Shift | 10,968 | `e63885abcb4832e8529f5c3327026ef1b6da2f1d95096ca9f62ed88f8591fe40` |
| Parity | 9,128 | `05bf3a28fda39af2f08d619053dfd831596bccf91faf96167b7383c4289bb6d6` |

The [path replay](gfn_discovery_parity_work.py) counts instruction
visits, encoded issue spacing and sites with nonempty wait masks, in
that order. A wait site may incur zero actual delay. Polling at the
grid barrier is outside this model. The bootstrap average includes
one seed warp and fifteen other warps per carrying block.

| Role | Shift | Parity |
| --- | ---: | ---: |
| Inverse | 819, 1609, 38 | 672, 1399, 39 |
| Forward | 816, 1641, 42 | 650, 1378, 36 |
| Carry | 409, 865, 17 | 410, 861, 16 |
| Bootstrap | 433, 945.75, 18.6875 | 435.375, 943.0625, 17.75 |
| Idle column | 20, 62, 2 | 20, 63, 2 |
| Idle carry | 11, 41, 2 | 11, 42, 2 |
| Common | 1426, 8378, 142 | 1423, 8376, 142 |
| Middle | 2565, 4556, 66 | 1422, 2908, 67 |

For each cooperative epoch, sum the two half-block costs in each
block and take their maximum. Add common work for each half. This
gives (171674, 360704.75, 8397.6875) for shift and
(150885.375, 326246.0625, 7893.75) for parity. Multiply these
maxima by 640 for an equivalent whole-grid price. The alternative
sum uses the actual counts of roles over the grid. A slice includes
one middle per step, one standalone boundary at the end and cooperative
boundaries for the other steps. Separate launches use the standalone
boundary throughout.

| Decrease over 33 steps | Visits | Spacing | Wait sites |
| --- | ---: | ---: | ---: |
| Cooperative sum versus shift | 30.041404% | 22.743812% | 2.947997% |
| Cooperative maximum versus shift | 28.783841% | 22.050974% | 3.173499% |
| Maximum versus fixed mixed shift | 18.506942% | 14.736755% | −1.217330% |
| Maximum versus padded fixed mixed shift | 15.184843% | 11.952903% | 1.026759% |
| Separate versus shift | 30.079361% | 20.951690% | −2.511038% |

The 32-step maxima versus shift give 28.785042%, 22.049998%
and 3.168785%. An independent calculation checked the totals,
including four two-trip loops in the shift middle and three
wholly padded early-exit warps. Against the [earlier V control](gfn_discovery_direct_stress.md#what-the-two-t4-receipts-measure)
the internal boundary plus middle has minimum proxy reductions of
18.31216535%, 17.36638970% and 16.21852274% at relative middle
weights 1/2, 1 and 2. All 213 placement masks and 12 price rays
were tested. Wait sites alone bind in each case. This comparison
excludes exits, cache effects, synchronization time and clock changes.

The independent parity traffic count agrees on 6,324,224 bytes for
an internal boundary and 10,288,000 for the final exit. Each warp
instruction touches 32-byte sectors. Simple bit packing still touches
one sector per internal group. At a flat 320 GB/s the ideal saving
from reading and writing only one bit per position would be 18.50
to 18.52 microseconds per step in this additive model. Defer packing.

## A sharp schedule bound

Use 40 column slots and 32 synchronized carry blocks. Each of 128
tiles requires 22 inverse jobs, an ordered carry and 22 forwards.
The eleven odd halves of the last tile must also be ready before
the first carry. There are 5,632 column jobs, so 141 epochs leave
only eight unused slots. A job stays live through its forward epoch.

Let K count inverse peaks after assigning inverses to blocks 0 to 7
first. With 141 epochs every wave has at least 32 jobs. In a carry
wave the busiest block always carries. Its column is an inverse
exactly when there are more than eight inverses. In a wave without
a carry any inverse is a peak. All 2,816 inverses finish before the
last carry, which must precede another epoch for the last forwards.
Thus at E epochs the inverse capacity satisfies

\[
2816 \le 8(E-2)+32K.
\]

At E = 141 this gives **K ≥ 54**. The [solver and replay](gfn_discovery_parity_retime.py)
attain 54 using 140 widths of 40 followed by 32, live cap 128 and
cumulative live count 15,170. Fixed-width caps 108 and 126 attained
68 and 55 peaks. A second frontier allows every slack placement and
every legal bootstrap. For fixed completed carries, inverses and
peaks it keeps the greatest completed forward count. An earlier
forward only frees space and its old slot can stay idle. The frontier
rejects 54 at cap 127 and accepts 55. An independent reverse search
tracked both counts explicitly and minimized accumulated loss
\(8+32[\mathrm{peak}]-\mathrm{inverses}\) per wave. Its cap-127
frontier for 54 peaks emptied after removing the last 40 waves.
This proves the minimum live cap of 128 for 54 peaks in this model.

For E = 141 + d the bound allows at most \(\lceil d/4\rceil\)
fewer peaks. Write I, F, C, B for inverse, forward, carry and
bootstrap prices and L, U for the two idle prices. Relative to
\(EF+127C+B+(E-128)U+K(I-F)\), each empty wave discounts at
most F−L and each wave with 1 to 8 jobs discounts at most B−U.
If a waves are empty and b are narrow then
\(40a+32b\le40d+8\), so \(b\le4(d-a)/3\) by integrality.
Each of the three prices has \(4(B-U)\le3(F-L)\). The combined
discount is at most d(F−L). Relative to the 141 optimum the
excess is at least \(d(L+U)-(I-F)\lceil d/4\rceil\), at least
9d visits, 84d spacing units and d wait sites before common work.
This argument concerns the specified paired role prices only.

## Physical check and memory trade-off

The [packed dispatch checker](gfn_discovery_shift_order.py) verified
all job offsets, roots, carry groups, predecessors and strict barrier
dependencies. The shorter initializer keeps 152 words per block.
Its padded SHA256 is `99eca300fc6df7809e84cdceef1e061fc846584316aaefeac3d66e69b3c9c2fe`.
The checker rejected 22 delayed first-tile halves, 11 delayed seam
halves and a stale 142-iteration loop that would read padding as
a tile-zero carry. Clang generated 2,606 virtual sites for each
pipeline. The full [UBSan CPU chain](gfn_discovery_parity_chain.py)
at d = 484 matched all 46,137,344 shuffled inverse and carried words
in the 141-epoch boundary. The subsequent standalone square, both
restarts and opposite wrap draws 1212 and 1220 passed.

For unchanged native lowering, removing PCs 8, 9 and 2025 through
2032 once per half removes (10, 59, 1) from the common charge.
The 141-epoch optimum then costs (148312.375, 322902.0625, 7595.75).
The 33-step peak model improves by 0.996152%, 0.612202% and
2.298726% against the original parity dispatch. Summing the
actual warp paths gives only **0.020750%, 0.042704%, 0.048562%**.
All 141-epoch plans perform the same useful column and carry jobs.
Simply permuting the old 142 waves reduces peak visits by 0.102209%
and leaves summed visits equal. A new native build is needed to
check the shorter loop assumption.

The locality control on the same widths minimizes cumulative live
images first, yielding 11,208 with a peak of 108. The original
142-wave schedule has 11,033 with a peak of 89. The 54-peak plan
raises the live footprint from 2.78125 to 4 MiB before roots, draws
and parity. Compare fully associative LRU data and draw traffic over
512 rows in phase order and striped order, each with 3, 3.5 and
4 MiB available. Each compressed trace also matched a literal
four-row replay. Extra 32-byte sectors relative to the original are

| Plan | Phase order | Striped order |
| --- | --- | --- |
| Locality control | 31,488 / 43,852 / 63,488 | 40,960 / 63,488 / 82,888 |
| 68 peaks | 3,933,604 / 2,188,320 / 1,101,908 | 1,711,712 / 1,066,696 / 865,392 |
| 55 peaks | 3,990,628 / 3,092,264 / 2,404,352 | 2,771,600 / 2,453,828 / 1,817,100 |
| 54 peaks | 4,000,536 / 3,206,200 / 2,621,440 | 2,919,188 / 2,678,436 / 2,074,368 |

The 54-peak plan adds 207.44 to 400.05 microseconds if every
extra sector transfers at 320 GB/s with no overlap. These order
and capacity sensitivities omit roots and parity accesses. They
give no hardware lower bound. Keep the original cooperative trial
for the first timing. A matched 141-epoch test should include the
locality control, which saves 0.365862% of peak visits in 33 steps.

## Reproduction and decision

Use the [offline Python prefix](gfn_discovery_survival.md#reproduction-and-resources)
with these arguments. The first command stages the two original
payloads into an empty directory. Run the build in the ARM64
guest with NVCC 13.0.88, g++-13 13.3.0 and CUDA 13.0.2 with
lib64 pointing to lib. Copy the built directory back for audit.
The last three commands use the current temporary local archives.

~~~text
gfn_discovery_parity_native.py stage TRIALS
gfn_discovery_parity_native.py build TRIALS --toolkit /var/tmp/gfn-cuda
gfn_discovery_parity_native.py audit /tmp/gfn-parity-native.KYbliCBb/compiled
gfn_discovery_parity_work.py /tmp/gfn-parity-native.KYbliCBb/compiled /tmp/gfn-middle.bnzvdVdB/high /tmp/gfn-seven.F3FWAWlG/reference
gfn_discovery_parity_retime.py /tmp/gfn-parity-native.KYbliCBb/compiled --traffic --replay
~~~

The one-core guest build took 5.94 CPU / 5.99 elapsed seconds
and peaked at 352,484 KiB. The guest was removed after extraction.
The final M4 path audit took 1.54 CPU / 1.57 elapsed seconds.
The combined schedule, cache and physical replay took 16.69 CPU /
16.98 elapsed seconds with peak RSS 351,879,168 bytes. Original
shift controls and 76 negative checks passed. Colab status was
idle with zero assignments and zero CU per hour.

The [matched pricing replay](gfn_discovery_parity_chain.md#comparison-with-the-revised-survival-estimate)
requires a 3.142137% nominal arithmetic time reduction to tie, rising
to 3.772024% with extra screen and restart costs. Parity needs
1,600,004 primaries versus 1,562,267 under the nominal control.
The [funded ceiling](gfn_discovery_survival.md#joint-support-and-revised-50-price)
and [mean with early stopping](gfn_discovery_stop.md) remain different
quantities. Credit zero incremental time saving until matched device
timings, sustained rates and the check and recovery costs support it.
