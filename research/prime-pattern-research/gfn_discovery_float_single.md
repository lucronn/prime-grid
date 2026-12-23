# Balancing two integer rows with one binary32 row

## Offline test · December 22, 2026

In the [original device test](gfn_discovery_float_middle.md), B's
integer-only mode I processed four rows serially on eight warps
while sixteen warps were inactive. Its GPU time alone exceeded
eleven-field K by 34.48%. Split each pair of floating-point rows
into two blocks, each owning one floating-point and two integer
rows with independent 256-thread subgroups. Eliminate the serial
loop and its scratch recycling barrier. This retains the 8+4
arithmetic and changes both the execution order and data access.

Test one shared block layout on the original four small fields.
Check all addresses and barriers, including 64-bit transfers.
Require the full physical packed transform to match the integer
polarization oracle at length 2^21 and the host two-step carry
replay. Verify the field and row ownership for the integer path.
Use the frozen K arithmetic, original integer rows, shortest valid
scratch layout for one FP row, and the same NVCC settings. Require
zero spills, at most 80 registers per thread for 768 threads,
51,200 shared bytes and no extra global pass. Record any penalty
for splitting a high-byte sector across two blocks.

Evaluate the two compiled warp paths separately. Use the
[existing estimate](gfn_discovery_float_middle_native.py) for
integer product weight 1 and 2. Charge two launches of 1,024
blocks, each rounding up to 26 per busiest SM. Calculate the
minimum overlap needed at unchanged boundary price and with a
relaxed lower bound. Also price each instruction type at full
overlap and at the overlap suggested by the former B experiment.
These are conditional engineering costs. Only advance to a
possible instrumented timing test if the implementation passes
arithmetic, resources and at least one complete-step price.
No further GPU request or candidate screening in this study.

## Result

The [single-row implementation](gfn_discovery_float_single.py)
passed the host arithmetic and resource checks. It removes the
four-iteration integer loop. The resulting arithmetic estimate
only wins at high assumed overlap, and the [measured mixed designs](gfn_discovery_float_middle.md#why-the-previous-price-model-missed)
ran slower than that estimator allows even at zero overlap.
This version has **no measured GPU speedup**. The next decisive
test is an isolated device timing of this new block including
its two disabled-side controls. Avoid integrating the outer
pipeline until it beats both the all-integer and serial controls.

### Implementation and arithmetic

Each of two grids has 512 by 2 blocks, one grid per binary32
size class. With field f and block index x, the first 256 threads
own row x of f. The other two groups take block x of integer
fields 2f and 2f+1 in the old row permutation. This covers
2,048 floating-point rows and 4,096 integer rows once each.
The groups use separate named barriers 1, 2, 3 with 256 arrivals
and disjoint scratch of 16,384, 17,408 and 17,408 bytes.
The kernel needs an opt-in dynamic allocation of 51,200 bytes.

For \(t=0,\ldots,255\), the outer middle address is
\((4\lfloor t/16\rfloor+f)8192+16x+(t\bmod16)\),
with stride \(16\cdot4\cdot8192\) between register entries.
The old half-warp and half-block lane numbers are respectively
\(32\lfloor t/16\rfloor+16(x\bmod2)+(t\bmod16)\)
and \(256(x\bmod2)+t\). Substitution gives the same global
coordinates, root table entries and terminal indices. In shared
memory the logical word \(256h+16m+l\) occupies
\(512\lfloor h/2\rfloor+32m+2(l\mathbin{\mathrm{xor}}m)+(h\bmod2)\).
Consecutive h values in each pair use one 64-bit instruction.

The [independent mapping replay](gfn_discovery_float_single_map.py)
covered 16,384 transferred words, 1,024 bank requests, all
8,388,608 packed coordinates and 131,072 terminal entries per
field. Of the 4,096 transfers at each outer exchange, 3,584
cross warps. Neither inner exchange crosses a warp. Using scalar
outer transfers touches only 16 banks per warp. Removing the
XOR from the inner transfer leaves two banks, and the old
half-warp stride would place 2,048 words out of range.

Clang with undefined-behavior checks matched all 8,388,608
coefficients of the new packed transform against the dense
integer polarization oracle. The unchanged geometric control
and low-word and scale mutations also passed. The full two-step
host replay at d = 484 agreed on 25,165,824 words at each of
two inverse and two carried outputs. This passed with both the
original and [folded carry](gfn_discovery_float_emit.py).
The integer path uses its existing host arithmetic. Device
synchronization still needs a real execution.

### An exact traffic minimum

Each handoff between single middle rows and 16-column jobs has
\(n=4\cdot512\cdot256=524,288\) intersections. Each
contains 16 explicit 24-bit words, or 48 bytes. For the same
materialized bytes, with one owner at each end and coalescing
only within a job, any packing requires at least **3.5n sector
requests** for one write and one read. Count requests before
cache reuse. Padding is allowed.

A pure 32-byte sector serves one intersection, costing at least
two requests. A mixed sector costs at least three because the
two intersections differ in a row or column owner. Let p count
pure sectors and s count all occupied sectors. Then requests
are at least \(3s-p\), with \(s\ge1.5n\). If \(p\le n\)
this proves the claim. For \(p>n\), a cell with k positive
pure sectors uses at most 48 of their bytes, wasting at least
\(16(k-1)\) bytes, including k = 1 by nonnegativity.
Thus \(s\ge1.5n+(p-n)/2\), which only raises the minimum.
Equality needs one full pure sector per cell with the remaining
16 bytes paired across two cells sharing an owner.

The split arrays attain the minimum. The 16-bit lows use
one full sector per cell on each side. High bytes need one
request per cell at the middle and one per two cells at the
columns. Total traffic is 1,835,008 requests or 56 MiB per
handoff, 112 MiB for both. The earlier paired-row job shares
96 bytes with each column job, giving 96 MiB for both.
Changing byte placement alone cannot recover the 16 MiB
difference. A dynamic program over 16-byte pieces checked
the optimum on 1×2, 1×3, 2×2 and 2×3 instances, permitting
half-empty sectors. Compression, sharing between jobs and
different job shapes can change the bound.

### Compiled work and price thresholds

The [native audit](gfn_discovery_float_single_native.py) verified
the staged source and module hashes, both disassemblers, and
both converged branches of each kernel. Both variants used 80
registers per thread, zero spills and zero stack. Each path
has two named barriers. The binary32 path retains eight
64-bit stores and eight 64-bit loads at the outer exchanges.

| Warp path | Visits | FP | Integer | Wide/high subset |
| --- | ---: | ---: | ---: | ---: |
| Small, one integer partner | 1,359 | 0 | 1,188 | 280 |
| Small, FP | 2,298 | 1,612 | 372 | 95 |
| Large, one integer partner | 1,376 | 0 | 1,204 | 281 |
| Large, FP | 2,707 | 2,020 | 373 | 95 |

Let t be wide-product weight minus one in [0,1]. Summing two
integer and one floating-point group per block, the integer
count dominates the FP count and half the total visits for
both sizes. With assumed overlap a, each of two launches
charges 26 blocks of eight-warp groups in 16-warp units.
The middle price is exactly
\(71,877 + 17,056t + 47,216(1-a)\).
For the [154-epoch placement](gfn_discovery_float_group.py),
each active epoch needs 32 identical carries. Take the larger
of the maximum idle price and the 32nd smallest active price
among the slots. Every slot costs at least its idle price and
the 32 cheapest active slots achieve this bound. Epoch prices
are continuous and nonincreasing in a. The middle is strictly
decreasing. The program solves for the tie and substitutes
each answer using exact fractions.

| Wide weight | Grouped break-even overlap | Optimistic lower limit | Step saving at 100% | At 98% | At 90% | At 43.033407% |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 98.852% | 93.270% | +0.374% | −0.304% | −3.234% | −22.129% |
| 2 | 85.254% | 67.160% | +4.957% | +4.356% | +1.706% | −15.179% |

The grouped tie points are 73789/74646 and 1238075/1452224.
Even granting the [boundary floor](gfn_discovery_float_middle.md#bound-on-reordering-the-boundary)
at full overlap, the tie requirements are 704615/755456 and
2536809/3777280. Since the floor and middle are affine in t
and the K upper chord is affine, at or below the smaller
threshold **no reassignment of these boundary roles can win**
anywhere in this price range. The final column is a sensitivity.
Measured apparent overlap does not identify the pressure parameter.

For a separate timing sensitivity, grant the integer-only part
twice its original throughput and keep the FP-only time
unchanged even though its warp count halves. The two event
times would be 0.689898 and 0.763902 ms. To beat K at
1.026015 ms requires apparent overlap above 62.007%.
Reusing the observed 43.033% gives 1.156914 ms. A new trial
needs direct controls because the isolated times, clocks and
scheduling can all change.

### Reproduction and resources

The [offline environment](gfn_discovery_prefix42.md#reproduction)
ran the map in 0.12 M4 CPU seconds, the first full replay in
12.42, the folded replay in 11.00 and the compiled audit in
1.24. Peak host resident size was 195,936,256 bytes. The
single-core 1 GiB Debian 13 guest used CUDA 13.0.88 and
g++-13 13.3.0. Its build took 1.647559 CPU seconds with
149,756 KiB peak, excluding setup. The guest was removed.
This follow-up used zero GPU time.

~~~sh
python -B gfn_discovery_float_single_map.py
python -B gfn_discovery_float_single.py
python -B gfn_discovery_float_single.py --stage /var/tmp/single
~~~

Copy the stage and `gfn_discovery_float_native.py` and
`gfn_direct_sass.py` into /var/tmp of the
[compiler environment](gfn_direct_sass.md#reproduction).
Run the following from that directory, then return the
compiled folder to the host.

~~~sh
NVCC_PREPEND_FLAGS=--fmad=false python3 -B -c 'from pathlib import Path
from gfn_discovery_float_native import build
build(Path("/var/tmp"), Path("/var/tmp/gfn-cuda"), ("single",))'
~~~

On the host run `python -B gfn_discovery_float_single_native.py COMPILED_FOLDER`.
The source manifest is `bb138494043c9faa99c836f7b849599a58697c8cc69448cc6658aa220599e236`
and the pinned sm_75 image is
`25447bcde52673343079e20ba6e8a6554061b7c1ad4af314c49bf6b3c813af57`.
