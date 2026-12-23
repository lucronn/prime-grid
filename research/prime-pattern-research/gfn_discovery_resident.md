# Keeping eight columns on chip across a parity carry

## Protocol before the integrated replay · December 22, 2026

The [cooperative implementation](gfn_discovery_signed_traffic.md)
uses the tiled work image as both inverse output and forward input.
Try retaining all eleven fields of eight columns × 512 rows in
one block. This could avoid four 88 MiB transfers per internal
square. The [older six-field strip](gfn_strip.md#t4-comparison)
lost 48.58% on device despite a substantial sector saving.
Keep the present middle transform, scales, protected exits, table
of draws and both parity buffers. Compare against the K arithmetic.

* Use 40 blocks with 512 threads, 32 strips of 104 columns and
  eight of 96. Invert the preceding two columns before any write
  to the common work image. Exchange the signed six-word record
  and slope only at the start of each strip. Require exactly one
  grid synchronization before processing the strips independently.
  Within each strip give one lane each row, including all eight
  digits of a group in order. Invert two fields at a time, park
  eight fields in registers and leave three in shared memory.
  One shared arena must fit in 65,536 bytes. One resident block
  on a T4 allows at most 128 registers per thread.
* Compare every load, transpose and exchange address against the
  physical layout, checking XOR partners, bank conflicts, sectors
  and the two wrap signs. Include the two-column prelude and the
  final strip. Run both multipliers at the physical length in a
  single-threaded host replay. Require byte equality of all inverse
  and carried words, parity and next forward with the independent
  materialized stages. Use the dense d = 484 fixture, both steps
  of the integer oracle and its checkpoint and sparse wrap cases.
  Reject damaged halos, signs and lane maps.
* Compile both multiplier paths for virtual sm_75. Check for local
  requests, out-of-line calls and repeated column arithmetic. Price
  global coefficient, draw and parity accesses, extra root requests,
  shared exchanges, barrier changes and incomplete blocks. Reject
  as a timing candidate if correctness fails or the sector advantage
  disappears. Investigate resource fit before considering any device
  work. No timing credit from host checks or virtual instructions.
  Keep the 43-bit outcomes reserved. Use no Colab resources.

## Arithmetic and the register limit

The proposed version that keeps eight fields in registers failed the
native resource check. The revised version keeps **four fields in
registers and three in shared memory**. It interleaves the remaining
four in pairs in their existing image slots. Each inverse finishes
reading before the first write. Each of the 512 row threads accesses
its own pairs until the forward exchange. A block barrier precedes
the forward reads. Every strip finishes its predecessor reads before
the grid barrier. This also covers the strip that reads the last two
columns of the preceding row.

For column c in 0 through 7, row r, even pair start f and strip
group starting at x, use plane f + floor(c/4) of the tile containing x.
The line is 128(c mod 4) + floor(r/4). The first word is at column
(x mod 32) + 2(r mod 4). These coordinates recover the pair, row,
group and column. The [host replay](gfn_discovery_resident.cpp)
and a separate enumeration verified 4,194,304 disjoint aligned
pairs. A warp touches eight sectors in a single 64-bit instruction.
The four traversals add 128 MiB per boundary with zero new allocation.
An identity XOR shuffle lets the compiler recompute the lane index
at each phase so fewer address calculations stay live across phases.

On the M4, both versions passed the d = 484 UBSan replay on the
physical 2,097,152 positions. The [timed control](gfn_discovery_signed_traffic.md)
uses 142 epochs and **141 grid barriers**. A separate run used the
[141-epoch alternative](gfn_discovery_parity_native.md#physical-check-and-memory-trade-off).
Within each run the first dense step matched the cooperative reference.
Both dense steps and both sparse draws 1212 and 1220 also matched
the materialized inverse, carry, parity and next forward. This covers
four boundaries per run, each with 46,137,344 inverse and carried
words, 23,068,672 next forward words, 2,097,152 parity entries and
20,480 predecessor records. The ordinary exit from the first
resident boundary through the next middle and inverse passed the
independent integer check and the GMP checkpoint and restart.

Flipping the slope bit, shifting a transmitted word by its modulus,
and separately removing either wrap sign each changed the emitted
values for both dense multipliers. A complete stale record can hide
an error. Substitution of each different row record changed the
first eight digits in 511 of 511 cases on the first dense step and
**zero of 510** on the second. The harness therefore checks all
seven components of each record before consumption. Final output
agreement alone would miss this class of error.

The [host launch recorder](gfn_discovery_resident_launch.py)
checked both multipliers, 64 timed and untimed schedule pairs
through 1,584 steps, 85,808 recorded launches, 28,560 parity
transitions and 58 rejected controls. An additional connected
33/32/32/33 sequence passed. The recorder includes failures on
the first and second cooperative calls and checks the alignment
of work, draws and parity planes before any launch.

## Compiler evidence and cost model

The initial Clang build had 15,037 virtual instruction sites and no
virtual local traffic. NVIDIA's compiler used 128 registers per
thread, a 312-byte stack and spill instructions for 376 bytes of
stores and 972 bytes of loads. Those totals count sites once.
The loop executes 38 scalar stores per thread before starting,
then 56 stores and 212 loads per thread plus 31 loads at half
width per group. The local request estimate is

    4 × 512 × (38 × 40 + (56 + 212) × 512 + 31 × 256) bytes
    = 286.46875 MiB per internal boundary.

Two independent readings of the native paths agreed. The full
arithmetic also passed with this layout, demonstrating why the
host and virtual tests cannot settle register demand. Preliminary
d = 484 builds with fresh lane indices still spilled with zero
and two staged fields. The four-field version passed. The
[linked NVIDIA audit](gfn_discovery_resident_native.py) checks
both disassemblers against the binary instructions and reconciles
the compiler and resource logs. Both multipliers at d = 484 and
538 used **127 registers, zero stack and zero spills** in the
revised kernel. The launch requires 65,536 dynamic shared bytes.
The T4 register allocation rounds to 128 registers, so both
registers and shared memory limit the kernel to one 512-thread
block per SM. The physical launch still requires an occupancy check.

The [traffic replay](gfn_discovery_resident_cost.py) counts 32-byte
sectors per warp instruction before cache reuse. This table covers
one internal inverse, carry and forward. It excludes the common
middle, endpoints, constant reads and grid protocol memory.

| Request MiB | Timed K | Original strip | Revised strip |
| --- | ---: | ---: | ---: |
| Image, draws, parity and predecessor input | 538.218750 | 216.750000 | 216.750000 |
| Roots including field headers | 55.000000 | 77.585449 | 77.585449 |
| Four explicitly staged fields | 0 | 0 | 128.000000 |
| Compiler spill requests | 0 | 286.468750 | 0 |
| Total | 593.218750 | 580.804199 | 422.335449 |

The paired native paths give 21 and 19 root and header loads per
warp in K. The strip uses 20 and 19. The base-32 layer adds eight
sectors for each regular warp and 53 for each predecessor warp.
The carry uses a 128-bit draw load, two 32-bit parity reads
and a 64-bit output store. The revised kernel saves **170.883301
MiB (28.8061%)** under this model. Only 2.09% survives with the
original register layout.

With one successful poll per block arrival on converged paths,
the reconstructed warp instruction counts fall from 89,084,896
to 88,123,808. Summed encoded issue spacing falls from 201,342,520
to 179,989,944. Sites with dependency waits fall from 4,702,648
to 3,965,048. Grid barriers drop from 141 to one. The explicit
512-thread barrier count rises from 5,664 to 15,008. Shared
lane traffic rises from 448.076 to 710.875 MiB and resident
warps per SM fall from 32 to 16. The least loaded strips run
12 groups and the others run 13. Each strip computes two extra
inverse columns, adding 1.953125% inverse work overall.

**Decision.** Retire the original layout. The revised one qualifies
for a matched timing experiment. Actual cache traffic and elapsed
time remain open. The [earlier six-field fusion](gfn_strip.md#t4-comparison)
lost 48.58% against its two-term control. A device comparison
should use identical warm and restored inputs, matched draws and
alternating order on a known composite. Require exact outputs,
independent normalized checks, complete intervals including exits,
recovery and an independent timing repeat before repricing. The
[campaign projection](gfn_discovery_prefix42.md#result-at-matched-odds)
receives zero additional time saving.

## Reproduction and resources

Use the [offline host environment](gfn_discovery_prefix42.md#reproduction)
and the [CUDA 13.0.2 setup](gfn_direct_sass.md#reproduction).
Create fresh output directories by running the stage commands
below. Transfer both directories and gfn_discovery_resident_native.py,
gfn_discovery_parity_native.py and gfn_direct_sass.py to Linux
for the two builds. Use g++-13 13.3.0, NVCC 13.0.88, sm_75 and
the toolkit's lib64 link to lib. Copy the built directories back
for the audits. K_ARCHIVE is the [signed build archive](gfn_discovery_signed_branch.md#resources-and-reproduction)
containing 484_skipped and 538_skipped. The path counts target
the observed compiler layout and check the instruction locations.

~~~sh
python -B gfn_discovery_resident.py host
python -B gfn_discovery_resident.py retimed
python -B gfn_discovery_resident.py host --layout original
python -B gfn_discovery_resident.py device
python -B gfn_discovery_resident_launch.py
python -B gfn_discovery_resident_native.py stage ORIGINAL --layout original
python -B gfn_discovery_resident_native.py stage FOUR
nice -n 19 python3 -B gfn_discovery_resident_native.py build ORIGINAL
nice -n 19 python3 -B gfn_discovery_resident_native.py build FOUR
python -B gfn_discovery_resident_native.py audit FOUR
python -B gfn_discovery_resident_cost.py --native K_ARCHIVE ORIGINAL FOUR
~~~

Final low-priority checks on one M4 thread used 18.21 and 18.26
CPU seconds for the two revised host runs, 445,366,272 bytes peak
RSS. The virtual compile used 2.93 CPU seconds and 507,281,408
bytes. The launch recorder used 1.58 CPU seconds and the native
cost audit used 1.52. The two final pairs of Linux builds used
23.04 CPU seconds in total, peaking at 348,452 KiB. Development
probes, earlier builds, independent checks and guest setup are
additional. Both temporary one-core, 1 GiB guests were removed.
The 43-bit screening results stayed reserved. Zero GPU and Colab use.

Final revised source manifests for d = 484 and d = 538 respectively

~~~text
ee2235658233a53352002de3d99ce6279a6aa0eec5c219251439c39d50315db9
12d4c3d5a10cbd5210573bdede656f786ddc35719729f5c5f22a9449170b025b
~~~

## Matched T4 protocol before allocation · December 22, 2026

Test the revised four-field staging layout R against K on the
known composite with d = 484. The [driver](gfn_discovery_resident_t4.py)
generates the timed unit from the frozen [signed trial](gfn_discovery_signed_middle.md).
Both arms use the same K transform, root address, work buffers,
draw table, middle and final exit. Measure the two setups separately.
Validate 40 cooperative blocks with 65,536 dynamic shared bytes,
one active block per SM, zero stack and spills, and at most 64
registers for each of 1,024 K threads or 128 for each of 512 R threads.

Generate the reference from witness 3 using the ordinary twelve-field
path. Check the independently enclosed exponent, both seam controls,
seven damaged inputs and the initial 28 steps. Run two independent
draws per 1,584-step interval with 800, 812, 801 and 800 triplings.
Restore the preceding second draw at steps 1,612, 3,196 and 4,780.
Require exact agreement on 23,068,672 words and 2,097,152 parity
bytes at every live and restored endpoint. Compare the common live
and restored outputs against the independent reference by GMP
normalization through step 6,364. Reject timing on any mismatch.

Warm up in KR, RK order. Score KR, RK, RK, KR, KR, RK, totaling
9,504 steps per arm. On each clock require five or six wins, at
least 0.5% pooled saving and positive savings in each block, each
half, each order and all six single omissions. Require all scored
temperatures at least 74 °C and at most 2% early-to-late drift in
each arm on each clock. Report the host cost including redraw,
publication and restore as a separate diagnostic. These repeated
draws share the same three scored intervals and T4.

Use the [42-bit prices](gfn_discovery_resident_price.py) with the
worst grouped time ratio and the slowest absolute R rate as a floor.
Charge both arms adverse setup and checkpoint peaks. Only a lower
bill than both historical and matched K at relative prime rates
1, .99 and .95 qualifies a timing pass for independent confirmation.
Require that confirmation before any planning credit.

One supervised zero-balance T4 request, 660-second work limit
including build, independent watchdog and verified release. Reserve
the 43-bit outcomes. The isolated worker, all 27 virtual device
entries and [25 corrupted receipt controls](gfn_discovery_resident_receipt.py)
passed locally. The 39-file source manifest is
`cf650d11c1127585a2f047e7acc673e2314b6ab184a075ff4121caeaefc03eb7`.

## Matched T4 result

**Retire the eight-column layout.** R took 61.964821% more GPU
time than K and lost every scored pair. Including redraw, refresh,
publication and restore, its elapsed host time rose by 61.545366%.
Both arms passed the exact live, restored and independent reference
checks, including continuations at 1,612, 3,196 and 4,780.

| Six scored pairs | GPU ms | Host ms | Host with boundary work, ms | GPU ms per step |
| --- | ---: | ---: | ---: | ---: |
| K | 32,753.883301 | 32,753.577500 | 32,942.172717 | 3.446326 |
| R | 53,049.768555 | 53,049.120119 | 53,216.553348 | 5.581836 |

R took 62.345%, 61.156% and 62.400% longer in successive blocks.
The penalty was 61.963% with K first and 61.967% with R first.
Scored temperature ranged from 76 to 77 °C and sampled clocks
from 765 to 1,215 MHz. Absolute early-to-late GPU drift stayed
below .071% in both arms. Both R multipliers used 127 registers,
both K multipliers 64. The four pipelines had one resident block
per SM, zero stack and zero spills in the integrated native build.

The modeled 28.8061% saving counts requests before cache reuse
in a single boundary. The device clocks cover the full intervals,
including the common middle. Halved warp occupancy, extra shared
traffic and barriers are plausible costs. These timings cannot
isolate their individual contributions. R would need to cut
**38.26% of its entire measured time** just to tie K.

The six pairs reuse three exponent intervals with two draw tables
each. The chain covers 6,364 of 332,504,890 steps, or .001914%
of this input. A fresh repeated-square check confirmed the
[known divisor](gfn_discovery_parity_inventory.md) 49,614,422,017
of the 100,094,048-digit input. This trial adds no prime-yield
observations. Even K took 13.37% less GPU time than in the
[previous trial](gfn_discovery_signed_middle.md#connected-t4-result-and-sanity-check)
over the same six groups by offset. Keep the historical throughput
allowance and the 95,750.485438 T4-year projection.

### Receipt and replay

The [report](<../experiments/short-transform-332268407/race/cuda-gfn-discovery-resident-484/f6b7c59557104097831b63d9e4b659dc/report.json>)
has SHA-256 `fa68c51805d987b8d1c43476eb1398fc3345d671280d549454205c9178d511a2`.
The build took 24.716 seconds and execution took 451.768 seconds.
The supervisor received the report 487.790 seconds after start.
The original release check timed out while account consumption
still showed one assignment. The runtime list was empty and
the provider lookup found the assignment gone. Reconciliation
under the original lock confirmed zero assignments and zero
CU/hour at 851.262 seconds. The budget (local file `budget.json`)
records 133 meter checks, 0.312129 CU elapsed equivalent including
the delay, and **zero billed CU**.

A separate reader verified the 39 source hashes, report digest,
order, clocks and charges. Including the two warmup comparisons,
R took 62.178535% longer on the GPU. The shared timing reader
reproduced the archived signed trial and rejected all 17 earlier
and 25 new damaged receipts. The [42-bit pricing checks](gfn_discovery_resident_price.py)
recovered the three historical prices, setup and boundary costs,
including a synthetic case where the pilot and integration bills
switch order. The local controller through the first release
check used 53.65 CPU seconds and 554,696,704 bytes peak RSS.
The final offline receipt replay took 1.06 CPU seconds.

Run in the [offline environment](gfn_discovery_prefix42.md#reproduction).

~~~sh
python -B gfn_discovery_resident_t4.py
python -B gfn_discovery_resident_t4.py --verify f6b7c59557104097831b63d9e4b659dc
python -B gfn_discovery_resident_price.py
~~~
