# A 40-block dispatch for the tile-major octet

## Protocol before compilation · December 21, 2026

Use the [eight-carry FIFO](gfn_aligned_octet_wide.md#address-and-dependency-proof)
and [tile-major addressing](gfn_aligned_octet_reuse.md).
Compile the real 1,024-lane cooperative body for sm_75 virtual
instructions with the existing grid synchronization stub.
Use one warp-uniform packed constant per block and epoch.
Store all 146 entries for a block consecutively, rounded up
to 19 sectors of 32 bytes, with 40 blocks. Include the
smaller 2,831,232-byte root banks, ordinary cache operators,
the signed bootstrap and one-source packed exchange.

Require the schedule decoder to give the same column address,
field, direction, activation and carry tile for every role
as an independently constructed host FIFO. Require both
multipliers at the smaller 32-bit-screened base to match
the natural-order reference at every output word. Reject
incorrect half, field, direction, missing or extra activity,
misassigned carry groups and epoch order. Require separate
512-lane barrier resources for the column and for bootstrap,
two warp barrier sites, the expected shuffle paths and
zero local loads, stores or calls in virtual instructions.

Compare straight-line address formation in both halves
with steady, fixed-direction roles, giving the fixed
control precomputed bases. Include a separate pessimistic
charge of both entire address probes at every epoch under
the earlier equal-instruction model. Check headroom against
the smallest full-conversion tile-major margin of 158.406 µs.
The probes cannot determine native latency. Inspect constant
storage and quantify the costs omitted from these comparisons
before giving any pricing credit. Use one low-priority
CPU thread with no GPU or cloud use.

## Control-flow check after the first compile

The first host replay passed and the complete address probes
cost 30 virtual instructions together. Inspection of the emitted
loop found hundreds of instructions hoisted into its prologue.
The [standalone weights](gfn_aligned_octet_placement.md#before-the-traffic-replay)
can therefore overprice the savings from removing paired
columns. Count actual recurring PTX paths on both schedules
before accepting the 158.406 µs margin. Enumerate a loop
iteration from the compiler's loop header through each possible
back edge. Classify columns by shuffle order, the carry by
its warp barrier and the bootstrap by its extra barrier. Bound
ambiguous paths in favor of and against the trial. Include
idle-path costs. Use the [specific fixed assignment](gfn_warp_ring.md#work-and-timing-sensitivity),
the same time scale and charge the 16 extra grid barriers.
Check both fixed versions, the aligned arithmetic and the older
cooperative reference, at multipliers 1 and 3. Compare both
full and quarter traffic conversion for the 17.70487 MiB
worst matched extra traffic. No price change from static paths.

## Dispatch and host replay

The [builder](gfn_aligned_octet_dispatch.py) compiles the
[cooperative kernel](gfn_aligned_octet_dispatch.cuh) with a
per-block table generated from the [independent FIFO trace](gfn_aligned_octet_lru.py).
Each block consumes one word per epoch. If a column job has
half-field index j, the low two bits encode idle, forward
or inverse in that order. Bit 3 is the half, bits 4–7 are
the field and bits 13–23 give \(\lfloor j/2\rfloor\). The
word offset is twice the word masked by 0x00ffe008. This
selects a 16,384-word physical plane and a half-row offset
of zero or 16. The upper byte gives the carry tile or 255
for an idle upper half. Only blocks 8–39 run a carry,
owning rows \(16(b-8)\) through \(16(b-8)+15\).

The 40 rows of 152 words include six padding words per row.
At 32-byte alignment a block uses 19 sectors, 608 bytes.
The only explicit PTX constant allocation in this generated
module is the resulting **24,320 bytes**. That leaves 41,216
of the 65,536 user constant bytes before adding anything
else to the module. The 11 compressed root banks use
31,143,552 bytes in global memory. The physical data
uses the tile, field, row, column order. There is one
work pointer, one root pointer and one draw pointer.

The generated lower half uses two 512-lane phases with
barrier resource 1. The bootstrap uses barrier resource 2
before the seed reads. Each half has its own 32 KiB union,
including the 25,856-byte carry structure in the upper
half. A fixed group retains its slope, five shuffled words
and three four-word shared vectors through an idle gap.
Every iteration except the first starts with a grid
synchronization. No lane exits early.

The [host fixture](gfn_aligned_octet_wide.md#full-host-results)
checks the compiled table, address and field decoder,
direction, row-group assignment, signed seed helper and
carry tile against an independent C++ construction on all
5,840 block-epochs. It permutes the 80 half roles in each
epoch. Flipped half, field, plane, direction, activity,
carry tile and row-group controls failed as required.
The early carry and early forward controls still failed.
**All 46,137,344 output words matched** the separate
natural-order reference across multipliers 1 and 3.
The host emulates barriers and the warp transfers. The
checks cover the internal boundary at one screened base.

## Virtual assembly and address probes

Clang 22 for sm_75 emits 3,181 and 3,184 static PTX
instructions for the two multipliers. There is one
warp-uniform constant load site, two mutually exclusive
column barrier sites, one bootstrap barrier, two warp
barriers and one grid stub. There are 16 butterfly
shuffles across both column directions and six indexed
shuffles in the carry. The bodies contain 56 scalar global
word loads, 62 two-word root loads, two half-word draw
loads, 43 scalar global stores and three vector shared
loads with six vector stores. No local operations, calls
or streaming hints appeared. The earlier aligned fixed
code gave 4,087 and 4,090 static instructions and the
[actual earlier V](gfn_ring_sustained_t4.py) gave 4,325
for both multipliers at both shifts. Whole-body counts
include mutually exclusive code.

The isolated address probes use steady active jobs and
count everything except argument loads, result stores
and return. They include one conversion of the output
address in each probe. The fixed control receives
precomputed field, half, root and row bases. The trial
has to decode the table.

| Setup | Fixed | Tile first | Difference |
| --- | ---: | ---: | ---: |
| Inverse column | 11 | 16 | +5 |
| Forward column | 12 | 16 | +4 |
| Carry | 9 | 14 | +5 |

Charging 30 extra instructions over all 146 epochs
costs 55.825308 µs under the [standalone-weight model](gfn_aligned_octet_placement.md#before-the-traffic-replay),
leaving 102.580692 µs out of the initial 158.406 µs
margin. The complete loop emits a different amount of
work per epoch. The following calculation includes its
actual address and predicate paths. Adding the above
probe charge again would double-count them.

## Full loop comparison

Read the emitted PTX labels and enumerate the single
loop from its header to the next visit. Retain the paths
containing the grid stub. The skipped stub in epoch zero
and the final return cancel in this count. Include the
straight-line entry path through its first unconditional
jump once. In each column branch, eight butterfly shuffles
precede the transpose barrier for forward and follow it
for inverse. The fixed code first checks for an ordinary
inverse at blocks below 22 before epoch 127, then checks
for the held tile. The carry paths have eleven stores.
The extra barrier identifies bootstrap. Charge warp zero
the union of the instruction sites on its possible seed
branches and the other 15 warps the short path. This
allows both sides of a divergent wrap even in a block
whose rows all have positive indices.

| Path per lane | Original V | Aligned fixed 1 / 3 | Tile first 1 / 3 |
| --- | ---: | ---: | ---: |
| Entry | 350 | 357 | 326 |
| Ordinary inverse I | 861 | 860 | 881 |
| Held inverse | 853 | 852 | 881 |
| Forward F | 887 | 886 | 899 |
| Regular carry C | 849 | 694 / 696 | 628 / 630 |
| Bootstrap including carry B | 887.375 | 732.375 / 734.4375 | 665.375 / 667.4375 |
| Idle column | 21 | 20 | 23 |
| Idle carry at startup | 14 | 13 | 13 |
| Idle carry otherwise | 17 | 16 | 13 |

The original V rows coincide at both shift points and both
multipliers. The distinction between its 4,325-instruction
body and the 4,087/4,090 aligned controls matters. The
former uses the original carry with two regular full-block
barriers. In particular \(F+C=1736>2I=1722\) there.
The separate-kernel estimates \(F+C=1809<2I=2044\)
had put the bottleneck on the inverse pair.

For the [specific control placement](gfn_warp_ring.md#work-and-timing-sensitivity)
there are four II pairs, ten IC, 22 FC and four single I.
Count the two entry paths, epoch zero with the held tile,
epoch one with bootstrap, 125 ordinary epochs, two epochs
without active inverses and the final forward drain. For
original V this gives
\[
 H_V=700+1722+1748.375+127(1736)+904=225546.375.
\]
For the trial two non-carry epochs have inverses only
and 16 are forward dominated, each beside an idle upper
half. In 16 carries at most two forwards occur and all
of them fit on unpaired SMs. Each of the other 112
carries has a paired forward. Therefore
\[
 H_T=652+2(881+13)+16(899+13)+16(881)+112(899)+127C+B.
\]
This yields 212,237.375 and 212,493.4375. Use the same
normalization and barrier charge as before,
\[
 \Delta=4999.562\,(H_{\rm control}-H_T)
             \frac{20480}{8033501696} -16(1.395411).
\]
The final columns are margins above 122.931166 µs after
the worst 17.70487 MiB additional traffic, at 3.2768 µs
per MiB or one quarter of that conversion.

| Control | A | Control H | Before traffic µs | Full µs | Quarter µs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original V specified | 1 | 225,546.375 | 147.303340 | −33.643144 | 9.868344 |
| Original V specified | 3 | 225,546.375 | 144.039694 | −36.906790 | 6.604699 |
| Original V slowest | 1 | 231,268.750 | 220.237894 | 39.291411 | 82.802899 |
| Original V slowest | 3 | 231,268.750 | 216.974249 | 36.027765 | 79.539253 |
| Aligned fixed specified | 1 | 223,216 | 117.601535 | −63.344949 | −19.833460 |
| Aligned fixed specified | 3 | 223,220 | 114.388872 | −66.557612 | −23.046124 |
| Aligned fixed slowest | 1 | 230,970 | 216.430175 | 35.483691 | 78.995180 |
| Aligned fixed slowest | 3 | 230,970 | 213.166529 | 32.220046 | 75.731534 |

### Sensitivity to block pairing

With 76 blocks and at most two per SM there can be zero,
two or four singles. Enumerate the three single counts
and three identical-type pair counts. For remaining
populations \(i,f,c\), put \(s=(i+f+c)/2\). The only
possible IF, IC and FC counts are \(s-c,s-f,s-i\).
Keep the nonnegative solutions. Both fixed controls
attain the lowest H on the specified assignment. At the
other extreme 11 II, 11 FF, 14 CC and four single C
attain the highest H even with every SM occupied.

| Original V constraints | Pair-count vectors | H range |
| --- | ---: | ---: |
| At least one FF | 18,480 | 231,226.375 to 231,268.750 |
| Any IF and zero FF | 2,344 | 226,992.750 to 227,076.750 |
| Zero IF and zero FF | 128 | 225,546.375 to 225,572.750 |

At the stated worst extra traffic, **one FF pair is
necessary and sufficient** to pass both original V full
conversion margins in this proxy. Nothing here assigns
probabilities to the 20,952 count vectors. A forced
placement itself could alter instructions and occupancy.
The earlier 158.406 µs margin therefore fails to hold
uniformly after replacing standalone weights by the
emitted paths. A fresh schedule or a smaller traffic
debit needs to cover the modeled gap before pricing a
native trial.

### Limits and reproduction

The grid synchronization stub is a block barrier used
to compile a static proxy. Real cooperative residency,
the 65,536-byte dynamic shared-memory opt-in, native
register allocation within 64 registers a lane, possible
spills, count-limited barrier semantics and the actual
constant and root cache behavior still need hardware
checks. The fixed normalization is a sensitivity with
uniform prices for unlike PTX instructions. The model
includes a separate grid wait. One cold fill per sector
of the dispatch table would add 23.75 KiB. The above
traffic test excludes constant and root fetches.
Keep the [matched discovery and proof estimates](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
at 112,353.623 historical and 113,261.547 cooperative
T4-years at .500088250031. No change to candidate supply
or yield.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_dispatch.py
~~~

The complete single-thread M4 run took 12.36 CPU / 13.55
wall seconds. Including the initial host run and the
compiler, path and assignment diagnostics, 43.30 CPU /
47.56 wall seconds with peak RSS 236,371,968 bytes. No
GPU or cloud allocation.
