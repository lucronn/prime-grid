# Reusing scratch across signed inverse, carry and forward columns

## Local protocol · December 21, 2026

The [signed T4 engine](gfn_warp_thermal.md) stores all 11
inverse fields, then all 11 carried fields, at every step.
Try to keep those images in a short circular scratch array.
The target is a lower total cost at equal discovery odds on
the same inputs, with the existing proof and recovery model.

Test a cooperative grid with 79 blocks of 512 threads and
one grid barrier between epochs on a 40-SM T4. Use 22 blocks
for inverse columns, 35 for carry and 22 for forward columns.
Process all eleven fields of 32 consecutive columns and 512
rows together. Keep the original paired carry and the timed
alternating floor octet, with the [original control](gfn_warp_exchange.md)
as a second work comparison. Use the first epoch to invert
both tile 0 and tile 127, retaining the latter in place in
the work array. Carry tile i in epoch i+1 and forward it in
epoch i+2. Reserve the first forward and last carry of a
multi-step run for ordinary launches.

* Compare three layouts. The control uses three inverse slots
  and two forward slots. Test aliasing the carry output with
  its input on the first 16 or 24 columns. On the tail, keep
  four slots. Write the carried tail into the slot that supplied
  that row's two predecessors, after the block has consumed
  them. Require unique writers, ordered reads, correct signs
  on both wraps, and a separate negative control for reusing
  the tail too early. Check all field positions and address
  conflicts with the actual barrier boundaries.
* Use exact warp sector counts and an explicit 4 MiB
  fully associative LRU model. Compare immediately interleaved
  traffic to phase-ordered traffic and a streaming lower bound.
  Count dirty evictions and drain the cache. Include draws,
  the special wrap, and a sensitivity to less available space.
  Validate counts independently. Require at least one layout
  with 10% lower modeled main-memory traffic across schedules
  at 4 MiB and report relative changes at smaller sizes.
* Count shared storage, resident blocks, extra carry work,
  critical SM work, skew and barrier costs. Use 320 GB/s only
  for bandwidth equivalents. At the measured step time, ask
  what fraction of the modeled bandwidth saving must turn
  into elapsed savings to offset the static work penalty and
  1 microsecond per grid barrier. Treat a fraction at or above
  one as an adverse result under that sensitivity. Test whether
  retiming operations or reassigning blocks can change the
  conclusion. Only consider implementation if traffic,
  occupancy and work admit a credible net improvement.
  No timing credit or GPU use in this experiment.

### Additional layout before the simulation

The rolling dependency has a smaller representation than two
predecessors. Retain the previous row-end slope and quotient
within each persistent carry block. Use 32 blocks with 16
rows of 32 active lanes each. Initialize them in the first
carry epoch using the final tile in the work array. Require
exactly one computation per subsequent position, besides the
startup. Test a fourth layout using these row records and
a three-slot, fully in-place ring. Check incorrect wrap sign,
stale record, wrong row and a damaged slope or quotient.
Compare both persistent row data and the original independent
halo calculation on the actual signed carry. Include a
fallback with one dedicated extra epoch for initialization.

Use 32-byte sectors, write allocation, and write-back on
eviction or final drain. Simulate 4, 3.5 and 3 MiB available
to field and draw accesses. Use stripe-ordered data, once
interleaving the three stages by row and once doing all
three reads before all three writes in each epoch. Model
whole rows of 32 adjacent words as consecutive sectors and
apply the two extra predecessor reads to the last sector
of the previous row segment. The special first halo accesses
the previous physical row. Charge the same 176 MiB for the
middle field transfers on both paths. State effects of root
traffic and constant loads separately. Use a cold boundary
and drain after each full boundary. Compare against a cold
pass per original stage with perfect within-stage reuse.
Keep bandwidth and work sensitivities separate.

### Retiming protocol after the three-slot pilot

The row records passed the 4 MiB model and retained the gain
at 3.5 MiB. Forty-four simultaneous column blocks on 40 SMs
force some double-column assignments. Test a second schedule
to remove that requirement. Use 40 blocks of 1,024 threads,
one per SM. The lower 512 lanes do one of 20 inverse and 20
forward tasks. In 32 blocks the upper 512 lanes advance one
carry tile together. Partition barriers within a block by
half. Keep all lanes in each grid synchronization.

One task handles one field in 16 columns. For
\(j=22t+2f+h\), tile t, field f, half h, invert at
\(\lfloor j/20\rfloor\), carry the whole tile at
\(2+\lfloor22t/20\rfloor\), and forward at
\(3+\lfloor j/20\rfloor\). Invert tile 127 during epochs
0 and 1 in the vacant forward half of the grid, then carry
and transform this tile in place in the work array. Use
j modulo 80 scratch slots for all other tiles. Reject a
premature reuse or wrong generation. Check the 79-slot
control. Use the same traffic test and work sensitivity.

For both schedules, run the actual floor octet square on
each connected input. Require bitwise equality to the
two-predecessor carry for both multipliers and every field
using retained records. Check all signed exports and known
closed-form values, detect the four record mutations and
a reversed wrap under undefined behavior trapping. Check
the uniform three-slot generation and the retimed 40
field-pair locations. No hardware timing inference.

### Associativity stress after full-width replay

The rolling record layout matched all output words and gave
the lowest traffic at 3.5 MiB. Its full-capacity results are
identical under both orders. Test set conflicts using the real
field-plane addresses, contiguous 32-column scratch rows and
ordinary 16-bit draws. Assume 4 MiB, 32-byte sectors and 16
ways, and try 12 ways at the same set count. Test low address
bits alone, XOR with the next 13 bits, and a multiplicative
permutation of sector addresses. Verify that the physical
remapping preserves the fully associative counts. These are
sensitivity models. The actual T4 mapping and policy are
unknown. If any full-capacity case fails to cover the 1 µs
barrier and work charge even at full bandwidth conversion,
look for a way to reduce the active working set before any
native allocation. Keep this check local.

### Barrier check before rerunning the mixed trace

The row-by-row pilot allowed a column block to write part
of its output before loading the remaining rows. A block
must load all its inputs before the shared exchange. The
same issue applies to the row groups of a carry block.
Retain the earlier row trace as an abstract sensitivity
only. For the corrected order, interleave the roles row by
row over the whole read phase, then repeat over the write
phase. Compare this with the whole-stage order and the
same three set functions. The two orders respect the
read-before-write barrier. Neither models the detailed
instruction scheduler or warp issue timestamps.

## The carry state fits on the chip

Each [existing column block](gfn_warp_exchange.py) handles
512 rows of 16 columns for one field. Keeping all fields
together would require 5,632 concurrent threads at the
current mapping or 90,112 live 32-bit words at a stage
boundary. The latter is 352 KiB against 256 KiB of registers
and 64 KiB shared on one T4 SM, before temporary storage.
Previous [six-field strip fusion](gfn_strip.md) took 48.58%
longer despite lower modeled traffic. The new grid keeps
only the dependency between consecutive pieces of a row
in shared memory. The ring itself resides in global memory.

For row r and tile t the first physical index is
\(i=4096r+32t\). Each signed [carry](gfn_dither_carry.cuh)
needs a local lift, the preceding slope in the quotient
calculation and the preceding quotient in the emission.
These two inputs together require four 32-bit words of
slope and eleven of quotient. The parity-free [specialization](gfn_pair_kernel.py)
requires no additional state. Save these 15 words from
lane 31 in each row, after calculating its quotient.
For the following tile, lane zero reads the preceding
record and the other lanes use their left neighbors.

For tile zero the predecessor is \(k=(4096r-1)\bmod 2^{21}\).
Compute both lifts at k−1 and k from the held tile, using
the former slope to obtain the quotient at k. Those two
positions are adjacent and k is positive even for row zero.
Only i=0 negates the two incoming values. Induction on the
tile index gives the same recurrent data as reloading two
predecessors at every boundary. Both multiplier-specific
quotients use that square's own draws and scaling.

One persistent block serves 16 rows. Use two banks, reading
the former and writing the latter, then switch after the grid
barrier. Keep the slope and quotient arrays separate. The
first host build caught four padding bytes in a structure
holding both. Such an array would take 34,816 bytes with
the ordinary 512-lane scratch. The separate arrays take
\(512\cdot60+2\cdot16\cdot60=32,640\) bytes. This fits
the column block's 32 KiB shared allocation by 128 bytes
when a block has a fixed role. The carry starts with 1,024
extra lift positions across all rows, then processes each
position once. The ordinary 254-output blocks schedule
2,113,792 lanes. The 35-block halo layout schedules
2,293,760, including padding. Its 15 full warps carry
32 adjacent outputs each, the last warp holds 15 predecessor
pairs. The 32-block record layout has 2,097,152 output lanes
plus initialization.

### Lifetime and arithmetic checks

A 32-column tile across all eleven fields occupies 704 KiB.
The [schedule checker](gfn_warp_ring.cpp) uses one tag per
sector group with identical row and field ownership. Its
readers must see the correct generation before writes. Two
roles cannot own conflicting accesses in the same epoch.
Within a column block all reads precede its transpose barrier.
Within a carry block the first slope barrier follows all
input reads. The in-place carry requires one read/write
pointer or equivalent alias-safe code. The separate input
and output restrict qualifiers in the old kernel would be
inappropriate on overlapping storage.

For the three-slot layout, inverse t, carry t−1 and forward
t−2 use distinct slots modulo three. A grid barrier precedes
reuse. Tile 127 is inverted in the external work image in
epoch zero by the vacant forward roles. Carry 0 reads the
initial seam there in epoch one. Carry 127 reads the held
image in epoch 128 and writes slot 1. Forward 127 consumes
it in epoch 129. No overlapping external producer is active.
For the partial aliases the last 8 or 16 columns rotate
over four slots. Carry i reads tail i and the predecessors
from tail i−1, then writes tail i−1 after those reads.
Forward i−1 reads tail i−2 and inverse i+1 writes tail i+1.
Immediate tail overwrite failed the lifetime check.

In the retimed alternative the first task of a tile starts
at an even residue from 0 to 18 modulo 20. Its last task
therefore starts one epoch later. Carry follows the last
inverse, and the first forward follows carry. Reuse at j+80
is four epochs later, after the last reader of j. All 2,816
task lifetimes passed. Capacity 79 failed. The held tile
uses the work image throughout, including its carry. The
host maps each pair of consecutive tasks to one contiguous
32-column field slot with index \((11t+f)\bmod40\).

The [host driver](gfn_warp_ring.py) applied the alternating
floor octet to the two connected full-width inputs. The
[row replay](gfn_warp_ring_host.h) used the actual generated
signed lift, quotient and emission. Each layout matched the
two-predecessor control bitwise on 23,068,672 field words
for each of two multipliers at both shifts. That gives
92,274,688 word comparisons per layout. All nine checked
boundaries agreed with the independent closed forms and
rejected the positive wrap. All four runs caught a wrong
row, stale record, altered slope, altered quotient and
reversed wrap. The reference arrays supplied the inverse
outputs to a sequential replay, with lifetimes tested
separately. Native concurrent transfers remain unverified.

## Traffic results

Each full image occupies 88 MiB. The cold-pass model for
the original uses eight transfers and 4 MiB of draws, or
**708 MiB** per internal step. The initial and final ordinary
passes of a block need separate measurement. Reference
sectors requested at the warp interface are larger. At
254 outputs per block, the [sector calculation](gfn_rotated_carry.md)
gives 3,451,448 field reads, 3,428,524 field writes and
189,912 draw sectors without parity. Adding six aligned
image transfers gives 743.755737 MiB. In the new layout
a full warp reads each field in four sectors and draws in
two. Each extra predecessor pair occupies one sector per
field and one for draws. This gives 732 MiB requested for
the three explicit-halo schedules and **708.1875 MiB**
for records and retiming. The large potential saving below
requires cache hits and reuse of dirty lines.

The model counts each 32-byte sector once on a read miss
and on dirty eviction or final drain. A full-sector store
miss allocates a line without reading its old contents.
All totals include 176 MiB for the middle pass. They omit
root traffic, constants and grid synchronization data.
Those inputs compete for space on an actual GPU. The
alternating version's 71,513,728-byte table includes unused
entries. Counting its issue patterns separately gives
188.375 MiB of requested sectors and about 27.5 MiB of
distinct data. Adding 27.5 MiB to both totals as a single
read would reduce the best percentage from 49.13% to 47.30%.

The two numbers in each cell are MiB for whole-stage and
striped issue order. Both respect the load-before-store
constraint. Available L2 space varies by column.

| Layout | Scratch KiB | 4 MiB | 3.5 MiB | 3 MiB |
| --- | ---: | ---: | ---: | ---: |
| Separate | 3,520 | 542.946 / 537.529 | 554.621 / 547.042 | 554.757 / 555.553 |
| Separate tail 16 | 2,464 | 360.141 / 466.703 | 511.266 / 484.009 | 512.075 / 510.407 |
| Separate tail 8 | 2,288 | 360.141 / 445.391 | 489.953 / 455.615 | 489.953 / 488.123 |
| Three slots with records | 2,112 | **360.141 / 445.391** | **360.141 / 445.391** | 445.391 / 445.391 |
| Retimed with records | 2,560 | 529.953 / 572.018 | 573.391 / 573.057 | 575.659 / 574.112 |

An independent simulation reproduced both 4 MiB record
cases. Each had 3,037,696 read misses. The whole-stage
order wrote back 2,996,224 sectors, the striped order
5,789,696. The extra **85.25 MiB** comes entirely from
dirty writebacks. Between a forward read and the next
inverse write to the same slot, the striped order touches
almost three slots, two complete work tiles and two
complementary partial work tiles. This can exceed 4 MiB
even before draws. Each dirty ring tile then drains once.
The respective totals of 360.140625 and 445.390625 MiB
save **49.132680% and 37.091720%** in this model.

The earlier row-local pilot gave 360.140625 MiB twice at
full capacity and 702.542480 MiB at 3 MiB in its interleaved
case. It permitted stores before the block's full read.
Only the two corrected schedules enter the decision.

### Physical address stress

For the record layout, map the 11 field planes with the
real row stride of 4,096 words, then three scratch slots
and the 16-bit draw table contiguously. This sector
permutation reproduced all fully associative controls.
Use 8,192 sets with respectively 16 or 12 lines per set.
For sector number x select the low 13 bits, the low 13
bits of \(x\mathbin{\mathrm{xor}}(x\gg13)\), or the high
13 bits of the low word of \(2654435761x\).

| Set model | 16 ways, phase / striped MiB | 12 ways, phase / striped MiB |
| --- | ---: | ---: |
| Low bits | 369.104 / 369.737 | 369.414 / 370.406 |
| XOR | 377.648 / 413.983 | 585.095 / 463.132 |
| Multiplicative | 365.134 / 405.985 | 486.892 / 445.899 |

The low-bit model concentrates work-array traffic on a
few sets, leaving other scratch lines live. In the 12-way
XOR case the whole-stage saving falls to 17.359398%.
Fully associative LRU can lose to these choices because
it admits streaming data into every part of the cache.

## Work and timing sensitivity

The record schedule needs 76 resident blocks of 512
threads. On a 40-SM T4, two blocks per SM require at most
64 registers per lane after allocation and at most 32 KiB
shared per block. The [separate kernels](gfn_warp_thermal.md#shift-four-results)
used 63 registers for either column and 59 for carry.
A combined loop also needs persistent pointers and
synchronization state. Native occupancy is unresolved.

To quantify skew, use a specific assignment. Four SMs
receive two inverse tasks each, four receive one inverse,
ten receive one inverse and one carry, and 22 receive
one forward and one carry. During epoch zero the forward
roles invert the held tile. This assignment can be forced
with 40 blocks of 1,024 lanes in two independent half
blocks, requiring named barriers and 64 KiB shared memory
opt-in. Using 76 ordinary blocks leaves pairing up to the
scheduler. The retimed 40-block alternative uses 20 inverse
and 20 forward lower halves and 32 carry upper halves,
with both directions paired with carry. The column and
carry halves together require 65,408 bytes using separate
arrays. One extra epoch for initialization would charge a
full carry and another synchronization.

Let I, F, M and C be inverse, forward, middle and carry
virtual instructions per lane. The fixed assignment sums
the largest SM loads in 512-thread units as
\(H=127(2I)+2(F+C)+F\). In the first 127 epochs two
inverses dominate. In the next two the forward and carry
pair dominates. The final epoch has only forward. For
retiming \(H=3I+141F+128C\) with 144 epochs. These
counts omit address, branch, initialization and grid
management work. They model perfect overlap of shorter
SM schedules up to the heaviest SM in each epoch.

Compare with \(A=11\cdot2^{17}(I+F)+8257\cdot256C\)
for the existing boundary and \(W=A+11\cdot2^{17}M\)
for the whole step. At measured step mean T ms, use
\(T(40\cdot512H-A)/W+0.001b\) ms as the penalty
sensitivity, with b grid barriers per step. This assigns
equal weight to virtual operations and charges for the
change in load balance. Actual arithmetic and memory
work overlap. Use the [scored time](gfn_warp_thermal.md#shift-four-results)
of V and P divided by 4,680 steps each. V uses
\((I,F,M,C)=(1022,1039,2382,770)\), P uses
\((1111,1128,2940,770)\).

| Schedule | H | Barriers | Penalty ms | MiB needed at 320 GB/s |
| --- | ---: | ---: | ---: | ---: |
| V records | 264,245 | 129 | 0.590862 | 180.317 |
| V retimed | 248,125 | 143 | 0.417217 | 127.324 |
| P records | 287,118 | 129 | 0.668030 | 203.867 |
| P retimed | 260,941 | 143 | 0.399932 | 122.050 |

The extra initialization epoch adds 0.009963 ms on V
or 0.009298 ms on P under this model. A fully dynamic
reassignment of 512-thread blocks could reduce the V
record sum to 263,203. Pairing two forward blocks in
every possible epoch could instead raise it to 269,033.

At 4 MiB the V record design needs **51.84% or 68.66%**
of its 1.139866 or 0.860518 ms bandwidth equivalent
to turn into time saved just to break even. Full conversion
would tolerate about 5.26 or 3.09 µs per grid barrier.
Retiming needs 71.51% or 93.63% conversion, with only
1.20 µs per grid barrier available in the latter case.
All three 16-way stress cases cover the work proxy at full
conversion. The 12-way XOR phase case needs 146.71%
and fails. At 50% conversion even the favorable fully
associative record order falls short. Static counts cannot
establish the fraction or a sustained saving.

Advance only the three-slot record schedule to a compiler
and occupancy feasibility check. A useful next experiment
is a generated 512-lane persistent column and carry body,
using the same row records and fixed scratch. Require
legal aliasing, barrier participation, correct mapping
of the 32-column pitch at both column interfaces, and
zero local memory or spills before timed trials. Test
cooperative residency and grid synchronization cost
before comparing connected arithmetic. The unchanged
middle kernel, first forward and final carry must be
included in any full-block benchmark.

The [joint exposure estimates](gfn_joint_exposure.md)
remain 112,353.623 and 125,907.976 T4-years at the two
prior prices for 0.500088250031 modeled discovery and proof
odds. Retain the 3,271,642 measured 44-bit survivors, modeled
deeper inventory and density, 1,570,382 nominal initial jobs
and 3,128,327 retry starts with all prior costs. The new
time credit is zero. There were no full target tests.

## Reproduction

Run locally in the project. The first command runs the
lifetime, fully associative and set checks. Pass `--pilot`
to the compiled executable to reproduce the relaxed row
order or `--striped` to run only the corrected interleaving.
The second command compiles the connected arithmetic and
both row mappings with undefined behavior trapping.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -c 'from tempfile import TemporaryDirectory
from pathlib import Path
from subprocess import run
with TemporaryDirectory() as d:
    test = Path(d)/"ring"
    run(["clang++","-std=c++17","-Wall","-Wextra","-Werror","-O3","gfn_warp_ring.cpp","-o",test],check=True)
    run([test],check=True)
    run([test,"--sets"],check=True)'
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_warp_ring.py
~~~

The final M4 traffic check used 10.83 CPU / 22.58 wall
seconds, peak RSS 113,410,048 bytes. The full arithmetic
replay used 32.71 CPU / 51.07 wall seconds, peak RSS
360,529,920 bytes. Including pilots and the padded-record
build failure, the parent runs used 62.89 CPU / 127.82
wall seconds. The two independent cache checks used
2.33 CPU / 4.99 wall seconds together. The independent
task schedule enumeration used 0.01 CPU seconds. All
runs were local. No cloud assignment or GPU charge.
