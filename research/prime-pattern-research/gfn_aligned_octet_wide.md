# An in-place wide octet boundary

## Protocol before the full host comparison · December 21, 2026

For the [eight-carry run](gfn_aligned_octet_placement.md#construction-and-independent-state-enumeration)
replace all global scratch by each task's own 16 columns of the
4,096-word work image. The question here is correctness. Test the
actual generated [signed, one-source carry](gfn_aligned_octet_ring.md#layout-and-sign-proof)
and both generated column directions at one surviving radix, using
the smaller surviving base, multipliers 1 and 3, midpoint draws,
and a shuffled order of block halves in each epoch. Compare every
output word against the separate inverse, sequential carry and
forward order. Require exact agreement, correct signed bootstrap,
disjoint concurrent owners and 128 ordered carries. The comparison
shares arithmetic helpers. It checks the new scheduling and addressing.

Before measuring, require a missing 512-lane column barrier, a
missing bootstrap barrier, an unreduced upper lane number, wrong
pitch on either part of the outer wing, epoch parity instead of
tile parity, an early carry and an early forward to be detectable.
The CPU checks emulate synchronization and do not time device code.
Keep the existing discovery odds and prices. Use one local CPU
thread with no accelerator or cloud allocation.

## Second layout before its host check

The first comparison matched all 46,137,344 output words. After
seeing a separate cache result, test tile-major storage as well.
Use the identical eight-carry schedule, input draws, signed exchange
and reference, permuting only the input and output of this boundary.
Set both column pitches to 32. Require the bootstrap to load the
last physical tile at the preceding row while indexing the draw
in natural order. Reject a missing tile offset and a stale 4,096
stride. Check actual boundary outputs in physical order after all
146 epochs. The middle kernel and the slice endpoints require
separate checks.

## Address and dependency proof

Let \(t,f,r,c\) denote the tile, field, row and column within
that tile, ranging over 128, 11, 512 and 32 choices. The two
word offsets are

\[
 W=((512f+r)128+t)32+c,\qquad
 T=((11t+f)512+r)32+c.
\]

Both are bijections by successive Euclidean division. A column
task fixes t, f and the high bit of c. A carry group fixes t
and the high five bits of r. The [host driver](gfn_aligned_octet_wide.h)
uses 40 lower halves for columns, assigning forwards first, and
the upper halves of blocks 8 through 39 for row groups 0 through
31. In a given epoch a task has one column owner or 32 disjoint
carry owners or is idle. Tile 127 is inverted at epoch zero.
Its last two values per row are read at epoch two. It remains
inverted until carry 127. An independent FIFO construction of
all 146 epochs verifies the required state at the **start** of
each epoch, then advances the state. Concurrent roles can run
in either order. The 145 intervening grid barriers make the
previous writes visible. Moving carry zero one epoch earlier
or forwarding task zero during its carry failed the state check.

The [column generator](gfn_aligned_octet_wide.py) retains the
[two transpose phases](gfn_ring_duplex.py). With pitch P equal
to 4,096 or 32, lane l and register i use the within-task address
\[
 (l\bmod16) + P\big(\lfloor \sigma(l)/16\rfloor+32i\big).
\]
The inside wing uses the identity. The outside wing swaps bits
4 and 8 of the lane. Thus both cover the same 8,192 words.
Exactly 4,096 words change warp. There is no valid warp-only
read-before-overwrite argument. The CPU dispatch completes all
reads and all shared writes from 512 lower lanes before starting
the second phase. Either stale pitch term or both stale terms
gave a different address set in both layouts. Dropping t from
the tile-major plane offset aliases 1,408 planes onto eleven.

Each upper warp loads one row of 32 columns from all eleven
fields. Its predecessor travels in the signed shared records
and six warp shuffles. All eleven stores for a lane target
its own input positions. Shared edges and saved registers
persist through the gap epochs. Edge selection uses **tile**
parity. Epoch parity disagreed at 64 of 128 carries. The
packed generation reads and writes a single record bank per
lane with the [row of 33 slots](gfn_aligned_octet_ring.md#layout-and-sign-proof).
The CPU runs lanes in increasing order, retains the old
lane-31 values, checks all shuffle senders, and uses the
generated warp synchronization points. Its serial order
lets each lane consume its predecessor after that predecessor
has written. Actual parallel writers still need warp ordering.

Use the upper lane number modulo 512, including the two seed
lookups. Otherwise every upper lane indexes beyond the
16-warp seed arrays. At bootstrap warp zero produces all
16 seeds, so 480 consumers depend on a different warp. The
emulator checks 512 bootstrap arrivals before loading the
seeds. For tile-major storage use the last tile and local
index \((32r-2+k)\bmod16384\) for k equal to zero or one.
All 1,024 addresses matched the preceding row and column
of the corresponding logical index modulo \(2^{21}\).
The logical index selects the draw. The signed bootstrap
already handles the negative wrap at row zero. The regular
quotient and emission use the positive sign, even for
physical address zero. A future kernel needs two distinct
512-lane barriers for the two halves, separate shared
storage, and a grid synchronization reached by every lane.

## Full host results

Use row 1428 and pair 1890, the [smallest surviving base](gfn_aligned_octet_quota.md)
after the 32-bit screen, with
\(B=512\cdot942856113619723935324372560386171812349739009\).
For multiplier A the [reference fixture](gfn_ring_duplex_test.h)
uses signed 32-bit draws from mt19937(53003+A) times
\(2^{120}\), stored at scale \(2^{-64}\) in each field.
The convolution bound is \(2^{21+2(31+120)}<.495Q\).
The draws for the carry come from mt19937(2522137+A)
rounded to interval midpoints, with endpoint values 4 and
65,532. Run the ordinary forward and middle stages once
per comparison. Give the resulting image to both arms,
permuting its physical order in the tile-major trial. The
reference performs all inverse columns, a single natural
order signed carry and all forward columns. The trial
shuffles the 80 half-block roles in every epoch with
mt19937(2026122157+A).

All four comparisons matched every output word. Each
covered 5,632 column tasks, 4,096 carry groups and
23,068,672 words, for **46,137,344 words per layout**.
The separate reference shares arithmetic helpers with
the trial. The test covers the internal boundary. An
integrated tile-major middle pass, endpoint conversions,
real barrier behavior, register pressure, occupancy and
device latency need separate evidence. Keep the [matched
discovery and proof estimates](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
at 112,353.623 historical and 113,261.547 cooperative
T4-years at .500088250031. No new labels or enrichment.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_wide.py
~~~

The combined Clang C++17 check with undefined-behavior
instrumentation used 13.22 CPU / 14.18 wall seconds on
one M4 thread. Including two preliminary address checks
and the original wide-only host run, 22.40 CPU / 24.14
wall seconds with peak RSS 236,371,968 bytes. No GPU
or cloud use.
