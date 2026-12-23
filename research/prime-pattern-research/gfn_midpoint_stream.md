# Rolling all eleven quotient words through a warp

## Scope · December 21, 2026

The [midpoint device trial](gfn_midpoint_t4.md) supplies
one slope by shuffle and the eleven quotient words by
shared memory. The [local generator](gfn_midpoint_stream.py)
keeps all twelve edge words in each thread's private
state. Compare a regular unrolled loop against a loop that
computes, shuffles and emits one field at a time. Check
the generated communication with exact signed word tests,
look at Clang sm_75 virtual instructions and estimate
whether an additional timing trial is warranted. Use
shift four and both multipliers. Keep the production
grid and barrier positions.

## Ownership and ordering

Block roles are fixed. The first warp in each carry block
reads the two raw positions preceding each of its sixteen
rows from the held tile. It stores 32 slopes, synchronizes
its warp, then odd lanes read their adjacent predecessors.
They store 16 terminal slopes at addresses 32 through 47
and 16 quotients in each field. The startup block barrier
makes these records visible to all 16 warps. The initial
record for row zero comes from the last row. Its own
quotient uses a positive predecessor, and position zero
negates the incoming slope and quotient exactly once.

For each tile, column 31 supplies the retained record
and all other lanes supply their own. Each lane reads
the preceding column modulo 32 with a full-mask
synchronized shuffle. The next retained record is its
own. Only column 31's copy is read on a later tile.
By induction this supplies both required predecessors
at every seam. No carry warp uses another warp's regular
state. All lanes in a warp take the same pipeline branch.

After the lift, each input word at one position belongs
exclusively to the lane writing that position. Neighboring
lanes obtain their values through shuffles. Hence one
lane may start output before another finishes its reads.
The three distinct ring slots separate simultaneous
inverse, carry and forward tasks. On the final tile
the lift reads held work and the output still goes into
the assigned scratch slot. All 129 grid synchronizations
remain. The carry storage is 896 bytes instead of 24,128.
The union still reserves 32 KiB for columns.

## Generated checks

The UBSan fixture executes the actual generated interleaved
initialization and advance bodies for multipliers 1 and 3.
It uses 16 rows, pitch 128, four tiles, signed lazy field
representatives and 13-bit midpoint lookup. A second
evaluation with the prior lift, quotient and emission
constructs the expected record at every position. Each
emulated shuffle checks its own supplied word, source
index, ordinal and mask, then reads the corresponding
independent value. The 512 lanes run in a permuted
order on each tile. The first three tiles alias their
input, and the last starts with poisoned scratch.

All 49,152 shuffle sends and 45,056 output words matched.
The host uses sequential initialization and checks the
placement of the startup barrier. Warp synchronization
and grid visibility on a device require native tests.
For the existing comparison against exact modular
integers see the [connected replay](gfn_midpoint_shuffle.md).

### Static assembly comparison

The compiler used CUDA declarations and a block barrier
as a placeholder for the real cooperative grid barrier.
The regular basic block starts after initialization and
ends before its common loop branch. Entries below use
multipliers 1 and 3 respectively. Every modified variant
has zero regular shared accesses, twelve indexed shuffles
and eleven output stores. The control has eleven shared
stores, eleven shared loads, one indexed shuffle and
eleven output stores. Static block barriers fall from
six to five. All retain the bootstrap warp barrier.
There are no local accesses or calls in virtual assembly.

| Variant | Whole body | Regular body | Quotient shuffles before first store | Live words, peak / throughout / difference |
| --- | ---: | ---: | ---: | ---: |
| Control | 4,255 / 4,256 | 791 / 792 | 0 | 242 / 199 / 43 |
| Entire quotient, clear on column path | 4,321 / 4,322 | 790 / 791 | 11 | 248 / 194 / 54 |
| Interleave, clear on column path | 4,281 / 4,282 | 780 / 781 | 1 | 219 / 174 / 45 |
| Interleave, retain on column path | 4,234 / 4,235 | 780 / 781 | 1 | 219 / 174 / 45 |

The live-word calculation solves a backward dataflow
equation on the virtual instructions. At each instruction
take the union of successor sets, remove unconditional
destinations and add source words. A virtual 64-bit
register contributes two, other integer registers one
and predicates zero. Many invariant addresses for both
fixed roles are hoisted before the loop. The final column
subtracts words present throughout this basic block to
isolate changes in local demand. Neither measure gives
a native register count. Clearing the state on the
non-carry branch adds 47 static instructions to the
interleaved source without improving its regular body.
Interleaving saves eleven virtual instructions per carry
lane, about 1.39% of that basic block.

## Timing sensitivity and decision

The [bank model](gfn_ring_banks.md#ownership-and-bank-proof)
charges 126 scalar shared wavefronts per field across
16 warps and both parities. Removing eleven fields on
32 blocks and 64 pairs saves 2,838,528 modeled wavefronts.
The replacement adds 720,896 warp shuffles and as many
lane-select instructions. The regular barrier disappears
once in each of 128 tiles in each carry block.

For a service-time sensitivity assume one shared wavefront
per SM cycle, 16 lanes of shuffle or barrier service per
cycle, 64 lanes of select service per cycle and even
distribution over 40 SMs. The first column of savings
below is a ceiling for converting the removed bank service
alone in this model. The second subtracts the new exchange
cost and the last adds a separate barrier allowance. All
numbers are microseconds per cooperative boundary.

| Clock MHz | Removed shared work | After exchange | Including barrier allowance |
| ---: | ---: | ---: | ---: |
| 450 | 157.696 | 57.572 | 64.853 |
| 705 | 100.657 | 36.748 | 41.396 |
| 735 | 96.549 | 35.248 | 39.706 |

The prior [break-even calculation](gfn_ring_sustained.md#next-measurable-target)
required about 43.35 µs per replaced boundary. Near
705 MHz even serial service conversion gives slightly
less. The slower-clock case would require roughly 67%
conversion. The model omits overlap, load imbalance,
address instructions, native scheduling, stalls and
spills. Native execution can differ in either direction.
The next economical check is a native register and
spill report for the interleaved version alongside an
already justified build. Prefer the lower static count
first. Require at most 64 registers, two resident blocks,
zero spills and a full connected comparison before
attempting timing. Defer a dedicated allocation.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_midpoint_stream.py
~~~

Final low-priority M4 replay 5.66 CPU / 6.60 wall seconds,
peak RSS 218,873,856 bytes. The earlier replay, header
inspection and two isolated PTX checks bring the total
to 16.06 CPU / 18.99 wall seconds. No GPU or cloud work
by this experiment. No elapsed saving credited.
