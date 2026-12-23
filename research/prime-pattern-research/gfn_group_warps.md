# Accounting for warp occupancy in shared progression powers

## Host protocol · December 21, 2026

Use the [new seed schedule](gfn_group_seeds.md)
and the same two compiled axes. Compare the 32-lane
multiply issue counts at 416 threads. At each assembly
level and output position group, charge the entire
warp when any lane needs the operation. Compare
a stable partition of two- and three-factor outputs
on both schedules. Align the first inverse ladder
to a warp boundary and assign one scale square to
a spare lane in each of the first two inverse expansion
stages. Share the multiply loop across the special
two ladders by masking their initial unused steps.
Check an unaligned layout as a negative control.

Count 32-byte sector requests for the external CRT
lookup data in all 56 existing positions, for one
warp per group of 32 consecutive group indices and
one instruction per factor slot. Test a second path
using the old modular exponent in 304 ascending
prime lanes with a constant folded into its initial
accumulator. Require agreement for all 283,076
entries, including forbidden zeros. Compare integer
multiply-reduce warp counts with the earlier 385-lane
inverse schedule. No further GPU allocation or time
credit for these operation counts.

## Masked multiplication counts

The [host model](gfn_group_warps.py) treats each
32-lane group executing a Montgomery multiplication
as one issue, however many lanes are active. This
is a schedule count. A physical multiplication
takes many instructions. Compiler choices and
memory stalls need separate measurement.

At 416 threads the inner loop advances by exactly
13 warps. The two old seed passes use
\(24(8+13)=504\) issues. Put forward seeds in lanes
0–254, leave lane 255 free, and put the inverse
ladders in lanes 256–391. Use one masked loop per
direction, allowing two and its inverse to finish
early. This takes \(8\cdot21+5\cdot23=283\).
For the first expansion stage use 168 products
and one scale square. In the second use 254
products and the remaining square. The 80 marked
products use a third stage. These cost 6, 8 and
3 more issues, so the new seed cost is 300.
An unaligned inverse start at 255 would touch six
warps. Its seed cost would be 302 with a merged
loop or 323 with a split loop. Separate full loops
for both exceptional powers could cost another 35.

| Axis | Active node warps by level | Three-term outputs | Extra warps in old order | After partition |
| --- | --- | ---: | ---: | ---: |
| Forward | 9, 7, 4, 1, 0 | 134 | 65 | 5 |
| Inverse | 10, 6, 3, 1, 1 | 263 | 74 | 9 |

Each axis has 75 mandatory output warps. Stably
partitioning two- and three-factor outputs places
the third operands together. Keep the original
rank in the high bits of the existing 32-bit value
word, with 18 low bits for the input. A consumer
must mask before arithmetic, identify injected test
rows by their original rank and report original ranks
after any confirmation. All 4,800 code and value
pairs recovered exactly through the rank packing.

| Output order | Assembly | Old seeds plus assembly | Shared seeds plus assembly | Reduction |
| --- | ---: | ---: | ---: | ---: |
| Original | 331 | 835 | 631 | 24.431138% |
| Partitioned | 206 | 710 | 506 | 28.732394% |

The initial code additionally required both reductions
above 25% and stopped on the original ordering.
That ordering misses 25% in masked work even though
it clears 25% in scalar calls. The final driver reports
both comparisons and checks the exact 204-issue
difference. Relative to the archived 835, the combined
schedule removes 329, or 39.401198%. A separate
implementation traversed the literal 416-thread loop,
matching the direct counts. No timings are inferred.

## Replacing the lookup table

All 56 positions require 304 distinct sector requests
per join when counted separately for each warp load
and factor slot. This requests 9,728 bytes for 608
useful bytes. Caches may serve repeated requests.
An independent calculation gave 303–304 unique
sectors over the entire join with a 32-byte aligned
base. A literal array of 17-word group records also
strides by 68 bytes. Store fields separately for a
device version so neighboring lanes read neighboring
words.

Here is a table-free alternative for a window starting
at \(K_0\), with \(A=2^{24},\ k=K_0+j,\ 0\le j<2^{22}\).
For every odd seed p in the [grouped CRT](gfn_group_seeds.md#initial-representatives),
\(d=P/p\), pack the constants
\[
 \gamma=-R(Ad)^{-1}\bmod p,\qquad
 \beta=K_0+A^{-1}\bmod p
\]
into two 11-bit fields. The base address costs
304 words per window for both constants together.
With \(q=A(j+\beta)\bmod p\), the lookup result is
\(\gamma(j+\beta)^{p-2}\bmod p\). This is zero on
the forbidden residue. Initialize the accumulator
to \(\gamma\) and scan the bits of \(p-2\) from the
low end. Skip the unused last square. For the initial
reduction and every subsequent product use the old
reciprocal multiply-high and one correction. All
inputs are under \(2^{23}\), and
\(\lfloor(2^{32}-1)/p\rfloor\) underestimates the
scaled reciprocal by less than one for odd p, so the
integer quotient is at most one low.

The calculation reproduces all **283,076** table
entries including 304 forbidden residues and **17,024**
window evaluations at the physical positions. The
independent check also reproduced all window values.
Sort lanes by p for this first stage. A warp's number
of conditional products is the popcount of the OR
of its exponents and the square count is the highest
bit length, less one when skipping the last square.
The old 385-lane pass uses 127 square and 124 multiply
issues. The new 304-lane pass uses 102 and 100 before
dropping ten squares, or **192 versus 251** total
small modular operations. These integer reductions
are separate from the 506 full Montgomery calls.

A block can reuse 304 initially free shared words
for the CRT contributions. Publish the contributions
before grouped reads, and finish all such reads before
overwriting that region with forward assembly nodes.
Choose a fixed mapping from sorted prime lanes to
group slots. The extra communication and setup
still require a device comparison. The 566,152-byte
residue table is unnecessary for this alternative.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_group_warps.py
~~~

Three M4 runs including the diagnostic stop, explicit
rank packing and packed-window refinement used 3.66 CPU
/ 3.72 wall seconds, peak RSS 76,431,360 bytes. Independent
warp, sector, small exponent and window checks used .63,
.76, .73 and .78 CPU seconds. No GPU work on this change.
The next comparison should measure complete joins with
original, partitioned-only and shared-partitioned plans
on the same gated positions. Require identical actual
keys, injected positives and transfer results before
using elapsed device times in the discovery price.
