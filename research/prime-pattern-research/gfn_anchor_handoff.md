# One word per predecessor field on the anchor grid

## Protocol before compiling · December 21, 2026

The [anchor price test](gfn_anchor_order.md#repricing-at-equal-modeled-odds)
requires nominal arithmetic reductions 2.479597% and
2.425519% against the matched control at the same screen
price. The [four-column carry](gfn_aligned_carry.md#four-column-identity)
has a 2.677823% virtual reduction but transfers 18 words
per predecessor. Test restoring a single 11-word transfer
by forming the scaled quotient before handoff. An
independent researcher proposed the same rearrangement.

For \(q_j\) in T, let \(C_j\) be the centered residue
of \(aT/q_j\) modulo \(q_j\). Replace the Montgomery
reduction of \(D_i\) by that of \(D_i+C_jt_{i,j}\).
Transmit just this word. The emitter should use a
coefficient \(B C_j/R\bmod q_j\) on its own lift word,
the current scaled quotient times \(-B\), and the signed
predecessor. Keep the four S rows and the fixed-point
rounding rule. Test both dense and paired arithmetic.

Require uniform signed range bounds even for the looser
off-guard arithmetic. Check both multipliers on all
150 anchor field choices at both ends of their legal
even-d intervals. Include zero, both guard edges, a
half-radix, ±1, a pseudorandom input and negative wrap.
Use Random(20261221565). Check every intermediate
quotient residue directly, every output against an
integer digit and all changed terms against omission,
stale-index and wrong-sign controls. Repeat the GMP
oracle with undefined behavior traps at both physical
endpoints. Check vector record transfer at the partial
last block and compare complete virtual counts for the
18-word and 11-word layouts with the same compiler.
Reject on any incorrect output, local load, store or
call, and require both a shared footprint at most
13,312 bytes per block and a whole-square reduction
above 2.48% against the 762-instruction reference
to retain this variant. Charge extra wide operations.
No GPU or price credit from compiler counts.

An alternative is to use an already scaled inverse
transform output in the previous term. Check the
opposite-sibling swap constraint before counting
free scales. The large objective still requires
a way to avoid most expensive primality tests.

## First outcome and mixed-layout protocol

The full quotient passed the arithmetic and footprint
tests. Its 657 virtual instructions versus 647 for the
18-word control yielded 2.444969% versus 2.677823% whole
square savings. It missed the 2.48% gate. The extra
diagonal products leave only two shared instructions
saved on the packed vectors. Test retaining the first
r unreduced source words for every r from 0 through 7,
in increasing original field index. Use a minimum number
of aligned vector transfers at widths four, two and one.
The output record occupies \(11+r\) words. With two
more words of slope scratch, r at most three fits four
blocks in 64 KiB on the shared memory constraint alone.

Before compiling mixed layouts, require 2.48% or more
against the packed 762 control and at most 16 KiB. Use
the lower endpoint with both multipliers to select the
fewest worst-case virtual instructions among eligible
layouts, breaking ties by lower storage. Reproduce the
winner at the high endpoint and require both independent
GMP and tagged transfer tests on both endpoints. Test
corrupted diagonal and previous signs on the shared
arithmetic even if no new layout qualifies. The bound
on block residency omits registers and launch limits.

## Arithmetic and range check

Use the [four-column definitions](gfn_aligned_carry.md#four-column-identity).
For a folded T field let \(w_i=\operatorname{Mont}(D_i+C_jt_{i,j})\).
Thus \(Rw_i=uZ_i\) in that field. Since \(BC_jt_{i,j}=uax_i\),
the field word
\[
 \operatorname{Mont}\bigl(
 \operatorname{center}(BC_j/R,q_j)t_{i,j}
 +\operatorname{center}(-B,q_j)w_i+s w_{i-1}\bigr)
\]
represents \(u(ax_i-BZ_i+sZ_{i-1})/R^2\), including negative
wrap. The generator obtains the first coefficient by scaling
the old raw weight by u. Each folded field adds one wide
diagonal product to the short row. The r other T fields
keep the original two-word representation. This choice is
independent for each field, with no change to the integer
quotient used in the carry.

Using the off-guard correction limit
\(4096\cdot64000d_{\max}+2048\sum_{k<4}T_k<2^{55}\)
and the four largest lift bounds, the short row is bounded
in absolute value by 2,426,358,812,939,124,736, the reduced
word by 1,177,299,069 and the final numerator by .457347
times \(Rq_j/2\). This includes the extra diagonal. S rows
use the earlier bounds.

The [integer replay](gfn_anchor_handoff.py) matched all 46,200
outputs. Replacing the preceding word by the current one
changed 39,600 results modulo their fields. Omitting the
diagonal or the emitter scale changed 25,200 each. The
wrong wrap changed all 6,600 wrap positions. The SHA-256
of the signed little-endian int32 output in loop order was

~~~text
9dba69982e40e6a5aa6f972e87920f31136f8b42e75c6094a5061ad4f7cf375a
~~~

## Cost of the mixed layout

The lower endpoint gave identical counts for both multipliers.
In order of r from zero through seven, the carry instruction
counts were 657, 647, 652, 649, 654, 644, 649, 647. The
shared operation counts were 10, 8, 10, 10, 12, 10, 12, 12.
The shared footprint in KiB is \(13+r\). The minimum at
r=5 consumes 18 KiB. Of the three eligible rows (r=1,2,3),
**r=1** wins with three four-word records in each direction.
The upper endpoint reproduced the counts for r=0,1,7.
All compiled versions passed the local-memory and call checks.

At r=1 the block uses **14,336 bytes** against 20,480 at
r=7, a 30% reduction. Six fewer words per store and read
save \(24(8257\cdot256+2^{21})=101062656\) logical shared
bytes per square. Four blocks fit 64 KiB by this constraint.
Register pressure and actual occupancy remain unmeasured.
Both r=1 and r=7 cost 647 virtual instructions, including
77 wide instructions. There are six extra mathematical
diagonal products in r=1. Equal virtual counts do not
establish equal native execution times.

The selected and fully folded plans each passed 16,384 GMP
coefficient checks across both endpoints with dense and
paired paths, both multipliers and undefined-behavior traps.
Tagged record checks included the first two blocks and the
partial block 8,256. The fully folded plan was repeated
in the second run. The new optional source counts in the
[generator](gfn_aligned_kernel.py) and [transfer code](gfn_aligned_round.py)
default to seven.

The whole-square count is 8,834,664,192 versus 9,077,750,272
for the matched 762-instruction reference, a 2.677823%
reduction (1.027515×). The [proportional sensitivity](gfn_anchor_order.md#repricing-at-equal-modeled-odds)
remains 112,135.804 / 125,595.839 T4-years at r=1.
This is a storage saving. There is no new measured time
saving or candidate enrichment. The [scaled roots](gfn_anchor_roots.md)
give an alternative 11-word design with a different state.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_anchor_handoff.py
~~~

The initial uniform run and subsequent mixed replay used
28.63 M4 CPU / 55.81 wall seconds, peak RSS 160,645,120 bytes.
This uses the same local compiler and Homebrew GMP as the
prior carry. No GPU or cloud work.
