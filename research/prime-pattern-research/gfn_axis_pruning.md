# Pruning the two shift-four product graphs

## Scope and test · December 21, 2026

Keep the two physical [2,400-value axes](gfn_shift_four.py),
the order of the outputs and the exact keys \(x^L\)
and \(-(16y)^{-L}\), where \(L=2^{23}\). The input
\(q=1+2^{24}k\) passed the small-prime mask through
8,192, so all the seed factors are units even at a
composite q. Fixed key equality also preserves hash tags,
all repeated hits, the direct confirmations and the
candidate supply. The experiment changes the computation
per passing q. No labels enter the construction.

The pilot first looked for unused binary splits over the
existing [greedy pair plans](gfn_seed_join.py). It then
tried moving the inverse scale and deleting nodes. The
reported plan is exploratory. Require strict reductions
in both scalar products and partitioned 32-lane issues,
at most five node levels and 1,024 slots per axis including
the empty slot. Reject on any signed product mismatch,
read of a missing operand, nonunit division or failed
modular check. Use the original plan, output replacement
alone and pruning with the old marks as controls.

## Finding alternative products

Use a positive label p for \(p^L\) on the left and
\(p^{-L}\) on the right. A negative label \(-p\) on
the right means \((16p)^{-L}\). Every marked product
must contain exactly one negative operand. The arithmetic
minus on the final right key is applied separately.

For each original node v, find every positive proper
divisor a of \(|v|\) such that both a and \(b=v/a\)
are cached and have strictly smaller original depth.
For positive v require \(a\le b\). For each target
value use the same rule without the depth restriction.
When no such output pair exists, use every cached triple
\(a,b,c\) with \(0<a\le b,\ abc=v\), requiring
\(b\le c\) for positive v. These choices ensure a
positive node never silently acquires a factor \(16^2\).
All original binary nodes have their defining recipe
available. Every output has a binary or ternary recipe.

For each operand x collect the distinct values with a
recipe using x. Visit nodes in decreasing original depth,
then increasing original consumer count, then signed
integer order. Delete x only if every remaining consumer
has another recipe avoiding x. Discard the recipes using
x. This preserves a nonempty choice at every live value,
and strict depth order rules out cycles. In increasing
original depth choose the recipe minimizing the largest
achieved operand depth, breaking ties by the first divisor
tuple in ascending order. Finally sort the nodes stably
by achieved depth. This greedy rule gives a feasible plan
without an optimality guarantee.

The [replay](gfn_axis_pruning.py) exposes
`plan(axis, reverse, remark=True)` where axis is the
pair of value and factor lists from
[the progression driver](gfn_progression_t4.py).
It returns sorted signed seeds, topologically sorted
operand pairs and output tuples in the original order.
A node's label is the product of its two operand labels.
Set `remark=False` for the original choice of scale
with the same pruning.

## Moving the inverse scale

A right value is at most 228,725, strictly less than
\(479^2\). Hence at most one factor, counted with
multiplicity, exceeds 478. Mark that factor when
present, otherwise mark the smallest prime. Sort each
signed row and rebuild the pair plan. This places the
scale on every occurrence of each of the 215 high
primes and leaves 17 smaller primes requiring a
second, marked copy. Earlier exploratory cutoffs
330, 220 and 1 left 127, 214 and 232 outputs without
a cached binary split, versus 87 with 478. The old
smallest-factor rule left 212. The raw 478 plan had
at least one four-term output. Recomposition removes
all four-term outputs before using the two- or
three-term encoding.

Take the [eight groups](gfn_complete_screen.md) of
254 common odd primes, in ascending order, with
32 per group and 30 in the last. The first 89 primes
are at most 478. Use the original unscaled roots for
the first three groups and multiply by \(16^{-L}\)
at the seven exceptional leaves. The remaining five
groups have 158 high primes, all marked. For one such
group with product P, take \(M=16P,\ R=2^{87}\) and
\[
 g_0=P^{-1}\bmod 16,\qquad
 g_p=(qM/p)^{-1}\bmod p,\qquad
 C=g_0/16+\sum_{p\mid P}g_p/p.
\]
Here the sum runs over the odd primes in the group
and \(q\equiv1\pmod {16}\). Multiplying by qM
and reducing separately modulo 16 and every p gives
\(qC=N+1/M\) for an integer N. The extra term is
constant for the whole group. Form
\[
 A=g_0\,2^{108}+\sum_{p\mid P}g_p\lceil 2^{112}/p\rceil,
 \qquad H=\lceil A/2^{25}\rceil,\qquad X=qH\bmod R.
\]
The bound \(A<33\cdot2^{112}<2^{118}\) fits a 128-bit
accumulator. The 16 term has no rounding error.
For \(2^{72}<q<2^{84}\) the bound
\(0\le H-RC<1+32\cdot1618/2^{25}\) gives
\[
 0<qH-RN=R/M+q(H-RC)<1.002q<R.
\]
Here even the smallest group product has 181 bits.
Consequently \(X=qH-RN\) and \(XM\equiv R\pmod q\).
Use the original unmarked forward sibling products in
the tree. Descending to the leaf p multiplies the scaled
root by \((P/p)^L\), giving exactly \((16p)^{-L}\).
The two padding leaves have unit forward values.

Every private prime \(p\ge1621\) is also marked. In
the single-prime quotient replace R in the numerator
and table by \(R/16\). Thus \(t=-(R/16)q^{-1}\bmod p\)
and \(X=(R/16+qt)/p\) give \(16pX\equiv R\pmod q\).
This integer may exceed q. It satisfies \(X<R\) and
\[
 X^2/(qR)<q/R+1/(8p)+R/(256p^2)<.126.
\]
The first Montgomery square before normalization is
below \(1.126q\). All remaining diagonal squares have
the established input bound \(2q\). The shifted quotient
and the modified CRT table need to be generated before
using the scaled roots. The seven exceptional high
leaves may be marked in place after expansion. Along
with 17 extra copies this takes 24 explicit multiplications
instead of 80, still with two squares for the scale.

## Measured counts and limits

| Plan | Left calls | Right calls | Total | Partitioned warp issues |
| --- | ---: | ---: | ---: | ---: |
| Original | 3,134 | 3,252 | 6,386 | 206 |
| New output splits alone | 3,035 | 3,201 | 6,236 | 201 |
| Pruned, old marks | 2,885 | 3,155 | 6,040 | 194 |
| Pruned, new marks | 2,885 | 2,906 | **5,791** | **184** |

The final left plan has 255 seeds, 274, 149 and 27
nodes at successive depths, and 35 triple outputs.
The right plan has 322 seeds, 242, 148 and 29 nodes,
and 87 triple outputs. The pruned old-mark control
has 385 right seeds, levels of 266, 165, 84, 25 and
3 nodes, and 212 triples. The new left and right
plans use 706 and 742 slots including zero.
[Warp accounting](gfn_group_warps.md) rounds each
level separately to groups of 32, then adds 75
mandatory issues per axis and one issue per group
of 32 triple outputs after stable partitioning.
Preserve original ranks across any reordering.

Pruning saves 595 assembly products, **9.3173%**.
With the 56 fewer explicit marks, the count for
the entire 314-ladder key computation drops from
13,905 to **13,254** per position, 4.6818% fewer
calls or a 1.049117× count ratio. This comparison
keeps the eight original tree shapes. It excludes
the mask, gate, table generation, index operations,
barriers and confirmation work. The five scaled
groups each add a fixed accumulator constant.
The 50 private quotients need their revised tables.

Only in a sensitivity where the entire 1,894.998724
T4-year high screen were proportional to the 13,905
calls would the saving be 88.7195 T4-years, .07046%
of the [slower projected total](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check).
The paired-rate discovery budgets remain 112,353.623
or 125,907.976 T4-years at .500088250031 modeled
odds including proof and independent replay. The
3,271,642 measured 44-bit survivors, assumed deeper
supply, paid quota and proof costs stay fixed here.
No accelerator timing credit follows from these counts.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_axis_pruning.py
~~~

The pilot reconstructed the axes by trial division.
The driver uses the existing FLINT factorization
and reproduces the same graph counts. It also takes
the first and last mask survivor at each of 73, 79
and 84 bits and the first mask survivor from
\(k=2^{48}\) with q divisible by 8,209. The
composite control checks the group arithmetic outside
the primality assumptions. Full integer complements
\(P/p\) independently check the claimed tree outputs.
All **33,600** assembled residues before the final
right negation matched direct Python modular powers.
No target prime was tested. The next test should
compile these signed plans, check the actual tree,
packed slots, keys and hash hits, and time complete
windows against the 314-ladder control.

The initial four low-priority Apple M4 pilots used
2.88 CPU / 3.62 wall seconds, peak RSS 75,497,472
bytes. One pilot stopped on a missing alternative
operand when using the original insertion order.
Sorting by old depth before choosing recipes fixed
that dependency. The saved driver used 1.60 CPU /
2.20 wall seconds, peak RSS 77,791,232 bytes, of
which .127683 CPU seconds built the two revised
plans from the existing axis data. No GPU or cloud
allocation.
