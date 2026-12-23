# Five sums with scaled roots and a pruned product tree

## Protocol · December 21, 2026

The interleaved [five-sum plan](gfn_five_sums.md)
mixes small and large primes in every group. The
[pruned graph](gfn_axis_pruning.md) saves scale
operations by grouping large primes together.
An exploratory calculation showed that naive
99-bit columns on the contiguous groups overflow.
Test the new signed 104-bit layout on the eight
contiguous groups, using the cached scaled roots
for groups 3–7. Keep the 50 private quotients.
Eliminate the two dummy leaves and propagate
the remaining seven high marks through maximal
subtrees in group 2.

Require all low columns to fit unsigned 32-bit
sums after offsetting, an exact top wrap modulo
the retained precision, every start below 1.35q
for the eight groups, matching independent raw
and powered checksums for all six original
endpoints, and exact equality of all keys on
those plus twelve unseen positions. Use
Random(20261221546) in width order 73 through
84, one uniform k in each full band resampled
until it passes the odd-prime mask. Include
composites. Check the complete signed graph,
its power and sign conventions and actual
multiplication counts. Require fewer than 13,254
calls with five coefficient products per common
odd prime. Use CPU only and charge no device
time saving for arithmetic counts.

## Failure of the literal transfer

The old 99-bit reciprocal construction relies on
interleaving. For the sorted 32-member groups the
largest possible unsigned low column reaches
6,966,115,930 before carrying. This maximum alone
concerns arbitrary nonzero residue digits. There
is also a failure inside the physical band.

In increasing k from \(2^{48}\), check mask and
Euler survivors for a low-column overflow in the
last group with its scale. At \(k=281474976710760\)
the modulus \(q=4722366482871390044161\) is prime.
With \(P\) the last 30-prime product and
\(g_p=(q(16P/p))^{-1}\bmod p\), split
\(\operatorname{round}(2^{99}/p)\) at 18-bit
intervals. Before bias or carry the four low
weighted sums are 4,136,838,279, 2,863,442,800,
3,927,412,275 and **4,323,518,750**. Wrapping
the fourth loses \(2^{86}\) before dividing
by \(2^{12}\). The error in the resulting
residue is \(q2^{74}\equiv2^{74}\pmod {2^{87}}\).
Neither \(2^{74}\) nor \(2^{87}-2^{74}\) is a
multiple of q. A direct transfer would give the
wrong inverse even for a prime gate survivor.

## Offsets and the final wrapped sum

Write \(R=2^{87}, D=2^{17}, S=DR=2^{104}\).
Take \(M=P\) for groups 0–2 and \(M=16P\) for
groups 3–7. In the latter case define
\(g_0=P^{-1}\bmod16\), otherwise set \(g_0=0\).
For the odd primes put
\[
 g_p=(q(M/p))^{-1}\bmod p,\quad
 d_p=\lceil S/p\rceil,\quad
 A=g_0 2^{100}+\sum_p g_pd_p .
\]
As in the [scaled-root proof](gfn_axis_pruning.md#moving-the-inverse-scale),
\(C=g_0/16+\sum_p g_p/p\) satisfies
\(qC=N+1/M\) for integer N. The largest group
sum \(\sum(p-1)\) is 45,770. Hence with
\(H'=\lceil A/D\rceil\)
\[
 0\le H'-RC<1+45770/131072,\qquad
 0<X=qH'-RN=R/M+q(H'-RC)<1.35q.
\]
Thus \(X=q(H'\bmod R)\bmod R\) and
\(MX\equiv R\bmod q\). The first unshifted
square is below \(1.35^2q^2<qR\).

For \(B=2^{18}\) split each \(d_p\) into four
balanced digits \(c_{jp}\in[-B/2,B/2)\) and
one high coefficient at weight \(B^4\).
At each step take \(((d+B/2)\bmod B)-B/2\),
subtract that digit and divide by B.
For low column j precompute
\[
 m_j=\sum_p(p-1)\min(c_{jp},0),\qquad
 K=\left(D-1+g_0 2^{100}+\sum_{j=0}^3m_j B^j\right)\bmod S .
\]
Split K into four ordinary 18-bit digits and
one high 32-bit word. Initialize each low sum to
\(K_j-m_j\) and the high one to \(K_4\).
Use unsigned 32-bit arithmetic for every product
and sum, encoding a negative coefficient modulo
\(2^{32}\). Propagate the high bits of each
completed low sum into the next one.

Before reduction, the exact low total including
incoming carry t lies in
\[
 [0,\ K_j+t+\sum_p(p-1)|c_{jp}|].
\]
Starting with zero carry, propagate the upper
bound shifted right 18 at each step. The maxima
in the eight groups are 141,262,071, 455,058,411,
935,645,206, 1,333,313,039, 2,153,319,185,
2,547,859,065, 2,735,787,936 and 3,200,254,967.
Thus the wrapped low results equal the exact
adjusted totals, even if intermediate values wrap.
For the high word, discarding a carry loses a
multiple of \(B^4 2^{32}=S\), which is harmless.
The offsets cancel the added minima. The resulting
104-bit word equals \((A+D-1)\bmod S\).
Dropping 17 bits gives exactly \(H'\bmod R\).
The per-position coefficient work uses 1,270
low word products, four carry transfers per group,
five initialized sums per group and eight final
low products. The old seven-column comparison
uses 1,778 coefficient products. These counts
exclude residue lookups and memory operations.

## Subtree marks and actual graph checks

A group of n real leaves uses \(n-2\) forward
products when skipping the root, and \(2n-2\)
products in the inverse descent. Unary links
pass through their only child. Across 254 leaves
this takes 238 ascending and 492 descending
products. The last two missing leaves therefore
save four calls over literal unit padding.

In group 2, zero-based leaves 25 through 31
require the scale. Multiply by \(16^{-L}\)
at the three maximal subtrees covering
\([25,26),[26,28),[28,32)\).
Every descent multiplies by the unscaled
complement. Each descendant inherits the factor
once. This saves four more products. With
\(L=2^{23}\) the [exact replay](gfn_balanced_groups.py)
gives this per-position schedule.

| Operation | Montgomery calls |
| --- | ---: |
| Forward starts and ladders | 5,352 |
| Inverse roots, private powers and inverse two | 1,351 |
| Ascend and descend | 730 |
| Two scale squares, 17 small copies and three subtree marks | 22 |
| Pruned assembly | 5,791 |
| Total | **13,246** |

The count is 4.7393% below the 13,905-call plan
and 39.0876% below ordinary, or 1.04975× and
1.64170× in count ratios. The new three marks
depend on internal levels and might add barriers.
A reduced scalar count need not reduce warp issues.

The 18 checked q values comprise seven primes
and eleven composites according to FLINT.
All **86,400 keys** agreed with direct powers.
Six of 144 scaled-plan inputs exceeded q, the
largest by 8.49%. The [program](gfn_balanced_groups.py)
also checks every input against the unsliced sum,
every root power against direct negative powering
and all private quotients. A second calculation
rebuilt the axes by a largest-prime sieve, checked
the column bounds and matched all four 48-value
SHA-256 digests for scaled and unscaled seeds and
their powered outputs. The first six k in order
are the endpoints from the [complete screen](gfn_complete_screen.md).
Each digest uses position then group order and
12 little-endian bytes per Montgomery integer.

## Cost and reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_balanced_groups.py
~~~

Two column pilots, an overflow search and two
complete local replays took 4.30 CPU / 5.66 wall
seconds on the M4, peak RSS 76,349,440 bytes.
The independent check took .08 CPU / .13 wall
seconds and 26,492,928 bytes peak. No device or
cloud time. If the entire high screen cost were
proportional to the 13,905-call kernel, the
additional difference would be 89.810 T4-years,
.07133% of the slower campaign. That pricing
assumption has no timing validation. The 13,905
variant itself missed the [incremental replication
criterion](gfn_complete_screen.md#timings-and-sensitivity).
The next cost check should account for active
warp masks, level barriers and table traffic
against the 391-ladder grouped baseline before
considering a device study.
