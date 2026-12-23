# Dense regular graphs in the leading product

Fix \(P=m-6\). For the [leading terms](proth_diffusion_ghost.md)
the coefficient at \(u2^P\) comes from
\[
 x^3\prod_{i\ge1}(1+x^{1+2^i})
        \prod_{4\le i<j}(1+x^{8+2^i+2^j})\pmod2 .
\]
Treat selected pairs as graph edges. Allow any nonempty support
of positive-degree vertices, all of common degree \(d=2^k\), and
all singleton choices, including overlaps. At \(m=332192807\)
the \(d=2^{27}\) family contributes **one** after substitution at
label 29. These slices leave the rest of the leading product and
the higher terms unresolved. [Replay](proth_diffusion_regular.py)

| \(P\) | \(d\) | Mask for \(u=1,\ldots,29\) | Bits at 5, 21, 29 | XOR | Peak states |
|---:|---:|---:|:---:|---:|---:|
| 87 | 32 | 92,626,522 | 1, 0, 0 | 1 | 1,240 |
| 87 | 64 | 303,895,060 | 1, 1, 1 | 1 | 2,112 |
| 332192801 | 134217728 | 334,247,884 | 0, 0, 1 | 1 | 17,410 |
| 332192801 | 268435456 | 346,453,721 | 1, 0, 1 | 0 | 44,212 |

Bit \(u-1\) records the coefficient at \(u2^P\). The XOR follows
by expanding \([q^{29}]\, (q+q^9+q^{25})^u\). Distinct positive
degrees give disjoint families. Together the two control families
give zero at the known prime \(1+29\cdot2^{93}\).

## Parity for any support

On a fixed set of \(l\ge1\) labelled vertices the number of
\(d\)-regular simple graphs is \(\binom{l-1}{d}\bmod2\).
Write \(l=A+r\) with \(A\) its largest power of two. On \(A\)
vertices act by the automorphisms of a complete binary tree.
The group has power-of-two order, so only fixed graphs matter.
The orbits of internal edges are indexed by the level of the
common ancestor and contribute degrees \(1,2,\ldots,A/2\) in
powers of two. Every internal degree below \(A\) occurs once.

For \(r>0\) each remaining vertex is adjacent to all or none of
the block. If \(d<A\), every such adjacency is absent, leaving a
\(d\)-regular graph on \(r\) vertices. If \(A\le d<l\), every
adjacency is present, leaving degree \(d-A\) on \(r\) and
\(d-r\) inside the block. This is exactly Lucas's recurrence for
the binomial, with zero for \(d\ge l\). Thus we only require bit
\(k\) of \(l-1\) to be one.

## Removing the long run

Set \(K=k+4,\ b=\operatorname{bitlength}(P+6)\) and assume
\(k<b\le k+2,\ L=P-K-(b-2)>0\). Write \(V=\sum_{i\in S}2^{i+k}\)
for the shifted support, \(W=\sum 2^i\) for the singleton subset,
\(l=w(V),\ s=w(W),\ y=s+2\), with \(w\) the bit count. We need
\[
 V+W=u2^P-1-y-2^{k+2}l .
\]
Here \(V\) is divisible by \(2^K\) and \(W\) is even. Since
\(y\le P+6<2^{k+2}\), the low \(K\) bits of \(W\) are forced,
with weight \(K-w(y)-w(l\bmod4)\). Require \(y\) odd.
After dropping these bits, the target has five high bits of
\(u-1\), then \(L\) ones, then the complement of \(l\gg2\)
in \(b-2\) bits.

In binary addition above the forced part, count positions with
both summands present as common and those with at least one as
occupied. Read bits from high to low. At target bit \(t\) with
outgoing carry \(c\), equal summands give incoming carry \(t\)
and both counts increase by \(c\). When \(t\ne c\), an exclusive
bit can instead keep the carry and add only to occupancy.
For the long run the entire path has the following possibilities.

| Incoming, outgoing carry | Occupied \(M\) | Common \(j\) |
|:---:|---:|:---|
| 0, 0 | \(L\) | 0 |
| 1, 1 | \(L\) | \(L\) |
| 1, 0 | \(L-1\) | Any \(0\le j\le L-1\), once each |

Let \(h,z\) count common and occupied positions outside the run
above the forced bits. Let \(a,c'\) count exclusive positions of
\(V,W\) above the forced bits. Orienting these positions has odd
multiplicity exactly when \(a\mathbin{\&}c'=0\), by Lucas.
The remaining tests reduce to
\[
 l+c'=M+z,\qquad a+y+w(y)+w(l\bmod4)=M+z+K+2,\qquad
 j=l-a-h .
\]
These are sufficient since \(l-a\) gives the common count and
the second equality recovers the singleton count including its
forced bits. The replay reads the \(b\) bits of \(l,y,a,c'\)
together from high to low, updating the complementary target and
the two sums. It discards impossible prefix differences using the
remaining suffix bounds and merges interval tests once decided.
For example, with \(p\) bits left, each unfinished addend ranges
from zero to \(2^p-1\). The remaining changes of \(h,z\) and the
population counts are \(O(b)\). Thus each surviving prefix
difference has \(O(b)\) possibilities, and the state count is
polynomial in \(b\). The weight correction is packed in blocks of
29 bits so each transition works for all requested multipliers.

## Independent bounded-degree check

Cap the graph degree \(d_i\) plus the singleton indicator \(e_i\)
at \(D=2\) or 3. For any four equal positive degrees use the same
binary tree action. A fixed graph cannot connect this block to
another vertex since the latter would need degree at least four.
Its internal graph is forced. Thus only multiplicities modulo four
matter. The replay counts residual graphs by removing one vertex,
choosing its neighbors by degree class with binomial weights and
decrementing their degrees.

For a split at \(B\), the bitset exponent is
\[
 3+\sum_i(4d_i+e_i)+\sum_{i<B}2^i(d_i+e_i).
\]
Read bit \(j2^B\) while constraining the high part by binary
addition with carry to \(u2^{P-B}-j\). At \(P=87,\ B=10\) the
contributions in increasing order from \(j=1\) are

| Cap | \(u=5\) | \(u=21\) | \(u=29\) | Totals |
|---:|:---|:---|:---|:---|
| 2 | 1, 1 | 0, 0 | 1, 0 | 0, 0, 1 |
| 3 | 0, 0, 1, 0 | 0, 0, 1, 0 | 1, 1, 1, 0 | 1, 1, 1 |

Cuts 9 and 11 gave identical totals. Direct labelled graph
enumeration matched 19 small cases per cap. A full bit scan for
fixed \(l,s\) verified all 29 regular coefficients at nine smaller
parameter pairs and both \(P=87\) controls.

Run `python3 -B proth_diffusion_regular.py` using the standard
library. One low-priority run used 3.85 CPU seconds inside Python,
5.49 seconds elapsed and 47,235,072 bytes peak resident memory.
The two prize-scale masks took 0.47 and 2.06 CPU seconds.
