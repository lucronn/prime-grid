# Cubic masks for a parity of positive representations

## Protocol · December 20, 2026

Use the [binary block service](prime_norm_window_wheel_parityblocks.md)
on the [two-offset draw](prime_norm_window_wheel_twooffsets.md).
Keep the physical affine ranks before compaction, including their
gaps. Try writing a whole parity as one coefficient of a cube,
first on a contiguous interval and then for an arbitrary shuffled
block. Work with positive representations by \(x^2+2y^2\).

* Predict a single cube with \(\sqrt k\) square translates for
  a run of \(k=4^d\) ranks. Test necessity of that support and
  classify the other positive run lengths that work as polynomial
  cubes. Test dyadic runs, arbitrary prefixes via binary rectangles,
  and an unrestricted set of raw ranks. Keep both directions of
  the finite window, and allow shifting the final coefficient.
* Split the base-four digits of a reversed mask into two binary
  indices. Try lifting the resulting binary matrix to a Hermitian
  matrix over the four-element field by a weighted trace. Seek an
  exact minimum cube count at that shape. Test zero diagonals,
  asymmetric inputs, lifting, reconstruction and sharpness versus
  ordinary binary product rank. Give a separate sparse construction
  and charge its input support even if it needs more cubes.
* Check all masks on four positions and all prefixes through 256.
  Include small translated intervals, sparse shuffled inputs,
  dummy slots, empty blocks and genuine miniature labels on disjoint
  ranges. Compare the requested coefficient with direct counts,
  and force failures from the wrong trace, taking the opposite
  orientation, and moving a gap. Compare ranks and operand sizes
  on the 524,288-rank raw panel, the actual balanced block sizes,
  and reproducible synthetic gapped lists of the same cardinality.
  Use a fixed sample seed of 20261220 and no production draw.
* Price the explicit square expansion, cancellation between
  translates, exact sorted merging and the alternative of keeping
  the cube implicit. Reject a physical speedup without a timed
  coefficient producer. One low-priority local thread, at most
  about two CPU seconds, no GPU, cloud, fitting or physical
  theta expansions.

### Extensions after the first replay

The 1,377- and 1,378-rank prefixes each used nine Hermitian
cubes, whereas the synthetic irregular lists needed 788 and
756. Test two refinements. Allow ordinary binary products on
the half stride and check the best integer rectangle for those
lengths. For the actual uniform padded shuffle bound the chance
that a bulk block has at least 1,300 real positions and admits
a Cantor decomposition with at most 925 input translates, or a
sum of ordinary raw-grid products with at most 560. Include
arbitrary global reversal and shift within the raw panel, the
dummy choices and a union over the complete bulk schedule.
Charge every support entry, including those reused in another
term. Try for a joint upper probability below \(2^{-100}\).

## Result

A contiguous interval of \(4^d\) ranks needs only **one cube of
a sum of \(2^d\) shifted positive-square series**. The support
size is sharp for this identity. On the two common interval
lengths 1,377 and 1,378 one ordinary product takes 78 and 79
input translates. Under the real shuffled law there is probability
below \(2^{-211}\) that *any* of the 2,608 large blocks both
contains at least 1,300 real slots and has such a raw-grid
product expansion with at most 560 translates in total. This
bound allows free changes at every early strike.

The savings concern a representation of the input. Even one
explicitly expanded nonzero operand in the construction has
over \(2^{166096399}\) terms after cancellations. The coefficient
still needs an implicit evaluator.

### One coefficient

Use the [two-offset labels](prime_norm_window_wheel_twooffsets.md)
and write them within a panel as \(N_i=N_0+iJ\), with
\(J=18DPw\) even, \(w\) the positive odd slope including its
offset, and \(0\le i<l=2^{19}\). Here \(D=2^{110730965}\),
\(P\) is the wheel product from five through \(2^{25}\),
\(X=2^{332192808}=T^2,\ T=2^{166096404}\). Over the binary
field put
\[
 S(q)=\sum_{n>0}q^{n^2}.
\]
Frobenius gives \(S(q)^2=S(q^2)\), so the ordinary positive
representation parity at \(N_i\) is \([q^{N_i}]S(q)^3\).
For a set of queried real raw ranks \(I\) take \(b\ge\max I\)
in the panel and \(M(z)=\sum_{i\in I}z^{b-i}\). The exact
answer, zero on the empty set, is
\[
            [q^{N_b}]S(q)^3 M(q^J).
\]
One must map shuffled entries to raw positions before this
step. Dummies contribute zero. No period reduction or truncation
of the physical norm is used.

### Contiguous intervals and prefixes

Write \(G_k(z)=1+\cdots+z^{k-1}\), with constant term one
for \(k=1\). For an interval ending at \(b\) the mask equals
\(G_k\). If \(k=4^d\), put
\[
 Q_d(z)=\prod_{j=0}^{d-1}(1+z^{4^j}).
\]
Then \(G_k=Q_d^3\). Each base-four digit splits uniquely into
a low bit and twice a high bit, so \(Q_d Q_d^2\) contains
each of the \(4^d\) monomials exactly once. The entire answer
is one coefficient of \((S Q_d(q^J))^3\). A polynomial with
\(m\) terms has at most \(m^2\) terms in its cube, giving
the sharp bound \(m\ge\sqrt k\).

These are the only positive run lengths for which \(G_k\)
is a polynomial cube. Write \(k=2^a u\) with \(u\) odd.
If \(u>1\), any nontrivial \(u\)-th root has multiplicity
\(2^a\). Otherwise the multiplicity at one is \(2^a-1\),
divisible by three precisely for even \(a\). Substitution
\(z=q^J\) multiplies the relevant nonzero-root multiplicities
by a power of two, giving the same obstruction.

With two distinct operands the even stride permits a simpler
identity for any \(k=uv\),
\[
 S^3 G_k(q^J)=
 \big(S G_u(q^J)\big)\big(S G_v(q^{uJ/2})\big)^2 .
\]
The two masks use \(u+v\) input translates. Any one product
with \(u',v'\) translates needs \(u'v'\ge k\), so the two
large block lengths admit 78 and 79 translates against a
lower bound of 75 in each case. This claim is for intervals.
The arithmetic progression is lost when a shuffled list is
silently renumbered as consecutive raw ranks.

### Hermitian lifting of an arbitrary list

Let \(\delta(a)=\sum_j a_j4^j\) for the binary digits of
\(a\). For a mask of degree below \(4^d\) form the binary
matrix
\[
 B_{ab}=[z^{\delta(a)+2\delta(b)}]M,\qquad 0\le a,b<2^d .
\]
Take \(d=10\) for the full panel. Over \(\mathbb F_4\) put
\(\omega^2=1+\omega,\ \bar c=c^2,\ \operatorname{Tr}(c)=c+\bar c\).
The unique Hermitian matrix \(H\) with
\(\operatorname{Tr}(\omega H_{ab})=B_{ab}\) is
\[
                   H=\omega B+\omega^2 B^{\mathsf T}.
\]
In fact for \(c=r+s\omega\) with binary \(r,s\), the
weighted trace of \(c\) is \(r+s\), and that of \(\bar c\)
is \(r\). This recovers both entries, including the case
of equal bits on the diagonal. An unweighted trace loses
every diagonal and makes the answer symmetric.

If \(H\ne0\), take \(t\) with \(t^\dagger Ht=1\).
A nonzero diagonal supplies a unit vector. On zero diagonals
use \(e_i+\omega\overline{H_{ij}}e_j\) for any nonzero
off-diagonal entry. Then \(v=Ht\) removes one rank by
\(H\leftarrow H+vv^\dagger\). Indeed \(t\) enters the
kernel, the old kernel stays there, and the change has
rank one. Iteration gives \(H=\sum_j v_jv_j^\dagger\).
With \(Q_j(z)=\sum_a(v_j)_a z^{\delta(a)}\),
\[
 S^3 M(q^J)=
 \operatorname{Tr}\!\left(\omega\sum_j
                      \big(S Q_j(q^J)\big)^3\right)
\]
using a **coefficientwise** trace. Each cube contributes
the matrix \(v_jv_j^\dagger\). Uniqueness of \(H\) proves
that its rank is the exact minimum cube count for these
digit positions and this common weighted trace. In particular
one needs at most 1,024 cubes for any raw query. Changing
the permitted monomial positions or the trace model can
change the answer.

An ordinary expansion with separate binary factors on these
digits has exact minimum product count \(\operatorname{rank}_2 B\)
by ordinary matrix factorization. Each rank-one term \(uv^T\)
lifts to the sum of two Hermitian squares, with vectors
\(u+v,\ u+\omega v\). This also gives a sparse choice by
expanding each nonempty row separately. With \(m\) requested
positions and \(r\) active rows, this uses at most \(2r\)
cubes and \(2(m+r)\) nonzero input entries. Rank minimization
alone need not yield that support bound.

For a prefix \([0,k)\), sum the rectangles given by the
highest bit at which an index is smaller than \(k\). Each
set bit of \(k\) supplies one rectangle since the remaining
lower bits vary freely in the two digit groups. Thus at most
\(2\,\operatorname{popcount}(k)\) cubes suffice. If \(k=2^a\)
the two factors are initial segments of sizes
\(2^{\lceil a/2\rceil}\) and \(2^{\lfloor a/2\rfloor}\).
They coincide at even \(a\). For odd \(a\) the vectors are
independent, giving Hermitian rank two.

### Exact ranks on representative masks

| Mask | Positions | Binary product rank | Hermitian cube rank | Active rows |
|---|---:|---:|---:|---:|
| Prefix | 1,024 | 1 | 1 | 32 |
| Prefix | 1,377 | 5 | 9 | 64 |
| Prefix | 1,378 | 5 | 9 | 64 |
| Prefix | 2,048 | 1 | 2 | 64 |
| Prefix | 226,514 | 8 | 15 | 512 |
| Prefix | 524,288 | 1 | 2 | 1,024 |
| Synthetic irregular | 1,024 | 431 | 706 | 642 |
| Synthetic irregular | 1,377 | 462 | 788 | 757 |
| Synthetic irregular | 1,378 | 465 | 756 | 756 |

The irregular rows are three reproducible controls sampled
without replacement on the raw panel before imposing any
strike history. The counts come from packed elimination,
with a separate check on the lower-left block. The final
512 columns of \(B\) vanish, so the lower-right block of
\(H\) is zero and its off-diagonal blocks are adjoints.
Taking a nonsingular cross minor of order \(r\) and its
adjoint gives rank at least \(2r\). The three measured
cross ranks were 283, 325 and 323. No rate is fitted to
these examples.

### A bound for the actual shuffled law

Fix all wide draws, offsets and live lists. On the ideal
shuffle a particular bulk block has \(k=1377\) or 1378 slots
drawn without replacement from \(t=\max(L,364989)\), where
\(L\) is the number of live ranks. A specified subset of
\(m\ge1300\) real ranks has probability at most
\[
 \frac{\binom{t-L}{k-m}}{\binom tk}
 \le \frac{\binom{364989}{78}}{\binom{364989}{1377}}.
\]
This holds also for empty or too-short live lists, with
impossible events given zero mass. The numerator permits all
dummy choices. A proposed polynomial need agree with that
subset only at live ranks. Each polynomial still determines
one such subset. This permits filling early strikes for free
when using the parity as a prime flag outside the previously
charged repeat event. Exact representation parity on repeated
labels can change when filling those positions.

Encode every nonzero cube input entry by one of 1,024
positions, one of three nonzero field values and a bit
ending the current cube. The final bit is fixed. Including
all shorter lists gives at most \(6144^h\) masks at total
input support at most \(h\), by the finite geometric sum.
For a sum of ordinary products use the shape
\[
    \sum_j \big(S U_j(q^J)\big)\big(S V_j(q^{J/2})\big)^2,
\]
with binary inputs, each supported in \([0,2^{19})\).
Each entry needs 19 address bits, a factor bit and a
separator, giving at most \(2^{21h}\) possible masks.
Both counts include cancellations and arbitrary regrouping.
An entry used in several terms is counted for each use.

Allow one global direction and placement in the raw panel
for another factor \(2^{20}\). There are \(16\cdot163\)
bulk blocks. A single multiply-high choice using 128 bits
has likelihood ratio at most \(1+2^{-109}\) to a uniform
choice even conditioned on the preceding choices. With
at most \(2^{23}\) such draws the ratio stays below
\(1+2^{-85}\). This multiplicative bound preserves the
small upper probabilities. The joint event that **some**
bulk block has at least 1,300 real positions and admits a
representation at these costs has the following bounds.

| Representation | Total input translates | Whole schedule |
|---|---:|---:|
| Weighted Cantor cubes | \(\le925\) | \(<2^{-329}\) |
| Ordinary binary products | \(\le560\) | \(<2^{-211}\) |

On panels with at least 300,000 live ranks one can even
allow adding any union of earlier blank bulk blocks within
the panel. For each fixed union, the combined set conditioned
on its real count \(m'\) is uniform, with
\(1300\le m'\le226514\) on the event in question. The
maximum point mass is at most \(1/\binom{300000}{1300}\)
by unimodality. Charge \(2^{162}\) choices of earlier blocks.
The resulting schedule bounds are \(2^{-235}\) and \(2^{-116}\)
respectively. This is an unconditional union with the live-size
restriction included. It does not condition the shuffle on
the earlier parity outcomes. The bounds address formal masks
and do not constrain evaluation specialized to one known
sequence of norm coefficients.

### Cost after the input reduction

An exact sparse implementation of a cube with operand
\(C(q)=\sum_n c_n q^n\) requests
\[
           \sum_{m+2n=N_b}c_m c_n^2 .
\]
Merge each nonzero shift of \(S\) in increasing order on
the left, and in decreasing order on the right. For each
shift, clip the integer square at the corresponding upper
endpoint. Merge equal indices in the field before testing
the single complementary index. With \(h\) translates
this uses \(O(h)\) live large words and
\(O(hT\log(2h))\) large-word comparisons and updates,
including the initialization of the clipped square lists
with \(O(h)\) integer square roots. Each square can advance
by addition of its next odd difference. A separate product
uses the same merge with the two input lists. This replaces
a per-rank square sweep by fewer lists on regular masks.

For the physical draw, even \(2^{20}J<X/2^{35}\) by
the wheel width and the slope box. Every shift in the
displayed formulas therefore preserves the central range
\(T/8\le n<T/4\) inside both clips. In each translate take
just the odd \(n\) for the left operand, or even \(n\) on
the right. Each gives \(T/16\) potential terms. A collision
with another distinct shift requires
\((n-n')(n+n')=\Delta\ne0\) for their difference.
There are at most \(2\tau(|\Delta|)\le2^{17}\sqrt T\)
solutions by the [elementary divisor bound](prime_norm_window_bilateral.md).
Even allowing \(2^{19}\) rivals leaves more than
\(T/32=2^{166096399}\) private entries per nonzero shift.
They cannot cancel inside the operand. One bit per entry
would already exceed the \(2^{67}\)-bit annual transfer
ceiling at 320 decimal GB/s. This prices explicit expansion
and leaves an implicit computation open.

Use the [same parity calendar](prime_norm_window_wheel_parityblocks.md)
for the actual 16 panels with 226,514 selected slots per panel,
174 possible replies each, 36-bit strikes and at least
\(2^{173058861}\) prime lifts per fixed rank under Dirichlet
GRH. Include generation, filtering, adaptive bisection,
misses, the 75-day reserve, one guarded base-3 proof and
an independent base-6 verification. After the common
19,286,758.669621-second residual, allow one second per
reply and the earlier addressing and transfer charges.
The .500000023620 modeled floor still requires every remaining
operation, including building these masks and acquiring the
coefficients, to fit 5.320855180 seconds per requested slot.
There is no measured end-to-end saving.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_cantor.py
~~~

The [replay](prime_norm_window_wheel_cantor.py) checked 349
matrices, including all 16 masks on four positions, 257
prefix lengths and 76 shuffled lists with dummies. Direct
positive counts on \(17+72(v+iw)\) with \(v=0,144\),
\(w=1,3\), \(0\le i<16\) agreed with the independently
expanded small cube. The unweighted trace changed 342 masks,
the transposed lift changed 296, and dropping the reversal
or the gaps each changed 32 answers. Three local M4 runs
used .66 CPU and .74 wall seconds in total, peak RSS
23,019,520 bytes. No search samples, fitting, GPU, cloud
or physical theta expansion.
