# How many low bits distinguish the occupied patches?

## Protocol · 2026-12-19

Use the [three-row mixed answer](prime_norm_half_mix.md).
Count tagged positive representations, including composites and
every occurrence of a repeated label. Start with the exact late
[secant classes](prime_norm_half_jump.md) on the fixed wheel.
Recompute the wheel mean with directed rounding. On the
[long randomized translation](prime_norm_half_bases.md) try
replacing the entire secant index by 224, 256 or 320 low bits
of the signed first parameter. Test the stronger event that
every record across all three rows has a different key, even
when one slot has many representations.

* For different positions, extend the [two-shell estimate](prime_norm_budget.md)
  to this sampler. On a single label, parametrize pairs by
  their midpoint and difference. Keep both possible contents
  at three. Use second moments in the central size range and
  the [dyadic box estimate](prime_norm_joint_box.md) at either
  end. Aim for a total collision probability below \(2^{-60}\)
  at 320 bits. Give no speed credit without a way of finding
  the occupied keys.
* Compare signed coordinates, ordinary positive counts,
  full patch occupancy and every coarser partition on all
  labels \(31\bmod96\) through \(2^{19}\). Include both
  midpoint cases, same-slot collisions and dropped signs.
  Check repeated labels and within-row collisions on all
  \(4^3\) anchor triples, with steps \(480\Delta\) for
  \(\Delta=5,7,9,11\), origins \(127+480a\), and widths
  four, two, two. Test the bare first-two-key decision
  against actual singletons and a one-key control.
* Verify the residue-pair second moment comparison on
  complete boxes at small dyadic moduli, including the
  imprimitive coefficient and zero frequency. Check the
  directed physical bounds by exponent arithmetic only.
  Price both the whole stream with a tail allowance and
  a two-key cap per slot, charging the work on empty
  slots and the cost of the primary proof and replay.
  Keep the direct discovery calendar until the cost of
  identifying the keys is established.

## Result

The expected number of occupied full secant classes
over the 7,986,469 tagged slots is **7,986,407.61775138**
to the digits shown. With the common long translation,
using **320 low bits** for the entire first-coordinate
key gives probability below \(2^{-60}\) of even one
collision anywhere, including on the same label.
Neither assertion assumes a prime distribution.
The proof pays separately for collisions within
one label and across different positions.

### Exact full-size occupancy

Fix \(H=2k=332192840,\ X=2^H\). Every label satisfies
\(X/2^{27}<N<X,\ N=31\bmod96\). In the signed form
\[
 x=1+4r,\quad y=3+16s,\qquad
 4x^2+3y^2=N,\qquad 2r^2+r+24s^2+9s=(N-31)/32 ,
\]
there is one sign choice for each positive pair. The
rectangular envelope \(|x|<2^{k-1}, |y|<2^k\)
contains exactly \(2^{k-2}\) consecutive \(r\)'s and
\(2^{k-3}\) consecutive \(s\)'s. Fix a secant class
\(r\bmod 2^{k-3}\). The congruence at that precision
determines \(s\) in the envelope by its odd difference
quotient. Then \(2r^2+r\) fixes \(r\) uniquely over
the integers. Thus every occupied class contains
exactly one point, including on composite labels.
The [low-transcript proof](prime_norm_half_preselect.md)
also gives uniqueness across hidden completions.

On either sampler let \(K=2^{k+400}\), \(J=2^{k+368}\)
and \(m=2^{d+1}W\), with odd primorial \(W\) through
\(2^{25}\). Condition on the slope, any shared
translation and the slot index. Over the \(K\)
consecutive anchor values, the [signed divisor
estimate](prime_norm_budget.md) has no guard terms.
The rounding error is at most \(2^{-400}\). The
truncated character tail is at most
\(2^{\omega(m)+1}/\sqrt N<2^{-1000}\) since
\(\omega(m)<2^{22}\). The resulting mean, with
these errors included, lies in
\[
 \begin{aligned}
 \mu&=\frac{\pi}{2\sqrt3}
       \prod_{5\le p\le2^{25}}\left(1-\frac{\chi_{-3}(p)}p\right)
          \ \pm 2^{-399},\\
 .999992314219386399 &<\mu<.999992314219386400 .
 \end{aligned}
\]
The product runs over primes. The [directed product](prime_cache_edges.py)
allows a relative \(2^{-80}\) margin, more than
the required error. This gives the expected number
of tagged occupied classes above, between
7,986,407.61775138 and 7,986,407.61775139.
It counts all representations. A single slot
can contain many of them.

### Different slots

Let \(L=2^t\), \(t=224,256,320\), and use the key
\(r\bmod L\). As in the [two-shell count](prime_norm_budget.md),
the proportion of odd positive \(x\) belonging
to a specified signed key is \(1/L\). There are
two opposite classes modulo \(4L\), both contained
in the dyadic part of the step. The mean count
per specified key is at most \(2/L\) and without
a key constraint at most two, for either the anchor
interval or the enlarged intervals below. Indeed
the conic count has the same fraction on the two
classes. The tile side \(2^{k-200}\) exceeds either
step by \(2^{234}\) or more, and the least shell
area exceeds \(2^{2k-94}\). Counting full tiles,
including every boundary tile, gives the same
relative error below \(2^{-90}\) as in that proof.

Across rows, condition on slope and shared translation.
The two anchors are independent, giving at most
\(4/L\) expected colliding pairs per choice of slots.
Within one row at \(i<j\), write the multiplier
as \(\Delta_0+b\) and enlarge \(z=a+ib\) to
\(0\le z<K+nJ<2K\) with independent \(0\le b<J\).
Here \(n\le4194303\). The first slot varies with
step \(m\), the second at fixed \(z\) with
step \((j-i)m<2^{k-434}\). Both are units on
the same prime support, \(mJ>2^{2k-90}\) and
the enlargement stays below \(X\) by the original
upper margin. For each first point count second
points at its key and divide by the original \(KJ\).
This costs at most \(8/L\) per unordered pair.
Over all slots the probability is below \(2^{49-t}\).
This proof works for the fixed sampler as well.

## Two points of a single label

For this part use the long translation of the
[shifted law](prime_norm_half_bases.md). Put \(Q=2^d\).
For fixed slope and all three anchors, the independent
translation gives \(Z\varphi(W')\) equiprobable distinct
values of any one label, where \(W'=W/15,\ Z=\lfloor .97X/m\rfloor\).
Every value is \(-1\bmod Q\), and
\[
     QZ\varphi(W')=\rho mZ/8>X/256,\qquad
         \rho=\varphi(m)/m>.03240017066179 .
\]
We may count over the entire interval \(0<N<X\)
subject only to this dyadic condition, then divide
by the stated number of actual translations.

Two different points with the same key have
\(r'=r\bmod L,\ s'=s\bmod L\). Write
\[
   (x'-x,y'-y)=(4Lga,16Lgb),\qquad
          g>0,\quad \gcd(a,b)=1 .
\]
Both differences are nonzero by the sign restrictions.
The midpoint \((\bar x,\bar y)\) is integral, and
equal norms give \(a\bar x+3b\bar y=0\). Hence
\[
  c=\gcd(a,3b)\in\{1,3\},\qquad
  (\bar x,\bar y)=(3b,-a)h/c
\]
for a nonzero signed integer \(h\). Expanding the
norm gives \(N=AB\), with
\[
\begin{array}{c|cc}
c&A&B\\ \hline
1&a^2+12b^2&3h^2+16L^2g^2\\
3&3(a/3)^2+4b^2&h^2+48L^2g^2 .
\end{array}                                                    \tag{1}
\]
The signed parameters recover the original ordered
pair by adding and subtracting the half displacement.
For an upper bound drop the primitivity, sign-class
and exact label conditions, retaining \(g>0\),
nonzero variables, and \(AB=-1\bmod Q\).

### Central size ranges

Split \(P/2<A\le P\) at dyadic \(P\le X\), so
\(B\le R=2X/P\). For either row of (1), let \(f(n)\)
count all representations on the left through \(P\),
and \(g_*(n)\) those on the right through \(R\).
The key sparsity occurs in the second moment itself,
\[
           \sum f(n)^2\le2^{64}P,\qquad
           \sum g_*(n)^2\le2R/L .                          \tag{2}
\]
For a form \(\alpha u^2+\beta v^2\) compare two
representations. If \(v^2\ne v'^2\), factoring
\(u^2-u'^2\) into two signed integers gives at most
\(2\tau(\beta)\tau(|v-v'|)\tau(|v+v'|)\) choices
of \(u,u'\), including the case where division by
\(\alpha\) removes factors. Sum over the two nonzero
differences, using
\(\sum_{j\le T}\tau(j)\le T(1+\log T)\). Here
\(1+\log(2\sqrt X)<2^{28}\).
On the left \(|v|\le\sqrt P\), \(\tau(\beta)\le6\)
and the diagonal costs at most \(16P\). The result
is bounded by \((16+2\cdot6\cdot16\cdot2^{56})P\).
On the right \(1\le v=g\le\sqrt R/(4L)\) and
\(2\tau(\beta)<2^{12}\). Thus the off-diagonal
is at most \(2^{68}R/L^2\). On the diagonal \(g\)
agrees, leaving at most \(4\sqrt R\) choices of
the two nonzero signed \(h\)'s per \(g\), or
\(R/L\) in total. This proves (2).

For \(P,R\ge Q\), summing each count in residue
classes modulo \(Q\) increases the squared norms
by at most \(2P/Q,2R/Q\), respectively, by
Cauchy–Schwarz. On units \(A\mapsto-A^{-1}\)
is a permutation. A second Cauchy–Schwarz bounds
the number of pairs in this band and row by
\[
                2^{34}PR/(Q\sqrt L).                      \tag{3}
\]

### Unbalanced ranges

If one of \(P,R\) is below \(Q\), the other, \(Y\),
exceeds \(X/Q\). For either form on this large side
and any odd target modulo \(Q\), the count is at most
\[
          2^{11}Y/(QD_0),\qquad
                D_0=1\ \text{on the left},\quad
                D_0=L\ \text{on the right}.               \tag{4}
\]
Indeed \(|u|\le\sqrt Y,\ |v|\le\sqrt Y/D_0\).
For \(\sqrt Y>Q\) there are at most four roots
in \(u\) per period at each \(v\). It suffices
to consider \(\sqrt Y\le Q\).

Here are details of the incomplete box estimate.
The [two-adic Fourier proof](prime_norm_joint_box.md)
for odd \(\alpha\) and \(\nu=\nu_2(\beta)\) extends
to \(\nu\le644\) with complete sum bound
\[
      2^{18+2\nu}\sqrt{Q\gcd(j_1,j_2,Q)}
\]
at frequencies \(j_1,j_2\). At primitive conductor
exponent \(a<8\) or \(a\le2\nu+2\), the trivial
four-root bound suffices, including the lift factor.
Otherwise use the same retained extra bit in the
imprimitive case and put \(c_0=\lceil(a+1)/2\rceil\),
\(b_0=a-c_0>\nu\). Translation along the tangent
requires the primitive frequencies \(U,V\) to obey
\(U\beta v=V\alpha u\bmod2^{b_0}\). Thus \(U\) is
odd and \(v\) is determined as a multiple of \(u\)
modulo \(2^{b_0-\nu}\). The norm fixes a unit
square there, so at most
\(4\cdot2^{2(c_0-b_0+\nu)}\) base pairs remain.
Each gives at most \(2^{b_0+1}\) lifts at this
conductor, with at most twice the usual lift factor
back to \(Q\). This gives the stated constant.

The zero frequency contributes at most \(16Y/(QD_0)\)
using the nonzero signed ranges separately. At a
nonzero multiple of a divisor \(b\mid Q\), the
normalized geometric sums of an interval have total
absolute value at most \((1+\log Q)/b\) when summed
over such frequencies. Split signs into at most four
rectangles of side at most \(Q\). As in the cited
proof, \(\sum_{b\mid Q}b^{-1/2}<4\). The total
nonconstant error is below \(2^{1400}\sqrt Q\).
It is less than \(Y/(QD_0)\) since
\(d<k-48000000\) by the [wheel size](quadratic_line_radius_strip_grh.md)
and \(2k-2d-320>d/2+1400\). This proves (4).
On the smaller side use at most \(4P\) or
\(4R/L\) unrestricted choices. The product with
(4) fits (3) comfortably.

There are fewer than \(2^{29}\) bands and two
rows in (1). Use \(PR=2X\) and divide by at
least \(X/(256Q)\) translations. Summing over
fewer than \(2^{23}\) slots gives an upper bound
of \(2^{97-t/2}\) on the probability of any
same-label collision within a slot. A separate
prime-researcher checked the parametrization,
diagonal and off-diagonal constants, small conductors
and interval lengths. Combined with different slots
this gives the bound
\[
        \Pr(\text{any key collision})
          <2^{97-t/2}+2^{49-t} .                          \tag{5}
\]
This is below \(2^{-60}\) at \(t=320\). The use
of the long translation in (5) is essential to this
proof. A fixed residue and short origin have many
fewer possible labels in the averaging step.

## Output cost and limited stopping

Full occupancy by tagged keys can be streamed to
toggle a slot bitmap. With 320 key bits and 23 slot
bits, the expected payload is under 342,417,227 bytes
before framing. Capping **all** records at \(2^{32}\)
or \(2^{33}\), debit the expected record count divided
by the cap by Markov, plus (5) and the \(2^{-80}\)
sampling failure. The conditional net floors from
the [mixed answer](prime_norm_half_mix.md) are then
.5015021229 and .5024318631. At the larger cap the
packed payload can reach 368,293,445,632 bytes.

Alternatively ask only for the first two **distinct**
keys per slot, or exhaustion if fewer exist. Retain
exactly the slots with one key. Outside (5) these
are precisely the slots with one representation.
Every prime has one. Every composite retained this
way also incurs the previous ordinary odd-mark debit,
so the same proof of the mixed lower bound applies.
This uses the [two-record stop](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied.md)
on shortened keys. Including (5), the net lower
bounds are .5033310857, .5033616028 and .5033616033
at 224, 256 and 320 bits. With 320 bits there are
at most 15,972,938 outputs and 684,839,717 packed
bytes. A slot-by-slot reader can omit the slot tag
with ordered framing and stream directly into the
decoder.

These floors require Dirichlet GRH for the prime
law, zero prior exclusions, delivery of all answers
and the same execution allowance. There are over
\(2^{k+377}\) eligible prime anchors per slot per
slope under that law. After the [shared-shift
charges](prime_norm_half_bases.md), 75 reserve days,
one deterministic T4 proof and an independent signed
replay, 16,192,834–17,719,388 seconds remain for all
other work. Two calls per slot would allow an average
**1.014–1.109 seconds per call**, including the cost
of empty answers, setup, retries and decoding. At
the \(2^{33}\) full-stream cap the allowance is
1.885–2.063 ms per potential record. Even a bitmap
of all possible 224-bit keys alone would exceed
\(2^{157}\) years at 320 GB/s. The [range test](prime_norm_half_straddle.md)
does not supply a fast locator. These sizes and
allowances give no direct calendar saving.

## Verification

Use the [same low-priority runner](prime_norm_half_jump.md)
with [prime_norm_half_occupied.py](prime_norm_half_occupied.py).
The wheel contains 2,063,689 primes including two.
The reduced census checked 5,462 labels, 4,953
representations and 40,053 partitions. The two
content cases occurred 2,758 and 2,612 times in
the pair checks. Ignoring the content gave 2,612
failures and the wrong sign changed 11,244 partitions.
Across 1,536 overlapping panels there were 128
within-slot and 6,314 cross-slot excess records.
Two-key truncation gave 48 singleton errors at
these deliberately short keys, versus 2,304 when
stopping after one. All 240 modular second-moment
comparisons passed. The first replay used .72 M4
CPU seconds, .74 wall seconds and 56,901,632 bytes
peak RSS. No fit or physical prime tests were used.
