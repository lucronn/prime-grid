# How much of the simultaneous lift can be grouped?

## Protocol · 2026-12-19

The [three-dimensional scan](prime_norm_half_batch.md)
can verify an arbitrarily long line with one quadratic.
The [uniform count](prime_norm_half_uniform.md) gives
the size of the linear test on each slot. Determine
whether most of this population can lie on a few
lines, or whether it already occupies almost as many
distinct low keys as there are triples. Distinguish
raw congruence solutions from verified integer points
and charge empty projections separately.

* Use the original TF25 draw with three independent
  starts and one slope. Fix the norm precision
  \(q=4\cdot2^{2p},\ p=110730954\), then group
  positions on the first signed parameter modulo
  \(B=2^b\). Vary \(b\) on either side of \(p\).
  For two positions within one slot compare the
  displacement formula and the area estimate with
  actual ordered pairs. For distinct slots test
  pairwise balance conditional on the requested
  class, including even differences of the indices.
  Pay for repeated labels. Aim for relative error
  below \(2^{-430}\) in the factorial moment for
  \(2p-k+512\le b\le d-4\).
* Calculate the expected saving available from
  combining **every** triple of a row at one key
  into one call, and from combining all rows too.
  Locate a range of depths on which nearly every
  low key is occupied and one on which nearly
  every triple is alone. Use actual draw probabilities
  and moment inequalities. Do not assume independent
  points, Poisson errors, or independent prime flags.
* Exhaust complete small anchor periods on signed
  boxes, with \(p=3,\ldots,6\) and both \(D\le M\)
  and \(D>M\) in the displacement congruence.
  Compare the full pair histogram against a
  separate reconstruction from differences and
  overlap lengths, test the weighted main term,
  and check all slope differences in rows of width
  four. Include a fixed-slope alias and shortened
  input intervals. Compare the two savings bounds
  with a miniature three-row draw by explicit
  enumeration. Reject any failed identity or physical
  margin. These are arithmetic checks, with no
  regression on prime labels.

## A limit on the benefit of combining a whole line

Use the [current signed rectangle](prime_norm_half_batch.md).
The \(2^{23}\) tagged positions give a mean of
\(R=2^{110730948}\) triples on the preliminary congruence.
A line in the joint scan belongs to just one row and
one low key modulo \(T=2^{110730954}\). Even merging
**all** nonempty lines of each such row and key into
one operation would save **less than .293%** of \(R\)
in expectation. Merging all three rows at the same
key saves less than .782%. This is a comparison with
verifying each affine triple once, before the cost of
finding those triples. The [full scan](prime_norm_half_batch.md)
already pays \(T\) shared setups, including empty
classes. The estimate concerns work in this family
of scans. There is no assumption of prime statistics.

### Parameters and statement

Write \(k=166096420,\ p=110730954,\ T=2^p,\ q=4T^2\).
For \(G(r)=2r^2+r,\ H(s)=24s^2+9s\), take intervals of
consecutive signed coordinates of lengths
\(L=2^{k-2}\) and \(J=2^{k-3}\). Let
\(M=2^{d-4}\). By the [TF25 draw](prime_norm_prefix.md)
a slot target has the form
\[
           A_i=A_*+MW(a+i\Delta)\pmod q ,
\]
where \(W\) is odd, the three row words \(a\) are
independent and the slope word \(\Delta\) is shared.
All four are uniform modulo \(q/M\), since the shorter
word has \(k+368\) bits and \(d-4\ge117521795\).
We use the fixed unguarded draw, with repetitions.
Even the product of the odd primes through 100 has
more than 64 bits. Therefore
\(d\le k-65-457\), giving \(M/J<2^{-510}\).
There is also ample room for \(M2^{21}\mid J\).

For any
\[
        B=2^b,\qquad 55366000=2p-k+512\le b\le d-4
\]
and \(0\le x<B\), let \(Z_x\) count all triples
\((r,s,\text{position})\) such that
\[
            r=x\bmod B,\qquad G(r)+H(s)=A_i\bmod q .
\]
Keep the slot tag even for equal targets. For a group
of \(S\) positions write \(R_S=SLJ/q\). We will use
one row or the entire schedule. Then
\[
 \begin{aligned}
 \mathbb E Z_x &= R_S/B,\\
 \mathbb E\sum_{x=0}^{B-1} Z_x(Z_x-1)
     &=\frac{R_S^2}{B}(1+\theta_S),\qquad
                    |\theta_S|< 2^{-507}/S .               \tag{1}
 \end{aligned}
\]
This is an average on the original input words.
The [uniform discrepancy estimate](prime_norm_half_uniform.md)
also gives \(|\sum Z_x/R_S-1|<2^{-864955}\) on
**every** draw. The total does not depend on \(b\).

## Different positions

For a single slot and key, exactly \(LJ/(BM)\)
points match the base residue. There are \(L/B\)
choices of \(r\), and the permutation \(H\) fixes
\(s\bmod M\). Each point then matches the entire
target with probability \(M/q\). This proves the
first mean and holds even with slope fixed.
Different rows have independent anchors conditional
on the slope, giving the exact product of the two
means at a key.

Within a row fix \(i<j\) and condition on the
complete first target modulo \(q\). The slope is
still uniform modulo \(q/M\) since the first
anchor is uniform. With \(g=2^{v_2(j-i)}\), the
second target is uniform on the class of the first
modulo \(gM\). As \(g\le2^{21}\), the second mean
is again \(LJ/(Bq)\) by using \(gM\mid J\).
Thus the cross product contributes
\((LJ/q)^2/B\) per ordered pair after summing over
the keys. This handles all coincidences between
different positions. Fixing the slope within the
row could make their two preliminary tests identical.

## Two distinct points of the same slot

If two solutions agree at a key then their second
coordinates agree modulo \(B\) as well. Write their
displacement as \((Ba,Bc)\). The two difference
quotients are odd and \(q\) exceeds both lengths,
so \(a,c\) are nonzero with common valuation \(j\).
Write \(a=2^j a_0,\ c=2^j c_0\) with odd parts.
Subtract the two norm congruences and divide by
\(B2^j\). This gives
\[
 4a_0r+48c_0s+a_0+9c_0+
       B2^j(2a_0^2+24c_0^2)=0\bmod q/(B2^j).
\]
Thus \(a_0+c_0=0\bmod4\). When this holds divide
by \(4a_0\) after taking the constant term to
the other side. The conditions before drawing the
remaining high target bits are
\[
 \begin{aligned}
  r+12(c_0/a_0)s &= C \bmod D,\quad D=2^{2p-b-j},\\
        G(r)+H(s)&=A_*\bmod M .
 \end{aligned}                                               \tag{2}
\]
All unit divisions are dyadic. For any solution
of (2) the conditional chance of hitting the slot
is \(M/q\).

Let \(L'=L-B|a|,\ J'=J-B|c|\) be the two overlap
lengths. Use only positive lengths. When \(D\le M\),
solve the second equation for \(s\) on the low graph
modulo \(M\). Its restriction modulo \(D\) preserves
the valuation of differences. Substituting in the
first equation gives a permutation in \(r\bmod D\)
since the other term has a factor four. Thus \(r\)
lies in one class modulo \(D\), and each such \(r\)
fixes \(s\bmod M\). When \(D>M\), solve first for
\(r\) as a function of \(s\). Its differences are
multiples of four times the argument difference,
so \(G(r)+H(s)\) is a permutation in \(s\bmod M\).
In this order \(s\) is fixed modulo \(M\) and then
\(r\) modulo \(D\). In either case the count differs
from \(L'J'/(DM)\) by at most
\[
                          L'/D+J'/M+1 .                     \tag{3}
\]
No common-period assumption on the overlap is needed.

### Sum over displacements

Let \(U=L/B,\ V=J/B\). For \(0\le j<\log_2 V\)
the signed \(a\)'s of valuation \(j\) with
\(|a|<U\) number \(U/2^j\), with mean overlap
\(L/2\). The analogous \(c\)'s number \(V/2^j\),
with mean overlap \(J/2\). Exactly two out of four
sign choices for each pair of magnitudes satisfy
\(a_0+c_0=0\bmod4\). Thus the mean overlap product
is \(LJ/4\) even on the retained pairs.
Multiplying by \(M/q\), the main contribution at
this valuation is
\[
     \frac{UV}{2^{2j+1}}\,\frac{LJ}{4Dq}
                 =\frac{(LJ/q)^2}{B\,2^{j+1}} .
\]
Summing the geometric series gives the factor
\(1-B/J\). The relative error from (3) at every
valuation is bounded by
\[
             2D/L+2M/J+4DM/(LJ)
\]
using the same overlap means. Since \(D\le2^{k-512}\)
and \(B\le M\), the combined relative error including
the missing \(B/J\) is less than \(2^{-507}\).
There are \(S\) diagonal slot choices among \(S^2\)
ordered pairs, and all the others have exact product
means. This proves (1). An independent review checked
the two orders of solution and the normalization.

## How many prefixes are occupied?

Write \(N=\sum_x Z_x\) and \(O_b=\#\{x:Z_x>0\}\).
The deterministic inequality
\(N-O_b\le\frac12\sum_x Z_x(Z_x-1)\) counts the
greatest possible saving from one call per occupied
key. At \(B=T,\ S=2^{23},\ R=R_S=T/64\), this
saves at most \((1+2^{-507})R/128\) in expectation.
If the rows are handled separately, the sum of
their squared widths is \(3/8\) of the combined
square, giving the stronger upper
\[
           \mathbb E[N-\text{occupied row and key pairs}]
                    \le (1+2^{-507})\,3R/1024 .
\]
In particular the expected number of nonempty line
solves in the joint scan is between
\(.9970703R\) and \(R\). This comparison assumes
that every nonempty clipped line is inspected.

There is also a narrow transition in occupied
prefixes relative to the available bit length.
For the full schedule put \(r_*=\log_2 R=110730948\).

* At \(b=r_*-128\), the expected fraction of empty
  keys is at most \(B/R+2^{-507}\). Indeed each
  empty class contributes \((R/B)^2\) to the sum
  of squared deviations about \(R/B\), whose
  expectation is at most \(R+2^{-507}R^2/B\) by
  (1). Except on probability below \(2^{-64}\),
  fewer than a \(2^{-63}\) fraction are empty.
  This holds simultaneously at coarser depths
  because an empty class has only empty descendants.
* At \(b=r_*+128\) the expected number of triples
  sharing a key with another, divided by \(R\),
  is at most \((1+2^{-507})R/B\), by (1). Except
  on probability below \(2^{-64}\) their number
  is less than \(2^{-63}R\). The same bound holds
  at all finer depths since a unique key stays
  unique. Both probability bounds use Markov's
  inequality only at the respective endpoint.

Consequently traversing even just one node per
occupied key near \(b=p\) is prohibitively costly.
There are still very few actual integer hits. The
conclusions do not price a calculation that skips
whole groups of these preliminary solutions by
using the higher norm bits. The [conditional schedule](prime_norm_half_quotient.md)
has .5024741660 net success probability under
Dirichlet GRH and zero prior exclusions if acquisition
and all remaining work fit 16,196,707–17,719,841
seconds after setup, input, per-slot cost, reserve,
a T4 proof and independent signed replay. The
[direct reference](prime_near_precision.md) remains
139,017–159,354 years to 50% for one M4 thread
and one T4 under its modeled assumptions.

## Checks

The [replay](prime_norm_half_census.py) uses the
[single-thread settings](prime_norm_half_mix.md).
On 40 panels both orders of (2) reconstructed the
complete displacement histograms of 2,634 ordered
pairs. The two orders were needed 368 and 18,912
times respectively. The area main term needed
rounding on 19,208 displacements. The cross-position
identities passed at 2,112 key and gap choices
including 483,840 explicit slope products. A fixed
aliased slope failed the product-mean comparison
on every one of those choices. Shortening both
coordinate intervals spoiled the simple mean on
eight panels. At three depths 196,608 complete
miniature three-row draws reproduced both factorial
moments and both occupancy bounds. The replay used
.53 M4 CPU seconds, .58 wall seconds and 33,816,576
bytes peak RSS. No GPU or production search was used.
