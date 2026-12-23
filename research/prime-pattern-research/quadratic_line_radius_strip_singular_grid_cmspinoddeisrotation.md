# Full projected rank at the doubled gap by averaging real rotations

## Statement and scope · 2026-12-19

Use the [column equations](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
and notation of the [finite coefficient count](quadratic_line_radius_strip_singular_grid_cmspinoddeisbarrier.md).
At the doubled gap take
\[
 K=166490646,\quad c=5638000,\quad l=49858882,\quad
 m=2^l,\quad P=8457500,\quad L=2^P .
\]
Consider the ten scalar columns with **zero slot difference**,
four linear coordinates weighted by \(L\) and six products
weighted by one. Outside the exclusions below, homogeneous
rows of length below \(L^2/3\) span the whole rank-eight
zero-slot kernel over the rationals. In particular their
linear projections have rank four. This forces rank four
also for the simultaneous slot test through the last
orthogonal spacing at most \(2\sqrt8 L^2\).

The exclusions consist of three events depending only on
\(r\bmod m\), of total complete fraction below \(2^{-382}\),
and an additional fraction below \(2^{-1000000}\) of
uniform feasible pairs \((r,y\bmod m^2)\). The latter
count uses the coupled absolute norm law. A transfer to actual
tuples uses the separate completion estimate at the end.

This is a paper obstruction for the **fixed** weights and
cutoff. The target-dependent residual can leave a smaller
radius. The proof counts homogeneous directions, including
ones violating the exact product identities. It gives no
lower bound on the number of genuine points after those
identities, or on the cost of evaluating the coefficient
by another method.

## Setup and excluded directions

Write \(R=\mathbb Z[\pi]\), \(\pi=\sqrt2,\ \epsilon=1+\pi\),
\(F=\mathbb Q(\pi)\), \(\delta=1+2\omega=\sqrt{-3}\).
Use \(Q(a)=a\bar a,\ B(a,b)=a\bar b+\bar a b\),
\([a,b]=(a\bar b-\bar a b)/\delta\), with bar fixing \(F\).
Let \(N\) be the real quadratic norm, and \(\nu=v_\pi/2\)
the valuation with \(\nu(2)=1\), also on the extension
by \(\omega\), which is unramified at \(\pi\).
Use the coefficient sup norms of the column proof, with
real basis \(1,\epsilon\). A real coefficient sup norm
is at most twice the maximum absolute embedding, and each
absolute embedding is at most four times the sup norm.

Take the tangent module \(\Lambda=\{\eta:B(r,\eta)=0\bmod m\}\).
Use \(u,v\in\Lambda,\ b=[u,v]/m\ne0\) and the reduced affine
origin \(w\), with
\[
 \|u\|,\|v\|\le2^{307}\sqrt m,\quad \|w\|\le2^{307}m^{3/2},
 \quad\|b\|\le2^{617}.
\]
Put \(A=Q(u), B_0=B(u,v), C=Q(v), S=(A,B_0,C)\).
The real column vector is
\[
       G=(D,E,A,B_0,C),\quad
       (D,E)=b(B(w,u),B(w,v))/m .
\]
Recall \(4AC-B_0^2=3m^2 b^2,\ b^2\in(A,B_0,C)\),
and \(b\Lambda\subset uR+vR\). In either embedding
\(|\sigma A|\ge2^{-1865}m\) by the discriminant identity,
\(|\sigma b|\ge 2^{-619}\) and \(|\sigma C|\le2^{621}m\).
Order the pair so that \(s=\nu(u)\le\nu(v)\). Since
\(b\delta r\in uR+vR\), \(s\le\nu(b)\le618\).

Remove the following events.

* A nonzero tangent has sup norm at most \(2^{-100}\sqrt m\).
  The complete fraction is at most \(2^{-383}\) by the
  [column estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md).
  Off this event the required reduced size bounds hold.
* There is a nonzero integral product relation \(S\cdot k=0\)
  of sup norm below \(H_0=2^{16617627}\) for some allowed
  pair. The [ideal-divisor count](quadratic_line_radius_strip_singular_grid_cmspinoddeisbarrier.md)
  gives fraction below \(2^{-3498}\).
* For some integer \(0\le i\le P+8\), a nonzero tangent
  of sup norm at most \(2^{i+320}\sqrt m\) is divisible
  by \(2^{2i+1800}\) in every coordinate. Equation (2)
  of the column estimate bounds each fraction by
  \(2^{17+4(i+320)-2(2i+1800)}=2^{-2303}\).
  The union costs less than \(2^{-2278}\).

## A necessary near-integral multiple of the columns

Here is the fixed-dimensional volume implication used to
detect a missing direction. Let \(\mathcal K\) be the
weighted rank-eight homogeneous kernel. If its eighth
Euclidean successive minimum is at least \(L^2/3\),
its dual in its span contains a nonzero vector of length
at most \(3\cdot 8!/L^2\). Indeed the alternating product
of seven independent vectors at the first seven minima,
divided by the covolume and identified with a normal in
the span, is in the dual by the integral determinant.
Minkowski's second theorem bounds the product of all
eight minima by \(2^8/\operatorname{vol}(B_8)\) times
the covolume, with \(B_8\) the Euclidean unit ball.

The integer kernel is primitive, so each integral functional
on it extends to the ambient free group by completing a
basis. In the weighted metric this says that the dual
vector is the orthogonal projection of an ambient dual
vector. Identifying a real covector with an element of
\(F\otimes\mathbb R\) uses the constant coefficient
\([1](xy)\) in \(1,\epsilon\), exactly the scalar dot
product since \(\epsilon^2=1+2\epsilon\).
Consequently there are \(\lambda\in F\otimes\mathbb R\)
and \(h\in R^5\) **outside** the real equation plane, with
\[
 \|h_{\rm lin}-\lambda(D,E)\|\le2^{18}/L,\qquad
 \|h_{\rm prod}-\lambda S\|\le2^{18}/L^2.                    \tag{1}
\]
The two real embeddings of \(\lambda\) are free. In
particular the argument does not require them to agree.

Write \(h_{\rm prod}=(h_A,h_B,h_C)\),
\[
 k=S\times h_{\rm prod},\quad
 \rho=l-2P+1400=32945282,\quad R_1=2^\rho.
\]
Then \(S\cdot k=0,\ \|k\|\le R_1\). If \(k=0\), write
\(h_{\rm prod}=\lambda_0 S\), where \(b^2\lambda_0\in R\).
The lower bound on \(|\sigma A|\) in (1) gives
\(|\sigma(\lambda-\lambda_0)|\le2^{1886}/(mL^2)\).
Thus \(b^2(h_{\rm lin}-\lambda_0(D,E))\) is integral
and both embeddings have magnitude below one by the
column bounds. It vanishes, contradicting the choice of
\(h\). Hence \(k\ne0\). Each \(k\) allows at most
\(|Nb|^2\le2^{2472}\) choices for \(h_{\rm prod}\)
modulo adding \(R S\). Such additions change the
linear expressions below by integral entries.

To count \(k\), take a shortest nonzero integral product
relation \(k_*\) of sup norm \(H_1\). We may assume
\(H_0\le H_1\le R_1\). We have \(k_*\times k=\mu S\),
with \(b^2\mu\in R\) and
\(\max_\sigma |\sigma(b^2\mu)|\le2^{3110}H_1 R_1/m\)
by the bound on \(A\). For each \(\mu\) the choices lie
in a rational plane with spacing at least \(H_1\).
Counting the two scalar coordinates of \(b^2\mu\)
and packing disks in this plane gives at most
\[
 2^{6400}\big((R_1/H_0)^2+R_1^4/m^2\big)                    \tag{2}
\]
choices. The exponents in parentheses are 32,655,310
and 32,063,364.

## Parameterizing all compatible origins

Define
\[
 M_h=\begin{pmatrix}2h_A&h_B\\h_B&2h_C\end{pmatrix},\qquad
 \Theta(w)=\frac1{m^2}M_h\binom{[w,v]}{[u,w]} .
\]
Replacing \(h_{\rm prod}\) by \(S\) gives exactly \((D,E)\)
by Cramer's rule. Since the two determinants have sup
norm at most \(2^{617}m^2\), (1) requires all four scalar
coordinates of \(\Theta(w)\) within \(2^{700}/L\)
of integers. Modulo \(R^2\) this function is unchanged
by \(w\mapsto w+m\eta\), \(\eta\in\Lambda\), since
\([\Lambda,\Lambda]\subset mR\).

For a fixed \(u,v\) there are at most \(2^{2472}\)
possible tangent modules. Indeed divide \(u\) by its
full power of \(\pi\) to obtain \(u'\). The trace kernel
gives \(r=\delta u' z\bmod2^{l-618}\) for a real unit
\(z\). Multiplying \(r\) by a real unit preserves its
tangent module, leaving at most \(2^{4\cdot618}\)
unrestricted lift choices.

Within one module any two origins have real unit ratio
modulo \(m\), since \(\Lambda/m\mathbb Z^4=r\delta R\bmod m\).
Relative to one origin their unit ratios modulo \(m^2\)
can be written \(a(1+m\omega t)\) with \(a\) real
and \(t\in R/mR\). Partition by \(t\bmod2\), taking
one base \(w_*\) per nonempty class. The new ratios
are \(a'(1+2m\omega t')\), so \(2\omega=\delta-1\)
gives
\[
                  w=w_* Z\bmod m\Lambda,\qquad
                  N(Z)^2=1\bmod m^2 .                       \tag{3}
\]
Indeed \(w_*\delta\in\Lambda\), and the absolute norms of
both origins equal \(-1\bmod m^2\). Each \(Z\bmod m^2\)
determines at most one pair \((r,y\bmod m^2)\), since the
class of \(w\bmod m\Lambda\) determines those two values.
We may count all \(Z\) in (3), at most \(16m^2\) by first
fixing \(N(Z)\) and the coefficient of \(\pi\).

There are fewer than \(2^{6500}m^2\) possible ordered
pairs \(u,v\) under the size checks. The first vector
admits at most \(2^{1236}m^2\) choices and \(b\) at most
\(2^{1238}\). At fixed \(u,b\) any two second vectors
differ by \(\alpha u\), \(\alpha\in F\). The content
ideal of \(u\) in the two \(R\)-coordinates divides
\(mb\), and at \(\pi\) it divides \(b\) since \(s\le\nu(b)\).
Thus \(b\alpha\in R\). In either embedding \(|\sigma u|\)
is at least \(2^{-940}\sqrt m\), by
\(|\sigma[u,v]|=m|\sigma b|\) and the upper on \(v\).
Hence \(|\sigma(b\alpha)|\le2^{1880}\), giving fewer
than \(2^{3770}\) second vectors.

## The rotation average

Use uniform \(Z\) in (3). For \(J\in R\) put
\(j=\min(2l,\lfloor\nu(J)\rfloor)\), taking \(j=2l\)
at zero. We claim
\[
 \left|\mathbb E\exp(2\pi i\, [1](JZ)/m^2)\right|
                       \le 2^{10}2^{j/2}/m.                  \tag{4}
\]
Here \(2\pi i\) in the exponential has its usual analytic
meaning. Set \(t=2l-j,\ n=\lfloor t/2\rfloor\).
Small \(t\le2\) is immediate. Write \(J/2^j=a+b'\pi\),
with at least one odd coordinate. For an ordinary
integer \(z\), multiplication by
\[
 \frac{1+2^{t-n-1}\pi z}{1-2^{t-n-1}\pi z}
             =1+2^{t-n}\pi z\bmod2^t
\]
permutes (3) by its norm one. Average over \(z\bmod2^n\).
Only \(Z=u_0+v_0\pi\) with
\[
 (2b'-a)u_0+2(a-b')v_0=0\bmod2^n
\]
remain. The coordinate \(u_0\) is odd. If \(a\) is odd
there are no survivors. Otherwise \(b'\) is odd, so
\(v_0\) is fixed as a multiple of \(u_0\bmod2^{n-1}\).
Each of the at most four norm values then gives an odd
square equation for \(u_0\bmod2^{n-1}\). There are at
most sixteen resulting pairs of residues. For each
allowed lift of \(v_0\), at most sixteen \(u_0\) work at
full precision. There are at least \(m^2\) solutions in
(3) since each even \(v_0\) gives four roots of
\(u_0^2=1+2v_0^2\bmod m^2\). These counts give (4).

Majorize the four near-integer tests by a product of four
Fejér kernels of length \(L/2^{800}\), each divided by
one quarter of that length. On the required interval
this majorizes one by the geometric sum formula. The
Fourier coefficients of the undivided kernels have
magnitude at most one. Thus the probability of passing
is at most \(2^{3208}L^{-4}\) times the sum of absolute
averages (4) for \(\|a\|,\|d\|\le L\) in \(R\), where
\[
              J=(a,d)M_h\binom{[w_*,v]}{[u,w_*]} .
\]
We next bound how often such \(J\) can have high content.

## Controlling the multiplier content

Write \(w_*/u=\delta q_1+q_2\) over the local real field.
Then \(\nu(q_2)\ge l-2s-1\) by tangency and
\(\nu(q_1)=-s\) since \(w_*\) is a unit.
The column of determinants for \(\delta u\) is
\((B_0,-2A)\), and that for \(u\) is \((mb,0)\).
Substituting and using the cross product \(k\) gives
\[
 AJ=q_1\big(\mathcal D-3m^2 b^2h_A d\big)
             +q_2 A mb(2h_Aa+h_Bd),\qquad
 \mathcal D=-2Ak_3a+(B_0k_3+4Ak_2)d .
\]
In particular \(j\ge j'\) implies
\(\nu(\mathcal D)\ge j'\) for every
\(j'\le j_*=l+P+20000=58336382\).

Put \(\kappa=\lfloor\min_i\nu(k_i)\rfloor\) and
\(k'=k/2^\kappa\). Then \(0\le\kappa\le\rho-16617627\)
by the small-relation exclusion. At least one of the
coefficients of \(a,d\) in \(\mathcal D\) has valuation
at most \(\kappa+6000\). In fact if
\(\nu(k'_3)>3700\), the relation and
\(\nu(A)=2s\le1236\) force \(\nu(k'_2)\le1237\),
so the second coefficient works. Otherwise the first
works. Fixing one multiplier and counting the other
in a real quadratic residue class gives at most
\[
  2^{10} L^2\big(1+L^2 2^{-2\max(0,j'-\kappa-6001)}\big)
\]
pairs with \(j\ge j'\) for \(0\le j'\le j_*\).
By (4), the part of the sum with \(j\le j_*\), divided
by \(L^4\), is bounded by
\[
 \frac{2^{50}}m
       \left(2^{(\kappa+6001)/2}+2^{j_*/2}/L^2\right)
                    <2^{-37605000}.                          \tag{5}
\]
Here summing even the largest bound in each range
\(j\le\kappa+6001\) and \(j>\kappa+6001\) over all
\(j_*+1<2^{26}\) levels suffices.

### High content forces a split relation

First \(k_3\ne0\). Otherwise \(A k_1=-B_0 k_2\)
with \(k_2\ne0\). The common ideal divisor of \(A,B_0\)
divides \(3m^2 b^2\) by the discriminant and its
\(\pi\)-exponent is at most 2472. Its norm is below
\(2^{4949}\), so \(|Nk_2|\ge|NA|/2^{4949}\), impossible
by the embedding lower bound on \(A\) and \(\|k\|\le R_1\).
For \(j>j_*\) and a nonzero multiplier, \(d\ne0\), since
otherwise \(\nu(2Ak_3a)\le1237+\rho+P+2<j_*\).
Moreover \(\nu(k'_3)\le P+3700\). If larger, then
\(\nu(k'_2)\le1237\), and the term \(4Ak'_2d\) in
\(\mathcal D/2^\kappa\) has valuation at most \(P+2476\)
and cannot cancel the other terms.

Set \(T'=2Ak'_2+B_0k'_3\).
The relation gives
\[
 {T'}^2=4A^2({k'_2}^2-k'_1k'_3)-3m^2 b^2{k'_3}^2 .
\]
Since \(\mathcal D/2^\kappa=T'd+2A(k'_2d-k'_3a)\),
multiplication by the opposite sign shows
\[
 \nu(k'_3a^2-2k'_2ad+k'_1d^2)
              \ge j_*-\kappa-2-2472-P-3700 .
\]
The sup norm of the element on the left is below
\(2^{\rho-\kappa+2P+8}\), which is smaller than the
forced ordinary power of two. Therefore
\[
                       k_3a^2-2k_2ad+k_1d^2=0 .              \tag{6}
\]

### Both possible directions must have large primitive height

Write \((a,d)=g(a_0,d_0)\) with a primitive pair over
the norm-Euclidean ring \(R\). Balance its two embedding
maxima by powers of \(\epsilon\), so each lies between
\(2^{x-3}\) and \(2^x\), the larger equal to \(2^x\).
Then \(0\le x\le P+6\), by \(|Ng|\ge1\).
By (6) and primitive polynomial division,
\[
 k_1 X^2+2k_2 XY+k_3 Y^2=(a_0 X+d_0 Y)(c_0 X+e_0 Y)
                \quad\text{in }R[X,Y].
\]
In each embedding the second pair has maximum at most
\(2^{\rho-x+8}\), by solving with the larger coefficient
of the first pair. Put \(U=ua_0+vd_0,\ V=uc_0+ve_0\).
Both are nonzero tangents and \(B(U,V)=2S\cdot k=0\),
so \(V=\delta U\xi\) for some \(\xi\in F\).
The determinants against \(u,v\) bound each \(|\sigma U|\)
below by \(2^{x-950}\sqrt m\). The upper on \(V\)
is \(2^{\rho-x+330}\sqrt m\). Consequently
\[
                 |\sigma\xi|\le2^{\rho-2x+1300}.
\]
Since \(\|U\|\le2^{x+315}\sqrt m\), the last excluded
event with \(i=\lceil x\rceil\) gives \(\nu(U)<2x+1802\).
Interpreting both tangents as \(\delta r\) times real
scalars modulo \(m\), their vanishing pairing implies
\(\nu(U)+\nu(V)\ge l-1\), since the pairing reduces to
six times the product of those scalars times \(Q(r)\).
Thus \(\nu(\xi)\ge l-4x-3605>0\).
Primitivity and the determinants of \(U\) against \(u,v\)
show that the content of \(U\) divides \(mb\).
As \(\delta V=-3U\xi\), it follows that \(3mb\xi\in R\),
and positivity of the valuation removes the \(m\)
from this requirement. Hence
\[
 l-4x-3605\le\nu(\xi)\le\log_2\max_\sigma|\sigma(3b\xi)|
                              \le\rho-2x+2000 .
\]
This forces \(x\ge P-3503\). For each of the at most
two projective roots of (6), the allowable \(g\) have
both absolute embeddings at most \(2^{3510}\).
Including the zero multiplier, fewer than \(2^{7200}\)
pairs can have \(j>j_*\). Their contribution divided
by \(L^4\) is at most \(2^{-33822800}\), even using
the trivial character bound one.

## Completing the count

Combining this last bound with (5) and the Fejér
majorant gives probability below \(2^{-33810000}\)
per \(k,h_{\rm prod}\) and base in (3). Multiply by
(2), \(2^{2472}\) choices of the product row per \(k\),
at most \(2^{6500}m^2\) ordered tangent pairs,
\(2^{2472}\) tangent modules per pair, four bases per
module and \(16m^2\) real residues per base. Divide by
the \(3m^4/4\) equiprobable feasible pairs in the
[column law](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md).
The remaining fraction is less than \(2^{-1000000}\).
In this argument the high right side is arbitrary once
the low pair fixes the homogeneous equations.

For true tuple mass the three \(r\)-only events transfer
by the [uniform low-residue estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
and fewer than \(17q\) expected orientations per draw.
For the additional pair event use equation (2) of the
[absolute-norm completion bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiscompletion.md)
with one height. Its occupied cubes contain at most
\(2^{4(P-497)+1}/M\) actual tuples per good pair, with
\(M=2^{d-2l}\), \(d=111490646\). At \(q\le2^{24}\)
the loss over 4,096 draws has exponent
\[
  4(P-497)-(d-2l)+1+4l-(2K-d-26)+12=51 .
\]
With that lemma the probability that any true tuple in
the plan escapes this rank obstruction is below
\(2^{-340}\). Only this transfer uses the separate
completion bound. No fitted ranking, production powers,
timed experiments or GPU work were used here.
An independent paper audit checked the doubled-gap
rotation argument.

## Appendix · Mean dual count on the smaller-gap side

For this calculation reset \(m=2^l,\ P'=P+\Delta,\ L'=2^{P'}\)
at either of the following gaps.

| \(c\) | \(l\) | \(P\) | \(\Delta\) | \(P'\) |
|---:|---:|---:|---:|---:|
| 5,530,000 | 49,966,882 | 8,295,500 | 30,000 | 8,325,500 |
| 5,400,000 | 50,096,882 | 8,100,500 | 200,000 | 8,300,500 |

Use the same ten scalar columns with zero slot difference.
Scale the four linear coordinates of the integral kernel
by \(1/L'\) and the six product coordinates by \(1/{L'}^2\).
Denote the resulting rank-eight lattice by \(\mathcal J\)
and its Euclidean dual inside its span by \(\mathcal J^*\).
The count includes zero. On **uniform feasible low pairs**
conditioned on the three regularity requirements below,
\[
        \mathbb E\#\{v\in\mathcal J^*:\|v\|_2\le1\}
            \le 2^{50000}\frac{m^2}{{L'}^{12}} .             \tag{7}
\]
It also holds with the count set to zero on removed
pairs and the expectation taken over the full law.
The argument allows any single choice of the column
data per pair satisfying the stated size bounds. It
does not assume a uniform distribution of actual hits.

Keep the first short-tangent removal. In the second
use \(H_0=2^{\lfloor l/3\rfloor-2000}\) with exponent
16,653,627 and 16,696,960 respectively,
and in the third take the union through \(P'+8\).
The fractions remain at most \(2^{-383},2^{-3498}\)
and \(2^{-2278}\) respectively. In particular these
requirements concern only \(r\). The module and origin
arguments still apply since \(2l<111490646\) and
\(l/2+P'+328<l-3\).

### Counting vectors rather than detecting one

By the primitive-kernel projection identity above,
each point of the normalized dual ball is the projection
of a weighted integral row with
\[
 \|h_{\rm lin}-\lambda(D,E)\|\le1/L',\qquad
 \|h_{\rm prod}-\lambda S\|\le1/{L'}^2
\]
for some \(\lambda\in F\otimes\mathbb R\). No minima
inequality is needed for this direction. These tests
are tighter than (1) with \(L'\) substituted for \(L\).
The projected vector is independent of the extension of
the functional. To bound the number of **distinct**
projections by the multiplier count, check the following.

* If \(k=0\), the denominator argument following (1)
  gives \(h=\lambda_0 G\) exactly, with
  \(b^2\lambda_0\in R\). All these rows project to the
  single zero vector.
* At fixed \(h_{\rm prod}\), any two eligible multipliers
  differ by at most \(2^{1887}/(m{L'}^2)\) at either
  embedding, using the lower on \(A\). Since
  \(\|D\|,\|E\|<2^{1238}m\), the two possible linear
  rows would differ in each embedding by at most
  \(8/L'+2^{3127}/{L'}^2<1\). Their integral difference
  is zero.
* Adding \(g S\), \(g\in R\), to this product row merely
  adds \(g(D,E)\) to the unique linear row when it
  exists. This adds an exact plane vector and preserves
  the projection. Consequently each nonzero \(k\) gives
  at most \(2^{2472}\) different projected points.
  For each coset of \(h_{\rm prod}\bmod R S\), use one
  representative in the test of \(\Theta(w)\). All
  additions by \(g S\) are integral there.

### Updated frequency estimates

Use \(P'\) everywhere in the multiplier boxes and
frequency estimates above. Put \(\rho=l-2P'+1400\),
\(j_*=l+P'+20000\). The last two columns give the
two exponents inside (2).

| \(c\) | \(\rho\) | \(j_*\) | \(\kappa\) upper | \(2\rho-2\log_2 H_0\) | \(4\rho-2l\) |
|---:|---:|---:|---:|---:|---:|
| 5,530,000 | 33,317,282 | 58,312,382 | 16,663,655 | 33,327,310 | 33,335,364 |
| 5,400,000 | 33,497,282 | 58,417,382 | 16,800,322 | 33,600,644 | 33,795,364 |

The second term dominates because \(4P'<2\log_2 H_0\).
Hence the number of \(k\)'s is bounded by
\[
         2^{6401}R_1^4/m^2
                  =2^{6401+5600}m^2/{L'}^8 .
\]
Since
\(j_*<2l-2000\), the calculation of \(\mathcal D\)
and its content bound are unchanged. The two exponents
inside (5), including \(1/m\) and before \(2^{50}\),
are at most \(-41632054\) and \(-37461691\) across both
rows, using their respective \(\kappa\) bounds.
For the high-content terms the comparison forcing (6)
uses
\[
 j_*-2-2472-P'-3700>\rho+2P'+8 .
\]
The primitive-height step is valid since
\(l-4(P'+6)-3605>0\), and still forces
\(x\ge P'-3503\). Thus the normalized high contribution
is at most \(2^{7200-4P'}\), with exponents
\(-33294800\) and \(-33194800\), respectively.
After the Fejér majorant the probability per base and
product representative is at most \(2^{10410}/{L'}^4\).

Finally, multiply the bounds for the ordered tangent
pairs, tangent modules, choices of base, real residues,
product relations, possible product representatives and
the last probability. Divide by \(3m^4/4\) feasible
pairs. Before adding zero the mean on the full law
with removed pairs suppressed is at most
\[
 2^{6500+2472+2+4+1+6401+5600+2472+10410}
       \frac{m^2}{{L'}^{12}}
       =2^{33862}\frac{m^2}{{L'}^{12}} .
\]
Here \(2l-12P'\) equals 27,764 and 587,764, respectively.
Including one zero and dividing
by the regular fraction, greater than one half, still
leaves the exponent overhead below 35,000, proving (7).
A separate paper audit checked both rows, including
the maximal content, the two frequency regimes,
the count of distinct projections and the overhead
33,862 before conditioning and adding zero.
