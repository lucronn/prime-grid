# A joint lattice enumeration for the affine coefficient

## Scope · 2026-12-19

For the [affine progression](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md)
test whether the actual signed low part of its stride allows
one search over the conic for **all** positions. The calculation
below gives a deterministic algorithm using fewer than
\(2^{110994501}\) terminal equation tests, with additional
polynomial work in the label bit length per chart and terminal
point. Even one operation per chart would be unaffordable. The
comparison is with literal enumeration in a theta series,
not with an ordinary primality test.

Use the parameters of the [gap argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md),
\[
\begin{gathered}
 X=2^{332981292},\quad D=2^{111490646},\quad
 Y=2^{221490346},\quad n=2^{27},\\
 A=5D-1\bmod6D,\quad q=p^2<2^{206},\quad p=5\bmod6,\quad
 qW=Yh+l,\quad 0<|l|<2^{475},\\
 N_i=A-6DW i,\qquad 0\le i<n .
\end{gathered}
\]
The row has \(X/2^{31}<N_i<X/4\), and \(N_n<0\).
All \(qN_i\) are seven modulo 24. By the
[ordinary parity identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
and the inert-square scaling, for any of the field weights
\(z\) the desired answer is
\[
 [x^{qA}]\frac{\mathcal X(x)^7}{1+z x^{6D qW}}
  =\sum_{\substack{a,b>0,\ 0\le i<n\\
                 a^2+6b^2=qA-6D(Yh+l)i}} z^i .               \tag{1}
\]
The sum is in characteristic two. Positive coordinates are
odd and \(3\nmid a\) automatically. The half-divisor
identity supplies equality of parities even if the individual
representations at \(N_i\) and \(qN_i\) differ. The four
weights can be accumulated in the same enumeration.

## An injective slope at full precision

For any two positive points contributing to (1), even at
different positions, the slopes \(a/b\bmod D^2\) coincide
only for the same point at the same position.

Indeed suppose two slopes agree. Their coordinate vectors
are proportional modulo \(D^2\) by an odd unit \(\lambda\).
Negate the second vector if necessary to take
\(\lambda=1\bmod4\) in the relation
\((a_i,b_i)=\lambda(a_j,b_j)\bmod D^2\).
The ratio of their norms gives
\[
        \lambda^2=1-6D l(i-j)/(qA)\bmod D^2.
\]
Here \(D\mid Y\), and all denominators are odd. The
root \(1-3Dl(i-j)/(qA)\) also equals one modulo four.
The sum of the two roots has valuation one, so the roots
agree modulo \(D^2/2\). Consequently the signed difference
is \(D(u,v)\), and
\[
     q(u^2+6v^2)+9l^2(i-j)^2=0\bmod D/2,
\]
using \(qA=-q\bmod D\). By the triangle inequality
in the norm, the nonnegative left side is at most
\(q^2 X/D^2+9l^2n^2<D/2\). It must vanish identically.
The simultaneous sign change cannot identify different
positive points. This proves injectivity and also excludes
cancellation between distinct positions via one such slope.
A full list of slopes would still have \(D^2/2\) entries.

## Fewer charts near the cube root

Instead set
\[
  U=2^{110994500},\qquad J=U/2,\qquad
  B=2^{55496386},\qquad c=3(D/U)l .
\]
Each positive coordinate is below \(UB\) since
\(qX/4<(UB)^2\). Choose \(1\le r,s<U\) odd with
\[
                r^2+6s^2=qA\bmod 2U .
\]
There are exactly \(U\) such pairs. For each of \(U/2\)
odd choices of \(s\), \(qA-6s^2=1\bmod8\) has four
roots modulo \(2U\). They occur in pairs differing by
\(U\), leaving two representatives below \(U\). These
roots can be lifted with a number of bit operations
polynomial in \(\log X\).

Write \(a=r+Uu,\ b=s+Uv\). The conic equation modulo
\(U^2\), after division by \(2U\), is exactly
\[
 r u+6s v+c i=\frac{qA-r^2-6s^2}{2U}\pmod J,\qquad
      0\le u,v<B,\quad 0\le i<n .                            \tag{2}
\]
Here \(2U\mid D\) and \(U^2\mid DY\). Conversely,
enumerate this affine lattice inside its box and check
the full integer equation in (1) at each output. This
last check retains the signed low limb, the high limb
and the actual height. Each positive point is visited
in precisely one chart. There is no preliminary loop
over the \(2^{27}\) positions.

## A bound on the entire set of terminal checks

For a chart let \(E_{r,s}\) count **nonzero** integer
triples \((u,v,i)\) with \(|u|,|v|\le B,\ |i|\le n\)
and
\[
                       r u+6s v+c i=0\bmod J.               \tag{3}
\]
If (2) has a point, subtract one fixed point from each
of its others. Thus it has at most \(1+E_{r,s}\)
outputs. We show
\[
                    \sum_{r,s} E_{r,s}<2^{110993200}.       \tag{4}
\]
In particular fewer than a \(2^{-1300}\) fraction of
the charts can have two or more candidates for the full
row before the final equation tests.

The case \(u=v=0\) gives no nonzero triple in (3)
because \(0<|c|n<J\). Otherwise write
\((u,v)=2^a(x,y)\) with at least one of \(x,y\) odd,
\(0\le a\le55496386\), and let \(B_a=B/2^a\).
Necessarily \(2^a\mid ci\). Put \(w=ci/2^a\),
\(J_a=J/2^a\). Since \(r^2+6s^2=-q\bmod J_a\),
the norm identity with \(d=ry-sx\) gives
\[
      6d^2=-H_a\bmod J_a,\qquad
      H_a=q(x^2+6y^2)+w^2,\qquad
      0<H_a<2^{110993260-2a}<J_a .                           \tag{5}
\]
For the size use \(7qB^2<2^{110992982}\) and
\(|c|n<2^{496650}\). These loose bounds also cover
either sign of \(l\). The small numerator in (5)
keeps the exceptional high-valuation cases finite.

For fixed \(x,y,i,a\) the number of \(d\bmod J_a\)
in (5) is at most \(8\cdot2^{\nu_2(H_a)/2}\).
Indeed first divide by two if possible, invert three
and remove the common even square power. An odd unit
has at most four square roots at any binary precision.
For a given \(d\) the map
\[
             (r,s)\longmapsto (rx+6sy,\,ry-sx)
\]
has determinant \(-x^2-6y^2\) of valuation zero or
one. An odd entry provides a unit pivot, so there
are at most two preimages modulo \(J_a\).
To lift to a chart, first lift \(s\) to its at most
\(2^{a+1}\) representatives modulo \(U\), then bound
the roots for \(r\) by four. Thus the number of
charts for this triple is at most
\[
                   2^{a+7}\,2^{\nu_2(H_a)/2}.               \tag{6}
\]

For fixed \(a,y,i\), sum the last factor over the
admissible \(x\). Let \(L_a=110993260-2a\).
For \(0\le j\le L_a\), the condition \(2^j\mid H_a\)
fixes \(x^2\bmod2^j\), since \(q\) is odd. Any such
quadratic congruence is covered by at most four classes
modulo \(2^{\lceil j/2\rceil}\). For zero use the
single divisibility class. Otherwise write the square
as \(2^{2b}\) times an odd unit, \(2b<j\). After
lifting the at most four odd roots the classes for
\(x\) are fixed modulo \(2^{j-b}\), which suffices.
Consequently
\[
\begin{aligned}
 \sum_{|x|\le B_a}^{*} 2^{\nu_2(H_a)/2}
 &\le \sum_{j=0}^{L_a} 2^{j/2}
                   \,4(2B_a2^{-j/2}+1)\\
 &\le 8(L_a+1)B_a+16\cdot2^{L_a/2}
       <2^{55496638-a}.
\end{aligned}
\]
The star omits the zero vector and keeps only the stated
primitive cases, so (5) supplies the upper truncation.
There are at most \(3 B_a\) choices of \(y\) and
\(3n\) choices of \(i\). Multiplying by \(2^{a+7}\)
from (6) and summing the resulting geometric bound
over \(a\) proves (4).

## Work and limits

For a literal output-sensitive algorithm solve (2) for
\(u\bmod J\) using the odd \(r\). Write \(u\) as the
resulting affine function of \(v,i\) plus \(J\) times
an integer. Box feasibility is then an integer linear
problem in three variables. The [fixed-dimensional
algorithm of Lenstra](https://doi.org/10.1287/moor.8.4.538)
gives a polynomial bound in the bit length. Recursively
bisect a remaining box coordinate, testing feasibility
before visiting descendants. Depth is at most
\(2\log_2 B+\log_2 n\). At each depth nonempty disjoint
boxes are bounded by the output count. Thus the entire
algorithm costs \(O((U+\sum E_{r,s})\,\mathrm{poly}(\log X))\)
bit operations with depth-first polynomial working space.
The exact equation tests total at most \(U+\sum E_{r,s}\).

This improves the exponent of a literal positive-coordinate
theta scan, whose outer coordinate alone has order
\(2^{166490646}\) at this size. The new algorithm still
requires \(2^{110994500}\) initial charts. At least one
feasibility decision per chart already exceeds the
15,612,801–17,612,443 projected T4 seconds for the
whole reliable reader. No improvement to the direct
year estimate follows. A useful next test would sum
the *feasible* singleton charts without visiting all
the empty local charts and without throwing away the
high equation. This was a paper derivation, with no
target arithmetic, model training or measured throughput.
