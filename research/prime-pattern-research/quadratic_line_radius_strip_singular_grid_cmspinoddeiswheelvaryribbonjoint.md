# One auxiliary polynomial per angular interval

## Result and scope · 2026-12-19

Use the full norm equation of the [affine reader](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbon.md)
to test a block of the [low charts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbontrace.md)
without generating those charts. At each position fix an angular
interval. A short integer polynomial in the two coordinates
vanishes at every lattice point on that part of the conic. The
polynomial is obtained before knowing whether there are any such
points. The following construction uses integer and rational
arithmetic, including for irrational radii.

For degree \(d\ge1\), set
\[
     m=2d+1,\qquad L=166490750,\qquad
     \nu=\left\lceil\frac{(d+1)L}{2d+1}\right\rceil+8.
\]
The full long row can be evaluated with at most \(2^{27+\nu}\)
block calls, each with bit complexity polynomial in \(d,L\).
One call returns the exact positive-coordinate parity in its
interval and requires an \(m\)-dimensional rational lattice
reduction and at most \(2d\) terminal root checks. The same
answers serve all geometric weights. This is a deterministic
bound on direct theta enumeration. It still has exponential
cost in the size of the input.

## Where the high index enters

Use \(X=2^{332981292},\ D=2^{111490646},\
Y=2^{221490346},\ q=p^2<2^{206}\), with the same prime
\(p=5\bmod6\) and \(qW=Yh+l\) as in the
[gap calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygapmean.md).
The coefficient uses the positive-coordinate parity on each
\[
               a^2+6b^2=N,\qquad N=qA(k)-6D(Yh+l)i,
                    \quad 0\le i<n\le 2^{27}.               \tag{1}
\]
Here \(A(k)=A(0)+6Dk\). The positive coordinates are odd
and \(3\nmid a\) by the class \(7\bmod24\). The ordinary
parity is unchanged by the auxiliary square on the labels.

Explicitly, in the [high-lift notation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonfold.md)
use \(U=2^{110994500}\), \(S=U^2/(2D)\),
\(k=\kappa+SK\), \(a=r+Uu,\ b=s+Uv\). On a feasible
low triple define the integer
\[
   C=\frac{qA(\kappa)-r^2-6s^2-2U(ru+6sv)-6Dl i}{U^2}.
\]
The remaining equation is exactly
\[
         u^2+6v^2+\frac{6DY}{U^2}h i=C+3qK .                \tag{2}
\]
The angular intervals used below are in the **actual**
coordinates of (1). Both their scale and the test polynomial
depend on \(K\) through \(N\). They cut across the low charts,
including their bounds on \(u,v\), and do not require a list
of triples compatible with \(\kappa\). The calculation tests
the simultaneous low congruence and (2). It handles the
positions separately and pays the factor \(n\).

## Integer harmonic functions and a rational lattice

Fix one \(N\) and let \(R=\sqrt N<2^L\). Write
\(\xi^2=-6\). For \(1\le j\le d\) define integer
polynomials \(F_j,G_j\) by
\[
       (a+\xi b)^j=F_j(a,b)+\xi G_j(a,b).
\]
Use the \(m\) functions \(1,F_1,G_1,\ldots,F_d,G_d\).
They restrict to independent functions on the conic:
in \(a+\xi b=R\exp(\mathrm i\theta)\) they are the
constant and the sine and cosine functions of distinct
frequencies, with nonzero scale factors.

For positive coordinates use
\[
       t=\frac b{R+a},\qquad
       a+\xi b=R\frac{(1+\xi t)^2}{1+6t^2},\qquad
                             0<t<1/\sqrt6.
\]
Cover by half-open intervals \(t=t_0+\eta z\),
\(0\le z<1,\ \eta=2^{-\nu},\ t_0=j_0\eta,\
0\le j_0<2^\nu\). Intervals beyond the positive range
can be discarded. On multiplying by \((1+6t^2)^d\)
and removing the scale \(R^j\) from each pair, the
coefficient rows in powers \(1,t,\ldots,t^{2d}\) are
\[
  (1+6t^2)^d,\qquad
       [1], [\xi]\ \text{of}\ (1+\xi t)^{2j}(1+6t^2)^{d-j}.
\]
Here \([1],[\xi]\) denote the two components in the basis
\((1,\xi)\). Denote their integer matrix by \(V\).
Independence gives \(|\det V|\ge1\). Each row has
\(\ell^1\) norm at most
\((1+\sqrt6)^{2j}7^{d-j}\le12^d\), so
\(|\det V|\le12^{dm}\) by Hadamard.

Take \(\widehat R=\lfloor2^B\sqrt N\rfloor/2^B\)
using the integer square root of \(2^{2B}N\), where
\[
 B=2d\nu+2d+4d(m-1)+\lceil\log_2(4dm)\rceil+2.               \tag{3}
\]
Let \(T(t_0)\) act on row coefficients by translation
\(t\mapsto t_0+z\), and \(D_\eta\) multiply coefficient
\(k\) by \(\eta^k\). Form the rational row lattice with
basis
\[
 \mathcal B=
   \operatorname{diag}(1,\widehat R,\widehat R,\ldots,
                         \widehat R^d,\widehat R^d)
                V\,T(t_0)\,D_\eta .
\]
Translation is unit triangular. The determinant bound is
\[
         |\det\mathcal B|
        \le 12^{dm} R^{d(d+1)}\eta^{d(2d+1)} .
\]
The exponent \(d(2d+1)\) comes from every Taylor degree
between zero and \(2d\). Use ordinary
[LLL reduction](https://doi.org/10.1007/BF01457454)
with parameter \(3/4\) after clearing a common denominator,
retaining its integer row transformation. The first row,
rescaled back, has form \(\mathbf v=\mathbf c\mathcal B\)
for nonzero integer \(\mathbf c\), and
\[
 \|\mathbf v\|_1
   \le\sqrt m\,2^{(m-1)/4}|\det\mathcal B|^{1/m}
   \le\sqrt m\,2^{d/2}12^d\,
                 2^{Ld(d+1)/m-d\nu}<1/4 .                   \tag{4}
\]
For the last inequality use \(\sqrt{2d+1}\le2^d\)
and \(12<2^4\). Any integer row combination satisfying
the last norm bound suffices.

## Precision and the forced zero

Let \(\mathbf w\) equal \(\mathbf c\) multiplied by the
diagonal matrix of powers of \(\widehat R\). The inverse
translation is \(T(-t_0)\) with maximum row sum at most
\(2^{2d}\). Each entry of \(V^{-1}\) is bounded by
\(12^{d(m-1)}\) from the cofactor determinant and
\(|\det V|\ge1\). Thus
\[
 \|\mathbf w\|_1\le
  \|\mathbf v\|_1\,2^{2d\nu+2d}m\,12^{d(m-1)}.              \tag{5}
\]
The point of bounding the scaled coefficients is that
this estimate does not need an a priori size bound for
the row transformation in the lattice algorithm.

Form \(P(a,b)\) from the integer coefficients \(\mathbf c\)
on the original \(m\) functions. At the approximate radius
and the same parameter \(t\), its absolute value is
below \(1/4\) by (4): the numerator is the polynomial
with coefficient vector \(\mathbf v\) at \(0\le z<1\),
and the denominator is at least one. The harmonic
functions at unit radius have absolute value at most one.
Since \(\widehat R\ge1\) and \(0\le R-\widehat R<2^{-B}\),
the error on replacing \(\widehat R\) by \(R\) is at most
\[
   \|\mathbf w\|_1 \max_{0\le j\le d}
                    ((R/\widehat R)^j-1)
       \le\|\mathbf w\|_1\,2d\,2^{-B}<1/4,
\]
by (3) and (5). Therefore \(|P(a,b)|<1/2\) on the
entire arc of the true conic. At every integer point
this forces the exact equation \(P(a,b)=0\).

## Exact nonempty-block test

Substitute \(a^2=N-6b^2\) to reduce \(P\) to
\(A(b)+a B_1(b)\), with degrees at most \(d,d-1\)
respectively. These two polynomials cannot both vanish
identically by harmonic independence. The eliminant
\[
                 E(b)=A(b)^2-(N-6b^2)B_1(b)^2
\]
is a nonzero integer polynomial of degree at most \(2d\).
Indeed \(N-6b^2\) has two simple roots and is not the
square of a rational function. This also covers a zero
component directly.

Find the distinct integral roots of \(E\) in
\(1\le b\le\lfloor\sqrt{N/6}\rfloor\). One option is
squarefree reduction and exact Sturm counts, bisecting
only intervals containing a real root until each remaining
interval contains at most one integer, testing any endpoint
roots explicitly. Equivalently use any exact polynomial
root isolation. At each candidate require \(N-6b^2\) to
be a positive square, take its positive root \(a\) and
check \(P(a,b)=0\) and
\[
                 t_0\le b/(\sqrt N+a)<t_0+\eta.
\]
Compare via rational inequalities and squaring after
checking signs. This removes extraneous roots from either
branch of the conic, handles endpoint conventions, and
counts every actual point exactly once. The empty-block
answer is certified when no candidate passes. XOR the
number passing into the bit at position \(i\), then apply
the prescribed field weights. A test of only the
eliminant without the final checks is insufficient.

## Cost and suggested controls

The matrix can be made integral by multiplying by
\(2^{dB+2d\nu}\), since \(t_0,\eta\) are dyadic
of denominator \(2^\nu\). Its entry bit lengths are
\(O(dB+2d\nu+dL+d)\). Basis construction and rational
LLL, the polynomial reduction and the root checks thus
have polynomial bit cost in \(d,L\). A serial pass stores
one block and the field accumulators. For fixed \(d\)
the angular work exponent in \(X\) is
\((d+1)/(4d+2)\), before polynomial factors and the
row length.

* Degree two gives dimension five, \(\nu=99894458\)
  and at most \(2^{99894485}\) block calls for the long row.
* Degree three gives dimension seven, \(\nu=95137580\)
  and at most \(2^{95137607}\) calls.
* The exponent tends to \(1/4\) at higher degree.
  For example \(d=L\) makes \(\nu\le L/2+9\)
  with dimension \(2L+1\). The polynomial overhead at
  that dimension is itself prohibitive.

Already at degree two the exponent is below the
\(2^{110994500}\) low-chart count. The selection bound
for [postponed high digits](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonfold.md)
does not apply since \(N\) is used to construct the
lattice before choosing any low residue. The count of
angular intervals still exceeds the budget for a full
reader by an exponential factor. No target throughput
or improvement to the direct year estimate is inferred.

For a finite control at \(d=2\) the unscaled input
rows as polynomials are
\[
 1+12t^2+36t^4,\quad 1-36t^4,\quad
 2t+12t^3,\quad 1-36t^2+36t^4,\quad 4t-24t^3 .
\]
Use a small row of \(N=7\bmod24\) including a prime,
an unmarked composite, a composite with several positive
representations, and an inert square multiplier. Set \(L\)
to a common integer upper bound on \(\log_2\sqrt N\).
Check the integer transformation, (4), the forced zero
at every independently enumerated point and exact membership
after elimination. Test occupied blocks and their two
neighbors at degrees two and three, with a full pass at
small \(L\). Include a deliberately shifted block, an
omitted conjugate check and a coarse-radius negative
control. Recompute the four moments from the accepted
points against the direct ordinary bits. This proof used
no arithmetic jobs, new labels, training or ledger edits.
