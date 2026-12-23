# A single octant on the square step at the cube-root threshold

## Protocol · 2026-12-18

Use \(D=3^a,\ X=D^3/3,\ W=3^{(a+1)/2}P\) and
the [square-step population](quadratic_line_radius_strip_square_budget.md)
\(N=C+8W^2j\in(X/2,X)\). Set \(C=5\bmod8,\)
\(C=1\bmod W^2/49,\ C=2\bmod49\) when seven
is present, one modulo \(W^2\) otherwise.
Test the entire fixed-stride interval of up to
65,536 labels as one thin annulus on the
original Gaussian plane. Fold all eight sign and
order choices **before** visiting any sectors.
Delay the condition at two until the final line.
Require exact positive counts and an explicit
price for all low pairs and empty sectors.

* Enumerate \(x^2+y^2=C\bmod W\), lift to a
  coset of determinant \(W^3\), then use only
  \(x>y>0\), slopes \(0,\ldots,n-1\) in units
  of \(1/n\). Test whether reducing each scaled
  sector leaves at most one line. On each line
  count radial endpoints in the admissible
  residue classes of the line parameter modulo
  four. Compare with granting all classes and
  keeping just the first. Test the cap on \(n\)
  explicitly, including cases where broadening
  the toy query needs extra sectors.
* Use \(a=5,7,9\) and \(P=7,35\), keeping empty
  ranges. At height five include \(P=1\).
  Test the first and last singleton and windows
  of widths 2, 5 and 16 at the start and midpoint,
  clipping to the population. At height seven
  also test the whole population for \(P=35\).
  Check integer counts by the divisor formula for
  two squares independently on every queried
  label. Include direct positive points through
  height seven and both sign orders. Confirm the
  full coefficient and each child on a miniature
  bisection. Time one local thread, with no large
  powers, GPU, cloud or new prediction data.

## The reduction

Write the two physical coordinates as \(x,y\).
On \(N=5\bmod8\) one is odd and the other is
twice an odd number. Neither zero nor equal
absolute values occur. Exactly one point of
every orbit under signs and exchange has
\(x>y>0\). Its norm contributes once to the
[positive Gaussian count](quadratic_line_radius_strip_ternary_line.md).
One can therefore work with a single octant,
leaving either coordinate free to be odd.

For \(x_0^2+y_0^2=C\bmod W\), set
\(x=x_0+Wu,\ y=y_0+Wv\). Require
\[
 x_0u+y_0v=\frac{C-x_0^2-y_0^2}{2W}\pmod W .
\]
The right side means divide by \(W\) over the
integers, then multiply by the inverse of two
modulo \(W\). This imposes the norm modulo
\(W^2\). With \(g=\gcd(x_0,W),h=W/g\), solve
first for \(v\bmod g\), then \(u\bmod h\).
As in the [affine lift](quadratic_line_radius_strip_square_line.md),
the physical basis is \((Wh,0),(Ws,Wg)\)
with \(s=-y_0/(x_0/g)\bmod h\). Its determinant
is \(W^3\). Low solutions are enumerated by
the existing square table and the bijection
\((x_0,z_0)\mapsto (x_0,2z_0)\bmod W\).

For an interval of \(k\ge1\) consecutive labels
the squared radii span \(8W^2(k-1)\). Put
\[
 n=\left\lceil\frac{D+24(k-1)}W\right\rceil .
\]
Use \(0\le i<n,\ 0\le ny-ix<x\) and
\(u_d=nx+iy\) in the [scaled sector proof](quadratic_line_radius_strip_annulus.md).
Only the first octant is needed. In its notation
the scaled box ratio is at most
\[
 \frac{8(k-1)}{nW}+\frac{X}{(nW)^3}
 \le\frac{24(k-1)+D}{3nW}\le\frac13,
\]
using \(3X=D^3\). For a zero-width integer box
widened to one, its ratio is at most
\(\sqrt X/(n^2W^3)\le1/(\sqrt{3D}W)\).
Thus the same one-line guarantee holds throughout.
The ray \(y=0\) admitted by the first sector
cannot contribute after the final test.

For a surviving line \(o+te\) at least one
component of \(e\) is odd, since it is part of
a basis of odd determinant. The norm modulo
eight depends only on \(t\bmod4\). If one
component of \(e\) is odd, the other even, the
required norm fixes the parity of \(t\). If
both are odd, a fixed parity of \(t\) either
makes the point invalid, or \(t\mapsto t+2\)
flips the even component between zero and two
modulo four. In all cases at most two classes
survive. For each surviving \(r\), count with
origin \(o+re\), direction \(4e\), the two
radial endpoints and the two ray bounds.

## Measured and projected cost

The [replay](quadratic_line_radius_strip_octant.py)
matched 67 interval counts and all nine pairs
of children in odd descents. It checked 169
distinct positions across the seven populations
by the divisor formula. Through height seven
the direct control counted 62 points with
larger odd coordinate and 51 with larger even
coordinate. There were 145,800 seeds, 576,720
sectors, 1,663,772 reduction steps, 117,745
candidate lines and 116,474 admissible parameter
classes, including classes with no radial hit.
There were 391 point contributions over the
queries. Granting all four classes changed
29 parities. Keeping the first admissible
class changed 21. In 23 queries the width
required additional sectors under the stated rule.

At height nine the eight queries on each
wheel used 248,832 sectors. They cost 1.358
CPU seconds on the 54,907-label line and
1.424 on the 2,197-label line. The full M4 run
used 3.80 CPU seconds, 3.90 wall seconds and
67,026,944 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_octant.py
~~~

At production \(a=69863443,\ P=P_{24}\).
The [quotient census](quadratic_line_radius_strip_dense.md)
gives \(W<2^{80043734}\) and
\(2^{110730937}<D<2^{110730938}\).
For \(k\le65536\) we have
\(D\le nW<D+W+2^{21}<2D\). The number of
low seeds is \(S=W\prod_{p\mid W}(1-\chi_{-1}(p)/p)\).
Consequently
\[
        D/31<nS<62D .
\]
In particular every fresh count visits more than
\(2^{110730932}\) sectors. Even one streamed bit
per sector at 320 GB/s exceeds \(2^{110730865}\)
years. Folding all sign choices into the octant
preserves the exact coefficient at the smaller
modulus required for the GRH bound. It leaves
the leading work at cube-root scale. The
[fixed-step plan](quadratic_line_radius_strip_square_budget.md)
cannot afford this enumeration. A further step
multiplier \(b\) changes the required norm
congruence and radial span, so the measured
procedure applies to the fixed stride only.
