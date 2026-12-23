# Counting signed-strip points in short real intervals

The [Pell parity test](grid_sphere_pellfilter.md) can work directly on
the [signed strip](grid_translate_family.md). One interval of a rational
slope gives at most four points to check with a five-dimensional integer
lattice. This covers a whole label in \(O(N^{3/10})\) intervals for
label value \(N\), with polynomial work in the bit length per interval.
Increasing the dimension brings the exponent down towards \(1/4\).
Even an adaptive cover by these small integer relations requires
**more than \(2^{83048198}\) relations** for one prize-size label.

A separate calculation specific to this strip excludes extra points
around **153,858,365 rational directions** at once on every label
screened through 759,250,124. Their guaranteed intervals occupy less
than \(2^{-83048196}\) in the slope coordinate. [Replay](grid_sphere_pellnarrow.py)

## What the grid check found

Set \(T=2^r,\ B=2^b,\ K=BT,\ z=1+jT,\ N=2K^2-z^2\). Use odd
\(|j|\le\lfloor B\sqrt2\rfloor,\ 3\nmid z,\ r\ge2b+2\).
Count coprime \(0<x<y\) with \(2y^2-x^2=N\). The
[primitive wedge formula](grid_record_phasepair.md) gives
\(2^{\omega(N)-1}\) points. These labels cannot be proper powers,
so the count is odd exactly for primes.

The replay computed all 65 points across 31 distinct labels.
An independent sweep of y agreed point for point. The predicted 13
primes agreed with FLINT, the [Lucas test](grid_sphere_lucas.md)
and the viewer's small-factor test after checking both reflected pixels.
At \(r=10,b=4\) the prime offsets were \(-21,-15,-11,1,13,19\).
They give two even groups modulo four, and four odd groups modulo 16.
At \(j=19\), search for **158296063** at the upper pixel
**(17698, 11552)**. [Prime Grid](<../../../../../../Explore Prime Grid.html>)

| r | b | Degree | Labels | Accepted intervals | Rational roots | Primitive points | Solver CPU ms | Direct y CPU ms |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 2 | 1 | 4 | 93 | 15 | 7 | 2.50 | 0.036 |
| 6 | 2 | 2 | 4 | 61 | 9 | 7 | 3.63 | 0.028 |
| 7 | 2 | 3 | 4 | 88 | 8 | 7 | 12.46 | 0.063 |
| 8 | 3 | 2 | 8 | 408 | 23 | 17 | 24.93 | 0.431 |
| 10 | 4 | 2 | 15 | 2,939 | 47 | 34 | 175.65 | 6.861 |

The first two rows repeat the same four labels. The solver time includes
failed intervals, lattice reductions, exact determinant and transformation
checks, and polynomial factorization. These small cases favor the direct
y sweep. The [Lucas test](grid_sphere_lucas.md) avoids either sweep.

## A real interval with an exact integer certificate

Reduce \(z+K\sqrt2\) to its known point \(c+v\sqrt2=\gamma\),
\(0<c<v\). Put \(\alpha=x+y\sqrt2\). Since both lie between
\(\sqrt N\) and \((1+\sqrt2)\sqrt N\),
\[
 t=\frac{\alpha-\gamma}{\sqrt2(\alpha+\gamma)}
   =\frac{x-c}{2(y+v)},\qquad |t|<1-1/\sqrt2<1/3.
\]
Take \(t=(a+s)/H\), \(-1\le s<1\), initially \(a=0,H=3\).
Bisect by replacing \((a,H)\) by \((2a\pm1,2H)\). With \(u=a+s\)
and \(q=H^2-2u^2\), the formulas are
\[
 qx=c(H^2+2u^2)+4vHu,\qquad qy=v(H^2+2u^2)+2cHu.
\]
The two numerators \(qx\) and \(q(x-y)\) are increasing in s throughout
the initial interval, so endpoint signs can discard an entire interval.

For degree d, use the \(L=2d+1\) polynomials given by multiplying
\[
       1,\quad x^k,\quad x^{k-1}y\qquad (1\le k\le d)
\]
by \(q^d\). Their integer coefficient matrix in s has absolute determinant
\[
       (2H)^{dL}N^{d(d+1)/2}.
\]
Indeed \(q^d\alpha^k\) equals
\(\gamma^k(H+\sqrt2 u)^{d+k}(H-\sqrt2 u)^{d-k}\).
The conjugate supplies the opposite powers. Before the \(\gamma\)
factors these are all degree-\(2d\) homogeneous monomials after a
two-variable linear change. Its determinant \(2\sqrt2 H\) enters to
power \(dL\), as seen on diagonal matrices and elementary shears.
The paired constants contribute \(N^{d(d+1)/2}\). Taking the two
integer coordinates of each pair divides by \(2\sqrt2\).
Using \(2y^2=x^2+N\) shows these coordinates have leading terms
\(2^{k-1}x^k,2^{k-1}x^{k-1}y\). Converting back divides by
\(2^{d(d-1)}\), giving the stated result.

For any nonzero lattice row \(P(s)=q^d F(x,y)\), require the exact test
\[
       \sum_i |P_i| < \big(H^2-2(|a|+1)^2\big)^d.
\]
This forces \(|F|<1\) everywhere in the interval. Every integer
point gives \(F=0\), so only rational roots of the nonzero polynomial
P of degree at most \(2d\) need checking. Substitute each back into
the formulas and keep integral, primitive points in the wedge.

LLL supplies a row with coefficient sum at most
\(\sqrt L\,2^{d/2}(2H)^d N^{d(d+1)/(2L)}\).
Since \(q\ge 7H^2/9\), for \(N<2^e\) the sufficient bisection depth
\[
       2+\left\lceil e(d+1)/(2L)\right\rceil
\]
follows by putting \(H=3\cdot2^{\mathrm{depth}}\) and using
\(L^{1/(2d)}\le\sqrt3\). For \(e=332192841\) the guaranteed depths
are 99,657,855 at \(d=2\), 92,275,792 at \(d=4\), and 83,088,744 at
\(d=1024\). These are bounds on a calculation per label. The
[coarse 2-adic cells](grid_sphere_bucket.md) use a different projection
shared across all labels. Related methods use
[Gaussian coordinates](proth_divisor_quarter.md) or
[low-bit expansions](principal_eta_seven.md) in other families.

## Allowing arbitrary intervals, degrees and disconnected sets

Even a relation chosen after inspecting the curve can cover only a
small part under the \(|F|<1\) criterion. Put \(w=\alpha/\sqrt N\),
\(1<w<U=1+\sqrt2\). Use any nonzero integer relation in the basis
above, with effective degree d and top terms \(A x^d+C x^{d-1}y\).
A nonzero constant cannot pass. Then
\[
  G(w)=w^d F\left(\sqrt N(w-w^{-1})/2,\,
                        \sqrt N(w+w^{-1})/(2\sqrt2)\right)
\]
has degree \(2d\). Its extreme coefficients satisfy
\[
   |G_0G_{2d}|=\frac{N^d}{2\cdot4^d}|2A^2-C^2|
                   \ge\frac{N^d}{2\cdot4^d}.
\]
Write \(\ell\) for the total length of the set where \(|F|<1\).
If positive, take \(2d+1\) equal-measure quantiles in its closure,
including the endpoints. Successive points are at least
\(\ell/(2d)\) apart and \(|G|\le U^d\) at them. Lagrange interpolation
then gives
\[
   |G_{2d}|\le U^d(2\exp(1)/\ell)^{2d},\qquad
   |G_0|\le U^{3d}(2\exp(1)/\ell)^{2d}.
\]
Here the leading coefficient bound uses
\(\sum_{i=0}^{2d}1/(i!(2d-i)!)=2^{2d}/(2d)!\) and the usual
factorial lower bound. Evaluation at zero costs at most \(U^{2d}\)
more. Thus \(\ell\le2^{7/4}\exp(1)U N^{-1/4}<23N^{-1/4}\).
This adapts the [interval interpolation argument](principal_conics.md)
to the two real embeddings. Since \(N>2^{332192812}\), covering the
whole wedge of length \(\sqrt2\) this way requires more than
\(2^{83048198}\) relations. The result concerns explicit real coverage.
It leaves open parity cancellation and ways to select just occupied
intervals.

## Shared empty intervals special to the signed strip

Now use the original \(\gamma=z+K\sqrt2\) before reduction. Allow
either sign of x, put \(t=(x-z)/(2(y+K))\), and take any rational
center \(a/c\) of absolute value below \(1/\sqrt2\), with \(c>0\).
Let \(\beta=c+a\sqrt2,\ Q=c^2-2a^2,\ A=2B^2-j^2,\ D=AT-j\).
Write
\[
 X+Y\sqrt2=\bar\beta^2\alpha,\qquad
 u=\frac{t-a/c}{1-2ta/c}.
\]
The integer tangent expression is even and satisfies
\[
 j(X-Qz)-2B(Y-QK)=\frac{-4Q(Bu+D u^2)}{1-2u^2}.
\]
This follows by substituting the rational formulas for
\((X/Q,Y/Q)\) at slope u. The coefficient of u uses
\(jK-Bz=-B\), independent of the large scale T.

If \(B^2Q\le D\) and \(16QD u^2\le1\), the absolute value is at most
\((1+1/4)/(1-1/8)=10/7<2\). The only possibilities are

* \(u=0\), giving \(\alpha=(\beta/\bar\beta)\gamma\).
* \(u=-B/D\), giving
  \(X/Q=z-4B^2/A,\ Y/Q=K-2Bj/A\).
  Equivalently \(\alpha=(\beta/\bar\beta)(\eta/\bar\eta)\bar\gamma\)
  for \(\eta=j+B\sqrt2\). Since A is odd, the integral X forces \(A\mid Q\).

If \(\gcd(N,Q)=1\), the first ratio \(\alpha/\gamma\) or the second
ratio \(\alpha/\bar\gamma\) is an integral norm-one unit. Indeed its
denominator divides N and also divides Q or \(AQ\), respectively.
Both cases give only the known point after reduction. The replay tested
11,252 tangent identities, including 44 exact zeros of the first type
and 13 of the second. Of the 44 tests inside the sufficient interval,
27 had coprime N and Q. All 27 gave the known point.

For every [screened label](grid_sphere_cross.md), take the reduced
fractions \(|a/c|\le1/3,\ c\le\lfloor\sqrt{759250124}\rfloor=27554\).
There are 153,858,365 by Möbius inversion. Since \(Q\le c^2\),
\(\gcd(N,Q)=1\) throughout. Also \(D>2^{r+26}\) and
\(1-2ta/c>1/2\). A common sufficient neighborhood is
\[
        |t-a/c|\le \frac{1}{8c\sqrt{3B^2T}},
\]
using \(D<3B^2T\). There are at most c centers for each c, so even
the wider label-specific neighborhoods of radius \(1/(8c\sqrt D)\)
have total length below \(2^{-83048196}\). Screening explains the
absence of extra points in these regions. The rest of the strip
still needs a separate calculation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_pellnarrow.py
~~~
