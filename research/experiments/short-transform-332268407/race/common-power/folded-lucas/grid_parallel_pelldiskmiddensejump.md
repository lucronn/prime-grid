# Two quadratic equations per row for the dense theta query

All \(2^{27}\) marks can be recovered in one sweep using
**\(2^{103810269}\) rows**. The first dense parity needs only a
constant number of intersections or interval counts per row. Each
row costs polynomial time in the exponent q, with a six-dimensional
lattice and univariate equations of degree at most four. This is an
improvement in the exponent over an [affine sweep](grid_parallel_pelldiskmidgeo.md)
at roughly \(q/3\). Even the row count remains prohibitive.

The [replay](grid_parallel_pelldiskmiddensejump.py) checks complete small
grids and individual rows at full label width and reduced exponents.
The prize value of the parity is unknown.
The [dense search](grid_parallel_pelldiskmiddense.md) uses these same
representations. A [higher-degree variant](grid_parallel_pelldiskmiddensebranch.md)
reduces the band count at the cost of work per label.

## Query and coordinates

Put
\[
 q=332192812,\quad m=q/2,\quad Q=2^q,\quad H=2^{27},\qquad
 N_j=1+Q(1+30j),\quad 0\le j<H .
\]
Each \(N_j\) is 17 modulo 120. With the
[theta product](grid_parallel_pelldiskmidtheta.md#the-eight-products)
\(F_{17}(z)=S_{24,1}(z)S_{10,1}(z)\), set
\(b_0=(Q-16)/120,\ D=Q/4\). The first dense bit is
\[
 [z^{b_0+(H-1)D}]F_{17}(z)(1+z^D)^{H-1}
 =\bigoplus_{j=0}^{H-1}[z^{b_0+jD}]F_{17}(z)
\]
because all H binomial coefficients are odd. Each term counts
positive pairs \(5x^2+12y^2=N_j\) modulo two. In fact both coordinates
are odd by reduction modulo eight, \(3\nmid x\) and \(y^2=1\bmod5\).
Thus \(x^2=1\bmod24,\ y^2=1\bmod10\). Pick the unique signs with
\(x=4u+1,\ y=10v+1\). Set
\[
 n=5x^2+12y^2,\qquad
 G(u,v)=(n-1)/8=10u^2+5u+150v^2+30v+2 .
\]
All desired points have \(G=Q/8\bmod Q/4\). Conversely, on this
congruence the only further tests are \(3\nmid x\) and
\(n\le N_{H-1}\). The factor five in the step is automatic,
and \(n>0\) excludes negative labels.

## Low coordinates and one congruence

Choose
\[
 b=\lceil(5m+120)/8\rceil,\quad B=2^b,\quad M=2^{q-2-b},
 \qquad S=M/B=R^2,\quad T=M/B^2 .
\]
The relevant powers of two have these exponents.

| B | M | R | T |
|---:|---:|---:|---:|
| 103,810,269 | 228,382,541 | 62,286,136 | 20,762,003 |

For every \(0\le v_0<B\) there is exactly one \(0\le u_0<B\)
with \(G(u_0,v_0)=0\bmod B\). Indeed the difference in G at two u
values is the difference of those arguments times an odd integer.
Solve by lifting from zero modulo two with derivative \(20u_0+5\).
Write \(u=u_0+BU,\ v=v_0+BV\). Both \(|U|\) and \(|V|\) are at most
\[
 L=1+\left\lfloor\frac{\sqrt{N_{H-1}/5}}{4B}\right\rfloor
 \le 2^{m-b+13}=2^{14}R .
\]
This follows from the signed coordinate bounds and \(N_{H-1}<2^{2m+32}\).

Use the following coefficients modulo M,
\[
 a=(20u_0+5)^{-1},\quad d=a(300v_0+30),\quad
 c=a\left(G(u_0,v_0)/B-M/2\right),\quad h=10Ba .
\]
Here d is even and \(v_2(h)=b+1\). The desired congruence becomes
\[
 W=U+dV+c,\qquad f=W+h(U^2+15V^2)\equiv0\pmod M .
\]
In particular \(B\mid W\).

## Short polynomials

In monomial order \(1,V,V^2,UV,U^2,U\) take coefficient rows of
\[
 M,\quad MV,\quad MV^2,\quad SWV,\quad
 Tz(W^2-2cf),\quad f,\qquad z=(1-2ch)^{-1}\bmod B^2 .
\]
All vanish modulo M at every hit. Reduce coefficients modulo M
so that the pivots are \(M,M,M,S,T,1\), keeping the first three
rows intact. In row five the U coefficient vanishes exactly and the
\(U^2\) coefficient is T modulo M. This gives a triangular basis.

Scale a column of degree i by \(L^i\). The determinant is
\(M^3STL^8=M^5 L^8/B^3\). Use lattice basis reduction with the
product of the six Euclidean lengths at most \(2^8\) times the
determinant. For example LLL with \(\delta=0.99,\ \eta=0.51\)
has consecutive orthogonalized squared lengths decreasing by at
most a factor of two. Size reduction then bounds the squared length
of row i by \(2^{i-1}\) times its orthogonalized squared length,
starting at one. Multiplication gives a length product factor at most
\(2^{15/2}\). The replay checks the product directly.

Sort by length after reduction. Any row shorter than \(M/\sqrt6\)
gives an exact zero at every hit, by Cauchy–Schwarz and divisibility.
If the second row is at least this long, the first has length at most
\[
 2^8\,6^{5/2} L^8/B^3 < 2^{15} L^8/B^3 < M/\sqrt6 .
\]
The height C of its homogeneous quadratic part, meaning the largest
absolute coefficient, then satisfies
\[
 C<2^{15} L^6/B^3\le R/2^{28}.
\]
In particular at least one row always gives an exact equation.
For the other reduced full-width examples with \(q\ge768\) divisible
by four the same argument gives \(C<R/2^{26}\), which also suffices.

When two independent equations are available, a common nonconstant
factor has degree at most one. Keep that line separately and divide
it out. The remaining coprime equations have at most four isolated
common zeros. A resultant and integer roots, with substitution and
a check of both equations, find their integral points. Skip any
already on the common line. A nonzero constant equation has no zeros.
Test every isolated point against the actual labels.

## Why one short equation suffices

Suppose the first row alone passes the length test. If it is linear,
keep its line. Otherwise write P for its polynomial and \(P_2\) for
the quadratic part. The construction gives integers \(z_0,\mu,\xi\)
such that
\[
 P\equiv z_0 f+\mu S WV+\xi T W^2\pmod M.
\]
Hence, with \(\alpha=z_0 h,\ \beta=\xi T\),
\[
 P_2\equiv\alpha(U^2+15V^2)+\beta(U+dV)^2\pmod S.
\]
The discriminant is congruent to
\(-4\alpha(15\alpha+\beta(15+d^2))\) modulo S.
Both terms vanish since \(S\mid B^2\) and \(BT=S\).
Its absolute value is at most \(5C^2<S\), so it vanishes exactly.
Thus \(P_2=e(pU+rV)^2\) with e a nonzero integer and
\(\gcd(p,r)=1\). In particular \(T\mid e\), since all three
coefficients are divisible by T.

Let \(\delta=r-pd,\ w=(-d,1)\). Reduce the gradient of \(P_2\)
at w modulo B. The \(\alpha\) term is zero modulo B and the other
gradient vanishes at w. Thus \(B\mid2e\delta\) by primitivity. Now
\[
 v_2(e\delta^2)\ge 2b-2-v_2(e)\ge\log_2 S ,
\]
using \(|e|\le C<R\) and \(5b>3m\).
Evaluating \(P_2(w)\) gives \(\alpha(15+d^2)=0\bmod S\), forcing
\(S\mid\alpha\) since d is even. In particular \((T/2)\mid z_0\),
so the full polynomial is divisible by \(T/2\) and its linear
part is \((z_0+2\xi Tc)(U+dV)\bmod S\).

Taking the gradient again, this time modulo S, gives
\(S\mid2e\delta\). Set \(J=S/2^{1+v_2(e)}\). Then \(J\mid B\)
and every hit has
\[
 pU+rV=p(W-c)+\delta V\equiv-pc\pmod J .
\]
The possible values occupy an interval of length at most
\(4L\sqrt{C/|e|}\), strictly below \(S/(2|e|)\le J\) because
\(8LC<S\). Therefore the centered representative of \(-pc\bmod J\)
is the only possible value. This produces one integer line.
On that line P has degree at most one. It is also valid to test
the original congruence and norm bounds directly on the line.

## Counting a line and recovering the labels

Find the integral points of the line by the Euclidean algorithm.
Substitute their primitive linear parametrization in \(n-1-Q\).
Solve the resulting quadratic congruence modulo \(2^{q+1}\).
Strip common powers of two from its coefficients and modulus,
split the variable modulo two and continue after substitution.
When the linear coefficient is odd, each root modulo two has a
unique lift. Otherwise the normalized quadratic has at most one
root modulo two. This leaves at most two disjoint classes. Stop
each branch once every coefficient is divisible by the modulus.

Split each class into three by the new parameter modulo three,
keeping \(3\nmid x\). On each of at most six resulting classes,
\[
 j(t)=(n(t)-1-Q)/(30Q)
\]
has integer coefficients and positive leading coefficient. Indeed
the numerator is coefficientwise divisible by \(2Q\), by three
after the split and by five from \(y=1\bmod10\).
It is nonnegative at every integer t since \(n(t)>0\) and j is
integral there. The condition \(j(t)<H\) leaves one interval,
found by an integer square root. XOR its length modulo two into
the dense answer. For the full mark vector, visit those t and
toggle position \(j(t)\). If the interval has length l, its two
endpoints and an integer midpoint imply
\(\lfloor(l-1)/2\rfloor^2\le H-1\) by second differences, so
\(l\le 2\sqrt H+2\). No iteration over H labels is required
for each row.

## Replay

At small exponents the norm bound on the reduced equations can
fail. The replay intersects all relevant multiples of M for two
equations with independent nonconstant parts there. Every point
matched a separate enumeration by positive y and integer square roots.

| q | H | Rows | Equation pairs | Representations | Dense parity |
|---:|---:|---:|---:|---:|---:|
| 16 | 8 | 16 | 2,345 | 3 | 1 |
| 20 | 4 | 64 | 899 | 2 | 0 |
| 24 | 4 | 128 | 3,175 | 2 | 0 |
| 28 | 2 | 256 | 2,651 | 3 | 1 |

At \(q=28\) two representations came from clipped line intervals.
The replay checked 729 small univariate congruences against every
residue modulo 64 and exercised the rank-one calculation on a
synthetic polynomial.

With \(H=2^{27}\), the known prime labels 85, 180 and 132 at
\(q=768,896,1024\) respectively gave independent test points by
Euclidean descent on \(5N_j=X^2+15Y^2\). The sweep recovered each
point using just its low row, and found no points in five additional
rows per exponent. Each of those 18 rows used one pair of equations.
These checks sample rows at reduced exponents. No full prize-size
row was evaluated.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensejump.py
~~~
