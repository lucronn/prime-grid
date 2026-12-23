# Searching a Riesel conic for a modular square root

Let \(n=k2^m-1\) be a [screened Riesel input](paired_band.md),
\(R=\sqrt n\), \(J=2^{27}\), \(D=3\) or \(7\). We have
\(2^{332192838}<n<2^{332192839}\), \(n\equiv7\bmod24\) and
no prime divisor through \(J\). For \(D=7\) take the subset on which
\(n\) is a nonzero square modulo 7. For both choices
\(\left(\frac{-D}{n}\right)=1\) by reciprocity.

A direction search reduces a scan of order \(n^{1/2}\) to a budget
of order \(n^{1/3}\). The latter still exceeds \(2^{110730946}\)
multiplier positions. A separate obstruction applies to searches
that turn the low bits into polynomial equations by smallness on the
real ellipse. Even reusing a single polynomial across an arbitrary
union of branches, a complete cover of the grid below requires
**more than \(2^{82909269}\) distinct polynomials**.

## A deterministic direction search

A prime in the chosen subset has \(n=x^2+Dy^2\). Indeed a modular
root \(r^2=-D\bmod n\) gives the primitive positive form
\([n,2r,(r^2+D)/n]\) of discriminant \(-4D\). Reduction gives
only \([1,0,D]\) in each case, by enumerating primitive reduced
forms with \(|b|\le a\le c,\ 3a^2\le4D\). This proves existence
without supplying the root to the search.

Suppose \(N=cn=x^2+Dy^2\) with nonnegative coordinates and fixed
positive \(c\), for example \(c=1,4\). Put \(B=\lceil N^{1/6}\rceil\).
Approximate the ratio of the smaller coordinate to the larger by
Dirichlet's theorem with denominator at most \(B\). This gives
\(0\le a,b\le B\), not both zero, with
\(|bx-ay|\le\sqrt N/B\). Consequently
\[
 X^2+DY^2=LN,\qquad X=ax+Dby,\quad Y=bx-ay,\quad
 L=a^2+Db^2\le(D+1)B^2.
\]
For each integer \(L\) through this bound, scan \(X\) downwards
from \(\lfloor\sqrt{LN}\rfloor\) while \(X\ge0\) and
\(B^2(LN-X^2)\le DN\). Check whether the difference is \(D\) times
a square. Each interval has at most
\(1+D\sqrt N/(B^2\sqrt L)\) integer positions by rationalizing
\(\sqrt{LN}-X\). Summing gives \(O_D(B^2+\sqrt N/B)\) positions.
For prime \(n\) with \(cL<n\), a hit has \(0<|Y|<n\), since \(LN\)
has odd valuation at \(n\). Then \(X/Y\bmod n\) is a root of
\(-D\). For composite inputs a nonunit denominator can expose a
factor. Finding a root alone gives no primality certificate.

To recover the representation directly, enumerate directions \(a,b\)
instead, try both signs of \(Y\), and test
\[
 x=(aX+DbY)/L,\qquad y=(bX-aY)/L
\]
for integrality. There are \(O(j)\) directions with
\(\max(a,b)=j\) and each has \(L\ge j^2\), giving the same cost bound.
The multiplier budget describes a full scan. Some inputs give early hits.

## A cover bound with arbitrary low-bit branches

Take integers \(0<x<R/2\) with \(x\equiv2\bmod4\) for \(D=3\)
or \(x\equiv0\bmod4\) for \(D=7\). More than \(R/16\) such \(x\)
exist. Each admits a 2-adic ordinate \(y_2\) because
\((n-x^2)/D\equiv1\bmod8\). Its positive real ordinate
\(y_\infty=\sqrt{(n-x^2)/D}\) may be irrational.

Use any rational polynomial \(F\) of total degree at most \(J\)
whose restriction to the ellipse is nonzero as a polynomial function.
Count a grid abscissa as covered by \(F\) when

* \(|F(x,y_\infty)|<1\), and
* for some choice of \(y_2\), \(F(x,y_2)\) is 2-integral.

Require also that \(F\) be integer-valued locally on
\(\mathbb Z_\ell^2\) at every odd prime \(\ell\).
These conditions include polynomials integer-valued on all integer
pairs satisfying the norm congruence modulo \(2^m\) inside a selected
low-bit branch, or any union of such branches. Each covered abscissa
uses a lift in the selected branches. Approximation of that lift by
integer pairs gives 2-integrality. At odd primes the Chinese remainder
theorem gives arbitrary local coordinates together with any fixed
admissible residue pair at 2. The branches can use different depths
and different choices of sign. The proof counts each polynomial once.

This extends the [fixed-progression argument](../auxiliary.md).
The bound concerns covering this whole grid. A method using stronger
side conditions, a targeted search for a single representation, or a
different way to exploit a lift can avoid that requirement.

### Choosing two sets of interpolation nodes

Reduce \(F=U(x)+yV(x)\) on the ellipse using \(Dy^2=n-x^2\).
Put \(d=\max(\deg U,1+\deg V)\) for nonconstant restrictions,
\(h=2d+1\), and \(\kappa=2400\). Of the \(M\) covered abscissas
keep a set \(S\) of at least half whose chosen \(y_2\)'s agree
modulo 4. Among closed intervals with integer endpoints and width
\(W\) counted in integer positions, maximize
\(T/W^{1/\kappa}\), where \(T\) counts points of \(S\) inside.
Taking the entire grid as a competitor shows
\[
 M\le 2T R^{1/\kappa}.
\]
Assume \(T\ge2h\), since smaller \(T\) already satisfies the bound
below. Put \(v=\lceil\log_2(2hW/T)\rceil\).

* Each residue class modulo \(2^v\) contains at most
  \(1+W/2^v\le T/h\) points. Choose \(h\) points distinct modulo \(2^v\).
* For real interpolation take \(h\) points from the same interval
  spaced by \(g=\lfloor(T-1)/(h-1)\rfloor\) ranks. A consecutive
  selected pair at distance \(H\) encloses at least \(g+1\ge T/h\)
  points, so maximality implies \(H+1\ge W/h^\kappa\).
  Hence \(H\ge W/(2h^\kappa)\).

### Denominators without both signs

For a local base point \((u,w)\) with \(u^2+Dw^2=n\), use
\[
 x(t)=\frac{(1-Dt^2)u-2Dtw}{1+Dt^2},\qquad
 y(t)=\frac{2tu+(1-Dt^2)w}{1+Dt^2}.
\]
At 2 take the base point from the chosen set. Every chosen lift has
\[
 t=(u y_2-wx)/(n+ux+Dw y_2)\in2\mathbb Z_2
\]
because \(x\equiv u,\ y_2\equiv w\bmod4\), and the denominator
is 2 modulo 4. Substitution recovers the lift. Since \(1+Dt^2\)
is a unit, distinct \(x\bmod2^v\) imply distinct \(t\bmod2^v\).

Now \(P(t)=(1+Dt^2)^d F(x(t),y(t))\) has degree at most \(2d\).
Its values on those \(h\) nodes are 2-integral. Lagrange interpolation
bounds the 2-part of every coefficient denominator by \(2^{2dv}\).
At each pole \(t^2=-1/D\) in the local algebraic closure,
\[
 P(t)=2^d(u-Dtw)^d(U_d+tV_{d-1}).
\]
The factors \(u\pm Dtw\) are units because their product is \(n\).
Combining the two pole values bounds the 2-part of the denominators
of \(U_d,V_{d-1}\) by \(2^{2dv+d+1}\).

For odd \(\ell>J\), interpolation of the original \(F\) on
\(\{0,\ldots,J\}^2\) and reduction by the unit \(D\) use only unit
denominators. At odd \(\ell\le J\), \(n\) is a unit. When
\(\ell\nmid D\), the norm represents each nonzero residue modulo
\(\ell\) by surjectivity of the finite-field norm or by splitting
the form into two linear factors. A nonzero partial derivative lifts
a solution. When \(\ell=D\), take \((\sqrt n,0)\) locally.

For either base point there are \(q\ge\ell-2\ge\ell/3\) classes of
\(t\bmod\ell\) with \(1+Dt^2\) a unit. Interpolate \(P\) at \(h\)
nodes cycling through these classes and adding \(\ell\) per cycle.
At most \(b=\lfloor2d/q\rfloor\) other nodes share a node's class.
Their differences contribute a denominator whose \(\ell\)-part
divides \(\ell^b b!\), hence divides \((6d)!\) since \(b\ell\le6d\).
At the poles, \(t\) is a unit except for \(\ell=D\), when
\(v_\ell(t)=-1/2\) costs at most \(d\) additional powers of \(D\)
in evaluating \(P\). The factors \(u\pm Dtw\) stay units in both
cases, and division by \(t\) loses no precision. The same local
points give integrality everywhere for a constant restriction if
it covers any point, so a nonzero constant cannot satisfy smallness.

Thus each nonzero leading coefficient has magnitude at least
\[
 \frac{1}{2^{2dv+d+1}D^d(6d)!}.
\]

### Real interpolation and the count

Use \(x=R(z+z^{-1})/2\) and
\(y=R(z-z^{-1})/(2i\sqrt D)\) on the unit circle. The coefficient
of \(z^{2d}\) in \(z^dF(x,y)\) is
\((R/2)^d(U_d-iV_{d-1}/\sqrt D)\). Its magnitude lies between
\[
 \frac{(R/2)^d}{\sqrt D\,2^{2dv+d+1} D^d(6d)!}
 \quad\text{and}\quad
 h\left(\frac{2R h^\kappa}{W}\right)^{2d},
\]
where the upper bound is strict by interpolation at the real nodes.
Indeed chord distances are at least the abscissa distances divided by
\(R\). Taking \(2d\)-th roots and using \(h^{1/(2d)}\le2\),
\(D^{3/4}<8\) and \((6d)!\le(6d)^{6d}\) gives
\[
 W<128\sqrt R\,(6d)^3 h^\kappa 2^v.
\]
Since \(2^v<4hW/T\), the width cancels. Hence
\(T<512\sqrt R\,(6d)^3 h^{\kappa+1}\).
Now \(6d<2^{30}\), \(h<2^{29}\), \(R^{1/\kappa}<2^{69207}\),
so \(M<2^{138936}\sqrt R\). Dividing the grid size by this bound
gives more than \(\sqrt R/2^{138940}>2^{82909269}\) distinct
polynomials.

## Checks

A direct scan and Euler's criterion agreed for all 753 primes
\(4096<n<65536,\ n\equiv7\bmod24\), for each choice of \(D\).
For \(c=1,4\) the direction search recovered a root on all 2,248
represented cases. Separate controls verified the rational
parameterization at 762 lifted points, valuation differences on
23,814 pairs, both node choices on a clustered grid and the target
bounds from the sieve parameters.

[Verification](root_conic.py) · [Recorded results](root_conic.json)
