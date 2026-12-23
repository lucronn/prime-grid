# A limit on polynomial searches for the two-square representations

For any of the 8,697,880 original sieve survivors put
\(X=2^{332192752}\), \(A=5^{24}\), \(N=1+AXu\), \(R=\sqrt N\),
\(L=6AX\) and \(J=2^{27}\). Consider trying to find the primitive
representations of \(N=x^2+y^2\) by turning congruences into exact
polynomial equations, as in small-root methods. For example, if
\(f=x^2+y^2-(1+AX)\), a polynomial from the ideal \((L,f)^h\)
divided by \(L^h\) takes integer values on every solution of
\(f=0\bmod L\). Where its absolute value is less than 1, it must
vanish at each integer solution.

Suppose each auxiliary polynomial \(Q\) has rational coefficients, total
degree at most \(J\), and takes integer values on all integer pairs with
\(x=25\bmod960\) and \(x^2+y^2=N\bmod L\). Allow a different polynomial
for each region. To cover the grid below by the smallness condition
\(\lvert Q(x,\sqrt{N-x^2})\rvert<1\), with \(Q\) nonzero on the circle
as a polynomial function, requires **more than \(2^{83,048,131}\)
polynomials**. The grid contains locally admissible abscissas, including
ones for which the real ordinate is irrational. This rules out covering those
points by such polynomial estimates. It leaves room for stronger preliminary
restrictions, direct parity cancellation and algorithms that use other
information.

## Grid and integer values

Take \(0<x<R/2\), \(x=25\bmod960\), \(\gcd(x,N)=1\). There are more
than \(R/4096\) such integers. Before the gcd restriction their count is
at least \(R/1920-1\). Each prime divisor of \(N\) exceeds \(J\) and
removes at most \(R/(1920J)+1\) values. There are fewer than
\(332192838/27\) prime divisors, counting multiplicity. Also
\(R>2^{166096406}\) since \(u\ge61\).

For every integer \(x=25\bmod960\), \(N-x^2=16\bmod128\).
Dividing by 16 leaves a unit congruent to 1 modulo 8, hence a square
to every 2-adic precision. The difference is 1 modulo both 3 and 5.
The two signs of the ordinate therefore lift to arbitrary powers of
\(L\), with 2-adic valuation 2 and unit residues at 3 and 5.

On the circle reduce \(Q\) to \(U(x)+yV(x)\) via \(y^2=N-x^2\).
Write \(d=\max(\deg U,1+\deg V)\), ignoring absent terms. If the
restriction is constant, it is an integer. To see this at 2, 3 and 5,
lift a grid ordinate past the precision of every denominator in the
reduction. At other primes the CRT makes the original \(Q\)
integer-valued locally on all integer pairs. The interpolation argument
below gives integrality of the constant there too. A constant gives no
new restriction.

## Denominators of the leading coefficients

Let \(d\ge1\). For \(p=2,3,5\) use both signs of a lifted ordinate,
adding and subtracting the two values. This makes \(8U(x)\) and
\(8V(x)\) integral at \(p\) for every \(x=25\bmod960\). Taking forward
differences on this progression shows the corresponding part of the
denominator of either leading coefficient divides
\(8\cdot960^d(d!)_{\{2,3,5\}}\), where the last factor keeps just
the indicated primes. Its factorial part is at most
\((2\sqrt3\,5^{1/4})^d < 6^d\), by summing the valuations of \(d!\).

For any \(p\ge7\), prescribe arbitrary integer coordinates to arbitrary
precision at \(p\), together with a fixed admissible pair modulo
\(\operatorname{lcm}(960,L)\), by CRT. Hence \(Q\) takes \(p\)-integral
values on all integer pairs. For \(p>J\), interpolation on
\(\{0,\ldots,J\}^2\) uses only unit denominators, so all coefficients
of \(Q,U,V\) are integral at \(p\).

For \(7\le p\le J\) we have \(p\nmid N\). There are
\(p-\chi_p(-1)\) solutions of \(x^2+y^2=N\bmod p\), by counting
\(x^2-t^2=N\) through \((x-t)(x+t)=N\) and using the quadratic
character \(\chi_p\). Discarding at most two solutions with \(y=0\)
gives at least \(h\ge(p-3)/2\ge p/4\) distinct good classes of \(x\).
Both signs of \(y\) lift at each such \(x\) since \(2y\) is a unit.
Thus both \(U(x)\) and \(V(x)\) are integral at \(p\) on these classes.

Choose \(d+1\) nodes by cycling through the \(h\) classes, adding
\(p\) on each new cycle. In a Lagrange denominator at most
\(b=\lfloor d/h\rfloor\) other nodes have the same class. Their
differences have \(p\)-part dividing \(p^b b!\), since the nodes
within a class are consecutive multiples of \(p\) apart. Now
\(b\le\lfloor4d/p\rfloor\), so this \(p\)-part divides \((4d)!\).
Together these bounds show that a nonzero leading coefficient of \(U\)
or \(V\) has absolute value at least
\[
 \frac{1}{8\,(960\cdot6)^d(4d)!}.
\]

## How much of the grid can a single polynomial cover?

On the unit circle put \(x=R(z+z^{-1})/2\) and
\(y=R(z-z^{-1})/(2i)\). The coefficient of \(z^{2d}\) in
\(z^dQ(x,y)\) equals
\((R/2)^d(U_d-iV_{d-1})\). At least one real coefficient is nonzero,
so the magnitude is at least \((R/11520)^d/(8(4d)!)\).

If \(s\ge2d+1\) grid values satisfy the smallness test, order them by
\(x\). Choose \(2d+1\) nodes spaced by \(g=\lfloor(s-1)/(2d)\rfloor\)
ranks. The complex chord between nodes \(i,j\) is at least
\(960g|i-j|/R\), using their real coordinates alone. Interpolating the
polynomial in \(z\), with magnitude below one at each node, gives
\[
 \frac{(R/11520)^d}{8(4d)!}
 < \frac{(2R/(960g))^{2d}}{(2d)!}.
\]
Using \(n!\ge(n/e)^n\), \((4d)!\le(4d)^{4d}\), and
\(2e\sqrt{8\cdot11520}/960<2\), this implies
\(2dg<2(4d)^2\sqrt R\). Thus even counting rounding of the node spacing,
\(s<2d+1+2(4d)^2\sqrt R<2^{60}\sqrt R\).
The same bound holds for smaller sets of points. Dividing the grid size
by this last bound gives more than \(\sqrt R/2^{72}>2^{83048131}\)
polynomials. In the common case with denominators supported on 2, 3 and
5 only, the factorial \((4d)!\) can be dropped throughout.

[Arithmetic checks](grid.py) · [Recorded checks](grid.json)
