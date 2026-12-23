# Computing an octic divisor row without supplied components

For \(M=F(-4)F(4)=3568939791361\), the [replay](grid_octic_theta.py)
used only the [octic polynomial](grid_octic.md) and the two inputs.
It computed the following nonzero entries of the [integer row](grid_octic_mask.md)
at \(H=10\), with the representative convention below.

| Residue | 1 | 7 | 103 | 439 | 721 | 1585 | 1879 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Divisors | 4 | 2 | 2 | 2 | 2 | 2 | 2 |

The minimum 2-adic valuation is one, agreeing with the one prime
\(F(4)=1062913\). The calculation used 32,769 pairs of residue
classes. Its cost grows as the square root of the **product** in this
regime. Even one prize-size label requires over \(2^{166096401}\)
classes before pairing in this implementation.

## One theta quotient per pair

Every divisor of the product is 1 or 7 modulo 48. For \(K\ge H\ge4\)
put \(B=3\cdot 2^K\). Use each \(0<c<B\) in these two classes.
Modulo \(2^K\), its negative is 15 or 9 modulo 16 and hence excluded.
The coordinate modulo three is always one. Consequently these classes
are unique representatives for every possible occupied bin of the
[ordinary row up to sign](grid_octic_row.md). Reduce them modulo
\(3\cdot2^H\) to combine finer bins.

Take \(0<d<B\) with \(d=Mc^{-1}\bmod B\), also 1 or 7 modulo 48.
Complementation interchanges the bins \(c,d\). Their common count is
the coefficient at \(s=(M-cd)/B\) of
\[
 \left(\sum_{i,j\ge0}-\sum_{i,j<0}\right)z^{Bij+di+cj}
 = E(Q)^3\frac{\theta_Q(xy)}{\theta_Q(x)\theta_Q(y)},
 \quad Q=z^B,\quad x=z^d,\quad y=z^c.
\]
Indeed the target equation is \((Bi+c)(Bj+d)=M\). The negative
quadrant contributes zero there, since \( -(Bi+c)\) would be a
positive divisor congruent to \(-c\bmod48\). The integer formula
includes shared factors and repetitions.

Here \(E(Q)=\prod_{m\ge1}(1-Q^m)\). The Jacobi expansions are
\[
 \theta_Q(x)=\sum_{j\in\mathbb Z}(-1)^jQ^{j(j-1)/2}x^j,\qquad
 E(Q)^3=\sum_{j\ge0}(-1)^j(2j+1)Q^{j(j+1)/2}.
\]
For the quotient identity, sum over \(j\) first, obtaining
\(\sum_{i\in\mathbb Z} x^i/(1-yQ^i)\) for \(|Q|<|x|,|y|<1\).
Both sides transform by \(x^{-1}\) under \(y\mapsto Qy\).
Their simple poles at one have residue \(-1\) by the Jacobi product
\(\theta'_Q(1)=-E(Q)^3\), and the transformation matches every
other pole. The difference is holomorphic on the punctured plane in
\(y\). Its Laurent coefficients vanish since \(Q^j\ne x^{-1}\).

## A bounded expansion in finer classes

If \(c+d>B\), use \(\theta_Q(Qw)=-w^{-1}\theta_Q(w)\) to replace
the numerator offset by \(c+d-B\), reverse the sign and add \(c+d-B\)
to \(s\). Equality \(c+d=B\) is impossible modulo three. In either
case \(s\le M/B\). Negative indices give zero.

Choose the smallest \(K\ge H\) with \(2M<3B^2\), so \(s<3B/2\).
With \(u=\min(c,B-c)\), the denominator through degree \(s\) is
\[
 \theta_Q(z^c)=(1-z^u)(1-A_u),\qquad
 A_u=z^{B-u}+z^B+z^{B+u}.
\]
The next omitted theta term starts at \(3B-2u\ge2B\). Since
\(A_u^3\) starts at or above \(3B/2\), use \(1+A_u+A_u^2\) for the
second inverse. Do the same for \(v=\min(d,B-d)\). The remaining
geometric coefficient at \(r\) counts \(ui+vj=r\) for \(i,j\ge0\).
If \(\gcd(u,v)\) divides \(r\), divide all three by that gcd, find
\(i_0=ru^{-1}\bmod v\), and return
\(1+\lfloor(r-ui_0)/(uv)\rfloor\). Otherwise return zero.

## Work and checks

For a single full-size input \(M>2^T\) with \(T=8R+220=332192812\).
At \(K=H=110730992\) the \(2^{H-3}\) possible classes give
\(2^{H-4}+1\) pairs including two fixed points, since \(M=1\bmod B\)
and only two square roots of one qualify. Even the denominator
\(\theta_Q(z)\) at \(c=d=1\) has at least \(2^{55365412}\) positive
indices within range. Indeed \(Bj(j-1)/2+j\le Bj^2\) and
\((Bj)^2<M\) for \(j\le2^{T/2-H-2}\).

The bounded expansion trades length for more classes. For \(n\) labels
the condition \(2M<27\cdot2^{2K}\) implies \(nT<2K+4\). Thus the loop
visits at least \(2^{K-4}\) pairs, at least \(2^{166096401}\) for one
label and \(2^{1008603649697989}\) for all 6,072,399. These bounds
apply to the explicit class loop. A way to combine the coefficients
before visiting the classes remains open.

The replay computed 13 rows, then checked every bin independently by
direct divisor scans. Five rows also agreed with ordinary power series
division at the original precision. The [earlier controls](grid_octic_weighted.md)
at \(t=4,-24,32\) reproduced prime counts 1, 0, 1. The pair
\(t=-2,4\) gave two primes. The pair \(t=-4,2\) contains two composites
sharing a factor. At \(H=5\) its four counts were all six, giving a
false prime indication, while \(H=10\) gave the correct zero. The
production [gap and degree conditions](grid_octic_row.md) matter
for decoding. They are independent of the theta identity.
One low-priority thread took 2.57 CPU seconds including the checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_theta.py
~~~
