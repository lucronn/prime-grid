# Full midpoint coverage and constant signs on a coset

## Protocol · December 21, 2026

For \(p=M^2+1\) prime, \(4\mid M\), put \(r=M/2\),
\(D=(p-1)/2=2r^2,\ H=\mu_r,\ Z=\mu_M\setminus H\).
Write \(\chi\) for the quadratic character and
\(f(y)=\chi(1-y)\). Test whether \(f\) can have a
constant nonzero sign throughout a multiplicative coset
of H other than H and Z. Such a coset with positive sign
would be necessary for a missing value in the
[earlier branch map](gfn_cm_shift_signs.md).

* Use a polynomial with high multiplicity on one part of
  a complete bipartite graph of square differences. First
  prove full coverage for both actual branches. Then test
  the equality case using reciprocal cosets. For opposite
  signs at reciprocal cosets compare the first two terms
  after the leading term of the derivative at an assumed
  extremal coset. Exploratory complex arithmetic suggested
  only \(z=M-2\) or its inverse and a subsequent obstruction
  with numerator \(-31+233M\). Require exact rational
  verification modulo \(M^2+1\), an independent derivation,
  and finite-field controls before using this calculation.
* For all prime fields through M=1200 use individual
  coset representatives with direct early termination on
  both signs. Count exceptions, including the small M=4
  boundary. On the smallest fields check the derivative
  expansion directly with binomial coefficients and enforce
  the coefficient symmetry even when no constant coset
  exists. Test any actual constant coset with the applicable
  formula. A contradiction from one coefficient is adequate.
  Do not infer any candidate pruning from a failure of
  these particular sign rules.

## Every midpoint value is attained

The two branches require \(\chi(x)=-1\) and
\(\chi(x-1)=-\chi(x+1)=\eta\). Each maps under
\(x\mapsto x^M\) onto **all of Z**. To see this, fix
\(z\in Z\). The r roots of \(y^r=z\) form a coset Y
of H. They exist by cyclicity, since \(z^{4r}=1\).
Each has \(y^{r^2}=-1\), so is a square with nonsquare
square roots. Negating either square root interchanges
the two signs at its neighbors if \(f(y)=-1\), as
\(\chi(-1)=1\). Thus a missing z requires \(f(Y)=+1\).
Inversion gives \(f(Y^{-1})=+1\) as well.

Use the Vandermonde argument behind the Hanson–Petridis
clique bound. For n distinct nodes \(A\subset\mathbb F_p\)
take \(c_a=1/\prod_{b\in A\setminus\{a\}}(a-b)\).
Lagrange interpolation gives
\(\sum c_a a^j=[j=n-1]\) for \(0\le j<n\).
For \(n\ge2,\ D+n-1<p\), put
\[
 L_A(X)=\sum_{a\in A} c_a(X-a)^{D+n-1}.
\]
Its degree is D with nonzero coefficient
\((-1)^{n-1}\binom{D+n-1}{n-1}\). If a point b outside
A has \(\chi(b-a)=\epsilon\) for every a, then
\(L_A(X)-\epsilon(-1)^{n-1}\) has a zero of order at
least n there. In its Taylor expansion at b, peel off
\((b-a)^D=\epsilon\) for orders zero through \(n-1\).
The remaining sums are moments of degrees \(n-1\)
through zero, giving the stated value and n−1 zeros.
For b in A with all off-diagonal signs equal one, the
same calculation gives multiplicity at least \(n-1\)
since the remaining powers are then positive. Thus a
clique of size n obeys \(n(n-1)\le D\).

Now use \(A=H\cup\{0\}\). The two cosets Y and its
inverse are disjoint, since \(z\ne\pm1\), and both
are disjoint from A. All cross differences would be
squares since \(y-h=-h(1-y/h)\) and every element
of Y and H is a square. This requires
\((r+1)2r\le D=2r^2\), a contradiction. The same
argument includes M=4. This removes a support assumption
from **every** sign test in z on these branches.

## No external coset has either constant sign for M ≥ 8

Suppose \(f=\epsilon\) on \(yH\) with \(y\notin\mu_M\).
Set \(z=y^r,\ z\ne\pm1,\ N=D+r-1\) in this proof.
At the points of \(yH\), all differences from H have
sign \(\epsilon\). At \(y^{-1}H\) the sign is
\(\epsilon\chi(y)\). With \(A=H,\ c_h=h/r\), write
\[
 L_H(X)=P(X^r),\qquad
 P(T)=-\sum_{j=0}^{2r}\binom N{rj}T^j.
\]
The identity follows by summing powers over H, since
r is even. In particular \(P_1/P_{2r}=D/r=2r\),
where subscripts denote coefficients.

If y is a square, the two signs agree. The polynomial
\(P(T)+\epsilon\) must be proportional to
\((T^2-(z+z^{-1})T+1)^r\) by the two root
multiplicities. Comparing the same two coefficients
gives \(2r=-r(z+z^{-1})\), impossible since \(z\ne-1\).

### Opposite signs

Even when y is a nonsquare, \(P'\) vanishes to order
at least \(r-1\) at both z and its inverse. Its degree
is \(2r-1\), and its constant and leading coefficients
agree by the same ratio. Thus for a nonzero K,
\[
 P'(T)=K(T+1)(T-z)^{r-1}(T-z^{-1})^{r-1}.
\]
Compare the terms at \(X=y(1+t)\). Divide the derivative
of \(L_H(y(1+t))\) with respect to t by \(t^{r-1}\)
and normalize its constant term to one. This is valid
since \(z\ne\pm1\). With \(W=(1+t)^r\), the factorization
gives the resulting polynomial as
\[
 Q(t)=(1+t)^{r-1}\frac{zW+1}{z+1}
 \left(\frac{W-1}{rt}\right)^{r-1}
 \left(\frac{zW-z^{-1}}{z-z^{-1}}\right)^{r-1}.
\]
For the direct expression note that
\(\sum_{h\in H}(h/r)/(X-h)=1/(X^r-1)\).
In the expansion of \(L_H\) about y, the term of
order \(r+j\) uses
\((y-h)^{D-1-j}=\epsilon/(y-h)^{1+j}\).
Consequently for \(j=0,1,2\),
\[
 [t^j]Q=\frac{r+j}{r}
  \frac{\binom N{r+j}}{\binom N r}
  (-1)^j [t^j]\frac{z-1}{zW-1}.
\]
In particular put \(c=z/(z-1)\). The direct values of
\(Q'(0),Q''(0)\) are respectively
\[
 (D-1)c,\qquad
 \frac{(D-1)(D-2)}{r+1}\big(2r c^2-(r-1)c\big).
\]
The product gives first derivative
\((r^2-1)/2+rz/(z+1)+r(r-1)z^2/(z^2-1)\).
Equating the slopes and using \(4r^2=-1\bmod p\)
requires
\[
 5(z^2+1)+(12-8r)z=0 .
\]
Its roots are \(M-2\) and \((-M-2)/5=(M-2)^{-1}\).

At either root the **second** derivative from the
product minus the direct one is
\[
                  \frac{-31+233M}{300}.
\]
The [exact expansion](gfn_cm_cosets.py) multiplies
the four factors as normalized derivative pairs in
\(\mathbb Q[i]\) with \(M=i\). All denominators are
units at the primes in question. In particular
the norms of \(M-2\), \(M-2\pm1\) and \(M+2\)
have prime factors only two or five. The product
derivative rule for pairs is
\((a,b)(c,d)=(a+c,b+2ac+d)\). Independent rational
arithmetic using logarithmic derivatives gave the
same discrepancy at both roots. For it to vanish,
p must divide \(31^2+233^2=55\,250=2\cdot5^3\cdot13\cdot17\).
This is impossible for \(M\ge8\). The smaller case
\(M=4,\ p=17\) really has the two opposite constant
cosets, represented by \(y=3,11\).

## Scope and measurements

The [replay](gfn_cm_cosets.py) enumerated 70 prime
fields through M=1200. Of 37,080 external square cosets
and 37,220 nonsquare cosets, the only two constant
examples were those at 17. The uncompressed polynomial
agreed with the compressed formula and its derivative
symmetry in the six fields through M=40. Direct Taylor
checks passed at both boundary examples. The result
allows no constant single shift \(\chi(z-a)\) with
\(a\notin\mu_M\cup\{0\}\), by rescaling Z. The two
internal cosets and paired products need separate
arguments. No composite or candidate is excluded.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_cosets.py
~~~

One low-priority M4 run took .26 CPU / .27 wall seconds,
peak RSS 53,395,456 bytes. The preliminary algebra and
library checks used .18 CPU seconds. No GPU or cloud use.
