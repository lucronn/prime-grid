# Even sections of the shifted Riesel representation series

Work in \(\mathbb F_2((q))\). Define
\[
 \Delta(q)=\sum_{n>0,\ n\ {\rm odd}}q^{n^2},\quad
 x=\Delta(q),\quad y=\Delta(q^3),\quad z=x+y,\quad F=x^4y.
\]
Let \(U\) keep even coefficients and halve their indices. For \(m\ge3\),
\([q^k]U^m(qF)\) counts, modulo two, positive representations
\(2^m k-1=4u^2+3v^2\) with \(u,v\) odd. At \(2^m k-1\equiv7\bmod24\)
the congruence already forces these two parities.

The unshifted series is a low-degree polynomial in a single Lambert
series \(s\). The shifted sections \(U^m(qF)\) are linearly independent
and transcendental over \(\mathbb F_2(s)\). Two specific dyadic
coefficients also give a finite lower bound for a polynomial replacement.

## The coordinate and the shift

Set
\[
 s=\sum_{\substack{d>0\\(d,6)=1}}\frac{q^d}{1+q^d}.
\]
Its coefficient at \(n>0\) is one exactly when the part of \(n\)
coprime to 6 is a square, by divisor pairing. Thus \(Us=s\).
The odd part of \(s\) is \(z\), since the exponent of 3 in an odd
integer is either even or odd. It follows that \(s+s^2=z\).

The [cubic modular identity](../class-select/proof.md) gives \(xy=z^4\).
Hence \(y/z\) solves \(T^2+T=z^2\) with zero constant term, so \(y/z=s^2\).
This yields
\[
 x=s(1+s)^3,\qquad y=s^3(1+s),\qquad F=s^7(1+s)^{13}.
\]
In particular \(\mathbb F_2(s)=\mathbb F_2(x,y)\), since \(s=z+y/z\).

For the [shifted Lambert tower](../tower.md), put
\(Y_\infty^2=(q+q^{-1})x\). Then
\[
 \boxed{U^m(qF)=U^{m-1}(Y_\infty x z^2)\qquad(m\ge2).}
\]
Indeed \(q^{-1}F\) is supported at \(6\bmod8\), so it disappears after two
sections. Replace \(q\) by \(q+q^{-1}\) in the product with \(F\), then
use \(F/x=x^2z^4\) and \(U(g^2)=g\).

## Separating the sections by congruences

Two facts suffice to force the representation bit.

* If \(p\equiv7\bmod24\) is prime, the bit is one. The prime splits in
  the Euclidean ring \(\mathbb Z[\omega]\), \(\omega^2+\omega+1=0\).
  Each of the two prime ideals over \(p\) has six generators, of which
  exactly two are \(1\bmod2\), since the units map onto
  \(\mathbb F_4^\times\). These are precisely the generators in
  \(\mathbb Z[\sqrt{-3}]\) of this odd norm. Thus there are four signed
  pairs of norm \(p=X^2+3v^2\). Neither coordinate vanishes. Reduction
  modulo 8 gives \(v\) odd and \(X=2u\) with \(u\) odd, yielding exactly
  one positive pair.
* If an odd prime \(\ell\equiv2\bmod3\) divides the input exactly once,
  the bit is zero. The polynomial \(T^2+T+1\) has no root modulo \(\ell\),
  so its discriminant \(-3\) is a nonsquare. A representation would
  force \(\ell\mid u,v\) and hence a second power of \(\ell\).

Take any finite nonempty set of distinct \(j\ge3\) and select one
\(j_0\). For each remaining \(j\) choose a distinct odd prime
\(\ell_j\equiv2\bmod3\) avoiding the factors of \(2^{|j-j_0|}-1\).
By the Chinese remainder theorem impose
\[
 k\equiv1\bmod2,\qquad 2^{j_0}k-1\equiv1\bmod3,\qquad
 2^jk-1\equiv\ell_j\bmod\ell_j^2\quad(j\ne j_0).
\]
The progression for \(2^{j_0}k-1\) has modulus
\(2^{j_0}\cdot6\prod\ell_j^2\) and is coprime to that modulus.
Indeed its residue at each \(\ell_j\) is \(2^{j_0-j}-1\ne0\), interpreting
negative powers by inversion. Dirichlet's theorem supplies a prime in
this progression, necessarily \(7\bmod24\). At the corresponding
coefficient \(k\) the selected section has bit one and every other
section has bit zero. This proves linear independence over \(\mathbb F_2\).

## Algebraic series have a finite section space in this coordinate

For any integer \(i\),
\[
 U(s^i)=s^{\lceil i/2\rceil},\qquad
 U((1+s)^i)=(1+s)^{\lceil i/2\rceil}.
\]
This follows from \(U(g^2 h)=g\,U(h)\) and \(Us=s\).

Suppose \(f\in\mathbb F_2((q))\) is algebraic over \(\mathbb F_2(s)\).
Put \(K=\mathbb F_2(s,f)\) and choose a basis \(e_i\) over
\(\mathbb F_2(s)\). The \(e_i^2\) are also a basis. Indeed they are
independent over \(\mathbb F_2(s^2)\) by squaring. A dependence over
\(\mathbb F_2(s)\) splits into two such dependences by writing each
coefficient as \(a^2+s b^2\), since \(s\) has \(q\)-valuation one
and cannot be a square in \(K\).

With a common nonzero polynomial \(D(s)\), write
\[
 f=\sum_i\frac{b_i(s)}{D(s)}e_i,\qquad
 e_i=\sum_j\frac{C_{ij}(s)}{D(s)}e_j^2 .
\]
Choose \(H\) bounding the degrees of all \(b_i,C_{ij}\).
The finite-dimensional binary space of
\(g=\sum_i p_i(s)e_i/D(s)\) with \(\deg p_i\le H\) contains \(f\)
and is stable under \(U\). In fact
\[
 Ug=\sum_j\frac{e_j}{D(s)}\, U\!\left(\sum_i p_i(s)C_{ij}(s)\right).
\]
The inner polynomial has degree at most \(2H\) before the section and
at most \(H\) afterward. Thus the iterates of an algebraic series span
a finite-dimensional space. The independence proved above contradicts
this for \(qF\) and for each \(U^m(qF)\), since every tail contains
arbitrarily large independent sets.

## A finite degree obstruction

Let \(r=136279841\). Use the published primality of
[GIMPS \(M_{136279841}\)](https://www.mersenne.org/primes/?press=M136279841)
as an external premise. This prime is \(7\bmod24\), while
\(2^{r+3}-1\equiv15\bmod25\) has exactly one factor of 5. Therefore
\[
 [q^{2^r}]qF=1,\qquad [q^{2^{r+3}}]qF=0.
\]
Every polynomial \(P(s)\) of degree at most \(2^r\) satisfies
\(U^rP=a+bs\), fixed by further sections. Its two coefficients above
must agree. Matching both requires degree **greater than \(2^{136279841}\)**
in \(s\), or total degree greater than \(2^{136279839}\) for a polynomial
in \(x,y\). The same stabilization applies to a rational function with
poles only at \(0,1,\infty\) in the \(s\)-coordinate if the polynomial
part has degree at most \(2^r\) and both finite pole orders are below
\(2^r\). Partial fractions reduce this to the negative powers above.

These bounds concern exact sections or replacements matching the two
specified coefficients. Sparse high powers can be inexpensive, and
an algorithm targeting individual coefficients could bypass both
obstructions. The CRT construction allows arbitrarily large multipliers
\(k\) and gives no density estimate for a bounded prize-size search.

## Reproduction

Run **check.py** with Python 3.10 or later and compare **result.json**.
The script checks 16,384 coefficients using separate Lambert and quadratic
series, 64 monomial sections and the shift formula. For shifts 3 through 6
it constructs four CRT witnesses, proves the four target primes by trial
division and counts all 16 representation bits directly. They form the
identity matrix. For the large dyadic example it checks only the two
modular residues.

~~~sh
rtk proxy nice -n 19 python3 -B check.py
~~~
