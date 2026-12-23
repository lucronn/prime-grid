# Frobenius addition with two short powers

A proposed fast rejection test replaces two long modular powers by
small powers and bit shifts. It detects the composite 2,047. For the
[December 20 cohort](grid_inspector.md), **every possible pair through
order 16 passes on all 2,329,787 candidates**. Allowing each order to
reach 91 could reject at most **84,183 candidates**, even if finding
every usable pair were free. This leaves at least 1,948,437 of the
[2,032,620 fixed selection](grid_inspector_mersenne_budget.md) to
test by other means. The calculation assumes the recorded trial
depths. The bounds apply to rejection by this identity.

[Offline replay](grid_inspector_mersenne_twoshifts.py) · [Many terms with one root of unity](grid_inspector_mersenne_galois.md) · [Related lifted products](grid_census_products.md) · [Signed binomial tests](grid_inspector_mersenne_sparsebinom.md)

## Short powers

Set \(M=2^p-1\) for a prime exponent p. Work in any commutative unital
algebra free of finite positive rank over \(\mathbb Z/M\). Find
\[
 x+y=1,\qquad x^\ell=2^a,\quad y^m=2^b.
\]
For prime M, Frobenius implies \(x^M+y^M=1\). Check this identity with
\[
 x^M=2^{a\lfloor M/\ell\rfloor\bmod p}\,x^{M\bmod\ell}
\]
and similarly for y. Computing M modulo \(p\ell\) supplies both small
exponents. A discrepancy certifies compositeness. The same test covers
additions with unit output z when dividing both inputs by z gives
such a pair.

For \(p=11\), take \(x=43,\ y=-42,\ \ell=8,\ m=4,\ a=9,\ b=8\).
The residual is 1,058 modulo 2,047. Among residues with both orders
through 16 coprime to p, 12 of 15 pairs reject at this exponent.
All 122 pairs at the prime controls \(p=5,7,13,17\) pass.

## The only possible scales

Assume \(p\ge332192831,\ \ell m=n\le8357\). Write
\(\rho=2^{(p+1)/2}\) modulo M, so \(\rho^2=2\). For every such
pair there is a row of the following table with
\[
 x=(u/w)U,\quad y=(v/w)V,\quad U^\ell=V^m=1,\qquad
 d_0\mid\ell,\quad e_0\mid m.
\]
In the algebra use \(T=\rho\). Over the complex numbers use
\(T=\sqrt2\). The last column gives the orders of the complex roots
of unity \(\xi,\eta\) solving \(w=u\xi+v\eta\).

| \((w,u,v)\) | \((d_0,e_0)\) |
|---|---|
| \((1,1,1)\) | \((6,6)\) |
| \((T,1,1)\) | \((8,8)\) |
| \((1,T,1)\) | \((8,4)\) |
| \((1,1,T)\) | \((4,8)\) |
| \((2,1,1)\) | \((1,1)\) |
| \((1,2,1)\) | \((1,2)\) |
| \((1,1,2)\) | \((2,1)\) |

To prove this, form the integral resultant
\[
 R(A,B)=\operatorname{Res}_Z(Z^\ell-A,(1-Z)^m-B)
       =\prod_{\xi^\ell=\eta^m=1}(1-A^{1/\ell}\xi-B^{1/m}\eta).
\]
A common root in the algebra gives \(R(2^a,2^b)=0\bmod M\) by the
Bézout identity and faithful scalar action. Expanding the product
shows that the absolute coefficient sum is at most \(3^n\) and that
all monomial indices satisfy \(i/m+j/\ell\le1\).

Set \(g=\lceil\log_2(3^{n+1})\rceil\). At \(n=8357\) we have
\(3ng=332140608<p\). Fold each exponent \(ia+jb\) modulo p.
The resulting sum is an integer multiple of M of absolute multiplier
at most \(3^n\). Subtract the multiple by appending terms at exponents
0 and p. Split the resulting exact zero sum at every consecutive
gap larger than g. Each lower part is divisible by the next power of
two and smaller than it in absolute value, so each block sums to zero.

For adjacent terms in a block, prescribe the same exponent difference
on replacing a,b by rational \(a',b'\) and dropping all multiples of p.
The coefficient rows are differences of indices in the triangle,
including the origin for appended terms. The right sides have magnitude
at most g. Scaling the two axes by \(1/m,1/\ell\) puts every row in
the difference hexagon of the standard simplex. Its vertices are
\(\pm(1,0),\pm(0,1),\pm(1,-1)\), so every two-row determinant has
magnitude at most n before scaling. Each augmented three-row determinant
is divisible by p and bounded by \(3ng<p\), hence zero. In rank one
the analogous two-row bound is \(2ng\). Rank zero is immediate.
Thus a rational lift exists with denominators coprime to p and the
prescribed residues, by solving a nonsingular minor and keeping free
coordinates at the original integers.

Each block still sums to zero after replacing the folded exponents
by the lifted ones. The two appended terms cancel at exponent zero.
Consequently \(R(2^{a'},2^{b'})=0\) over the reals, so
\[
             1=2^{a'/\ell}\xi+2^{b'/m}\eta .
\]
Of the three 2-adic valuations at least two equal the minimum.
Divide through by that power of two. The remaining scale \(2^s\),
\(s\ge0\) rational, is a sum or difference of two roots of unity
times a root of unity. It lies in a cyclotomic field. Every conjugate
of this real element is real since complex conjugation is central.
If s has reduced denominator h, then \(2^s\) generates
\(\mathbb Q(2^{1/h})\) by Bézout. Eisenstein at two forces \(h\le2\)
since larger h gives nonreal conjugates. The triangle inequality
gives \(s\le1\). This leaves precisely the seven rows above.
The orders follow by taking absolute values in each triangle.
Reducing the exponents modulo p gives the asserted U and V.

## Where a discrepancy can occur

For a fixed row, take all \(\ell\)-th and m-th roots of unity and
both signs of T when present. Multiply all **nonzero** values
\(w-u\xi-v\eta\). This is a nonzero integer, by Galois invariance
and integrality. At least one term is omitted and each absolute value
is at most four. Thus its binary length is at most \(4\ell m\).

Here is why that small integer covers all exceptions, even for repeated
prime factors of M. For any \(q^f\parallel M\), two has order p
modulo q, so \(q>2p\). Extend the scalars modulo \(q^f\) by adjoining
a primitive root of order \(\operatorname{lcm}(8,\ell,m)\) with its
cyclotomic polynomial. This extension is free and faithful. The
roots of each relevant order have unit pairwise differences because
q does not divide the order. Split U and V into root pairs by
the corresponding polynomial idempotents. Also split the two choices
of \(\rho=\pm(\zeta_8+\zeta_8^{-1})\), using the fact that the
difference between these square roots is a unit.

On a component corresponding to a complex zero, the cyclotomic
automorphism sending roots of unity to their M-th powers fixes
\(\sqrt2\) since \(M=-1\bmod8\). Also \(\rho^M=\rho\) modulo M
by Fermat's theorem at p. The complex identity therefore gives the
required addition on that component. Any failure entails a nonzero
idempotent on which one of the other complex terms vanishes after
specialization. The integer product annihilates the idempotent.
A nonzero idempotent in the extended free module has a unit coordinate
because the ideal generated by q is nilpotent. Hence the full
\(q^f\) divides that integer. In particular a failure cannot have
a unit residual throughout M.

## Counting exceptions across every pair at once

Group the roots by their actual orders d and e. By swapping x,y
one may take \(d\le e\). If the allowed cap is K, the row is
possible only for
\[
 \operatorname{lcm}(d,d_0)\le K,\quad
 \operatorname{lcm}(e,e_0)\le K .
\]
For each such choice form the same product restricted to primitive
roots of those orders. If there are any complex zeros then
\((d,e)=(d_0,e_0)\). In these five cases with \(d\le e\), the
nonzero terms have total product of magnitude at most
\(2^{4\varphi(d)\varphi(e)}\le2^{64}\). They cannot support an
exception after trial screening through 76 bits.

For all other pairs the product is the resultant of \(\Phi_d(X)\)
against \(v^{\varphi(e)}\Phi_e((w-uX)/v)\), using the product over
the two signs of T if present. Keep the absolute odd part once per
distinct value D. Every possible exception requires a prime above
\(2^{76}\) dividing a D. Such a prime divides at most one candidate
because the order of two recovers p. A value D thus covers at most
\(\lfloor\log_2(D)/76\rfloor\) candidates.

| K | Distinct values above \(2^{76}\) | Sum of bounds | Bound after archive check |
|---:|---:|---:|---:|
| 16 | 12 | 13 | 0 |
| 20 | 56 | 71 | 58 |
| 24 | 135 | 190 | 177 |
| 32 | 481 | 909 | 896 |
| 48 | 1,864 | 5,668 | 5,655 |
| 64 | 4,092 | 19,739 | 19,726 |
| 91 | 9,747 | 84,196 | 84,183 |

Multiply the twelve values at cap 16 to get a **1,183-bit** modulus.
The replay computes the product of all 2,329,787 Mersenne candidates
modulo this modulus, advancing powers of two by consecutive exponent
differences. The residue is coprime to the modulus, ruling out all
twelve values for every cap. This removes 13 from the summed bounds.
All other rows are ceilings on possible eliminations. They supply
no observed additional rejections. The same result applies to a
calculation that checks many additions individually when each pair
satisfies the power conditions.

## Replay checks

For \(p=127,131\), enumeration of all rotations for orders through
four satisfying the lift inequality gave 266,320 resultant comparisons.
The 28 zeros were exactly the predicted specializations. A second
calculation reproduced the aggregate bounds at caps 16, 32 and 64.
At cap 16 direct multiplication in cyclotomic quotients independently
matched all 421 signed products. A larger direct check at cap 32
reached its four-second CPU limit. The main replay, including
the complete cohort comparison, used 3.07 CPU seconds on one thread.
