# Elliptic trace sums on the Gaussian Mersenne grid

The first **996,578,493 positive-degree moments** of the Gaussian
elliptic seed polynomial agree with their prime predictions at every
one of the 5,680,249 [screened positions](grid_gaussian_mersenne.md).
This is an identity, including at composite labels. Replacing the
individual trajectory by these trace sums therefore removes zero
additional candidates. The same applies to the corresponding leading
coefficients obtained by Newton's identities.

For an odd prime exponent \(p\ge5\) put
\[
 N=G_p=2^p-(2/p)2^{(p+1)/2}+1,\qquad F(u)=-\frac{(u-1)^2}{4u}.
\]
Here \((2/p)\) is the Legendre symbol. On the curve \(y^2=x^3-x\)
the endomorphism \(1+i\) acts on \(u=x^2\) by \(F\). Two such steps
act as doubling in this coordinate, since \((1+i)^2=2i\).

Start with the one-element multiset \(\mathcal S_3=\{-1\}\).
Each subsequent multiset replaces every \(z\) by the two roots of
\(u^2+(4z-2)u+1\), counted with multiplicity. This is the inverse
relation \(F(u)=z\). The resulting \(\mathcal S_p\) has
\(2^{p-3}\) entries, the roots of a monic integer polynomial.
Its power sum \(S_j=\sum_{u\in\mathcal S_p}u^j\) is an integer.
At a prime label these are precisely the normalized seeds satisfying
\(F^{\circ(p-1)}(u)=0\), since \(F(-1)=1\) and \(F(1)=0\).
At composite labels \(S_j\) still denotes the power sum defined by
the polynomial, independently of which roots are actual residues.

## Trace formula

Use the two linear functionals given on monomials by
\[
 U_j=\mathcal U(X^j)=\binom{2j}{j}/4^j,\qquad
 V_j=\mathcal V(X^j)=\prod_{a=0}^{j-1}\frac{4a+1}{4a+3}.
\]
Let \(J=p\) on the full grid and \(J=3p\) after the two original
strip exclusions. For \(0\le j\le J\) the exact formula is
\[
 \boxed{\quad 8S_j\equiv U_j+(2^p-1)V_j\pmod N.\quad}                 \tag{1}
\]
In particular, the screened exponent minimum \(332{,}192{,}831\)
gives the stated coverage. The argument uses only the known strip
condition and \(4^p=-1\bmod N\).

For the stronger operator statement put
\[
 (\mathcal T P)(z)=P(u_1)+P(u_2),\qquad
 u_1+u_2=2-4z,\quad u_1u_2=1.
\]
The monomial images are \(2T_j(1-2z)\) with the Chebyshev polynomial
\(T_j\). This is an integral linear operator preserving degree bounds.
For every polynomial of degree at most \(J\),
\[
 \boxed{\quad \mathcal T^p P=P+(2^p-1)\mathcal V(P)\pmod N.\quad}      \tag{2}
\]
A whole block of elliptic trace updates thus has an explicit formula.
Its applicability to composites is what prevents this calculation
from serving as an early primality screen.

## Why the prime prediction has this form

Suppose \(q=N\) is prime and set \(k=(q-1)/4\), which is even.
The [Gaussian orbit proof](grid_gaussian_orbit.md#why-a-prime-reaches-zero-at-the-prescribed-index)
gives \(E_1(\mathbb F_q)=\ker[1+i]^p\), with \(2^p\) points, and
shows that the nonzero finite abscissas in the image of \(1+i\) are
squares. Conversely a rational point with nonzero square abscissa
\(x\) lies in that image. To see this, solve
\(z^2-2ixz-1=0\) for a predecessor abscissa. The discriminant is
\(4(1-x^2)\), a square by the curve equation and \(-1\) square.
Then \(z^3-z=2ixz^2\) is a square too, since \(q\equiv1\bmod8\).
Choose the predecessor's sign to obtain the given point.

The points outside the image number \(2^{p-1}\) and have exact
depth \(p\) under \(1+i\). Their normalized coordinates \(u=x^2\)
have four points each, using the two signs of \(x\) and of \(y\).
They therefore account for all \(2^{p-3}\) seeds. In this coordinate
the two conditions for a nonsquare \(x\) and a rational ordinate
are precisely
\[
 u^k=-1,\qquad (1-u)^{2k}=-1.
\]
For \(u\in\mathbb F_q\) the indicator of the joint condition is
\[
 \tfrac18(1-u^k+u^{2k}-u^{3k})(1-(1-u)^{2k}).
\]
This expression also gives zero at 0 and 1. Multiplying by \(u^j\)
and summing over the field for \(0\le j<k\), only exponent \(4k\)
survives. Hence
\[
 8S_j=(-1)^j\left(\binom{2k}j-\binom{2k}{k-j}\right)\pmod q.
\]
At \(j=0\) this predicts \(\binom{2k}k=1-2^p\bmod q\).
Since \(k=-1/4\bmod q\), substitution of that prediction and taking
successive ratios gives (1). The cheap comparison addressed here
uses the predicted center. Independently evaluating the full central
binomial coefficient is a different calculation.

## Proof of automatic agreement

By the [original divisor rule](grid_gaussian_mersenne.md#what-transfers-from-the-viewer),
all prime divisors are 1 modulo \(4p\). After both original strip
checks, they are at least \(12p+1\). In particular every positive
integer through \(4J\) is invertible modulo \(N\). Also
\(G_p(2^p+(2/p)2^{(p+1)/2}+1)=4^p+1\).

**The action near infinity.** In coordinate \(t=1/u\), the forward
map is \(g(t)=-4t/(1-t)^2\). Over the rationals define
\[
 A(t)=\sum_{j\ge0}\frac{U_j}{4j+1}t^j,\qquad h(t)=tA(t)^4.
\]
Then \(A+4tA'=(1-t)^{-1/2}\). Substituting
\(A(g(t))/\sqrt{1-t}\) into the same differential equation gives
the same right side because \(tg'/g=(1+t)/(1-t)\) and
\(1-g=(1+t)^2/(1-t)^2\). Uniqueness as a formal series implies
\(A(g(t))=\sqrt{1-t}\,A(t)\), so \(h(g(t))=-4h(t)\).

All coefficients of \(h\) through degree \(J\) reduce modulo \(N\).
The linear coefficient is one, so the truncated coordinate change is
invertible. As \((-4)^p=1\bmod N\), both \(g^{\circ p}\) and the
\(p\)-fold iterate of its compositional inverse \(w\) equal
\(t+O(t^{J+1})\) modulo \(N\).

The inverse branches at \(X=1/t\) are \(1/w(t)\) and \(w(t)\).
Only the former contributes negative powers of \(t\) to
\((\mathcal T P)(1/t)\). Substitution of \(w(t)\) preserves regular
series, so after \(p\) steps the negative powers equal those of
\(P(1/w^{\circ p}(t))\). For degree at most \(J\) these coincide
with those of \(P(1/t)\). Thus \(\mathcal T^p P-P\) is constant.

**The constant term.** On \(0\le\theta\le\pi\), substitute
\(X=\sin^2(\theta/2)\). The normalized integrals with weights 1
and \(\sin(\theta/2)^{-1/2}\) on this interval give respectively
\(\mathcal U\) and \(\mathcal V\), by the beta integral. Their
values on monomials are the rational products above. The trace image
of \(X^j\) becomes \(2\cos(j\theta)\). For the second weight set
\[
 I_j=\int_0^\pi\cos(j\theta)\sin(\theta/2)^{-1/2}\,d\theta .
\]
Integrating the derivative of
\(\cos((j+1/2)\theta)\sqrt{\sin(\theta/2)}\), whose endpoints vanish,
gives \((4j+3)I_{j+1}=(4j+1)I_j\). Thus \(I_j/I_0=V_j\) and
\(\mathcal V\mathcal T=2\mathcal V\). These rational identities
reduce modulo \(N\). Applying \(\mathcal V\) to the constant
difference just proved gives (2).

The first weight gives \(\mathcal U\mathcal T P=2P(0)\) by cosine
orthogonality. Since the two roots coincide at \(z=0,1\),
\(\mathcal U\mathcal T^2 P=4P(1)\) and
\(\mathcal U\mathcal T^3 P=8P(-1)\). Hence
\(\mathcal U\mathcal T^p(X^j)=8S_j\), proving (1) by (2).
Newton's identities use only invertible indices through \(J\), so
the same automatic agreement extends to the first \(J\) leading
coefficients wherever those coefficients exist.

## Replacing a trajectory by a rational map

At a prime label the counting argument also gives an exact degree
bound on a seed-dependent shortcut. Fix \(3\le r\le p\). A nonconstant
rational map of degree \(d\) can send at most \(d\,2^{r-3}\) of
the \(2^{p-3}\) primitive seeds to **any** valid depth-\(r\) seed.
There are at most \(2^{r-3}\) such outputs, each with at most \(d\)
preimages. Covering all inputs requires \(d\ge2^{p-r}\), attained by
\(F^{\circ(p-r)}\). This counts agreement on actual field inputs.
A method producing a fixed witness independently of its seed is
outside this bound.

## Checks

The [one-thread replay](grid_census_endomorphism.py) uses Python 3.12
and python-flint 0.9.0. It computes the power sums by the integral
Chebyshev recurrence and compares them with (1). It also checks
(2) on monomials evaluated at \(0,1,-3\).

* The five prime and six composite examples gave 203 and 426
  matching positive-degree moments respectively. Four primes and
  four composites passed both initial strip checks.
* Exhaustive projective iteration at 41, 113 and 2,113 recovered
  exactly 4, 16 and 256 seeds. Each set agreed with the character
  conditions, and the direct binomial and power sums agreed.
* At the composite 8,321 the exhaustive scan found zero valid seeds.
  All thirteen positive-degree polynomial moments still matched.
