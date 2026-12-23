# Can short polynomial identities supply the power witness?

On both [Pell](grid_pell_six.md) [progressions](grid_pell_normbands.md),
put \(z=22b^2,\ N=2z^3-2z+1\). I tried to represent a square root
of \(-1\bmod N\) as a ratio of two quadratics in z. At least one
of the six integer coefficients needs **55,365,464 bits**. For prime
labels, every residue admits such a ratio using at most **55,365,469
bits** per coefficient. The root comes within five bits of the
universal upper bound. The new wheel also admits a 45-coordinate
representation, with a separate obstruction below.

The [replay](grid_pell_constructfast.py) constructed a ratio for every
one of 266 successive states of two smaller power witnesses. The
construction takes the residue as input. I found no way to supply the
initial witness cheaply or to skip full-scale powering. The bounds
concern these coefficient representations. They do not bound arbitrary
algorithms or the time for an individual test.

## The three representations

Write a residue as \(F(x)/G(x)\bmod N\), with integer coefficients
and invertible denominator. Let H be the maximum bit length of the
absolute coefficients across both sides. The choices of coefficients
are unrestricted and may change at each state. The three bases below
use the constants d and C from this table.

| Basis on each side | d | C | Minimum H for a square root of −1 | H sufficient for every residue at a prime |
|---|---:|---:|---:|---:|
| Both grids, \(1,z,z^2\) | 3 | 4 | 55,365,464 | 55,365,469 |
| Wheel, powers of X | 45 | 415,900 | 3,275,131 | 3,691,032 |
| Wheel, mixed basis | 45 | 70,880 | 3,620,151 | 3,691,032 |

In each case \(N=f(x)\) for an irreducible integer polynomial of odd
degree d and each basis polynomial has degree below d.
For the cubic take \(x=z\) and \(f(T)=2T^3-2T+1\), irreducible by
the rational root test.

For the new wheel, take \(x=X=2^{7382062},\ 27\le c<2^{70852}\) and
\[
 Z(T)=88T^{13}(T+c)^2,\qquad
 f(T)=2Z(T)^3-2Z(T)+1
 =1362944T^{39}(T+c)^6-176T^{13}(T+c)^2+1 .
\]
Here \(Z(X)=z\). The leading coefficient is \(2^{10}11^3\).
For either \(p=2,11\), write a for its valuation in that coefficient.
All coefficients at index j have valuation at least \(aj/45\),
since \(176=2^4\cdot11\) and the middle term ends at degree 15.
Every root must have valuation \(-a/45\). Otherwise the constant or
leading term would have unique minimum valuation. The product of the
roots of a rational factor is rational, so its degree is divisible by
both 9 and 15. Thus the degree-45 polynomial is irreducible for every
wheel offset.

The ordinary basis is \(1,T,\ldots,T^{44}\). For the mixed basis take
\[
   T^{i-k}(T+c)^k Z(T)^j,\qquad
   0\le i<15,\quad k=\lfloor(2i+12)/15\rfloor,\quad 0\le j<3 .
\]
The degrees \(i+15j\) are distinct. This basis keeps both clusters
of complex roots under control.

## Why a small modular equality would be exact

Let \(\theta\) run over the d roots of f, let a be the leading
coefficient, and let \(M_\theta\) be the maximum absolute basis
value there, including one. In all three cases
\[
  \log_2 d+\frac{(d-1)\log_2 a+\sum_\theta\log_2 M_\theta}{d}<C .
\]
For powers of T use \(M_\theta=\max(1,|\theta|)^{d-1}\) and
the Mahler measure bound \(M(f)\le\|f\|_1\). The cubic has
\(\|f\|_1=5\), and the wheel satisfies
\(\|f\|_1\le(1362944+177)2^{6\cdot70852}\).

For the mixed basis, \(|Z(\theta)|<2\) by the cubic equation,
so \(|\theta|^{13}|\theta+c|^2<1\). One of \(|\theta|,|\theta+c|\)
is below one and the other is between \(c-1\) and \(c+1\).
Writing \(e=15k-2i\), we have \(-2\le e\le12\).
If \(|\theta|<1\), then
\(|\theta|^{i-k}|\theta+c|^k\le|\theta+c|^{e/13}\).
Otherwise the bound is \(|\theta|^{-e/2}\). Both are at most
\(c+1\), so \(M_\theta\le4\cdot2^{70852}\).

Consider two states with coefficient bit lengths \(H_i,H_j\) and
\(w_j=w_i^W\bmod N\), \(W=2^{j-i}\). The crossed polynomial
\(P=F_i^W G_j-G_i^W F_j\) vanishes at x modulo \(N=f(x)\).
Its integer resultant with f is a multiple of N by the resultant
Bézout identity. In the root product for the resultant, the degree
of P is at most \((W+1)(d-1)\), and each side at \(\theta\)
has magnitude bounded by the corresponding products of
\(d\,2^{H_i}M_\theta\) and \(d\,2^{H_j}M_\theta\). Since
\(2^{332192809}<N<2^{332192813}\), the inequality
\[
               W(H_i+C)+(H_j+C)+1<332192809/d
\]
forces the resultant to vanish. Irreducibility now gives the exact
power equality in \(E=\mathbf Q(\theta)\) between the lifted ratios.
The basis ensures a nonzero denominator there.

For the last state before \(-1\), use \(P=F_i^2+G_i^2\).
The analogous inequality \(2(H_i+C)+1<332192809/d\) would give
a square root of −1 in an odd-degree field. This proves the lower
bounds in the first table.

## Constructing a ratio for any supplied residue

For prime N and \(H=\lceil332192813/(2d)\rceil\), evaluate all
coefficient vectors in \([0,2^H)^{2d}\) by \(F(x)-wG(x)\bmod N\).
Two collide by counting. Their difference gives the required ratio.
Indeed a nonzero polynomial of this size in the basis cannot vanish
at x modulo N, because its nonzero resultant has log magnitude in
bits less than \(d(H+C)<332192809\). Thus the difference has a
nonzero denominator modulo N.

For construction, take the lattice of the same linear congruence.
Its determinant is N since the basis includes one. The classical
LLL bound with parameter \(3/4\) gives a nonzero vector of length at
most \(2^{(2d-1)/4}N^{1/(2d)}\). The same denominator argument
applies. This permits 55,365,471 bits in the cubic basis or 3,691,055
in either wheel basis.

## How often coefficients must be large

Consider any chain \(w_{i+1}=w_i^2\bmod N\) ending at \(-1\).
Count the states before \(-1\). None is \(0,1,-1\) modulo N.
Likewise no lift equals one of those three values, since degree below
d makes those equalities polynomial identities. No other root of
unity belongs to an odd-degree field.

Let \(h\) be absolute logarithmic height in bits. A lifted ratio has
\(h(F_i(\theta)/G_i(\theta))<H_i+C\). The archimedean contribution
uses \(d\,2^{H_i}M_\theta\) as before. At finite places use
\(\max(1,|\theta|_v)^{d-1}\), since all coefficients are integral.
Their combined contribution is \((d-1)\log_2 a/d\).
On an exact transition height doubles.

For the cubic a positive lower height bound is
\(\log_2(\lambda)/3\), with \(\lambda=1.839286755\ldots\)
the [fundamental unit](grid_pell_six.md#quantifying-the-prime-density-multiplier).
Indeed \(1-1/\theta\) satisfies \(X^3-X^2-X-1=0\), giving the same
field, and nonunits have height at least \(1/3\).

For the wheel use \(\log_2((1+\sqrt{17})/4)/45\).
To see this, a nonzero nonunit has height at least \(1/45\).
For a unit let U be its monic minimal polynomial of odd degree.
Its reverse polynomial cannot be proportional to U, since that
would force a root \(1\) or \(-1\). Nor can U have a root of
modulus one, which would give a common root with its reverse.
Normalize the ratio of the reverse to U to have constant term one.
Its Taylor series begins \(1+a_k x^k+\cdots\) with nonzero integer
\(a_k\). Multiply by a Blaschke product J with zeros at the roots
of U inside the disk. Both J and the multiplied ratio are analytic
and bounded by one in the disk, with constant term of magnitude
\(b=1/M(U)\). Each kth coefficient has magnitude at most \(1-b^2\).
Indeed average over kth roots of unity, view the result as a function
of \(x^k\), and apply Schwarz–Pick at zero. The coefficients differ
by at least b, so \(b\le2(1-b^2)\), as required.

For any block of length t, one inexact transition forces the sum
of all H in that block to be at least
\((332192809/d-3C-1)/2\). If all are exact, the last height is at
least \(2^{t-1}\) times the relevant positive minimum, which gives
a stronger bound for the listed lengths.

| Basis | Block length | Minimum sum of H in each block |
|---|---:|---:|
| Cubic | 29 | 55,365,462 |
| Wheel powers | 30 | 3,067,181 |
| Wheel mixed | 30 | 3,584,711 |

For a fixed cap on H, take any two states within that cap separated by
at most g steps. The displayed resultant inequality makes their power
transition exact for the g values below. A run of such links can span
at most \(s-1\) steps, since \(2^s\) times the minimum height exceeds
the cap plus C. Thus any window of \(s+g\) states has at least g
outside the cap. Either all its within-cap states belong to one run,
or an intervening gap already excludes g states.

| Basis | Bit cap | g | s | Minimum outside cap in 95,966,809 states |
|---|---:|---:|---:|---:|
| Cubic | 64 | 20 | 8 | 68,547,720 |
| Wheel powers | 2,000,000 | 1 | 29 | 3,198,893 |
| Wheel mixed | 1,000 | 6 | 24 | 19,193,358 |

The state count uses a full order-\(2^{2S+2}\) witness at
\(S=47983404\). For a shorter witness use the same window bound
on its actual length.

## Reduced checks

The replay used \(X=2^B,\ S=(13B+2)/2,\ b=2^S(X+c)\) and two
independently FLINT-proved primes. It obtained \(w_0\) by the ordinary
base-five power \(5^{(N-1)/2^{2S+2}}\), checked the final −1, and
recovered each intervening state by six-dimensional lattice reduction.

| B | c | Prime bits | States | Observed H | Last H |
|---:|---:|---:|---:|---:|---:|
| 6 | 177 | 302 | 81 | 49–50 | 50 |
| 14 | 687 | 651 | 185 | 107–109 | 108 |

All 264 adjacent crossed resultants were nonzero multiples of N.
The positive control \(2T^4-2T^2+T=T f(T)\) gave zero resultant.
Three reduced wheels checked polynomial irreducibility and all
45 mixed basis degrees. The resulting bit bounds above use interval
arithmetic at the full parameters.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_constructfast.py
~~~
