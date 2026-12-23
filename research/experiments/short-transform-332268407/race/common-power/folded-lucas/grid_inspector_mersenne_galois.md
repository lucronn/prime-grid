# When a short additive relation survives Frobenius on every candidate

For each Mersenne candidate \(M=2^p-1\) at a prime exponent
\(p\ge332192831\), consider a sum of signed, binary shifts of
powers of a primitive root Z. If the sum vanishes, primality would
force it still to vanish after replacing Z by \(Z^M\). This is
potentially cheap since the exponents on Z wrap at its order.

For one root of order 8 with the orientation below, **every such
relation through 12 terms survives automatically** on all inputs.
Even three terms allow a cyclotomic degree over the fixed field
through **326**. The bounds apply to any choices of the shifts,
including choices depending on p. At a small composite outside the
bounds, five terms suffice to reject, so the size condition matters.
[Replay](grid_inspector_mersenne_galois.py) · [Two independent short powers](grid_inspector_mersenne_twoshifts.md)

## Polynomial statement

Work in a commutative unital algebra of finite positive free rank
over \(\mathbb Z/M\). Take \(L\ge1\) coprime to M and
\(\Phi_L(Z)=0\). If \(8\mid L\), require
\[
 Z^{L/8}+Z^{-L/8}=\rho,\qquad \rho=2^{(p+1)/2}.
\]
A uniform negative sign can be changed by relabeling the primitive
root by a unit power congruent to 3 modulo 8. A mixture of these
orientations on different components is outside this hypothesis.

Let \(F(X_1,\ldots,X_r,Z)\) have integer coefficients of total
absolute mass \(C\ge1\). Bound the total degree in the X variables
by \(e\ge1\), allowing arbitrary powers of Z. Put \(d=\varphi(L)/2\)
if \(8\mid L\) and \(\varphi(L)\) otherwise. Define
\(g=\operatorname{bitlength}(6 C^d)\). Then
\[
 (r+1)(2g+1)(ed)^r<p
 \quad\Longrightarrow\quad
 \left[
 F(2^{a_1},\ldots,2^{a_r},Z)=0
 \ \Longrightarrow\
 F(2^{a_1},\ldots,2^{a_r},Z^M)=0
 \right].
\]
For prime M the implication is just Frobenius. It is automatic
under the bound even if M is composite.

For t signed terms \(2^{a_i}Z^{b_i}\), divide out the first
binary shift. Use \(r=t-1,\ e=1,\ C\le t\). The largest d certified
by this bound at the first eligible prime exponent is as follows.

| Terms | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| d | 9,111 | 326 | 67 | 26 | 14 | 9 | 7 | 5 | 4 | 3 | 3 |

If the shifts use one free step, the degree is the spread of the
step multipliers after extracting a common rotation. For \(C\le2^{32}\)
the limits for L equal to 8, 32, 128 and 512 are respectively
615,171, 40,003, 2,525 and 158. These bounds also cover sums with
many repeated terms.

## Lifting the norm

Take \(\zeta=\exp(2\pi i/L)\) and \(K=\mathbb Q(\zeta)\).
Use the subgroup G of the Galois group fixing \(\sqrt2\) if
\(8\mid L\), otherwise the full group. Its size is d. When
\(8\nmid L\), adjoining eighth roots admits an automorphism with
index 1 modulo L and 5 modulo 8, so \(\sqrt2\notin K\).

Take the product of \(F(X,\sigma\zeta)\) over \(\sigma\in G\).
Its coefficients are integers or belong to \(\mathbb Z[\sqrt2]\).
Write the product \(A+\sqrt2 B\), taking \(B=0\) in the rational
case. Under each embedding the coefficient mass is at most \(C^d\).
Averaging and differencing gives combined mass at most \(2C^d\)
for A and B. The original algebra receives a map
\(\mathbb Z[\zeta]\to R\) sending \(\zeta\) to Z, and
\(\sqrt2\) to \(\rho\) when present. Hence the product vanishes
modulo M at the chosen rotations, by the identity factor and
faithful scalar action.

Each monomial has index \(I\ge0,\ \sum I_j\le ed\) and binary
shift \(I\cdot a+\epsilon/2\bmod p\), where \(\epsilon\) is
zero in A and one in B. Fold into \([0,p-1]\). Append balancing
terms at 0 and p as in the [two-shift proof](grid_inspector_mersenne_twoshifts.md#the-only-possible-scales).
Retain every individual term, including tied positions. The total
absolute mass is at most \(6C^d\). Splitting at gaps larger than
g gives exact zero blocks.

For consecutive entries within each block prescribe the equation
\[
 (I'-I)\cdot a'=\delta-(\epsilon'-\epsilon)/2 ,
\]
where \(\delta\) is their integer gap. Use zero index and flag
for both balancing terms. The equations hold modulo p with a.
Every order-k minor of the coefficient matrix has absolute value
at most \((ed)^k\). Indeed after scaling by ed each row is a
convex combination of differences of vertices of the standard
simplex. By multilinearity it suffices to consider differences
of two coordinate vectors or signed single vectors. Their minors
are zero or signed one by expanding along a row with at most one
entry, or using vanishing row sums when every row has two entries.

At rank k every augmented order-\((k+1)\) determinant with doubled
right column has absolute value at most
\((k+1)(2g+1)(ed)^k<p\). It is divisible by p, so it vanishes.
A rank minor stays nonzero modulo p. Keep free coordinates at their
original values and solve for the others. This gives a rational
lift \(a'\equiv a\bmod p\) with a common denominator D coprime to p,
using twice the absolute pivot determinant or two at rank zero.
The lifted blocks still sum to zero and the balancing terms cancel.
Thus the norm polynomial vanishes at \(2^{a'_i}\) in characteristic
zero, with the positive real square root of two.

## Transporting the zero to the original algebra

Let \(\theta=2^{1/D}>0\), and let n be its degree over K.
Complex conjugation fixes its monic minimal polynomial by uniqueness.
The constant coefficient is real of magnitude \(\theta^n\),
since each root is \(\theta\) times a root of unity. Thus
\(2^{n/D}\in K\). This real element has only real conjugates,
as K is abelian. Its degree over the rationals is the reduced
denominator of \(n/D\), by Bézout and Eisenstein at two.
That denominator is at most two. Thus either \(n=D\) or
\(n=D/2\), the latter requiring \(\sqrt2\in K\).
The minimal polynomial is respectively \(Y^D-2\) or
\(Y^{D/2}-\sqrt2\).

Consequently every element of G extends fixing \(\theta\). One
vanishing factor of the lifted norm implies vanishing for every
factor. The automorphism indexed by M belongs to G since
\(M=-1\bmod8\). Specialize \(\zeta\mapsto Z\) and
\(\theta\mapsto2^{D^{-1}\bmod p}\). The latter satisfies the stated
monic polynomial, including the prescribed orientation in the
half-degree case. Monic division gives the map on
\(\mathbb Z[\zeta,\theta,1/2]\), covering negative lifted exponents.
Applying it to the factor indexed by M proves the implication.

## A failing example outside the bound

Use \(M=2047=23\cdot89\) and the rank-two algebra
\[
 \mathbf F_{23}[Z]/(Z^2-64Z+1)
 \ \times\ \mathbf F_{89}[\epsilon]/(\epsilon^2).
\]
Use the polynomial generator on the first side and \(Z=12\)
on the second. In both components \(Z^4=-1\) and \(Z+Z^{-1}=64\).
The five-term relation
\[
 1+4+512Z+4Z^5+64Z^6 = 69-3588Z = 0
\]
holds. Replacing Z by \(Z^M=Z^{-1}\) changes 12 to 52 on the
second side and leaves residual 37 there.

For both reduced controls the replay uses an already known split
component and a quadratic quotient on the complementary modulus.
It divides by the first term, requires the remaining terms distinct,
and looks up the last term by addition. Repeated terms can be
carried to the next binary position and opposite terms cancelled.
Each operation preserves a discrepancy because \(2^M=2\) here.

| p | Chosen component | Vanishing sets at 2, 3, 4 terms | Failures through 4 | Vanishing sets at 5 | Failures at 5 |
|---|---:|---|---:|---:|---:|
| 11 | 89 | 1, 3, 55 | 0 | 260 | 5 |
| 179 | 1,433 | 1, 3, 727 | 0 | untested | untested |

The examples use already known composites to check whether the
identity itself can fail. The replay took 0.73 CPU seconds on one
thread.
