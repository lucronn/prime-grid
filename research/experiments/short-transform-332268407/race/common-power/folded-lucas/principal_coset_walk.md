# Constant-space walks on projected Mersenne residues

The [two-base screen](principal_coset_grid.md) stores lists of residues.
An alternative uses two running values and a gcd. In an ideal random
mapping on a projected group of at least \(2^{50}\) elements, even
3,047 free comparisons along 3,047 updates give at most
**\(4.13\cdot10^{-9}\)** probability of a repeat. Allowing comparison
of every pair of visited elements gives the same upper bound.
A cheaper deterministic squaring walk detected at most **7 of 409**
historical factors in any one of five settings. Its largest hit had
72 bits.

I also checked a degree constraint on other rational walks. Whenever
the projected group has size at least \(2^{50}\) and index at least
\(2^{29}\), every rational function of degree at most **39,694**
carrying that group back into itself away from zeros and poles has
the form \(cX^a\). This is a restriction on one proposed strategy,
with arbitrarily chosen constants allowed.

[Offline replay](principal_coset_walk.py) · [Source records](principal_factor_trace.md) · [T4 timing](../../broad-screen/cuda/summary.json)

## Running a walk without knowing the factor

Let \(M=2^p-1\) for an odd prime p and \(E=2pS\) for a positive
integer S. At each prime \(q\mid M\) the map \(x\mapsto x^E\) on
units has image \(H=\mu_r\), where \(D=\gcd(E,q-1)\) and \(r=(q-1)/D\).
The iteration \(x\mapsto(x+c)^E\bmod M\) projects correctly at
every q and keeps each component in \(H\cup\{0\}\). A projected
collision implies q divides the gcd of M and the difference.
Only a proper gcd here proves compositeness. Coincidence on every
component can also occur on prime inputs.

The replay advances a slow value once and a fast value twice.
At five small Mersenne numbers and four offsets each, the comparisons
agreed with an independent full orbit stored at a known factor. Across
91 comparisons, 14 of 20 first meetings at the selected factor gave
proper divisors. The projected recurrence used only a few registers.
The full local orbit was kept in the verifier.

## A degree bound on the subgroup

Take a rational function \(F=P/Q\) of degree d over the prime field,
with coprime polynomials. Suppose F sends every x in H with
\(P(x)Q(x)\ne0\) into H. If F has a finite nonzero zero or pole over
the algebraic closure, the following four conditions are incompatible:
\[
 B r<q,\qquad T<q,\qquad 2dT+C<2r,\qquad
 C(B-d-1)>dT(T-1),
\]
where \(B=2d+2,\ C=\lfloor r/B\rfloor,\ T=3d+3\).
A rational function with no such zero or pole is a scalar monomial,
allowing negative exponents.

To see this, take
\[
 \Psi=\sum_{a<C,\ b<B,\ c=0,1}\lambda_{abc}X^{a+br}F^{cr},
 \qquad W=XPQ.
\]
For a summand \(U=X^n F^m\), \(W^k U^{(k)}=U L_k\), where
\(L_0=1\) and
\[
 L_{k+1}=W L_k'+(n P Q+m X(P'Q-PQ')-k W')L_k .
\]
Thus \(\deg L_k\le2dk\). At a valid point U equals \(X^a\).
For each \(k<T\) set the polynomial
\(\sum\lambda_{abc}X^a L_k\) identically to zero. These are at most
\(TC+dT(T-1)<2BC\) linear conditions, so there is a nonzero
coefficient vector.

Write \(Q^r\Psi=U_0Q^r+U_1P^r\) with each \(U_i\) supported at
the \(BC\) distinct exponents \(a+br<q\). Identical vanishing
would force a nonzero \(U_i\) to vanish to order at least r at a
finite nonzero zero or pole of F. This is impossible. The first
\(BC\le r\) derivatives there, after row and column scaling, give
a falling-factorial Vandermonde matrix on distinct field elements.

Consequently the nonzero polynomial \(Q^r\Psi\) has multiplicity at
least T at each of at least \(r-2d\) points. Here \(T<q\) ensures
ordinary derivatives detect multiplicity. Its degree gives
\[
 T(r-2d)\le C-1+r(B-1+d),
\]
contradicting the third inequality. For \(r\ge 2^{50}\) and
\(D\ge2^{29}\) the fourth condition follows from
\(2^{50}-(2d+2)>18d(d+1)^2\), verified through d = 39,694.
The other three conditions follow directly at these sizes.

For a constructive check at \(q=601,\ r=100\), take
\(F=(X+7)/(2X+3)\). The linear system had nullity 36. The replay
produced a degree-405 polynomial and checked vanishing through its
fifth derivative on all 20 valid points.

## Walks acting before projection

Suppose instead that G of degree d respects the cosets of
\(\mu_D\) on the full group of units. For \(\zeta\) of order D
this means \(G(\zeta x)^D=G(x)^D\) wherever both are defined.
If \(q-1-2d>2dD\), clearing the denominators gives an identity by
root counting. Hence \(G(\zeta X)=\zeta^j G(X)\) for a fixed j.
Every finite nonzero zero or pole comes in a D-element orbit. Thus
\(d<D\) forces a monomial. This argument applies at \(D=2p\)
for the two benchmark exponents and \(q\ge2^{80}\).
The preceding subgroup proof permits walks only defined on H.

At a prime r the monomial map acts as \(u\mapsto au+b\) on
logarithms modulo r. A constant map collapses immediately. A
nonconstant translation has period r unless it is the identity.
Otherwise shifting by the fixed point makes the map multiplication
by a, of period \(\operatorname{ord}_r(a)\) away from the fixed point.
This allows short periods for special residuals.

## Product budgets and tests

Charge 6.6899224 ms per full product, even ordinary multiplies, and
grant the 20.386-second input budget entirely to arithmetic. This is
an optimistic model drawn from the fastest measured T4 squaring step.
For a straight-line calculation with t products or divisions and
free affine combinations, the rational degree is at most \(2^t\).
One can keep all intermediate values over a common denominator and
at most double the maximum numerator or denominator degree at each
charged operation. The subgroup bound therefore needs at least 16
products for a nonmonomial rational update. The elementary map
\((X+c)^{2p}\) needs at least 30 at the two reference exponents.
Even a lower-degree representative agreeing just on H is impossible
when \(r>4p\), by clearing the denominator and counting roots.

For the random-mapping calculation assume fresh outputs are independent
uniform elements of H until the first repeat. Starting with one element
and adding t outputs gives probability at most \(t(t+1)/(2r)\).
At 16 products per update the budget allows 190 updates and a bound
of \(1.62\cdot10^{-11}\). At 30 products it allows 101 updates and
a bound of \(4.58\cdot10^{-12}\). The usual approximation
\(\sqrt{2r\log2}\) gives about 39.5 million steps for half probability
at \(r=2^{50}\), or 91.8 T4 days at 30 products per step. This
estimate credits the first repeat immediately. The model concerns
one projected component. It does not assert uniformity of particular
walks, include zeros or estimate the frequency of factors.

For a separate deterministic test, start at \(y=3^{E2^{64}}\)
and compare \(y^{2^j}\) with y for successive j. Use S from the
[two-base construction](principal_coset_grid.md). Count binary powering
for E, the next 64 squarings, and two products per comparison for
squaring and multiplying a gcd accumulator. Gcd time is omitted.
The replay projects the equalities to known divisors and checks each
hit by direct powering. A starting value one is counted separately.

| Smoothing bound | Start at one | Additional hits | Largest additional factor bits |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 47 |
| 128 | 1 | 1 | 47 |
| 256 | 1 | 2 | 70 |
| 512 | 2 | 5 | 72 |
| 1,024 | 3 | 4 | 72 |

If r is prime and \(y\ne1\), any hit requires
\(r\mid\prod_{j=1}^{3047}(2^j-1)\). Prime divisors at least
\(2^{50}\) of this product have reciprocal sum below
\(3047\cdot3048/(100\cdot2^{50})<8.25\cdot10^{-11}\), by its
bit length. This is an arithmetic sum. Turning it into a success
probability would require a model for the distribution of r.

The offline replay took under one CPU second on a low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_coset_walk.py
~~~
