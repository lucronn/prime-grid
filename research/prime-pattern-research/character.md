# Power symbols on generalized Fermat numbers

## Protocol frozen before calculation, 2026-12-16

For `N=x^(2^k)+1`, test the proposed sign formula below at order `m=2^h`
for all `1≤h≤k+1`, on all even `2≤x≤64` for `k=1,2,3`. Use only
`x≡0 (mod 2m)` for the prediction. Keep the next exponent range untouched.
Test `g=T, 2, T−1, T+1, T²+1` and `1+T+T²`, skipping zero algebraic values.
The first two have obvious norms, the next three have norms supported
on 2, and the last is a cyclotomic unit. Factor by trial division and
compute the oriented local power characters directly. At order 2 compare
against independent binary Jacobi. Any discrepancy falsifies the
implementation or argument. Count cancellations on composites with a
nontrivial local character and check what fails outside the hypotheses.
No learned features, stochastic sampling or selection of a best statistic.

As a separate positive control use the [order study](structure-protocol.md)
with `x=2^40 r`, `3·2^38≤r<2^40`, `k=22`. Enumerate all bases which are
perfect powers of odd exponent greater than 1. Test them against the same
trial sieve through `2^38` if affordable, otherwise stop at the first
survivor. A survivor disproves the assertion that trial division here
subsumes this algebraic exclusion. Reject a 10× yield gain if the entire
set of such bases is smaller than 90% of a proved lower bound on the
number of ordinary survivors.

## Why every supported character cancels

Let \(k\ge1,\ D=2^{k+1},\ m=2^h\mid D,\ h\ge1\), and \(x>0\) be
divisible by \(2m\). Write \(N=x^{D/2}+1\). Take any integral polynomial
\(g\) whose resultant with \(T^{D/2}+1\) is a nonzero signed power of
two, including \(\pm1\). At \(q^e\parallel N\), the order of \(x\bmod q\)
is \(D\), so \(q\equiv1\bmod D\). Define \(j_q\bmod m\) uniquely by

\[
 g(x)^{(q-1)/m}\equiv (x^{D/m})^{j_q}\pmod q.
\]

For \(\zeta=\exp(2\pi i/D)\), let \(v\) be the valuation at \(1-\zeta\)
normalized to give the uniformizer value 1. Then

\[
 \exp\!\left(\frac{2\pi i}m\sum_{q^e\parallel N}e j_q\right)
 =(-1)^{v(g(\zeta))\,x/(2m)}.
\]

In particular the product is 1 if \(4m\mid x\). When \(m=2\) this
is the ordinary Jacobi symbol. For higher orders the orientation by
\(x^{D/m}\) matters. Computing individual \(j_q\) in the check uses
the factorization, so it cannot serve as a cheap feature on unknown inputs.

**Proof.** In \(K=\mathbb Q(\zeta)\), put \(b=g(\zeta)\) and
\(\beta=1-x\zeta^{-1}\). The norm of \(b\) is the resultant up to sign,
so \(b\) is a unit away from the unique dyadic prime. The ideal of
\(\beta\) equals that of \(x-\zeta\), with quotient ring
\(\mathbb Z/N\mathbb Z\) by evaluation at \(x\). Thus each \(q^e\parallel N\)
gives a single prime ideal in \((\beta)\), with valuation \(e\), residue
field \(\mathbb F_q\), and \(\zeta\mapsto x\). By the tame Hilbert
symbol formula, the product of all odd local \(m\)-th Hilbert symbols of
\((b,\beta)\) is the displayed product or its inverse, depending on the
reciprocity convention. All complex places contribute 1. By Hilbert
reciprocity it remains to compute the single dyadic symbol, which is
its own inverse here.

In the dyadic completion write \(\beta=(1+4u)^{m/2}\). Such an integral
\(u\) exists with reduction \(u\equiv x/(2m)\) in the residue field
\(\mathbb F_2\). Indeed for \(j\ge2\) each squaring carries
\(1+2^ja\) to \(1+2^{j+1}(a+2^{j-1}a^2)\). The map in parentheses
preserves reduction and is bijective by Hensel's lemma. Undo \(h-1\)
squarings starting with coefficient \(-x\zeta^{-1}/(2m)\).
Compatibility of Hilbert symbols now gives
\((b,\beta)_m=(b,1+4u)_2\). If \(u\) reduces to 0 then
\(Z^2+Z-u\) has a simple root modulo the uniformizer, hence \(1+4u\)
is a square. If it reduces to 1, the same polynomial gives the
unramified quadratic extension, since its reduction is irreducible
and separable. Its local norm group comprises exactly the elements
of even valuation. These cases give the claimed sign.

The threshold is sharp for the whole class since \(g=T-1\) has
valuation 1. At \(x=2^{40}r,\ k=22\) all \(h=1,\ldots,23\) give 1
for every candidate, including all composites. These are all nontrivial
orders dividing \(D\). The proof also covers the second family
with \(k=11,\ x=2^{81120}r\) through order \(2^{12}\).

## Checks and limits

The 96 inputs included 27 primes and 69 composites. Of these, 15 primes
and 33 composites admitted at least one in-scope order. All 139 prime
and 329 composite predictions agreed. There were 82 predicted minus
signs and 198 cases where nontrivial local symbols multiplied to 1.
For example \(x=8,\ k=1,\ g=T,\ m=4\) gives \(N=65=5\cdot13\) with
local codes 1 and 3. The binary Jacobi algorithm agreed on all 544
order-two cases including those outside the divisibility condition.
Zero composite rejections give exactly 1× enrichment and 100% recall
in the eligible pool. The family-wide result follows from the identity.

Outside the hypotheses, \(x=2,\ k=1,\ m=4,\ g=T\) gives code 1
at \(N=5\). For \(k=1,\ g=T+3\), the norm is 10. Even with \(8\mid x\)
both signs occur on primes (\(x=16,24\)) and composites (\(x=8,64\)).
The zero at \(x=32\) merely detects 5. The proof does not address
arbitrary additional odd norm support or nonmultiplicative tests.

## An algebraic exclusion after sieving

A perfect power \(x=y^d\) with odd \(d>1\) gives the proper divisor
\(y^{2^{22}}+1\) of \(N\) by the odd sum-of-powers identity. It suffices
to take odd prime \(d\le79\) since \(x<2^{80}\) and \(y\ge2\).
Enumerate multiples of \(2^{\lceil40/d\rceil}\) between the exact
integer root bounds for \(3\cdot2^{78}\le y^d<2^{80}\), then deduplicate.
This is a conventional algebraic factorization.

There are 609 distinct bases, of which 361 have **no prime divisor of
the candidate through \(2^{38}\)**. All potential divisors are among the
2,553 primes \(q=1\bmod 2^{23}\) up to that limit. Direct powering took
987,806 base-prime checks with early exits. For example,

\[
 x=2^{40}\cdot824862293248=96796672^3,\qquad
 96796672^{2^{22}}+1\mid x^{2^{22}}+1.
\]

Every candidate here exceeds \(2^{79.5\cdot 2^{22}}>10^{100000000}\)
using \(3>2^{1.5}\) and \(2^{10}>10^3\). A second enumeration including
all composite odd exponents matched the distinct count. An independent
deterministic Miller–Rabin scan regenerated the eligible primes. In the
second test, \(-y^{2^{22}}\bmod q\) must have order 1 or \(d\) for
the least odd prime exponent \(d\). Checking those two possibilities
reproduced the full ordered list of 361 bases exactly.

For each \(q\), at most \(2^{22}\) residue classes of \(r\) can vanish.
Subtracting \(2^{22}\sum_q\lceil 2^{38}/q\rceil\) from \(2^{38}\)
leaves at least 186,906,574,848 ordinary survivors. These 361 removals
therefore save at most \(1.932\cdot10^{-9}\) of the full tests in a
uniform survivor search before overhead. All primes survive. This
rules out 10× for this exclusion on this pool, however cheaply applied.

Run [character.py](character.py) with `python3 -B character.py` in this
directory using [structure.py](structure.py). The [recorded run](character.json)
used Python 3.14.6 on an Apple M4, 2.74 s elapsed, 2.62 s CPU, 19.8 MiB
peak RSS, no GPU. Enumeration of the exclusion list alone took 0.13 ms.
No full-size primality test, training or proof of a prime was needed.
The underlying discovery and proof cost model gains no material discount.
The next distinct question is whether two independently available roots
of the same polynomial can yield a proper gcd on a positive fraction of
survivors without first constructing a root by a full modular power.
