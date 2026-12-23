# Combining 337,223,773 binary patterns in a classical factor screen

A single recurrence combines \(p\) potential factor checks into at most
**56 modular products after initialization** at \(p=337223773\).
Testing eight coefficients on 3,895 archived Mersenne factors recovered
**441 distinct factors across 439 exponents**. The largest hit was
841,989,048,839 (40 bits). Every hit had \((q-1)/(2p)\le1267\).
All 53 archived factors above \(2^{84}\)
escaped. This measures coverage of published factors, with the known
factors supplying small moduli for replay. The full calculation on an
unknown candidate would need arithmetic modulo the entire candidate and
a final gcd.

## Collapsing the rotations

Let \(p\) be an odd prime and \(N=2^p-1\). Set
\(Q_a(z)=1+az-z^2\). Each \(Q_a(2^j)\) compares a small number of
cyclically shifted binary patterns modulo \(N\). Define
\(L_0=2,\ L_1=a,\ L_{j+2}=aL_{j+1}+L_j\). Then

\[
 \boxed{\prod_{j=0}^{p-1} Q_a(2^j)\equiv L_p(a)\pmod N.}
\]

For each prime \(q\mid N\), the order of 2 modulo \(q\) is \(p\).
Thus all differences of distinct powers in the product are units
modulo \(N\). Successive monic division gives
\(X^p-1=\prod_j(X-2^j)\) over \(\mathbb Z/N\), including any repeated
prime factors. In the quadratic algebra with roots \(\alpha,\beta\)
of \(X^2-aX-1\), we have \(\alpha\beta=-1\), and the product equals
\(-(\alpha^p-1)(\beta^p-1)=\alpha^p+\beta^p=L_p(a)\).

Compute \(L_p\) from the leading binary digit using a pair of adjacent
terms. The identities
\(L_{2k}=L_k^2-2(-1)^k\) and
\(L_{2k+1}=L_kL_{k+1}-a(-1)^k\) give the next adjacent pair using
one product and one square per remaining bit. This is 28 pairs of
operations plus initialization and a gcd for the benchmark.
A gcd strictly between 1 and \(N\) certifies compositeness.

For \(a=1\), \(0<L_p<N\) for \(p\ge3\), and the integer at our exponent
has 234,114,878 bits. At \(p=179\) the 179 terms combine to give
\(\gcd(L_{179},2^{179}-1)=359\), with a zero at rotation 168 modulo 359.
At \(p=239,487\) the corresponding divisors are 479 and 4871.

## How often can this work?

Let \(H=\langle 2\rangle\bmod q\). A hit at a particular prime divisor
\(q\) occurs precisely for \(a=z-z^{-1}\), \(z\in H\). These are
**exactly \(p\) different classes**. A second root of the same quadratic
would be \(-z^{-1}\), outside the odd-order group. Thus a uniform random
128-bit integer, including zero, hits \(q\) with probability at most
\(p(1/q+2^{-128})\). Zero gives a trivial product and counting it only
increases the bound.

Assume the [archived 84-bit screen](../../broad-screen/ranking.json)
is complete. There are at most \(\lfloor p/84\rfloor\) distinct factors.
For any fixed surviving composite the union bound gives a rejection
probability below **\(7\cdot10^{-11}\)** per random coefficient. Even
9,903,486,071 independent draws fall short of a one-half rejection
probability. The expected time saved by a single draw against the
[26.11-day test](../../broad-screen/cuda/summary.json) is under 158
microseconds, before paying for the draw. The measured checked
squaring alone averages 6.69 milliseconds on a T4. A deliberately
selected coefficient can behave differently.

## A cutoff even for selected coefficients

For any positive integer \(a\), set
\(\alpha=(a+\sqrt{a^2+4})/2\), \(c=\log_2\alpha\).
The polynomial \(X^2-aX-1\) is irreducible over the rationals by
the rational root test. Its roots are units. On a hit modulo \(q\)
map \(\alpha\) to the corresponding \(z\in H\).
The homomorphism \((u,v)\mapsto 2^u z^v\) from \(\mathbb Z^2\)
onto \(H\) has a kernel lattice of determinant \(p\).
The centrally symmetric convex region

\[
 2|u|\le T,\qquad |u|+c|v|\le T
\]

has area \(3T^2/(2c)\). If \(3T^2>8cp\), Minkowski's convex body
theorem supplies a nonzero kernel point. Negate the pair to ensure
\(u\ge0\). The algebraic integer \(2^u\alpha^v-1\) then vanishes
modulo \(q\) at this root. It is nonzero in characteristic zero,
since equality would force \(u=0\) by norms and then \(v=0\).
Its nonzero integer norm is divisible by \(q\), giving

\[
 q\le(2^u\alpha^{|v|}+1)(2^u\alpha^{-|v|}+1)<2^{T+2}.
\]

At our reference exponent \(T=24987\) works for \(a=1\). For
**every** \(1\le a<2^{128}\), the inequality \(\alpha<a+1\) gives
\(c<128\), so \(T=339273\) works simultaneously. In particular,
even unrestricted selection within that family can hit only prime
divisors below \(2^{339275}\).

Grant the much stronger hypothetical screen that removes every
candidate having *any* factor through 339,275 bits at zero cost.
Extrapolating the [historical density model](hybrid.md) as
\((339275-1)/(83\cdot2231746.1413538274)\), retaining the P−1 credit,
still gives 379 independent full tests or about **27.11 T4-years**
at 50% discovery odds. This extreme extrapolation quantifies a
screen followed by equal-odds testing. The factor size bound is
deterministic. The discovery estimate is heuristic.

## Verification

The [replay](orbit_product.py) checked 752 complete products at small
moduli, enumerated the exact set of coefficients for ten prime divisors
and compared the trace to a separate Fibonacci recurrence on all 31,160
archived coefficient-factor pairs. The orbit replay took 0.60 seconds
on one low-priority Apple M4 CPU thread with the Python environment
already loaded. A separate calculation recovered the same hits by
finding the quadratic roots and raising them to the power \(p\)
modulo each archived factor. The coefficients were
\(1,3,5,7,11,13,17,19\). Each archived exponent and factor passed a
primality check, and each divisor was verified by modular exponentiation.
The [results](orbit_product.json) give the deduplicated pair hash,
the counts for each coefficient and a first example.
[Initial factors](../../../../prime-candidate-shortcut/verified-factors.json)
· [Additional reports](../../../../prime-candidate-shortcut/20261215/deep-screen.json)
· [Last interval](../../cofactor/p1-records/audit.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B orbit_product.py
