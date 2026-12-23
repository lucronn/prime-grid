# A signed Mersenne test from the quadratic Gauss sum

The quadratic residues of p give the exact p-bit word required of
\(p^{2^{p-2}}\bmod(2^p-1)\) at a Mersenne prime. This prediction took
the same sign on all 302 odd prime exponents through 2,000. Comparing
the actual power retained all 14 primes and rejected 287 of 288
composites. At p = 11 the composite 2,047 passes with residue 906.
The comparison still needs \(p-2\) modular squarings.

[Replay](grid_census_gauss.py) · [Related shift powers](principal_phase_table.md) · [Discovery estimate](grid_census.md)

## Why the sign is fixed

Put \(M=2^p-1,\ h=(p-1)/2,\ \epsilon=(-1)^h,\ E=(M-1)/2\)
for odd prime p. For coprime \(1\le a<b\) write \(u=[a^{-1}]_b\)
using the least positive residue. The Jacobi symbol satisfies
\[
 J(a,b)=\left(\frac{2^a-1}{2^b-1}\right)
 =\begin{cases}1&2u\le b,\\-1&2u>b.\end{cases}
\]
For \(a=1\) this is immediate. Otherwise reciprocity gives
\(J(a,b)=-J(b\bmod a,a)\). With \(v=[b^{-1}]_a\), the equality
\(au+bv=1+ab\) puts \(2u>b\) exactly when \(2v\le a\).
Induction proves the formula. Direct Jacobi symbols agreed on all
75,915 coprime pairs with \(b<500\).

Use the Legendre symbol modulo p to form
\[
 G=\sum_{i=1}^{p-1}(i/p)\,2^i
 =\prod_{\substack{1\le d<p\\d\ \mathrm{odd}}}(2^d-2^{-d})\pmod M,
 \qquad G^2=\epsilon p\bmod M .
\]
To verify the product, first replace 2 by a primitive complex p-th
root \(\zeta\). The sum has squared absolute value p by character
orthogonality. In its squared magnitude, writing \(i=tj\) leaves
the inner sum over nonzero j equal to \(p-1\) for \(t=1\) and
\(-1\) otherwise. The product has squared absolute value p because
the exponents \(\pm2d\) cover all nonzero residues and
\(\prod_{i=1}^{p-1}(1-\zeta^i)=p\). Conjugation multiplies both by
\(\epsilon\), so their squares agree. To fix the sign put
\(\pi=\zeta-1\). Modulo \(\pi^{h+1}\) the first surviving term in
each is \(-\pi^h/h!\). For the sum use \((i/p)=i^h\bmod p\)
in each coefficient \(\sum_i(i/p)\binom{i}{j}\) with \(j\le h\).
For the product use \(\prod_{d\ \mathrm{odd}}2d=(p-1)!/h!\).
Here p is divisible by \(\pi^{p-1}\). Specialization to 2 is valid
since \(\Phi_p(2)=M\).

Two is a square modulo M. Each product factor has Jacobi sign
\(J([2d]_p,p)\), negative exactly when \([d^{-1}]_p\) is odd.
Such odd d pair under inversion except for 1. Consequently
\((G/M)=-1\) and \(B=-G\bmod M\) has Jacobi sign +1 on every input.
If R has ones in the positions of the nonzero quadratic residues
modulo p, \(G=1+2R\bmod M\). Rotating R by one leaves bit 1 empty,
so adding one gives Hamming weight \(h+(h\bmod2)\). The replay
checks the rotated word against the character sum and independently
checks the product for \(p<300\).

## What the actual power adds

Set \(Q=p^{2^{p-2}}\bmod M\). Since \(B^2=\epsilon p\bmod M\),
we have \(Q=B^{E+1}\bmod M\). Therefore
\[
 Q=B\ \Longleftrightarrow\ B^E=1,\qquad
 Q^2=\epsilon p\ \Longleftrightarrow\ B^{M-1}=1\pmod M .
\]
A prime passes the signed condition by Euler's criterion.
The second condition is ordinary Euler testing at base p since
\((p/M)=\epsilon\) by reciprocity and \(M=1\bmod p\).
Both tests had the same single false pass through 2,000. Their
equivalence on all Mersenne inputs remains open here.

Given the unsigned pass, the signed pass requires B to have odd order
at every prime q dividing M. Lifting to a prime power adds only an odd
factor to the order. At \(q=7\bmod8\) an even order means a negative
Legendre sign. These failures must occur an even number of times
counting multiplicity since the total Jacobi sign is positive and
\(B^E=\pm1\bmod q\) forces B square at \(q=1\bmod8\).
The replay checks two local failures. Each q divides M and yields
\(Q=-B\bmod q\). These examples compare individual components only.

| p | q | B modulo q | Q modulo q | Legendre sign of B |
|---:|---:|---:|---:|---:|
| 131 | 263 | 55 | 208 | −1 |
| 179 | 1,433 | 146 | 1,287 | +1 |

An unsigned pass also restricts the size of each prime power
\(q^e\parallel M\). Put \(d=\gcd(E,(q-1)/p)\). The order of
\(\epsilon p\) modulo \(q^e\) divides \(pd\) since \(q\nmid E\).
Thus \((\epsilon p)^d\) belongs to the group of p powers of two.
All integers \((\epsilon p)^{ad}2^b\) for nonnegative a,b with
\(ad\log_2 p+b<\log_2(q^e/2)\) have distinct residues by size and
unique factorization. They lie in this same group. Their count
dominates the area of the triangle by rounding coordinates down.
Hence \((\log_2(q^e/2))^2\le2pd\log_2p\).

## A second prediction from the same shift symbols

For \(i\ne0\bmod p\), put \(u=[i^{-1}]_p\). The Jacobi symbol of
\(1+2^i\) is \(J([2i]_p,p)J(i,p)=(-1)^u\operatorname{sgn}(p-2u)\)
for \(1\le i<p\). Summing over u and including i = 0 gives
\(\epsilon\) on every input. For a prime, Euler's criterion then gives
\[
 \sum_{i=0}^{p-1}(1+2^i)^E
 = p\sum_{\substack{0\le k\le E\\p\mid k}}\binom Ek
 =\epsilon\bmod M .
\]
The first equality follows by summing the geometric series, with
each \(2^k-1\) a unit for \(p\nmid k\). Through p = 257 this powered
sum retained 11 primes and rejected all 43 composites. At p = 11
it returned 22. Direct binomial sums agreed through p = 13. A separate
Python integer implementation checked the signed and aggregate
comparisons against Lucas–Lehmer over both full test ranges.

## Reusing the predictions

* [Doubling orbits](grid_census_orbit.md) reduced 6,328 powers to
  2,965 over the 52 cases with \(7\le p\le257\). The smallest count
  for this formula in the archive is 166,105,576 for a single candidate.
* [Short product identities](grid_census_products.md) through 14
  factors in total reduce to cancellations and \(1+2^3=(1+2)^2\)
  after folding shifts. This is a bound on identities of the bases.
* [Quadratic norm coordinates](grid_census_coords.md) gave the
  first 64 bits by two methods at three prize-size exponents.
  The norm equation also held for all 96 composite controls.

## CPU cost

Medians of six alternating runs over each full batch, in milliseconds.
FLINT checked primality independently. Timings include prediction
and the actual power for the signed screen.

| Prime exponents | Cases | Lucas–Lehmer | Screen |
|---|---:|---:|---:|
| 521–1,021 | 75 | 28.037 | 14.6725 signed |
| 127–181 | 12 | 0.415 | 11.140 powered sum |

FLINT performs modular powering in native code. The Lucas–Lehmer
loop calls FLINT from Python at every step. The ratio reflects these
implementations at small sizes. A composite can survive the signed
screen, so survivors need a separate proof. The aggregate needs p
powers in the measured implementation. Neither experiment supports
a reduction in the prize-scale discovery estimate.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_gauss.py
~~~
