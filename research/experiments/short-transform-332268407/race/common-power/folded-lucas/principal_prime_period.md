# Minimum binary linear recurrence dimension on prime inputs

Let H be a finite set of odd primes. Among all purely periodic binary sequences f such that \(f(q)=[q\in H]\) at **every odd prime q**, the least degree of a homogeneous linear recurrence over \(\mathbb F_2\) is

\[
 \boxed{\displaystyle \sum_{p\in H}(p-1)+(|H|\bmod2).}
\]

This allows arbitrary values at composite inputs. The zero sequence has degree zero. The result concerns linear production of the answer bit with no transient prefix. Nonlinear decoding, an algorithm specialized to a bounded interval, or evaluation of just one input can have different costs.

## Application to Mersenne numbers

For any finite list S the [cyclic trace bit](principal_factor_trace.md) has finite support on odd prime inputs. All prime-power orders in its indicator sum are greater than one, so each can contribute at just one prime input if the order itself is prime.

* For \(S=\{1+2pk\le2^{91800}:k\ge0\}\) with prime \(151<p<2^{31}\), every divisor d of \(2^n-1\) is covered when n is prime, \(n\le91768\), and \(p\nmid 2^n-1\). Indeed \(d(d^{-1}\bmod 2p)<2^{91800}\). For the four exponents used in the [rank certificates](principal_factor_trace_rank.py), coprimality is checked below. Thus \(C_n=2^n-1\) and the bit is one at all 8,865 odd primes in this range. The lower bound is **384,817,679**. Additional nonzero prime inputs can only raise it.
* For the shared prefix of all odd j up to \(10^9\), at a prime \(335544235\le q\le500000000\) the only possible nontrivial divisor of \(2^q-1\) in range is \(2q+1\). It must be prime, since a smaller prime divisor is impossible. It divides exactly when it is prime and \(q\equiv3\bmod4\), by the quadratic character of 2. These 266,893 hits force degree at least **111,343,733,042,471** in a recurrence correct on all odd primes. A segmented sieve and modular powering agreed on the hits. This is a lower bound on an exact global recurrence for the bit, even though testing the first multiplier directly is cheap.

## Proof

For the upper bound use the XOR of the functions \([p\mid n]\) over H. Each is the sum of the nth powers of all pth roots of unity in the algebraic closure of \(\mathbb F_2\). Only the root 1 can coincide between different primes. It survives exactly when \(|H|\) is odd. The surviving roots are closed under squaring, so their product of linear factors is a binary recurrence polynomial.

For the converse, write the least period as \(2^v L\), L odd. On each odd residue class modulo \(2^v\) consider f as a function of \(n\bmod L\) via the Chinese remainder theorem. For \(v=0\) use a single slice. Every slice vanishes on all units modulo L by Dirichlet's theorem on primes in arithmetic progressions and finiteness of H. In particular each \(p\in H\) divides L.

Let F be the union of the Fourier supports of these slices on \(\mathbb Z/L\), with coefficients in the algebraic closure of \(\mathbb F_2\). Each support is closed under multiplication by 2 because its function has binary values. The recurrence degree is at least \(|F|\). Indeed the power of the shift that advances by one modulo L and zero modulo \(2^v\) is a power of the original shift. Each frequency in F supplies a distinct eigenvalue on the span of shifted sequences, by projecting to a slice. This span has dimension the minimal recurrence degree. In the equality case all eigenvalues of that power are simple, and the shift itself is diagonalizable because it commutes with that power. Hence the least period is odd.

### Relations on the unit inputs

Factor L into odd prime powers \(\ell^a\) and use the corresponding frequency coordinates. In the coordinate of size \(\ell^a\), group frequencies by their residue b modulo \(\ell^{a-1}\). Each group has \(\ell\) columns indexed by \(b+j\ell^{a-1}\), \(0\le j<\ell\). On unit inputs their sum is zero, by summing a geometric progression. These relations are independent since their supports are disjoint. They give every relation because the Fourier matrix is invertible and restricting to units deletes exactly \(\ell^{a-1}\) rows.

In each group call \(j=0\) the anchor. On unit inputs the anchor column equals the sum of all nonanchor columns. All nonanchor columns together are a basis on the units. Taking tensor products gives the basis for any set of coordinates restricted to units.

Fix \(p\in H\) and use the slice that contains \(n=p\). Restrict every coordinate except p to units. The function is nonzero there since \(f(p)=1\), and it vanishes when p too is restricted to units. Expand in the nonanchor bases of the other coordinates. At least one coefficient function of the p-coordinate is nonzero and vanishes on its units. In some p-group its Fourier coefficients must all be the same nonzero scalar, by the relations just proved.

Thus for each of its \(p-1\) nonanchor choices there is a supported tuple with that p-coordinate. For every other coordinate the tuple has either the anchor or the particular nonanchor of the selected basis column in that coordinate. Choose one such tuple for each nonanchor p-coordinate. They are distinct.

### Counting the selected frequencies

For each p rotate its selected tuples by multiplying every coordinate by \(2^t\), choosing t uniformly over a full cycle modulo L. The selected tuples stay in F. The total number of selections, counting repetitions across different primes, is \(\sum_{p\in H}(p-1)\).

Fix a tuple y in F having k nonzero coordinates. Only one of those k coordinates can serve as the selecting p on any given selection. For a fixed such p, every other nonzero coordinate \(\ell\) of y forces at most one value of \(t\bmod\operatorname{ord}_\ell(2)\).

* If its selected group has nonzero lower residue b, both allowed digits have that same residue. Reducing the rotated coordinate modulo \(\ell^{a-1}\) and dividing out the power of \(\ell\) in b fixes \(2^t\bmod\ell\).
* If b is zero, a nonzero result requires the unique allowed nonanchor. Its rotation also fixes \(2^t\bmod\ell\).

Consequently the probability that p selects y is at most \(1/d\), where d is the order of 2 modulo the product of the other \(k-1\) primes, taking \(d=1\) for the empty product. For \(k\ge2\),

\[
 2^d-1\ge 3^{k-1},\qquad d\ge k.
\]

The expected number of selections of y is at most one. It is strictly below one if \(k\ge3\), since \(3^{k-1}>2^k-1\). For \(k=2\) equality would require two distinct primes both having order 2, which is impossible. A tuple with no nonzero coordinates is never selected. Summing expectations proves the lower bound \(\sum(p-1)\).

### The parity term

Equality in this lower bound forces an odd period, no zero frequency, and only single-coordinate frequencies. Each active prime p has exactly \(p-1\) frequencies, and every other coordinate is absent. Hence \(f(n)=\sum_{p\in H}g_p(n\bmod p^{a_p})\), and vanishing on all units forces each \(g_p\) to be constant \(c_p\) on its units, with \(\sum c_p=0\).

A group with nonzero lower residue contributing to \(g_p\) would need all p coefficients equal and nonzero. Only \(p-1\) are available. In the zero-residue group the anchor is absent, so all \(p-1\) nonanchors have coefficient \(c_p\). At \(n=p\) this coordinate contributes \((p-1)c_p=0\), and the other coordinates contribute \(c_p\) in total. Therefore \(c_p=1\) for all p and \(|H|\) must be even. Odd cardinality requires at least one additional dimension, completing the proof.

## Independent finite check

For 56 periods, including even periods, repeated prime powers and products of three odd primes, the [verification program](principal_prime_period.py) enumerates the possible recurrence polynomials dividing \(x^L+1\) up to the constructive upper bound, using L here for the full test period. It computes \(x^n\) modulo each polynomial, eliminates the constraints at the units by binary Gaussian elimination, and finds all attainable answer patterns at the odd prime divisors. The 1,414 polynomial systems agreed with the formula on all 152 period and label-set combinations. The program also computes the two application counts.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_prime_period.py
~~~
