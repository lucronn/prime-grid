# Reading a prime count with equal-block partitions

For each input n let
\[
 E_a(n)=\frac{(an)!}{(n!)^a a!}
       =\prod_{i=2}^{a}\binom{in-1}{n-1}.
\]
This counts ways to divide \(a n\) labeled objects into \(a\) unordered groups of size \(n\). The product follows by choosing the other members of the group containing a distinguished object and repeating.

There are two different ways to use it on the [8,425,946 screened Proth candidates](principal_factorial_batch.md).

* With enough blocks the remainder of \(E_a(n)\) modulo n is exactly the prime indicator. This bypasses the earlier common rational denominator and the real rounding step. It introduces a separate partition count for each candidate.
* For the decision alone, \(a=\lceil n^{1/5}\rceil\) blocks and one additional binomial coefficient suffice. Two blocks and a longer sequence of binomial coefficients work as well. These versions return a gcd equal to one exactly on primes in this family.

The first binomial in the product already has exponentially many bits in the bit length of n. The small benchmarks favor direct primality testing. No measured reduction in the discovery budget follows. [Reproducible calculations](principal_factorial_partitions.py) · [Limits on cancellation at a shared factorial index](principal_factorial_inclusion.md) · [Actual Mersenne carry projections](principal_mersenne_eight.md)

## What the partition count detects

For prime q write \(s_q(x)\) for the sum of the base-q digits. Legendre's formula gives
\[
 (q-1)v_q(E_a(n))=a(s_q(n)-1)+s_q(a)-s_q(an).
\]
Since carrying can only decrease a digit sum, \(s_q(an)\le s_q(a)s_q(n)\). Hence
\[
 v_q(E_a(n))\ \ge\ (s_q(n)-1)v_q(a!).
\]
If \(n=q^e\), every factor in the product is one modulo q by Lucas' theorem. The bottom e digits of both indices are all \(q-1\) and the remaining lower digits vanish.

The target inputs exclude higher powers independently. Write \(n=1+2^m A h\) as in the shared factorial family. Since \(Ah\) has at most 1,511,023 bits and \(m=330681884\), a positive integer square root would be strictly between 1 and \(2^{m-1}-1\) yet congruent to \(\pm1\bmod 2^{m-1}\). For an odd power \(n=u^r,\ r>1\), the quotient \((u^r-1)/(u-1)\) is odd, forcing \(u=1\bmod 2^m\), again impossible. The [Mersenne list](principal_carry_projection.md) excludes higher powers separately.

## Full remainder and 24-bit count

Suppose n is odd, has no prime divisor below \(\ell\ge2\), and \(n\ge\ell^4\). Choose \(a\ge\lceil n/\ell^2\rceil\). For an input with at least two distinct prime factors, let \(q^e\Vert n\). Then \(s_q(n)\) is odd and at least three.

* If \(e\ge2\), the other factor is at least \(\ell\). Thus \(a\ge q^e/\ell\ge q^{e-1}\). The digit bound gives \(v_q(E_a(n))\ge 2q^{e-2}\ge e\).
* If \(e=1\) and \(q\le a\), the digit bound suffices again.
* If \(q>a\), then \(q>\sqrt n\). Write \(j=n/q\), so \(\ell\le j<q\). We have \(aj\ge q\). Adding a copies of n in base q causes a carry. This puts q into the multinomial and \(q\nmid a!\).

Consequently \(E_a(n)\bmod n\) equals zero for these composites and one for primes. The bound on a is sharp for \(n=\ell q\) with primes \(\ell<q\), \(q>\ell^3\). When \(a<q/\ell\) the base-q addition has no carry. This also supplies counterexamples on the [arithmetic progression preserving the original sieve](principal_factorial_inclusion.md). Choose \(\ell=2097169\), the first prime above \(2^{21}\). For any surviving h, the residue class \(q\equiv n_h(B_0)/\ell\bmod hL\) is invertible, so Dirichlet's theorem gives arbitrarily large q in this class. The size assumption matters for the stated formula. For \(n=35,\ell=5\), two blocks miss the factor five.

For the actual list, \(n\equiv1\bmod2^{128}\) and \(v_2(E_a(n))\ge v_2(a!)\ge128\). The quotient identity is
\[
 -\left\lfloor E_a(n)/n\right\rfloor\equiv [n\ {\rm prime}]\pmod{2^{128}} .
\]
Thus the sum of negative quotients modulo \(2^{24}\) suffices for the count. The [packed weights](principal_factorial_batch.md) give locations for up to four hits with 128 bits. For smaller test inputs, multiplying the negative quotient by n before reducing works even when \(n\not\equiv1\bmod2^{24}\), provided \(2^{24}\mid E_a(n)\). The quotient can be computed from \(E_a(n)\bmod 2^{24}n\). Computing only \(E_a(n)\bmod 2^{24}\) always gives zero in this regime.

The small case \(n=2049=3\cdot683\) shows the distinction between detecting a composite and obtaining a zero remainder. At 64 blocks the remainder is 1,773. It is a multiple of three and fails at 683. At 228 blocks it is zero.

## Reducing the number of blocks

In the following gcd tests let n be odd and greater than one. Prime powers always pass because the partition count is a unit at their prime and each additional binomial has top index \(n-1\), with all base-q digits maximal. To prove the converse assume at least two distinct prime factors.

**Cube root.** Take any \(a\ge2\) with \(a^3\ge n\). Then \(\gcd(E_a(n),n)>1\). If the least prime q is at most a, the digit bound proves it. Otherwise \(n=qr\) with primes \(a<q<r\). We have \(r< a^2<aq\), so adding a copies of n in base r forces a carry and \(r\nmid a!\).

**Fifth root.** One additional coefficient suffices when \(a^5\ge n\). Use
\[
 G=\gcd\left(n,\ E_a(n)\binom{n-1}{\lfloor n/a\rfloor}\right).
\]
Suppose \(G=1\). Again the least prime divisor \(q>a\). Since \(q\nmid a!\), adding a copies of n has no carry in base q. Every digit of n is at most \(s=\lfloor q/a\rfloor\). Write the two leading digits as \(D,d\), at positions \(k,k-1\), with \(k\ge2\) since \(n\ge q^2\). In particular
\[
 q>aD,\qquad n\ge Dq^2>a^2D^3 .
\]
The digit at \(k-1\) of \(n-1\) is d. For Lucas' theorem to allow the binomial to be a unit, the corresponding digit
\[
 \left\lfloor\frac{(D\bmod a)q+d}{a}\right\rfloor
\]
must be at most d. If \(a\nmid D\), this forces \(D\bmod a=1,\ d=s,\ t=(q\bmod a)+d<a\). It also gives \(s<a\), hence \(D=1\). Since \(q>a\) is prime, \(t\ge2\).

For \(k\ge3\) the next lower digit of \(\lfloor n/a\rfloor\) is at least \(\lfloor tq/a\rfloor>s\), a contradiction. For \(k=2\) we have \(n=q(q+d)\), and \(q<q+d<2q\). Because q is the least prime factor, \(q+d\) is prime. Adding a copies of n in this base has a carry since \(aq\ge q+d\), another contradiction. Therefore \(a\mid D\), giving \(n>a^5\).

**More binomials.** For \(a\ge3\) use lower indices \(\lfloor n/B_i\rfloor\) with
\[
 B_i=a(a-1)^{i-1},\quad i=1,\ldots,u,\qquad a^2 B_u^3\ge n .
\]
The fifth-root proof first forces \(a\mid D\). If \(B_{i-1}\mid D\) but \(B_i\nmid D\), the digit at \(k-1\) of the new lower index is at least \(\lfloor q/(a-1)\rfloor>s\) because \(q>aD\ge a^2\). Thus \(B_u\mid D\), contradicting the size bound.

For \(a=2\) take \(B_i=2^i\). Let \(j=v_2(D)+1\). Then \(j\le u\) since \(4D^3<n\le4B_u^3\). At position \(k-1\) the lower digit is \(\lfloor q/2+d/2^j\rfloor\). It exceeds d when \(d<s\). When \(d=s\), use \(2^{j-1}\le D\le s\) to get at least \(s+1\).

For each version write g for the resulting gcd. On the actual screened family a composite gives \(g\ge2097169\). Consequently the nearest integer to \(\sum_h 1/g_h^2\) is the exact prime count, since the total composite contribution is below \(8425946/2097169^2<0.000002\). The gcd decisions themselves already suffice to compute the count.

## Controls and cost

The exact factorial and modular binomial implementations agreed on 485 parameter choices. Separate digit and carry checks covered every odd integer from 3 through 99,999, comprising 9,591 primes, 93 higher prime powers and 40,315 other composites. The cube-root and fifth-root tests and the varying-length tests with 2, 3 and 7 blocks all gave the predicted answers. There were 1,875 direct gcd cross-checks below 1,000. The two-block factor alone missed 3,802 composites, including 39. It also misses \(2^{29}-1=233\cdot1103\cdot2089\). The extra binomial in the fifth-root test caught 29 composites missed by the corresponding partition count alone.

With 256 blocks the quotient count passed all 25 nonempty subsets of three small divisor batches, covering 48 appearances including 16 primes. The replay also checks nine sharp boundaries using valuations, three with explicit integers.

Median low-priority CPU times in microseconds on small prime inputs follow. The 64-block column measures the quotient computation on these primes.

| n | Cube root | Fifth root | 64 blocks | Wilson | FLINT primality |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 257 | 4.7 | 2.6 | 66 | 0.40 | 0.074 |
| 769 | 14.7 | 3.8 | 276 | 1.55 | 0.073 |
| 3,329 | 202.7 | 38.3 | 4,539 | 17.5 | 0.075 |

At the two endpoints of the Proth family the full-remainder block counts have 332,192,769 and 332,192,865 bits. The fifth-root version requires 66,438,563 and 66,438,582 bits to write the block counts alone. For two blocks the first factor \(\binom{2n-1}{n-1}\ge 2^{2n-1}/(2n+1)\) already makes the explicit calculation infeasible. Reducing it only after construction leaves that cost intact. Computing its valuation from a known prime divisor was cheap on the actual Mersenne examples. That approach presupposes a compositeness witness.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_factorial_partitions.py
~~~
