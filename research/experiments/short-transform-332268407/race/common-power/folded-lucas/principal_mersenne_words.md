# Shared word positions for Mersenne exponents

On the [prior list](principal_quintic.md) of 7,669,879 exponents, two shared calculations and one direct sieve proved **39,382 additional Mersenne numbers composite**. The remaining list has **7,630,497** positions. The reduction is 0.5135% of that list. The new complete factor cutoff is \(q<16p+1\).

The all-one digits of \(M=2^p-1\) yield a short recurrence for ordinary word counts and a common family of possible factors. The shared word tests contributed 55 exclusions, four of which the direct sieve also found. The direct sieve was faster and removed 39,331 positions on its own. The full word criterion still needs either the primitive correction or a very large product. [Replay and all exclusion checks](principal_mersenne_words.py)

## All-one coefficients

Take an odd prime p. Every prime divisor q of M has \(\operatorname{ord}_q 2=p\), so 2 is a quadratic residue and \(q=\pm1\bmod 8\). On the divisors of M the function \(\lambda(n)=[n=7\bmod8]\) is additive on products modulo two.

Work over the binary field. Allow a part of size j in an ordered composition if its coefficient in \(P=z^7/(1+z^7+z^8)\) is one. Count by total size n and number of parts, using X for the latter. Let A count all nonempty compositions and B count those that are a single copy of their shortest period. As in the [earlier word calculation](principal_words.md),
\[
 A_n(X)=[z^n]\frac{XP}{1+XP}
       =[z^n]\frac{Xz^7}{1+(1+X)z^7+z^8},\qquad
 B_n(X)=\sum_{d\mid n}\mu(d)A_{n/d}(X^d).
\]
Since \(A_n(1)=\lambda(n)\), Möbius inversion gives \(B_M(1)=1\) precisely when M is a power of one prime congruent to 7 modulo 8. In fact \(\lambda(n)\) counts such prime powers dividing n modulo two. M cannot be a higher power. Even powers fail modulo eight, and for odd \(e>1\), \(a^e+1\) with odd \(a>1\) has an odd factor greater than one from the geometric quotient. Thus \(B_M(1)\) is the primality bit.

Put \(L=\lfloor p/3\rfloor,\ r=p-3L,\ Y=1+X\). The ordinary count has the exact form
\[
 F_p=\frac{A_M(X)}X
   =\sum_{h=0}^{L-1}\prod_{i=1}^h(1+X^{2^{p-3i}})
   =\sum_{h=0}^{L-1}Y^{(2^p-2^{p-3h})/7}.
\]
In particular \(F_{p+3}=1+Y^{2^p}F_p\), including intermediate composite exponents. To prove it, expand the denominator in \(Yz^7\). The term of degree j in Y can contribute only for \(j=8a\). Its coefficient is \(\binom{U-1+a}{8a}\) with \(U=2^{p-3}\) and \(7a\le U-1\). The constant term is one. For positive a, Lucas' theorem requires \(8a\ge U\), since \(8a\) must fit the binary digits of \(U+(a-1)\). When \(U<8\) no positive a works. Otherwise write \(a=U/8+b\). The lower bits give precisely the same test with \(U/8,b\) in place of \(U,a\). This proves the recurrence.

There is an additional compression for field evaluation. Formally,
\[
 F_p^8+Y^{2^p}F_p=1+Y^{8(2^p-2^r)/7}.
\]
For \(p>3\), on \(\mathbf F_{2^p}\) with \(X\ne1\) write \(Y=Z^{-7}\), possible uniquely since \(7\nmid M\). Then
\[
 Z^{2^p}F_p=\sum_{i=1}^{L} Z^{2^{r+3i}} .
\]
A zero of the right side is fixed by the \(3L\)-th Frobenius power, by adding its eighth power. Since \(\gcd(p,3L)=1\), a nonzero such Z must be 1, giving \(X=0\). At \(X=1\), \(F_p=1\). Thus no nonzero field input gives a zero of \(A_M\), even for composite M. The costly information in the primitive count comes from proper divisors.

## A set of small integers shared by all large p

The nonzero degrees of \(A_M\) have the form
\[
 j=1+\sum_{h=1}^i c_h2^{p-3h},\qquad c_h\in\{0,1\},\quad c_i=1,\quad L-i\text{ odd}.
\]
The empty sum is allowed when L is odd. A selection with last bit i occurs in exactly \(L-i\) prefixes. The weight is \((2^L-(-1)^L)/3\). Multiplication by \(8^i\bmod M\) rotates j to
\[
 z=8^i+\sum_{h=1}^i c_h8^{i-h},
\]
with the same gcd against M. Thus the possible z have octal digits zero and one, starting and ending in one. Their construction is independent of p.

The first scan uses \(1\le i\le18\). When \(L-i\) is even, replace z by \(z(1+8^a)\) with a odd and \(i<a\le i+2\). This gives disjoint octal positions and the required last-bit parity. The new factor is a unit because two has odd order modulo every prime dividing M. Thus every tested z is equivalent to a genuine support position at each prize exponent.

The second scan allows internal digits \(-1,0,1\), with the leading digit one and the last digit either sign, through \(i=12\). Each signed z arises from a difference of two rotated support positions. Choose \(h>i+1\) with \(L-h\) odd and \(h<L\). Give each word the same high and low digit one and choose its interior digits so the difference is \(8z\). Division by eight preserves all gcds.

For each z the replay factors z once. For every prime factor \(q\ge2\cdot335544235+1\) with \(q=\pm1\bmod8\), factor \((q-1)/2\) to locate possible prime exponents in the interval. Check \(2^p=1\bmod q\) for each possibility. Independent checks verify both primes and run the trace recurrence for \(2^p+2^{-p}\). At a prime q this trace equals two exactly when \(2^p=1\bmod q\).

| Screen | Integers tested | Possible (word, q, p) | Factor hits | Distinct p | Additional exclusions in order | CPU s |
|---|---:|---:|---:|---:|---:|---:|
| Positive digits | 262,143 | 1,617 | 143 | 137 | 19 | 1.508 |
| Signed differences | 531,440 | 1,125 | 275 | 260 | 36 | 0.603 |
| \(q=14p+1\) | 291,822 prime pairs | 291,822 | 41,831 | 41,831 | 39,327 | 0.085 |

For example \(p=336556889,\ q=8077365337\) came from \(z=4466783031361\). The largest new sparse factor was \(q=77424525889=192p+1\) at \(p=403252739\), itself a signed word. The full \(14p+1\) sweep includes \(p=335556413,\ q=4697789783\).

## Complete comparison and reproducibility

For \(q=14p+1\) to be a factor, \(p=1\bmod4\) is necessary by the quadratic condition. Primality of q requires \(p=2\bmod3\). Sieve both progressions at \(p=5\bmod12\) through the square root of the largest q. Center each modular square first so \((7\cdot500000000)^2<2^{64}\). Independent FLINT powering covered every prime pair. FLINT primality and the trace check covered every hit. Those controls cost another 0.422 CPU seconds. The previous screen covered \(q<14p+1\). Since all possible factors are \(2bp+1\), this now covers \(q<16p+1\).

The replay checks each hit against the earlier archive and \(b=1,3,4,5\) tests. It also reconstructs all 7,669,879 previous entries in blocks, verifies the [original checksum](principal_quintic.md), removes the union of all hits, and checks the new checksum. The remaining exponents sum to 3,185,913,508,148,379. Their SHA-256 as sorted little-endian unsigned 32-bit words is
~~~text
5dce0840ad5fe29347525b2576f567396d4f579c0b8cf61e7ecb6e7e5e139710
~~~
The recorded per-stage digests cover sorted ASCII rows consisting of p, q and the first generating z, separated by single spaces, with a final newline on each row. The direct sieve uses z equal to zero. The entire replay took 5.18 user CPU seconds and peaked at 198 MB resident memory on one low-priority process.

## An exact collision test and its cost

For an exponent interval \([A,T]\) with \(A>3,\ w=\lceil T/2\rceil<A\), take the product of all signed words with \(1\le i<w\) as above. For every prime p in the interval this single product is coprime to M precisely when M is prime.

Indeed the \(2^w\) zero-one sums on powers \(8^j,\ 0\le j<w\), are distinct modulo M. Rotation maps the weights to distinct binary positions \(3j\bmod p\) using fewer than p positions. If M is composite, some prime factor is at most \(\sqrt M<2^w\), so two sums coincide there. Their difference, after stripping powers of eight and a possible sign, occurs in the product. No single difference vanishes modulo M. Consequently even a gcd equal to M proves compositeness. At \(w=250000000\) the product has \(3^{w-1}-1\) terms, over \(2^{396226404}\) by \(3^{53}>2^{84}\). The tested implementation cannot evaluate that product at prize size.

Direct composition enumeration through length 63 verified the ordinary and primitive counts. A separate polynomial recurrence checked every all-one length through exponent 17, and field gcds and the eighth-power identity were checked at the prime exponents above three in that range. On all odd prime exponents through 47 the Möbius parity matched independent primality tests. The positive-digit gcds missed the composite at \(p=11\). The full signed product classified every label in four intervals ending at 7, 11, 19 and 23, including gcd 2047 at \(p=11\).

Replay from this directory with Python 3.12, python-flint 0.9.0 and NumPy 2.5.5.
~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_words.py
~~~
