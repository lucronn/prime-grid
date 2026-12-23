# A periodic Lambert identity and the cost of shifting its index

The first layer of the [weighted theta coefficient](proth_cm58theta.md)
has a logarithmic derivative at the **candidate index** \(n\).
The original square index \(M\) has a known factorization from the
small multiplier. At that index every finite collection of periodic
divisor sums modulo powers of five has indistinguishable inputs
with different answers, even for a fixed exponent and an unbounded
multiplier. Seven finite pairs below test both indexing choices
on reduced exponents. [Replay](proth_cm58lambert.py)

Write \(s\) positive odd and prime to three, \(u\ge k\ge1\),
\(S=2^u s,\ M=S^2/4,\ n=1+232M\). Use \(R_k\bmod5^k\)
as defined in the weighted theta calculation.

## A positive identity at \(n\)

Let \(C_0\) count positive points \(x^2+58y^2=n\) whose signed
coordinate \(X=1+58a\) has \(4\nmid a\). The two divisor types
in the [coordinate calculation](proth_cm58theta.md) are
\(d=gb^2+(58/g)c^2\), \(b\) odd. At \(g=29\) one has
\(d=5,7\bmod8\). At \(g=1\) one has \(d=1\bmod8\) exactly when
\(c\) is even. Thus \(4\mid a\) corresponds precisely to
\(d=1\bmod8\). The complementary divisors give the same answer,
including the pair \(1,n\). Consequently
\[
          2C_0=\sum_{d\mid n}[d\not\equiv1\bmod8],
          \qquad R_1=C_0\bmod5 .
\]

Let \(e(d)\) be the least nonnegative inverse of \(d\bmod5^k\)
when \(5\nmid d\) and \(d\not\equiv1\bmod8\), and zero otherwise.
It has period \(8\cdot5^k\). Put
\[
 P(q)=\prod_{d\ge1}(1-q^d)^{-e(d)},\qquad
 \frac{qP'(q)}{P(q)}=\sum_{d\ge1}d e(d)\frac{q^d}{1-q^d}.
\]
Since \(1+3S^2\ne0\bmod5\), every divisor of \(n\) is invertible
modulo \(5^k\). The coefficient at \(q^n\) equals \(2C_0\bmod5^k\).
This gives the first count at arbitrary precision. Its direct
divisor evaluation requires the factors of \(n\).

## What a periodic Lambert observation sees

For index \(m\) and period \(L\) keep the entire table
\[
 T_L(m)_{i,j}=\#\{d\mid m:d\equiv i,\ m/d\equiv j\bmod L\}.
\]
It evaluates every coefficient at \(q^m\) of
\(\sum_{a,b\ge1} h(a,b)q^{ab}\) with \(h\) periodic in both
arguments modulo \(L\). This includes periodic Euler-product
logarithmic derivatives after taking a common period with the
output modulus, and ordinary Eisenstein divisor sums with
periodic characters and nonnegative integer powers. Powers of
\(q\,d/dq\) multiply by powers of \(m\). One may decode the
resulting tables jointly by any function.

At \(u=9,\ s=3073+6i\), the following pairs have identical
**integer** tables at the indicated indices. Every candidate is
squarefree with all prime factors above \(2^{24}\). The left
label always has \(R_3=0\). Each label is prime or a semiprime,
so supplying one factor suffices to check the claim.

| Table index | Period | Left index (factor) | Right index (factor) | Right \(R_3\) |
|---|---:|---:|---:|---:|
| \(M\) | 89,088,000 | 47,009,433 (prime) | 61,857,433 (28,268,819) | 1 |
| \(M\) | 89,088,000 | 47,038,178 (prime) | 61,886,178 (21,865,937) | 5 |
| \(M\) | 89,088,000 | 47,473,918 (prime) | 62,321,918 (114,132,329) | 25 |
| \(n\) | 89,088,000 | 41,904,375 (27,088,993) | 56,856,434 (22,801,313) | 5 |
| \(n\) | 89,088,000 | 78,937 (31,808,297) | 2,669,562 (21,451,033) | 25 |
| Both | 87,000 | 58,223,191 (17,934,361) | 29,469,691 (18,994,793) | 5 |
| Both | 87,000 | 40,195,846 (22,702,417) | 1,959,346 (18,874,417) | 25 |

The first three pairs have the same bit lengths at both indices.
For these and the last two pairs the two multipliers are primes
congruent modulo the indicated period. The periods are
\(2^{13}\cdot3\cdot29\cdot125\) and \(8\cdot3\cdot29\cdot125\).
The equalities persist at every period dividing the displayed one.
The second-layer examples also differ modulo 25. The last layer
in each group agrees through 25 and separates modulo 125.

The replay verifies the stated factors by FLINT primality and exact
division, constructs all divisor tables, then uses the
[norm lift](proth_diffusion_fareywhole.md) and independent Cornacchia
depths to verify each nontrivial weight. The pairs were found by
matching tables of small factorizations and by projecting primes
\(p=x^2+58y^2\) back to \(2^u s=\pm y/x\bmod p\).

## Uniform obstruction at the square index

Fix any \(u\ge k\), even the prize exponent, and let \(s=3073+6i\)
range without an upper cutoff. Allow finitely many observations
of \(T_L(cM)\bmod5^K\) with any fixed periods, positive rational
rescalings \(c\), and precisions. For nonintegral \(cM\) use an
empty table. Take common \(K\ge1\), and let \(A\) be a common
multiple of six, all periods and all rescaling numerators and
denominators. Fixed dilations and ordinary coefficient extractions
at multiples of the index are thus included.

* For every starting label satisfying
  \(\sum_{p^e\parallel n}\lfloor e/2\rfloor\le1\), these data
  recur at infinitely many labels satisfying the same bound and
  failing level one. For a squarefree starting label the new
  candidates can all be squarefree.
* The data alone cannot compute \(R_k\) on the whole unbounded
  family, regardless of whether that exponent has a prime.
* If \(s\) has a prime divisor of exponent one coprime to \(A\),
  the first assertion even holds with the **exact integer** tables.

To see the first claim, replace \(s\) by \(s'\) obtained by
multiplying by \(r=4\cdot5^{K-1}\) distinct new primes, all one
modulo \(A\). A new prime has exponent two in \(cM'\) whenever
the index is integral. The three choices of divisor exponent leave
both residues unchanged. Each table is multiplied by
\(3^r=1\bmod5^K\). For the exact-table variant replace just the
specified prime by a new one congruent to it modulo \(A\).
Corresponding divisor pairs then have exactly the same residues.

Strengthen these progressions at primes \(\ell\mid A\) as needed
to preserve \(s\bmod\ell^{v_\ell(n)+1}\) and hence all old
multiplicities there. Choose a fresh prime \(p=59\bmod232\).
Such primes exist by Dirichlet's theorem. They split since
\((-58/59)=1\), and fail level one since they are three modulo
eight. Avoid \(p\) in the fixed factors of \(s'\). Write
\(s'=b z\), leaving the last new prime \(z\) variable. The new
candidate is
\[
                        N(z)=1+Cz^2,\qquad C=58(2^u b)^2.
\]
At \(p\) there are two simple roots, so impose a unit residue class
on \(z\bmod p^2\) with \(p\parallel N(z)\). The sieve below makes
\(N(z)\) squarefree outside the preserved primes. The first-layer
count is then a unit modulo five by the
[multiplicity calculation](proth_cm58theta.md).

For the second claim start with \(s\) divisible by every prime
of \(A\) except 2 and 3, still \(s=1\bmod6\), so \(n\) is coprime
to \(A\). The construction gives a squarefree failure. Repeat it
with \(v_p(N(z))=10^k-1\) imposed instead, by lifting at \(p\)
and excluding the next lift. Here Dirichlet's theorem alone
suffices. The [oriented divisor class](proth_cm58theta.md)
at level \(k\) lies in \(C_2\times C_{2^k}\), and each weight
depends only on this class. Holding the other prime exponents
fixed, the \(10^k\) choices at \(p\) are \(5^k\) copies of a
complete block of \(2^k\) exponents. Hence the weighted sum over
divisors is zero modulo \(5^k\). Dividing by two for complementary
pairs preserves zero. This label has the same observed tables and
a different exact coefficient.

### Squarefree sieve for the new prime

In addition to the fixed congruences, avoid all unwanted
\(\ell^2\mid N(z)\) for primes \(\ell\le100\) by CRT. At an
unrestricted odd prime at most two unit classes modulo \(\ell^2\)
are forbidden. At primes dividing \(C\) none are. This gives a
fixed reduced progression modulo \(Q\) for the prime \(z\).
As \(V\) tends to infinity it contains
\((1+o(1))V/(\varphi(Q)\log V)\) primes up to \(V\).

For \(100<\ell\le V^{1/4}\), \(\ell\nmid Q\), the
Brun–Titchmarsh inequality on the at most two extra progressions
modulo \(Q\ell^2\) removes at most
\(10V/(\varphi(Q)\ell(\ell-1)\log V)\) for sufficiently large
\(V\). The summed loss is at most a tenth of the main scale.
For \(V^{1/4}<\ell\le V^{2/3}\), counting all integers in the
two residue classes costs \(O(V^{3/4}+V^{2/3})\).

For larger \(\ell\), write \(N(z)=d\ell^2\), so \(d=O_C(V^{2/3})\).
At fixed \(d\) the positive numbers \(\ell\sqrt d+z\sqrt C\)
from solutions have reciprocal \(\ell\sqrt d-z\sqrt C\).
The ratio of any two, ordered larger over smaller, has integral
half-sum with its reciprocal. That integer exceeds one, so the
ratio exceeds two. Each \(d\) allows \(O_C(\log V)\) solutions.
The total loss is \(o(V/\log V)\), proving infinitude.

## Scope and cost

The uniform argument concerns the square index and fixed rescalings
over unbounded multipliers. The finite witnesses also test the
shift to \(1+232M\). Additive convolutions, shifts beyond the
displayed cases and formulas specialized to the bounded prize
interval require separate analysis.

On 147 small labels the logarithmic derivative agreed at all
three precisions with direct counts, 74 of which were positive.
The single-thread nice-19 M4 replay took 0.010436 internal CPU
seconds, 0.34 elapsed seconds and 41,517,056 peak resident bytes.
Pair discovery and development were additional. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58lambert.py
~~~
