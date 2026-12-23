# Where the subset rows cancel

For the [subset test](grid_inspector_mersenne_subset.md), combining
all sizes equal to two modulo twelve gives a row of density one at a
prime and **less than \(2^{-76}\)** at a screened composite. Before
combining, fewer than **one in \(2^{31548}\)** of all possible
subset sizes have a discrepancy at even one address. Choosing a
uniform random subset and inspecting the entire row for its size
gives discrepancy probability below **\(2^{-22300}\)**.

The screened bounds use prime exponents \(332192831\le p<450000000\)
and the recorded trial depths of at least 76 bits from the
[December 20 selection](grid_inspector_mersenne_field.md).
The exact parity can also be computed by two prefix counts below.
This takes \(O(\sqrt M\log M)\) arithmetic operations for
\(M=2^p-1\). The first eligible exponent still requires over
\(2^{166096415}\) floor divisions in one loop.
[Offline replay](grid_inspector_mersenne_subsetfold.py)

## Density after combining

Write \(M=\prod_i a_i\) with \(a_i=q_i^{e_i}\) the full powers of
its distinct prime divisors. The [subgroup formula](grid_inspector_mersenne_subset.md#full-density-versus-vanishing-density)
sums nested subgroups for each prime. All contributions from a given
prime are contained in a single subgroup of size \(a_i\).
At a composite M there are at least two distinct primes, since
an odd-exponent Mersenne number cannot be a proper power.
If every \(q_i>Q=2^{76}\), the support is at most
\[
 \sum_i a_i\le a_1+M/a_1\le Q+1+\frac{M}{Q+1}<\frac M Q .
\]
For the first inequality, the product of two or more integers at
least two dominates their sum. For the second use convexity on
\([Q+1,M/(Q+1)]\). The strict inequality uses \(M>Q(Q+1)^2\).
Thus a single uniformly chosen address in the combined row would
give a one-sided test with false pass below \(2^{-76}\). At address
one the answer is exact. Acquiring either address is the costly part.

## Which sizes can change any address?

In the binary cyclic ring with \(X^M=1\) keep every size k separate:
\[
 H_k(X)=[y^k]\prod_{j=0}^{M-1}(1+yX^j),\qquad
 U(X)=\sum_{j=0}^{M-1}X^j .
\]
At \(k=0,M\) the row is always the constant polynomial one.
For \(0<k<M\) the prediction at a prime is \(H_k=U\).
At a root of order \(d\mid M\), the full product becomes
\((1+y^d)^{M/d}\). At order one every k gives one by the all-one
binary expansion of M. At higher orders U vanishes. Since the
roots are distinct, a discrepancy anywhere occurs **exactly** when
some \(d>1\) dividing M satisfies
\[
   k=dj,\qquad j\text{ uses only set bits of }M/d .
\]
This last condition follows by expanding the powers in binary.
At address one the contribution of each such d is
\(\mu(d)\bmod 2\) by summing inverses of the primitive d-th
roots. The discrepancy test above allows all d, including those
whose contributions disappear at address one.

There are \((2^p+4)/12\) sizes congruent to two modulo twelve.
This is odd for odd \(p\ge3\). Thus their common prediction alone
would give U. The exceptional sizes change that prediction to the
sparse row at a composite.

## A bound in every interval of sizes

Fix \(d>1\) as above, \(b=\lfloor\log_2 d\rfloor\).
The p-bit representation of \(M/d\) repeats after the binary point
in the expansion of \(1/d\). It contains no \(b+1\) consecutive ones.
Indeed a shifted fractional part is at most \(1-1/d\), whereas
that many leading ones would give at least \(1-2^{-b-1}\).

In an interval of \(2^L\) consecutive sizes with \(d<2^L\), the
possible j lie in at most \(2^{L-b}\) consecutive integers. They
are distinct modulo \(2^{L-b}\). Among the low \(L-b\) bits at
least \(\lfloor(L-b)/(b+1)\rfloor\) must be zero. The fraction
covered by this d is at most \(2^{-Z}\) where
\[
 Z=b+\left\lfloor\frac{L-b}{b+1}\right\rfloor,\qquad
 Z-\beta\log_2 d>
 (1-\beta)(b+1)+\frac{L+1}{b+1}-3
 \ge 2\sqrt{(1-\beta)(L+1)}-3
\]
for \(0<\beta<1\). The larger d each cover at most one size.

Take \(\beta=1/4\) for the screened range. There are at most
\(p/76\) prime divisors counted with multiplicity. Hence
\[
 \sum_{d\mid M}d^{-1/4}
 \le(1-2^{-19})^{-p/76}
 \le\exp\left(\frac{p}{76(2^{19}-1)}\right)<2^{17}.
\]
For \(L=p\) there are no larger d. The union bound is
\(2^{20-\sqrt{3(p+1)}}<2^{-31548}\).
Even restricting uniform sampling to the requested size class
increases the bound by less than twelve. At least \(2^{31543}\)
draws would be necessary for 50% probability of observing a
discrepancy under uniform sampling in that class.

With no trial-depth assumption, each prime divisor exceeds
\(2^{29}\) since it is one modulo \(2p\) for prime p.
Taking \(\beta=1/2\) gives a corresponding Euler product below
\(2^{1422}\), using \(2^{-14}\) as the bound per prime before
summing powers. The full-interval discrepancy rate is then below
\(2^{1425-\sqrt{2(p+1)}}<2^{-24350}\).

## Choosing a random subset

For the screened case put \(L=(p-1)/2,\ W=2^L\).
There are at most \(2^{p/76}\) divisors since \(e+1\le2^e\).
The interval bound including all larger d gives discrepancy
fraction at most
\[
 \delta=2^{20-\sqrt{3(L+1)}}+2^{p/76-L}
       < 2^{-22302}+2^{-22304}
\]
in every block of W consecutive sizes.

The sizes of uniform random subsets have binomial probabilities
\(f_k=2^{-M}\binom M k\). Writing \(m=2^{p-1}\), their maximum is
\[
 4^{-m}\binom{2m}m=\prod_{j=1}^m(1-1/(2j))
 \le (m+1)^{-1/2}<1/W.
\]
Partition the sizes into blocks of width W. The sum of the
within-block ranges of f is bounded by the total variation of the
sequence, at most twice its maximum by unimodality. Consequently
\(W\sum_{\rm blocks}\max f\le1+2W\max_k f_k<3\). The probability
of any discrepancy at the observed size is below
\(3\delta<2^{-22300}\). The estimate concerns discovering a
discrepancy through this sampling method.

## Computing the combined bit without visiting the sizes

At address one the combined bit is the parity of the squarefree
divisors of M that are one modulo four. Compute over the binary
field, with positive integer indices,
\[
 S(X)=\sum_{\substack{uv\le X\\u=1\bmod4\\u\ {\rm squarefree}}}1,
 \quad C(X)=\sum_{\substack{uv\le X\\u=1\bmod4}}1 .
\]
The exact bit is \(S(M)+S(M-1)\). Every u counted in C has the
unique form \(u=u_0 a^2\) with squarefree \(u_0\), odd a and
\(u_0=1\bmod4\). This gives the recursion
\[
 S(X)=C(X)+\sum_{3\le a\le\sqrt X,\ a\ {\rm odd}}
                    S(\lfloor X/a^2\rfloor).
\]
For \(h=\lfloor\sqrt X\rfloor\) count the strips \(u\le h\) and
\(v\le h\) and subtract their intersection:
\[
 C(X)=\sum_{\substack{u\le h\\u=1\bmod4}}\lfloor X/u\rfloor+
 \sum_{v\le h}\left\lfloor\frac{\lfloor X/v\rfloor+3}{4}\right\rfloor
 -h\left\lfloor\frac{h+3}{4}\right\rfloor \pmod 2.
\]
The cache uses \(O(M^{1/3})\) integer keys. All recursive arguments
are of the form \(\lfloor X/j^2\rfloor\) for one of the two starting
bounds X. Indices \(j\le X^{1/3}\) and values at larger indices each
contribute at most \(X^{1/3}\) distinct keys. Charging each possible
index \(O(\sqrt X/j)\) arithmetic operations bounds the whole
calculation by \(O(\sqrt M\log M)\), counting divisions on up to p-bit
integers as single operations and assuming constant-cost cache access.
The method bypasses construction of the full cyclic row.

## Checks

The direct product kept all sizes for odd p through 11. The
predicted and observed exceptional sizes agreed exactly. At
\(p=9,11\) respectively, 12 and 28 sizes had any discrepancy.
In both cases just **one** exceptional size contributed in the
requested class. The combined supports had 7 and 23 addresses.
There were 16,380 further checks of the binary run bound.

A literal rectangle count and a square sieve checked the first
2,048 prefix counts and differences. The aggregate decision
matched FLINT at every odd exponent from 3 through 35. A single
low-priority replay gave these CPU timings.

| p | Bit | Cached prefixes | Milliseconds |
|---:|---:|---:|---:|
| 21 | 0 | 153 | 1.225 |
| 23 | 0 | 242 | 2.536 |
| 29 | 0 | 968 | 16.930 |
| 31 | 1 | 1,536 | 43.595 |
| 35 | 0 | 3,870 | 183.162 |

At p = 23 the [earlier cyclic row](grid_inspector_mersenne_subset.md#a-faster-way-to-build-the-row)
took about 714 ms and Lucas–Lehmer took about 1.08 microseconds.
The prefix method computes the single answer. The comparison uses
separate runs. Prize-size results here are bounds on work and
sampling probabilities.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_subsetfold.py
~~~
