# A screened family for the unpadded word transform

The transform guard admits **297,798 integer bases**. Trial division
through \(2^{32}\) rules out 26,977 of them, leaving **270,821**.
Every survivor has a first Euler witness candidate at most 79.
For 16 survivors, passing the Euler test alone would certify primality.
All surviving prize-size labels have open primality status in this
calculation.

The truncated local-density model below predicts **0.04680 primes**
among the survivors. Assuming independent hits, that is about **4.57%**
for the entire family. The model extrapolates far beyond the reduced
tests. It supplies neither a proof of existence nor a discovery ETA.

[Screen, witness selection and reduced certificates](grid_affine_word_search.py) ·
[Full-size modular step against GMP](grid_affine_norm_transform.md) ·
[Sparse checkpoint](grid_affine_word_shortcut.md) ·
[Two-base certificate limits](grid_affine_homogeneous.md)

Two larger populations use related transforms. The
[shift grid](grid_affine_word_shifts.md) screens 42,467,328 inputs
and tests a common exponent on reduced examples. The
[two-channel calculation](grid_affine_word_fermat.md) uses an
adaptive second field. Their populations overlap in 65 initially screened inputs.
The [extended shift sieve](grid_affine_word_bands.md) retains 48 of these.

## Reusing the family

From the script directory with NumPy and python-flint installed, use

~~~python
from grid_affine_word_search import T, base_parts, screened_bases

pairs = screened_bases()
b, a = map(int, pairs[0])
parts = base_parts(b)
direct = pairs[pairs[:, 0] % (1 << 14) == 0]
~~~

The two columns are the base B and suggested witness a in ascending
base order. Only the small parameters are materialized.
The first pair is \(B=912987=3^2\cdot61\cdot1663,\ a=7\).
The first Euler-only pair is \(B=917504=7\cdot2^{17},\ a=11\).

## Range and trial screen

Put \(t=2^{23},\ y=B^t,\ n=y^2-y+1=\Phi_{6t}(B)\).
With \(P=2^{64}-2^{32}+1\), let \(M=\lceil B/2\rceil+3\).
The imposed guard \(6tM^2<P\) allows
\(M\le605395,\ B\le1210784\). For the lower limit,

\[
 10^{100000000/(2t)}=912986.75586687959\ldots .
\]

The map is increasing. Interval logs with \(B^{2t}/2<n<B^{2t}\)
give 100,000,002 digits at 912987 and 102,056,924 digits at 1210784.
The preceding integer base misses the threshold even under the upper
bound. Thus the base interval is exactly \([912987,1210784]\).

Each prime divisor p is odd and different from three. Indeed y is
zero or one modulo three. Since \(y^3=-1\bmod p\) and \(y=-1\)
would force \(p=3\), y has order six. As t is a power of two, B
then has order \(6t=50331648\), so \(p=1\bmod 6t\). This is the
same [order argument](grid_affine_norm_chain.md#one-label-per-input)
at a much higher degree.

Only ten primes through \(2^{32}\) need a divisibility check. Compute
\(y\bmod p\) using 23 successive squares and test \(y^2+1=y\bmod p\).
The intermediate squares and the final increment fit in 64 unsigned
bits. The replay independently checked \(B^{3t}=-1,\ B^t\ne-1\bmod p\)
for every removal.

A separate check generated the ten primes by direct trial division
of the 85 numbers \(6tk+1\) in range with positive k. Testing the
order condition with integer modular powers on all bases still in
play at each prime reproduced the same set of 270,821 survivors.

| Prime | Newly eliminated bases |
|---:|---:|
| 754,974,721 | 6,607 |
| 1,107,296,257 | 4,362 |
| 1,711,276,033 | 2,861 |
| 1,811,939,329 | 2,589 |
| 2,013,265,921 | 2,339 |
| 2,113,929,217 | 2,279 |
| 2,717,908,993 | 1,708 |
| 2,868,903,937 | 1,593 |
| 3,221,225,473 | 1,500 |
| 4,076,863,489 | 1,139 |

If \(B=u^\ell\) for a prime \(\ell\ge5\), then
\(\Phi_{6t}(u^\ell)=\Phi_{6t}(u)\Phi_{6t\ell}(u)\) gives a
proper decomposition. The only such base here is \(2^{20}=16^5\),
already removed by 2,013,265,921.

## A shared power for the certificate

The first witness a is the smallest odd prime with \((n/a)=-1\),
computed from \(B\bmod a\). Since \(n=1\bmod4\), quadratic reciprocity
gives \((a/n)=-1\). For 154,783 survivors a is seven. At a prime n,
Euler's criterion requires

\[
 z=a^{(n-1)/(2B)}=a^{B^{t-1}(B^t-1)/2}\bmod n,
 \qquad z^B=-1\bmod n .
\]

The exponent is integral for both parities of B. A failed Euler
condition proves compositeness. A pass gives \(a^{n-1}=1\) and,
if \(2\mid B\), the required order condition at two. For each odd
prime \(p\mid B\), check
\[
                   \gcd(z^{2B/p}-1,n)=1.
\]
The additional exponents B and \(2B/p\) are at most B and fit in
21 bits. The powers of z can share their first 20 squarings.
The witness bound of 79 applies to the initial Euler test.

If all checks pass, the known part \(B^t\mid n-1\) exceeds
\(\sqrt n\), giving Pocklington's criterion. In detail, for each
\(p\mid B\), the order of a modulo every prime divisor of n must
contain the full p-part of \(n-1\), hence at least \(p^{t v_p(B)}\).
Every prime divisor would then exceed \(\sqrt n\). If a check gives
gcd n, another witness can supply that p by passing
\(a_p^{n-1}=1\bmod n\) and
\(\gcd(a_p^{(n-1)/p}-1,n)=1\). A proper nontrivial gcd proves
compositeness.

## When fewer order checks suffice

Let U be the product of the complete prime-power parts of B already
certified, and put \(V=B/U\). The condition **\(U^3>B^2\)** suffices.
Indeed \(U>V^2\), so \(F=U^t,\ c=V^t\) satisfy \(F>c^2+c\) by
expanding \((V^2+1)^t\). Every prime divisor of n is one modulo F.
If n were composite, write \(n=(1+Fj)(1+Fk)\) for positive j,k.
Since \(y=Fc\),
\[
              j+k+Fjk=Fc^2-c.
\]
Thus \(jk<c^2\) and \(j+k\le jk+1\le c^2\), while
\(j+k=-c\bmod F\) implies \(j+k\ge F-c>c^2\). This extends the
[power-of-two criterion](grid_affine_norm_chain.md#why-base-seven-alone-suffices)
to any combination of witnessed prime powers.

Taking just the two-part U, the threshold in this base interval is
\(2^{14}\mid B\), because \(2^{39}<912987^2\) and
\(2^{42}>1210784^2\). Sixteen screened pairs satisfy it. Their
simpler certificates still require the long modular power.

## Yield model and finite checks

At any eligible prime \(p=1\bmod6t\), exactly \(2t=\varphi(6t)\)
residue classes of B are struck. At all other primes the number is
zero. The scarcity of eligible primes comes with many roots per
eligible prime. To estimate yield, condition on the actual screen
through \(L=2^{32}\). At a larger cutoff H use the local-density
heuristic

\[
 \rho_H(B)=\frac{e^\gamma\log H}{2t\log B}
     \prod_{\substack{L<p\le H\\p=1\bmod6t}}
       \left(1-\frac{2t}{p}\right).
\]

Here \(e^\gamma\log H\) approximates the reciprocal survival
probability of ordinary integers, and \(2t\log B\) approximates
\(\log n\). The product is an additional model correction.
The screen of actual bases stops at L. The replay enumerates only
the eligible primes for the later corrections.

| \(\log_2 H\) | Eligible primes since previous row | Reciprocal mean rate | Expected primes | Independent chance of at least one |
|---:|---:|---:|---:|---:|
| 32 | 0 | 5,891,048 | 0.045972 | 4.4931% |
| 36 | 138 | 5,794,269 | 0.046739 | 4.5664% |
| 40 | 2,313 | 5,787,951 | 0.046790 | 4.5713% |
| 44 | 33,292 | 5,786,515 | 0.046802 | 4.5724% |

The last column is \(1-\prod_B(1-\rho_H(B))\). At the last mean
rate, reaching 50% in an independent model takes about 4.01 million
fresh tests, exceeding the available population. Every eligible
prime is larger than this whole interval of B. Uniform mixing over
complete residue classes, independence across labels and the
uncomputed tail are assumptions. Repeating a base gives the same
integer.

The reduced replay used \(t=4,\ 2\le B\le255\). A direct gcd against
all primes through 128 agreed with the restricted screen on all 254
inputs, leaving 207. FLINT independently proved 65 labels prime.
The first witness covered every Pocklington condition for 57 of
those primes. The partial criterion raised that count to 62,
including two certified by the two-part alone. Extra witnesses
completed the full Pocklington checks for all 65. At \(B=10\) the
first witness seven gave \(z=1000000\) and the Euler condition,
while witness two supplied the missing order for five.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_search.py
~~~
