# How much can guaranteed factor orders buy?

The order condition speeds up a sieve by reducing the list of possible
divisors. At any fixed depth it returns **exactly the same candidates**
as full trial division. Two families also admit explicit ceilings on what
*deeper* screening can buy, even with zero screening cost.

Run `python3 structure.py` from this directory. The [protocol](structure-protocol.md)
records the two successive questions. [Saved results](structure.json) include
the timings and all depth comparisons. No prize-sized number was expanded.

## Common construction and proof

Write \(d=2^m,\ b=2^s r,\ N=b^d+1\), with \(3\cdot2^{s-2}\le r<2^s\).
Monotonicity gives \(L=2^{s-2}\) distinct integers. Every prime \(q\mid N\)
is odd and \(b^d=-1\bmod q\). Its order must be \(2d\), since every proper
divisor of \(2d\) divides \(d\). Thus \(q=1\bmod 2d\). For each such prime,
cyclicity of the multiplicative group gives exactly \(d\) roots in \(b\),
and multiplication by \(2^s\) permutes the residues of \(r\).

We also have \(N-1=2^{sd}r^d,\ r^d<2^{sd}\). For a witness \(a\)
with Jacobi symbol \((a/N)=-1\), Euler's criterion requires
\(a^{(N-1)/2}=-1\bmod N\) if \(N\) is prime. Conversely, if this holds,
the order of \(a\) modulo every prime divisor of \(N\) contains the entire
2-part of \(N-1\). Hence each such divisor is at least \(2^{sd}+1>\sqrt N\).
This proves primality, including for even \(r\). The existence of a Jacobi
nonresidue follows because \(N\) lies strictly between consecutive squares.
An actual search must find and charge for the witness.

## Narrow interval, exact upper bound

At \(m=22,\ s=40\), there are **274,877,906,944** candidates of
100,484,875–101,008,906 decimal digits. Each admissible prime \(q\)
eliminates at most
\(d\lfloor L/q\rfloor+\min(d,L\bmod q)\) multipliers by counting complete
periods and the final partial period. Summing over primes bounds the union
even if the events are dependent. Every target prime exceeds the sieve
bound, so the yield ratio, when defined, is \(L/\#\text{survivors}\).

| Divisor limit | Admissible primes | Survivors at least | Yield vs raw at most |
| --- | ---: | ---: | ---: |
| \(2^{32}\) | 44 | 237,045,284,864 | 1.160× |
| \(2^{35}\) | 323 | 214,442,180,608 | 1.282× |
| \(2^{38}\) | 2,553 | 186,906,574,848 | 1.471× |

For \(q=1+2dk\), the progression sieve strikes the single residue
\(k=-(2d)^{-1}\bmod p\) for every odd prime \(p\le\sqrt B\).
Here \(q>\sqrt B\), so none of these strikes removes \(p\) itself.
A second check on every \(q\) used strong probable-prime bases 2, 3, 5,
7, 11 and 13 within their deterministic range. Both prime lists agreed.

## Wide interval, deep sieve bound

Now take \(m=11,\ s=81120\), so \(L=2^{81118}\) and all candidates
have 100,022,235–100,022,491 digits. The following calculation needs
the 291 admissible primes through \(2^{23}\) only. This second interval
is wide enough to control overlaps even for much larger sieve depths.

Let \(S(B)\) be the exact survivor fraction, \(P(B)=\prod(1-d/q)\)
and \(\lambda(B)=\sum d/q\), over admissible primes through \(B\).
The code evaluates \(P(2^{23})>1/2\) by rational arithmetic.

1. **Bound the missing primes' contribution.** Write \(h=2d=4096\).
   Brun–Titchmarsh gives \(\pi(t;h,1)\le 2t/(\varphi(h)\log(t/h))\)
   for \(t>h\), with \(\varphi(h)=d\). Partial summation, dropping
   the nonpositive lower boundary term, gives for \(X=2^x,\ Y=2^y\),
   \(23\le x<y\le1024\),

   \[
   \lambda(Y)-\lambda(X)
     \le 2\log\frac{y-12}{x-12}+\frac{2}{(y-12)\log 2}.
   \]

   Since \(\lambda(2^{23})\le-\log P(2^{23})<\log 2\), the total
   \(\lambda\) is below 11. See Montgomery and Vaughan, *The large
   sieve*, Mathematika 20 (1973), 119–134.

2. **Control dependence.** For \(j\) distinct primes the Chinese remainder
   theorem gives exactly \(d^j\) root classes modulo their product. Each
   class's count in the interval differs from its mean by at most one.
   With \(M\le 2^{1012}\) admissible primes, the order-\(j\)
   inclusion–exclusion sum differs from the independent sum by at most
   \(\binom Mj d^j/L\le 2^{1023j}/L\).
   Bonferroni brackets the actual survival by truncation after 63 and 62
   terms. The independent product lies between the corresponding independent
   truncations, whose width is at most \(\lambda^{63}/63!\). Thus

   \[
   |S(B)-P(B)| \le 63\,2^{1023\cdot63-81118}+11^{63}/63!<10^{-20}
   \]

   for every \(B\le2^{1024}\). This is a finite counting inequality.
   No independence assumption on primality is involved.

3. **Bound enrichment.** In the tail \(q>X\), put \(\rho=d/X\).
   Since \(-\log(1-z)\le z+z\rho/(1-\rho)\) for \(0\le z\le\rho\),
   the inverse tail product \(P(X)/P(Y)\) is at most

   \[
   C(x,y)=\left(\frac{y-12}{x-12}\right)^2\frac1{1-u},\qquad
   u=\frac{200}{69(y-12)}+\frac{11}{2^{x-11}-1}.
   \]

   Here \(\log2>0.69\) and \(e^u\le1/(1-u)\) for the listed pairs.
   The prefix and \(C(23,1024)\) imply \(S(B)>1/18000\) throughout.
   With \(\epsilon=10^{-20}\), we therefore have
   \(S(X)/S(Y)\le C+(1+C)18000\epsilon\).
   The code rounds all upper bounds in this table up.

| Depth in bits | Maximum gain over preceding depth | Maximum gain over raw |
| --- | ---: | ---: |
| 23 → 40 | 7.250× | 14.292× |
| 40 → 84 | 6.890× | 88.252× |
| 84 → 1,024 | 198.127× | 16,779.273× |

These are worst-case ceilings over each **whole** interval. They do not
bound the yield of an arbitrary subset ranked by a different feature.

## Validation and conditional cost

At \(s=10\), exhaustive direct division through 4,096 and the restricted
sieve agreed for all 768 examples. Every candidate received an exact
label, including rejected ones. A split-exponent calculation replayed each
positive certificate. The two proof calculations share Python integer
arithmetic. Independent target-scale replication is outstanding.

| \(m\) | Bits | Survivors / 256 | Proved primes | Recall | Yield vs direct |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 | 79–80 | 90 | 27 | 100% | 1× |
| 3 | 157–160 | 64 | 9 | 100% | 1× |
| 4 | 314–320 | 127 | 6 | 100% | 1× |

The equality is pointwise, so label permutations and random rankings
cannot change the comparison when the whole survivor set is retained.
There is no fitted model or sampling interval. The Apple M4 run with
Python 3.14.6 took 0.262 s wall, 0.257 s CPU and 19.2 MiB peak RSS.
The toy subset took about 0.09 ms to generate, 0.26 ms for prime tables,
7.83 ms for direct sieving, 2.09 ms for restricted sieving, 38.62 ms
to label and 1.17 ms to replay. These timings are single-run diagnostics.

For a **scenario**, approximate the residual Bateman–Horn product beyond
\(B\) by one and the inverse Mertens product through \(B\) by
\(e^\gamma\log B\). This gives \(p\approx e^\gamma\log B/\log N\)
for a survivor, with no extra multiplier for the forced order. These
assumptions can fail for growing degrees, short intervals, or structured
subsets. Assuming independent outcomes and applying the 50% formula
at the interval endpoints gives the following scale estimates.

| Family and depth | Tests for 50% | Years at 26.11 days per test plus one replay |
| --- | ---: | ---: |
| Narrow, 38 bits | 3,418,623–3,436,451 | 244,549–245,824 |
| Wide, 84 bits | 1,539,400–1,539,404 | ≈110,120 |
| Wide, 1,024 bits | 126,279 | ≈9,033 |

The day rate is a parity assumption borrowed from the project's Mersenne
estimate. Actual Proth throughput, witness search and independent verifier
speed are unmeasured. An ordinary binary test needs about 332–336 million
full-size squarings and up to \(sd\) extra multiplications. Its successful
residue proves primality. Budget \(nT_{\rm test}+T_{\rm replay}\) plus
candidate generation, sieve, witnesses, retries and result handling.
For the narrow family, random sampling without replacement until \(n\)
survivors requires \(n(L+1)/(LS+1)\) raw inputs in expectation. At 38
bits and the larger modeled test count this is at most 5,053,886 inputs
and 283,856,561,076 small modular squarings for a straightforward screen.
The deep comparison grants free screening and omits all such overhead.

Retire the proposed gains from order-only trial division at these depths.
A distinct test would ask whether a cheap algebraic exclusion removes
an appreciable fraction of the **same** survivors beyond this sieve.
