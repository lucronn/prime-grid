# A deterministic screen that can reach the square root

For each of the **5,262,516** eligible Proth candidates, a sequence of modular binomial comparisons can reject all composites, including those with repeated factors. It needs **one coefficient per stage**, and only surviving labels continue. The exact sequence has 6,841,307 stages on a complete path. A modified search on a fresh random batch has **608 stages**, with a probability below \(2^{-91}\) that any harmonic exception affects any of the raw labels.

The cost of obtaining a single coefficient is open. The first exact index is already \(2^{34}\). An implementation that could finish every comparison in **90 milliseconds** would fit the modeled one-year budget for the existing batch, including one Proth test and an independent full repeat. This is a performance requirement. Ordinary modular computation of the binomial is far too expensive.

[Executable checks](proth_eta_harmonic.py) · [31-bit sieve](proth_eta_band31.md) · [Related weighted test](proth_eta_truncated.md)

## One coefficient covers an interval of possible factors

Let \(n\) have no prime divisor through \(2^a\). Put \(b=a+d<2a,\ Y=2^b\). Keep \(n\) if
\[
                      \binom{n^2-1}{Y}=1\pmod{n^2}.
\]
Take \(p^e\parallel n\). Every \(1\le i\le Y\) contains at most one factor \(p\), so \(n^2/i\) has \(p\)-adic valuation at least \(2e-1\). Since \(Y\) is even,
\[
 \binom{n^2-1}{Y}=\prod_{i=1}^{Y}(1-n^2/i)
        \equiv 1-n^2 H_Y\pmod{p^{2e}},\qquad
 H_Y=\sum_{i=1}^Y 1/i .
\]
Products of any two correction terms vanish at the stated precision. A prime \(p>Y\) passes automatically. For \(p\le Y\), put \(j=\lfloor Y/p\rfloor<2^d\). Removing all terms with denominators prime to \(p\) gives \(pH_Y=H_j\bmod p\). The factor \(p\) is detected exactly when \(p\) does not divide the reduced numerator of \(H_j\). In particular the multiplicity \(e\) does not affect detection.

There are two equivalent versions. As a reduced rational, \(nH_Y\) has denominator coprime to \(n\) and the test is \(nH_Y=0\bmod n\). One can omit all terms through \(2^a\) since every such denominator is invertible modulo \(n\). Also any product \(P\) of current labels may replace \(n\) in the coefficient if checking each label modulo \(n^2\) and the labels are pairwise coprime. Different batches can compute the same stage independently.

## A guaranteed step size for the existing batch

Since \(\operatorname{lcm}(1,\ldots,j)\le4^j\), the positive numerator of \(H_j\) is at most \(j4^j\). A prime power crossing the midpoint divides the central binomial, giving the [inductive lcm bound](proth_eta_binomial.md). Take the largest integer \(d\ge1\) satisfying
\[
                    2(2^d-1)+d\le a .
\]
Then \(j4^j<2^a<p\), so **no harmonic exception is possible**. A pass certifies roughness through \(2^{a+d}\). A failed test certifies compositeness provided \(Y<n\), as holds here.

From \(a=31\), start at depths 34, 38, 42, 46 and 50. The step grows to 26. The replay groups identical increments into 24 blocks and reaches \(b=166096420\). Every candidate is below \(2^{332192835}<2^{2b}\), so a composite must have failed by the last test. Any surviving input would be proved using the [base-three Proth test](proth_eta.md) and a full independent repeat. At most one successful label needs to be proved.

## A shorter path on a fresh batch

Use the two layouts in the [random batch calculation](proth_eta_random_start.md), now with **\(s=2{,}602{,}664\) random bits**, or 325,333 bytes. The progressions have \(2^{27}\) raw labels. They are affine in a shared uniform seed with slope divisible only by 2 and 3. The same 31-bit sieve and shortage analysis apply since the proof there uses only \(s>2158\) for its rounding error and the indicated parity and width inequalities. Keep the first 5,262,516 trial survivors.

Start from the [502 endpoints](proth_eta_gates.md). Subdivide the first six intervals up to 196 bits with the guaranteed increments, stopping at each original endpoint. These give 35 exact calls. Then use the original endpoints to 67,108,864 and append intervals of at most 1,301,268 bits to \(166096418\). There are 573 later calls, all with \(b<2a\). The endpoint again exceeds the square root of every input. The index and upper argument are deterministic given the label and stage. Only the initial batch draw is random.

For each later interval, any prime that can cause an exception divides the fixed positive integer
\[
                  \prod_{1\le j<2^d}\operatorname{num}(H_j).
\]
The base-two logarithm of this product is at most \(\sum_{j<2^d}(2j+d)<2^{2d+1}\), so it has at most \(2^{2d+1}/a\) distinct prime factors above \(2^a\). For each such prime and each raw label, the probability of divisibility is at most \(2^{-a}+2^{-s}\), by counting complete periods of the seed. The probability that even one raw label meets an exceptional prime at any later interval is therefore bounded by
\[
       2^{27}\sum_{\rm later}\frac{2^{2d+1}}a(2^{-a}+2^{-s})
        <2.638\cdot10^{-28}<2^{-91}.
\]
The replay rounds the negative powers upward before summing with rationals. This union bound works before any selection, with arbitrary dependence between stages and labels. In particular it covers the first possible failure of exact detection. Genuine primes always pass. The short path requires a new trial sieve and fresh density assumptions.

## Timing requirements

Use one 365-day serial T4 budget, reserve 1,000 seconds for setup, and charge two full tests at 2,256,001 seconds each for the original batch. That leaves **27,022,998 seconds**. For the fresh batch the wider multiplier gives 332,192,833 squarings and at most \(62+\lceil(s+30)/6\rceil-1\) further products by the [six-bit table calculation](proth_eta_random_start.md). At the previous uniform rate this rounds up to 2,258,434 seconds per proof. Its reduction and setup costs require actual measurements.

For the [stage-entry moment calculation](proth_eta_gates.md), assume that joint entry probabilities for any distinct labels at possibly different depths \(a\) are bounded by the product of \(\min(1,1.10\cdot31/a)\). This allows ten percent over the nominal roughness rate. Use \(\lambda=1.25/W\) for full-path price \(W\). If \(M\) is the upper bound on the per-label exponential moment, charge \((N\ln M+\ln20)/\lambda\) for at most 5% modeled overrun risk. For each block of equal increments the replay uses at most 128 pieces. It rounds each piece's entry probabilities up to the first one and telescopes the exponential differences.

| Path | Assumed all-in comparison price per label | Filter allowance in seconds | Spare seconds |
|---|---|---:|---:|
| Existing | 90 ms flat | 25,679,267 | 1,343,731 |
| Existing | 10 ms plus 6.78969 ms per added bit | 26,729,871 | 293,127 |
| Fresh | 30 ms plus 6.78969 ms per added bit | 26,802,942 | 215,190 |

At the [joint prime-event assumptions](proth_eta_stages.md), the chance of at least one prime exceeds 0.58034200. Subtracting 0.05 leaves **over 53.03%** under the model. On the fresh path subtract the additional sieve shortage and harmonic exception bounds, totaling under 0.000008, and assume the prime and entry conditions on the new population. These are conditional budgets. The probability of a prime among the actual candidates is a number-theory model, distinct from the rigorous exception probability over fresh seeds.

## What computation is missing?

An ordinary product for the first exact stage already has **17,179,869,184 terms per label**. At the first divisor of \(n\) a denominator becomes noninvertible, so a modular implementation cannot assume all divisions work. A direct integer output at the final depth needs more than \(2^{166096418}\) bits even for one binomial, by \(\binom{m}{k}\ge(m/k)^k\) and the input widths. The question is how to compute the indicated residue or zero condition without forming that integer, expanding the product, or first finding the factors.

The replay checked 1,104 ordinary binomials against rational denominators, including 183 cases where a harmonic exception really occurs outside the guaranteed increment. All 200 end-to-end small inputs matched trial division at each attempted cutoff, with 180 primes. It checked 48 short seed intervals for a planted exception at \(p=7\). These are arithmetic controls at small sizes.

~~~sh
rtk proxy nice -n 19 python3 -B proth_eta_harmonic.py
~~~
