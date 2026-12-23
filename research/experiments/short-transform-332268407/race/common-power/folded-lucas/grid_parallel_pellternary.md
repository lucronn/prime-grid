# Can two Bernoulli numbers locate a prime on the grid?

The formula recovered the prime count and first position in all 29 small exact examples. The original screen through 65,536 left 11,618,844 positions. The [extended sieve and common base](grid_parallel_pellseed.md) reduced that to **10,324,926**. The ordinary rounding needed to read the answer remains out of reach. In the finite-difference expansion, the first possible signal occurs at index \(2^{332192932}3^9\) or later. [Continued fraction test](grid_parallel_pelllambert.md) · [Density checks](grid_parallel_pellrate.md)

[Replay](grid_parallel_pellternary.py) · [Grid spacing checks](grid_parallel_sqeven.md#fourth-spacing-check-near-34-billion) · [Earlier denominator intervals](grid_parallel_pellshift.md) · [Two-position decoder](grid_parallel_pellcode.md)

## Candidates and proof

Set
\[
 s=332192932,\qquad t=2^{26}-1,\qquad R=2^s,\qquad
 A=R3^t,\qquad N_j=1+R3^j,\quad 1\le j\le t .
\]
The endpoints have 100,000,038 and 132,019,102 decimal digits. We chose s after small-divisor screening of nearby shifts. Its odd part \(s/4=83048233\) is prime and exceeds t, so s and j cannot share an odd divisor greater than one. Also \(3^t<R\).

For \(j=2\bmod4\) the candidate is divisible by 5. For the remaining positions choose a base g as follows.

| j mod 4 | g | Possible values of \(N_j\bmod g\) |
|---:|---:|---:|
| 0 | 5 | 2 |
| 1 | 41 | 30, 13 |
| 3 | 5 | 3 |

Here \(s=12\bmod20\), \(2^s=37\bmod41\) and \(3^4=-1\bmod41\). All entries in the last column are quadratic nonresidues. Quadratic reciprocity and Euler's criterion give
\[
 g^{(N_j-1)/2}\equiv -1\pmod{N_j}
\]
for every prime in the table. Conversely, a pass forces the order of g modulo every prime divisor to be divisible by R. Each such divisor is at least \(R+1>\sqrt{N_j}\), proving primality. The replay compared 1,176 decisions across 12 smaller rows with FLINT and agreed on all seven primes and all composites.

## What the screen measured

For each prime \(5\le p\le65536\) the residues of \(3^j\) repeat with period dividing \(p-1\). A strike removes the entire progression satisfying \(2^s3^j=-1\bmod p\). The incidence counts include repeat removals. Two implementations agreed on the packed survivor masks, with bit zero representing \(j=1\). The replay checks both mask digests.

| Trial bound | Primes with strikes | Incidences | Survivors |
|---:|---:|---:|---:|
| 4,096 | 298 | 81,403,358 | 15,121,469 |
| 65,536 | 3,413 | 99,005,100 | 11,618,844 |

The screen proves that 55,490,019 positions are composite. The first and last survivors are 9 and 67,108,856. The endpoint \(N_t\) has divisor 157. The extra label \(N_0\) has divisor 17.

## Reading the first prime

Write H for the set of prime positions, \(C=|H|\), \(L=2^{s-2}\) and \(K=2^{24}\). For ordinary Bernoulli numbers, von Staudt–Clausen gives
\[
 \Delta=B_{A/2}-B_A=J+\sum_{j\in H}\frac{1}{N_j},\qquad J\in\mathbb Z.
\]
Indeed, the predecessors dividing A and missing from the divisors of \(A/2\) are precisely \(R3^j\) for \(0\le j\le t\). The reciprocal sum is below \(1/(2R)\), so \(J=\operatorname{round}(\Delta)\) in ordinary real arithmetic. The choice of A removes the earlier auxiliary power sum.

The numerator of \(\Delta\) is divisible by \(L3^t\). To see this, take \(n=A,A/2\) in the Bernoulli multiplication formula
\[
 pB_n=\sum_{i=0}^{n}\binom ni p^i B_i
              \sum_{a=0}^{p-1}a^{n-i}.
\]
At \(p=2\) the constant term is 1. For \(i\ge1\) the valuation is at least \(v_2(n)+i-1-v_2(i)\ge s-1\), using \(v_p(B_i)\ge-1\). At \(p=3\) the constant term \(1+2^n\) equals 2 modulo \(3^{t+1}\) by lifting the exponent. The \(i=1\) term has valuation at least \(t+1\) since \(B_1=-1/2\). Each later term has valuation at least \(t+i-1-v_3(i)\ge t+1\). Subtract the two identities and divide by p.

Since \(N_j=1\bmod R\) and the screen gives \(C<K\), we obtain
\[
 C=(-J)\bmod K,\qquad
 Z=\operatorname{round}(\Delta/L)=\frac{J+C}{L}.
\]
The second equality uses \(0\le C-\sum_{j\in H}1/N_j<L/2\). Reducing modulo \(3^t\) now gives
\[
 Z\equiv4\sum_{j\in H}\frac{3^j}{N_j}\pmod{3^t}.
\]
The smallest j occurs once, with coefficient 1 modulo three. Thus the first position is **\(\min(v_3(Z),t)\)**, where \(v_3(0)=\infty\). Equivalently use \(J+C\) directly. The value t means empty because \(N_t\) is composite. On smaller rows where the endpoint can be prime the count disambiguates it. The resulting position fits in 26 bits. Determining it this way can require examining up to t ternary digits.

## Other ways to read the same grid

**All positions.** Put \(d_j=3^{t-j}\). Since \(A/N_j=d_j-d_j/N_j\) and
\(\sum d_j/N_j<3^t/(8R)<1/2\), a single ordinary rounding yields
\[
 \operatorname{round}(A\Delta)\bmod 3^t=\sum_{j\in H}d_j.
\]
The sum is below \(3^t\). Its base-three digits are the grid in reverse order. The modulus has 106,365,032 bits.

**Count and up to two addresses.** Use the [92-bit decoder](grid_parallel_pellcode.md) with
\[
 M=2705851605922922914507143041,\quad
 w=12195396102934090440467721886892033,\quad W=KA-w .
\]
Here \(w=1\bmod K\) and \(M\mid W\). For every hit,
\(W/N_j=K d_j-(K d_j+w)/N_j\). The total correction is below \(2^{-224000000}\) using \(3^5<2^8\). Hence
\[
 Y=\operatorname{round}(W\Delta)\bmod KM,\qquad
 Y\bmod K=C,\qquad
 K^{-1}Y\bmod M=\sum_{j\in H}d_j\bmod M .
\]
The 116-bit word provides the count in every case. At counts one or two, the decoder recovers the positions using at most 32 possible matchings. At higher counts the first-position formula still applies.

## What happens if we stop the calculation early?

For cutoff b, use the [finite Bernoulli expansion](proth_divisor_zeta.md)
\[
 D_b=\sum_{k=0}^b \frac{1}{k+1}
 \sum_{i=0}^k(-1)^i\binom ki(i^{A/2}-i^A),\qquad D_A=\Delta .
\]
The numerator of each summand is a multiple of \(k!\). For composite \(k+1\ne4\) this cancels the denominator. At 4 the two powers agree modulo four. For a prime \(p=k+1\), the signed binomial coefficients equal 1 modulo p. Summing the powers leaves 1 modulo p precisely when \(k\mid A\) and \(k\nmid A/2\), and zero otherwise.

Consequently the exact bitmap identity holds at **every cutoff**, with H restricted to \(N_j-1\le b\). At \(b\ge6\max(s,t)\) the count and first-position identities hold for this restricted set too. Indeed, for every omitted term the valuation at \(p=2,3\) is at least \(\lfloor k/p\rfloor-\log_p(k+1)\ge k/6\) for \(k\ge36\), so the two divisibilities survive truncation. The first surviving j is 9. Every shorter bitmap calculation with \(b<R3^9\) returns an empty grid even if a later candidate is prime.

Computing the unrounded local residues of \(\Delta\) gives zero modulo \(L3^t\). Ordinary rounding supplies the information about the prime positions. Direct real evaluation would have to handle the size of \(B_A\), with \(A>2^{438557963}\) and \(|B_A|=2A!\zeta(A)/(2\pi)^A\). The cutoff result applies specifically to this expansion.

## Experiments and cost

The replay computed 29 Bernoulli differences exactly for \(A<100000\). The 14 empty rows, six singletons, six doubles and three triples all matched direct primality checks. One run used 1.95 CPU seconds for the Bernoulli calculation and about 0.00007 seconds for direct checks. The examples share prefixes. These timings describe the small controls only.

The full bitmap matched on all 24 rows with \(3^t<2^s\). The combined rounding with \(K=4,M=13\) matched on all 21 rows with \(t\le3\). Direct finite differences checked all 2,980 partial sums from four rows. Eleven larger reciprocal controls used a supplied integer part in the required congruence class. Another 512 synthetic tests supplied positions at the target width.

For a sensitivity calculation, assume independent prime events for the survivors with
\[
 \rho_j=\frac{\prod_{p\le65536}(1-1/p)^{-1}}{s\log2+j\log3}.
\]
The multiplier is 19.7576704. This heuristic has no calibration at prize size.

| Assumption | At least one prime anywhere in the grid | Exactly one or two |
|---|---:|---:|
| Reference rates | 57.89% | 52.17% |
| 90% of each rate | 54.09% | 49.65% |

At the reference rates, testing survivors in order reaches 50% at **9,047,767 tests**, ending at \(j=52{,}259{,}416\). Binary powering needs \(s-1+\lfloor j\log_2 3\rfloor\) squares per test. The replay checks an integer ratio for every floor because floating point rounds up at \(j=64{,}497{,}107\), beyond this prefix. The prefix totals 3,380,305,940,132,434 squares. Writing just s bits per square at a sustained 320 GB/s takes 13,909 years with this storage scheme. The calculation omits reads, arithmetic and extra multiplications. The direct [Mersenne timing model](grid_census.md) concerns a different family. The screen and the small controls establish no one-year discovery estimate for the new grid.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellternary.py
~~~
