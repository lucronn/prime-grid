# Checking the 2,310 shift and a faster square at 100 million digits

The viewer's best shift produced **44,213 prime pairs on fresh rows**. Small divisors predicted 44,287. Screening more divisors directly selected **52,413 primes with the same 85,671 picks**. On the prize-size family, shifting by 2,310 also gave essentially the baseline number of positions passing the small-divisor check.

The new modular square took **0.288 CPU seconds per update** averaged across two consecutive, independently checked steps. That rate would require about **3.03 CPU years for one base-three power**. The density model below describes the initial screen through \(2^{32}\).

The [subsequent screen through \(2^{40}\)](grid_heritage_window.md) proved the original timing candidate composite and left 6,450,191 survivors. Repeating the measurement at the first surviving multiplier gave 0.275 CPU seconds per step. The updated model requires about 3.23 million tests for 50% discovery.

[Reproduction script](grid_heritage_transform.py) · [Native square](grid_heritage_transform.cpp) · [Screen](grid_heritage_density.md) · [Proof and independent verifier](grid_heritage_adaptive.md)

## Two grid checks

I ran the installed [Prime Grid worker](<../../../../../../Explore Prime Grid.html>) on both halves. Starting at displayed ↘ diagonal 31,881 it checked 9,818,625 placements through width 150 and chose diagonal 34,191, width 150, with 60,179 overlaps. A calculation using visible length and common small-divisor exclusions predicted the same shift before looking at the new pairs. The shift is \(2310=2\cdot3\cdot5\cdot7\cdot11\).

After the [previous holdout](grid_heritage_pairs.md), I extended both signed progressions from index 245,761 through 262,144. The prime labels from FLINT and an independent progression sieve agreed on the counts. The reference randomly re-pairs endpoints within each signed diagonal and block of 256 rows while preserving its marginal counts.

| Pairs considered | Pairs | Prime pairs | Reference mean | Reference SD |
|---|---:|---:|---:|---:|
| All | 4,915,200 | 44,213 | 18,862.91 | 125.20 |
| Both ends clear through 719 | 165,922 | 44,213 | 44,286.84 | 98.69 |

The raw overlap is 2.344 times the reference. After accounting for small divisors, the difference is −0.75 reference standard deviations. Screening the destination through 2,657 kept all 85,818 prime destinations among 140,291 positions. Taking 85,671 of those in a seeded random order gave 52,413 primes, 8,200 more than using the source pixel. This holds the number of picks fixed. The costs of acquiring a source label and of screening a destination can differ.

For the prize experiment use
\[
 B=273992304024574539740328983693440\,t^2,\quad
 41974809\le t<50363417,\quad D=2^{21},\quad N=1+B^D .
\]
These candidates have 100,000,001 to 100,331,881 decimal digits. The screen through \(2^{32}\) removed 348,071 out of 8,388,608. For the 8,386,298 ordered pairs \((t,t+2310)\), the left and right endpoints passed 8,038,332 and 8,038,309 times respectively. Both passed **7,704,748** times versus **7,704,781.83** from multiplying the marginal rates by the pair count. The outcome measured here is survival under trial division. These pairs overlap, so this comparison is descriptive.

## Measured cost

The Apple M4 runs used one low-priority thread. Both implementations included plan construction once in the two-step comparison. Each computed \(x\mapsto3x^2\mapsto9x^4\) with an exact independent check. The timing excludes input generation and the independent checks. The moduli have similar bit lengths and different forms.

| Number | Plan and two updates, CPU seconds |
|---|---:|
| [Earlier weighted transform](grid_affine_word_split.md), \(1+913408^{2^{24}}2^{32}\) | 1.250459 |
| Six transforms, \(t=41974810\) | 0.594231 |

The ratio was **2.10×** in this short comparison. The new plan used 0.018821 seconds, followed by 0.293649 and 0.281761 seconds for the two dense steps. A separate repeated-tile update took 0.290115 seconds. All 96 possible trial primes through \(2^{32}\) were checked directly for the benchmark candidate. The arrays for digits, roots and work total 240 MiB. These measurements cover three modular updates at full length. A full test also needs the remaining power, terminal order checks and error control.

### What a one-year search would require

The integrated test from three computes \(3^{B^{D-2}}\bmod N\), then tests the terminal order conditions. The binary loop needs **332,192,492 steps** at the benchmark. A fixed seed can be inconclusive at a prime. A uniform-unit seed has a proven high success probability at a prime and needs general multiplication. The native loop supports multipliers one and three. The shorter independent verifier uses \(D/4\) powers of B in the exponent after a checkpoint has been produced. It also needs general products. Its quarter-length check does not reduce the total exponent length by a factor of four.

For an illustrative estimate, model the survival of a screened multiplier through \(2^{40}\) by the complete-period product \(H=0.802096468556\) for the 9,732 active primes beyond \(2^{32}\). Then use the usual rough-integer prime density at that cutoff, with Euler's constant \(\gamma\).
\[
 p(t)\simeq\frac{H e^\gamma \log(2^{40})}{D\log B},\qquad
 k_{50}=\left\lceil\frac{-\log2}{\log(1-p(t))}\right\rceil .
\]
This assumes independent outcomes, successful detection at every prime and ordinary behavior beyond the cutoff. The computed product describes complete periods. Actual t values occupy a short interval and the prime density of this family is unknown. The endpoints below apply each indicated rate to every draw.

| Assumed cost and density at t | Chance per test | Tests for 50% | Allowed seconds/test | Allowed ns/step |
|---|---:|---:|---:|---:|
| 41,974,810 | \(1.72020\cdot10^{-7}\) | 4,029,466 | 7.826 | 23.56 |
| 50,363,416 | \(1.71451\cdot10^{-7}\) | 4,042,839 | 7.800 | 23.40 |

Writing one whole 24-byte digit array to device memory per update would take \(24D/(320\cdot10^9)\) seconds at 320 GB/s. At the first rate, the writes alone would cost **52,249 seconds per candidate**, or **6,676 device-years** for the modeled schedule. This budget applies to that representation and write schedule. It leaves open other representations, fused computations and search methods that skip tests. [T4 specifications](https://www.nvidia.com/en-us/data-center/tesla-t4/)

The new code has CPU measurements only. Giving it the archived 6.689922 ms Mersenne GPU step would imply about 284,000 T4-years at the first rate. For comparison, the direct Mersenne model needs 2,032,617 candidates and 780,061,285,122,904 steps, or **165,479 T4-years** before confirmation. The latter extrapolates short timings to larger sizes, with over 67% of the steps beyond the measured plan. [Direct schedule and assumptions](grid_census.md) · [GPU measurements](../../broad-screen/cuda/summary.json)

## Exact arithmetic

For a degree d from 8 through D, a power of two, store \(x=\sum_i x_i B^i\) with \(|x_i|\le2B/3\). Each digit uses three 64-bit words with the top word signed. A binary step with \(c=1\) or 3 needs the coefficients of
\[
 f(X)=c\,x(X)^2\bmod (X^d+1).
\]
Every coefficient has magnitude at most \(4dB^2/3\). Use six primes \(p_j=2^{57}-k_j2^{22}+1\) with \(k_j\) equal to 14, 88, 109, 205, 248 and 298. The replay checks primality and the respective quadratic nonresidues 5, 3, 3, 3, 7 and 3. The product \(Q=\prod_j p_j\) has 342 bits. The coefficient bound is below \(0.151Q\) even at the largest t.

For each field, a primitive \(2d\)-th root \(\psi\) gives a negacyclic transform. In the recursive split, node i uses \(\psi\) to the bit-reversed index i, reversing \(\log_2 d\) bits. Negating the reversed table within each level gives the inverse roots. With Montgomery scale \(R=2^{64}\), input reduction starts at \(R^{-1}\). The pointwise Montgomery square gives scale \(R^{-3}\). The unnormalized inverse contributes d. A final Montgomery multiplication by \(cR^4/(dQ_j)\), \(Q_j=Q/p_j\), returns
\[
 r_{ji}=[f_i Q_j^{-1}]_{p_j}.
\]

The initial reduction gives values below \(4p_j\). Each of the 21 forward levels adds less than \(2p_j\) to the maximum. For a word a the fold \(a-\lfloor a/2^{57}\rfloor p_j\) lies below \(2p_j\) because \(2^{57}-p_j<2^{31}\) and the word quotient is at most 127. Fold before squaring and in the inverse. Products with a twiddle are below \(46p_j^2<Rp_j\). The products plus Montgomery corrections fit unsigned 128 bits, and the reductions give values below \(2p_j\).

### Reconstructing directly in base B

For each i compute
\[
 m_i=\left\lfloor\frac{\sum_j r_{ji}+2^{56}}{2^{57}}\right\rfloor .
\]
The exact sum \(\sum_j r_{ji}/p_j\) is an integer plus \(f_i/Q\). Replacing the denominators by \(2^{57}\) changes it by less than \(2.8\cdot10^{-8}\), so rounding still recovers that integer. Split the constants once as
\[
 Q_j=a_j+B b_j,\qquad Q=q_0+Bq_1+B^2q_2.
\]
Here \(b_j<2^{127}\) and \(q_2<2^{26}\). Consequently \(f_i=X_i+BY_i+B^2Z_i\), where
\[
 X_i=\sum_j r_{ji}a_j-m_iq_0,\quad
 Y_i=\sum_j r_{ji}b_j-m_iq_1,\quad Z_i=-m_iq_2.
\]
Accumulate \(S_i=X_i+Y_{i-1}+Z_{i-2}\), reversing signs on wrapped indices. This directly merges the columns at the correct power of B. Each limb accumulates at most a dozen products of a 64-bit component and a 57-bit residue plus small corrections, within signed 128 bits.

The bounds on \(b_j,q_2\), with \(m_i\le6\), give
\[
 -2^{32}B<S_i<(6\cdot2^{57}+2^{32})B .
\]
Set \(V=S_i+(2^{32}+1/2)B\) and \(r=\lfloor2^{222}/B\rfloor\). Then \(0<V<2^{60}B\), \(r<2^{64}\). Compute the outgoing carry by
\[
 h_i=\left\lfloor\frac{\lfloor V/2^{94}\rfloor r}{2^{128}}\right\rfloor-2^{32}.
\]
Before the outer floor the approximation to \(V/B\) falls short by at most \(V/2^{222}+2^{-64}<1/8+2^{-64}\). Thus \(S_i-h_iB\) lies between \(-B/2\) and \((5/8+2^{-64})B\). Adding the previous carry, with a minus sign at the wrap, preserves the digit bound since \(|h_i|<2^{60}\) and \(B>2^{158}\).

## Independent checks

* At degrees 8 through 512, 280 updates including limiting digits matched direct GMP arithmetic. Six complete binary powers agreed with GMP and Python's built-in modular power. Three gave explicit Fermat failures. Independent Lucas order tests proved the 1,268-bit and 2,535-bit positive controls. The latter also passed the standalone fourth-root check with \(j=2\). The reduced run passed AddressSanitizer and UndefinedBehaviorSanitizer.
* For the full-size tile check, repeat a 128-digit block T times. Let H be the ordinary schoolbook square of the block polynomial. At position \(128k+j\) the expected raw coefficient is \(3((2k+2-T)H_j+(2k-T)H_{128+j})\), by counting the contributions before and after the wrap.
* For the full-size consecutive check, \(M=2147483629\) is prime and B has order \(M-1\) modulo M. Start at \(a_0=1\), take \(a_{i+1}\) to be the centered residue of \(B^{-1}a_i\bmod M\), and set \(x_i=(B a_{i+1}-a_i)/M\). This gives a nonrepeating dense input. Telescoping gives \(Mx(B)=-a_d-1\bmod N\) with M coprime to N. Starting with this numerator and denominator, replace them by \(c\) times the numerator squared and the denominator squared at each step.
* For either expected identity, the audit forms the difference polynomial, recovers a candidate k modulo \(B^2\) from its first two columns, and verifies the exact equality with \(k(B^d+1)\). Starting at carry \(-k\), it adds each coefficient, requires zero remainder on division by B, and checks the final carry equals k. This checks all 2,097,152 output digits after each full-size update.

Run from this directory with Clang, Homebrew GMP and the installed grid. The default run uses a practice degree of 16,384. The full run benchmarks both the earlier candidate and the first survivor, then uses the survivor timing for CPU projections.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_transform.py --full --grid
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_transform.py --sanitize
~~~
