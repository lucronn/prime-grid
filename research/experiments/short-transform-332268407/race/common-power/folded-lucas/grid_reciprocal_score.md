# Locating a prime with two 23-bit results

Follow-up experiments tested [nearby prime interference](grid_reciprocal_neighbor.md), a [binary detector](grid_reciprocal_binary.md) and [one complex correlation on a translated template](grid_reciprocal_template.md).

The [seven-prime grid pattern](grid_reciprocal_runs.md) led to a family of prime candidates indexed by successive divisors. Two sums of the **same arithmetic function** can identify a prime in a new draw of 6,944,000 positions. Given each sum to absolute error at most 0.4, the lower bound on finding a prime with a passing proof witness is **50.10805%** over that draw. This includes a penalty for having too many hits to decode.

The arithmetic needed to produce the sums at 100 million digits remains open. A direct summatory algorithm on the earlier consecutive row avoids the 333 TB product but needs at least \(2^{166096416}\) entries in its quotient table. Even at eight small candidates it lost to individual primality checks by several orders of magnitude. The prize-size tests performed here concern input structure and error bounds. The actual prime locations remain unknown.

[Position decoder and proof checks](grid_reciprocal_word.py) · [Full-scale bounds](grid_reciprocal_score.py) · [Summatory experiment](grid_reciprocal_quotients.py) · [Fresh-draw density calculation](grid_reciprocal_density.md)

## The arithmetic function

For primes p and integers \(j=1,2\), set
\[
 F_j(p)=(p-1)^j,\qquad F_j(ab)=F_j(a)+F_j(b),\qquad F_j(1)=0.
\]
If \(n=ab\) with \(a,b>1\), then
\[
 F_j(n)\le(a-1)^j+(b-1)^j \le (n-1)^j .
\]
This follows by induction from \(ab-1\ge(a-1)+(b-1)\). Thus \(F_2(n)/(n-1)^2\) is exactly one at primes. At a composite n with least prime r it is at most \(1/n+1/r^2\), by \(r\le\sqrt n\) and \((n/r-1)/(n-1)<1/r\). The bound covers powers and repeated prime factors.

A shared series for both calculations is
\[
 \sum_{m\ge1} F_j(m)z^m
 =\sum_{p\ {\rm prime}}(p-1)^j\sum_{e\ge1}\frac{z^{p^e}}{1-z^{p^e}} .
\]
Each alignment \(d n_d=R+Ad\) lets us evaluate a progression of coefficients by the identity \(F_j(n_d)=F_j(R+Ad)-F_j(d)\). It holds even if d and the candidate share a factor.

## Two signed sums on new rows

Use the [fresh sampling rule](grid_reciprocal_density.md#sampling-5734400-positions) with **620 rows** in place of 512. Keep \(B=2^{23}\), \(t=11200\), \(X=2^{332192810}\), \(D=BX\), \(K=\lceil D/(qW)\rceil>2^{209130445}\). In each row take \(R=qWk\), \(A=1+qc\) and
\[
 n_d=A+R/d,\qquad 1\le d\le t .
\]
Here \(D\le R<3D\), \((n_d-1)d<3D\), and \(0\le (A-1)d/R\le t/K\). All prime divisors exceed B. Ranks i run from 1 to 6,944,000 in row-major order. Equal values at distinct ranks count separately.

Take the prime \(l=6944009\). Let \(w_{i,1}\) and \(w_{i,2}\) be the centered residues of i and \(i^2\) modulo l, in \([-(l-1)/2,(l-1)/2]\). Form the two sums
\[
      U_j=\sum_i w_{i,j}\frac{d_i^2}{R_i^2}F_2(n_i),\qquad j=1,2,
\]
where \(R_i\) is the center of rank i's row. An exact prime contributes its weight times \((1+(A-1)d_i/R_i)^2\). The resulting excess above its unit signal is between zero and \(3t/K\). A composite contributes a nonnegative unweighted score at most
\[
     (1+t/K)^2(1/X+1/B^2).
\]

Before rounding the row coefficients, each unweighted error is nonnegative. The largest possible positive error uses the positive weights, and the negative error is bounded by the absolute mass of the negative weights. Independent sums over all ranks agreed.

| Weights | Positive mass | Absolute negative mass |
|---|---:|---:|
| i | 6,027,407,624,010 | 6,027,407,623,974 |
| \(i^2\) | 6,025,659,411,102 | 6,025,659,411,306 |

### Keeping integer coefficients

The replay uses \(h=\lfloor2^{120}R/D\rfloor\) and \(b=\lfloor 2^{344}/h^2\rfloor\) per row. Its sum is
\[
       \widehat U_j =
       \frac{\sum_i w_{i,j} b_i\,d_i^2 F_2(n_i)}
            {2^{104}D^2}.
\]
Truncating h changes \(R/(Dh/2^{120})\) by at most \(2^{-120}\) from one. Rounding b costs at most \(9\cdot2^{-104}\) per unit weight since \(d(n-1)<3D\). Multiplying the exact score bound by the largest signed mass and charging the truncations against the full absolute mass gives
\[
 \left|\widehat U_j-\sum_{i:\,n_i\ \rm prime} w_{i,j}\right|<0.085655 .
\]
An additional 0.4 of absolute numerical error per sum is safe. The denominator is a power of two. Only the nearest integer reduced modulo l is needed from each sum.

### Decoding and validating a proposal

With one or two prime ranks x,y, use \(x=0\) as padding when there is just one. The rounded residues s,z satisfy
\[
 s=x+y,\qquad z=x^2+y^2,\qquad 2z-s^2=(x-y)^2\pmod l .
\]
A modular square root and division by two recover the unordered pair. Each field value fits in 23 bits. For an empty set both residues are zero. Reject invalid roots or out-of-range positions. Three or more primes can mimic a pair. For instance the triples at 1, 2, 6 and the pair at 4, 5 both give 9 and 41. Check the proposed labels with the deterministic [order and discriminant certificate](grid_radial_order_tree.md#certificate).

The 46-bit result is minimal for an additive code required to distinguish **all** unordered pairs including repeats and the zero padding rank. All nonzero ordered differences must be distinct. Otherwise a difference collision yields equal sums of two different unordered pairs. There are \(6944001\cdot6944000>2^{45}\) differences. This lower bound refers to that specific decoding requirement.

### Probability and compact sampling

Conditional on a good q, the one-row proof gives lower bounds \(p_0=0.99861883616304\) on an empty row and \(p_1=0.00134265970479\) on a row with exactly one prime. With independent rows take the disjoint events of one or two singleton rows and all others empty. Using the unrounded bounds in the replay gives
\[
 620p_1p_0^{619}+\binom{620}{2}p_1^2p_0^{618}
           -2^{-38}-2^{-470} > 0.50108058839.
\]
The deductions cover sampler failure and all missed order witnesses. There is no condition on the unknown behavior of primes beyond the proven bounds for that sampling law. Success still requires the two numerical readings and the final proof.

The [short rational walk](grid_radial_walk.md#why-these-short-moves-preserve-the-chance-of-a-hit) can optionally replace independent starts. Enumerate the \(M=K\varphi(W)\) equiprobable row choices by k followed by admissible c in increasing order. Choose the first index uniformly and use 619 fresh moves \(t/v\bmod M\) from the earlier law. As \(M<2BX/q\), the first index and all moves take at most 27,692,488 bytes in the fixed-width representation, excluding q. The bound concerns stored random choices. Efficient rank conversion at full size is a separate cost.

For a direct comparison, weight each visited row by \(z^Y\) for its hit count Y and \(|z|=1\). Its multiplication operator has norm one. Replacing each walk transition by the uniform projection changes the expected product in absolute value by at most \(619\lambda\), by telescoping and the spectral norm bound \(\lambda<8.109\cdot10^{-10}\). Fourier inversion gives the same bound on each coefficient. Subtract twice that error for the probabilities of one and two hits. The resulting success lower bound is **50.107958%**. This bound uses the same accuracy and certification assumptions.

### Checks

The [decoder replay](grid_reciprocal_word.py) exhausted 33,153 pairs including repeats over the field of size 257 and checked 4,124 boundary or random pairs over the full field. A second implementation checked 50,008 full-size pairs. These controls used known locations. An independent calculation by prime-power incidence also passed 65,536 combinations of two small rows.

In the end-to-end test, each smaller experiment used two rows of four numbers, q = 65,537 and W = 27,720. The replay computed the scores on actual integers, rounded, decoded and checked the proposed positions with order certificates. Independent direct primality checks supplied the expected locations. All 910 cases with zero, one or two primes decoded correctly. There were 114 further cases with more than two prime positions.

| Sampling | Empty | One | Two | More | Maximum observed error |
|---|---:|---:|---:|---:|---:|
| Independent | 125 | 209 | 119 | 59 | 0.048961 |
| Walk | 152 | 184 | 121 | 55 | 0.053202 |

## Can the earlier saved row be searched directly?

For the [saved consecutive family](grid_reciprocal_runs.md), write \(T=2^{320090954}\operatorname{lcm}(1,\ldots,B)\), \(K_0=T/B\) and \(n_d=1+T/d\). Every prefix satisfies
\[
     S_j=\frac{F_2(\binom{T+j}{j})}{K_0^2}
        =\sum_{d=1}^j\frac{F_2(n_d)}{K_0^2}.
\]
Any prime contributes \((B/d)^2\ge1\). A composite contributes at most \((B/(d r_d))^2+r_d^2/K_0^2\) for any prime divisor \(r_d\). At the 349,546 known exclusions take the largest recorded prime. At other composite positions the least prime exceeds \(2B\). All selected factors satisfy \(r_d^2\le n_d\) including the small recorded ones.

The [bounds replay](grid_reciprocal_score.py) starts from \(\sum_{d\le B}1/(4d^2)\), bounded by the Basel sum and integral tail estimates. At each exclusion replace \(1/(4d^2)\) with \((B/(d r_d))^2\) using fixed-point arithmetic and outward error bounds. The total contribution from all composites is below **0.907097** including the negligible \(B(T+1)/K_0^2\). Using the smallest recorded factors instead gives an upper estimate of 1.026927. Among 7,467 positions hit more than once, the cross-hit at \(d=410758\) is decisive. Direct full-width arithmetic verified both 59 and 13,948,061 divide that label. The larger factor lowers the bound by more than 0.1198.

Thus a reading within \(1/32\) of \(S_j\) can test for a prime in the prefix by comparing it with \(61/64\). Search the full prefix followed by at most 23 bisections to find the first prime, if present. The preceding probability calculation concerns fresh randomized rows. The saved T has unknown prime content.

There is also a linear count. The sum of \(dF_1(n_d)/T\) on any subset has integer part equal to its prime count. Each prime contributes one. For composites the total is at most \(\sum 1/r_d+B^2\sqrt{T+1}/T\). The exclusions contribute at most 0.738089 to the reciprocal sum. The remaining least primes are distinct, by the one-strike rule, and exceed \(2B\). Every block of 510,510 consecutive integers contains at most 92,160 such primes by coprimality through 17. Filling the earliest blocks first and using each block's left endpoint adds at most 0.235950. The total bound is below 0.975. For the 512 fresh rows the analogous sum uses \(dF_1(n_d)/R\) with R from each row. Its excess above the prime count is below \(5734400/B\) plus the shift and square-root terms, hence below 0.684.

## Measuring the cost of the reading

For the saved row put \(G(x)=F_2(x!)\). Then the numerator of \(S_j\) is \(G(T+j)-G(T)-G(j)\). The [producer](grid_reciprocal_quotients.py) computes G without forming any factorial, binomial or product of candidate labels. It sums \((p-1)^2\lfloor x/p^e\rfloor\) for each prime power up to x. For \(p>\sqrt{x}\) there is only the first power. Let \(r=\lfloor\sqrt{x}\rfloor\), and \(P(u)=\sum_{p\le u}(p-1)^2\). Their contribution equals
\[
     \sum_{k=1}^{\lfloor x/(r+1)\rfloor}\big(P(\lfloor x/k\rfloor)-P(r)\big).
\]
For each distinct quotient v of x maintain the count, sum and sum of squares of surviving integers from 2 to v. At each prime p remove multiples \(pu\) with \(u\ge p\) that survived smaller primes. Descending v permits lookup of the prior counts at \(\lfloor v/p\rfloor\) and \(p-1\). This leaves the three prime moments giving P.

All 512 consecutive differences and 4,655 small binomials matched exact arithmetic. All 12 test rows returned the correct first prime or empty result. Single-thread CPU times in milliseconds are illustrative. The grouping column includes all prefix calls in a search with the initial \(G(T)\) shared. The direct check uses the first prime returned by FLINT with precomputed small labels.

| T | Positions | First d | Grouped ms | Direct ms |
|---:|---:|---:|---:|---:|
| 1,720,320 | 8 | 1 | 25.31 | 0.00030 |
| 6,881,280 | 8 | 4 | 67.31 | 0.00053 |
| 55,050,240 | 8 | Empty | 113.11 | 0.00082 |

The table has at least \(\lfloor\sqrt T\rfloor\) distinct indices even before retaining moments, ruling out this implementation at the target height. For the shifted random rows the two useful outputs are weighted sums of \(F_2(R+Ad)-F_2(d)\). A fast producer for those sums would be needed for a practical search.

## Reproduction

Run each replay from this directory. All full-size checks use one low-priority CPU thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_density.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_score.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_quotients.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_word.py
~~~
