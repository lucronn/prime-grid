# One translated template and one complex reading

The [common-denominator experiment](grid_reciprocal_star.md) screens an actual 5.5-million-position draw and tests shared powers. A [divisor summation](grid_reciprocal_divisor.md) gives an alternative calculation of two binary readings. [Saving intermediate order witnesses](grid_reciprocal_cuts.md) reduces the cost of verifying a selected candidate.

The [ten-prime tracks](grid_reciprocal_ten.md) reuse the same spacings by moving a whole line of pixels. A version for 100-million-digit primes uses **one fixed set of 5,000 offsets** for 1,100 independently translated rows. A fresh draw has probability greater than **50.00825825%** of one or two prime positions with passing proof witnesses. One complex sum with absolute error at most \(2^{-42}\) in each coordinate locates both in this case. This uses 5,500,000 positions, down 20.8% from the [earlier two-sum construction](grid_reciprocal_score.md).

The full-size sum has yet to be computed. A reduced computation recovered all 488 test cases with at most two hits. Dense transforms and the fixed linear approximations studied below cost too much at full scale. The smaller position count measures the design of the candidate set. The elapsed time for a prize search remains unknown. [Executable checks and benchmarks](grid_reciprocal_template.py)

## Sampling the same spacings every time

Take the step distribution, constants and base wheel from the [wide-wheel analysis](grid_reciprocal_wide.md). Specifically, use a fresh product q of 216,697 certified 512-bit primes, the prescribed fallback and duplicate rejection. Put
\[
 N=332192810,\quad X=2^N,\quad H=2^{N+44},\quad B=2^{23},
 \quad Y=150000000,\quad t=5000,
\]
\[
 W_0=\left(\prod_{p\le Y}p\right)\operatorname{lcm}(1,\ldots,t),
 \quad W=2^s W_0,\quad R=qW,
\]
where s is the least nonnegative integer giving \(R\ge BX\). Since \(qW_0<X\), we have \(BX\le R<2BX\). In particular \(\log_2 W>221243969\) and \(s>4801969\). Multiplication by a power of two preserves \(C=W/\varphi(W)\), between 33.51180 and 33.54966.

For each row r from 0 through 1099 draw \(c_r\) uniformly from \([0,W)\) subject to \(\gcd(1+qc_r,W)=1\). Draw independently given q. Define
\[
 n_{r,d}=1+q(c_r+W/d),\qquad 1\le d\le t,\quad i=tr+d.
\]
All positions are above X and below \(4BX\), with 100,000,001 through 100,000,008 digits. Their prime divisors exceed Y. Within a row the labels are pairwise coprime since their differences have prime factors only from \(qW\). For distinct d and e use \(n_{r,d}-n_{r,e}=qW(e-d)/(de)\) and \(0<|e-d|<Y\).

The fixed step and 1,980 chosen pixels in the earlier experiment follow a different distribution. The bound here is a before-sampling probability under the fresh draw.

## Counting one or two hits

Condition on the good q event from the [seed discrepancy estimate](grid_radial_seed.md#distribution-of-the-product). At each d the index h in \(1+qh\) runs once through \([W/d,W/d+W)\) before conditioning on admissibility. Every prime in this progression qualifies. The endpoints \(y_j=1+q(W/d+jW-1)\), \(j=0,1\), have \(\Delta=y_1-y_0=R\), \((y_0+y_1)/\Delta\le3\) and \(X<y_0<y_1<H\). Thus the wide-wheel single-position bounds \(a,a_+\) apply directly, using the same estimates modulo \(2q\) and 120. There are exactly \(\varphi(W)\) admissible translations.

Apply the [Selberg estimate in c](grid_reciprocal_wide.md#sieve-the-random-shift) with multiplier \(k=1\), hence \(J=1\). For \(z=2^{110600000}\) and the upper bound \(C_+\) for C the conditional ordered pair probability is at most
\[
 b=\frac{2 C_+^2(1+2^{-492})^2}{(\log z)^2}
       +C_+(1+\log z)^2 2^{221200000-221243969}
   <3.830407\cdot10^{-13}.
\]
The second term is below \(2^{-43900}\). If D counts prime positions in one row, set
\[
 \mu=ta,\qquad u=ta_+,\qquad F=t(t-1)b,\qquad \rho=\mu-F/2 .
\]
Then \(\mu\le\mathbb E D\le u\), \(\mathbb E D(D-1)\le F\) and \(\Pr(D>0)\ge\rho\). The first 959 rows alone have probability at least \(1-(1-\rho)^{959}-2^{-38}-2^{-470}>0.5001882777\) of a prime with a passing witness.

For the locator, replace rows one at a time by a three-point law with probabilities
\[
       p_0=1-\rho,\qquad p_1=\mu-F,\qquad p_2=F/2
\]
on zero, one and two hits. This law obeys the same moment bounds. For any mix of original and replaced rows, let \(A_0,A_1,A_2\) be the probabilities of zero, one and two hits among the other \(j=1099\) rows. By independence and the moment bounds,
\[
 A_0\ge(1-u)^j>0.4489,\quad
 A_1\ge j(\mu-F)(1-u)^{j-1}>0.3545,\quad
 A_2\le\big(jF+j(j-1)u^2\big)/2<0.3255.
\]
The probability of finishing with one or two hits given y in the current row equals \(A_1+A_2,\ A_0+A_1,\ A_0,\ 0\) at \(y=0,1,2,\ge3\), respectively. It is bounded below by
\[
 Q(y)=A_1+A_2+(A_0-A_2)y+(A_2-A_0-A_1)y(y-1)/2.
\]
Equality holds through two. At three this is \(A_2-2A_1<0\) and it decreases thereafter. The linear coefficient in this factorial basis is positive and the quadratic coefficient negative, so taking expectations shows that replacement can only decrease the success probability. This includes two hits in the same row.

For \(m=1100\), after all replacements the bound including sampler and witness losses is
\[
 m\rho(1-\rho)^{m-1}+\binom m2(\mu-F)^2(1-\rho)^{m-2}
      -2^{-38}-2^{-470}>0.50008258255 .
\]
The deterministic order proof applies because \(q\mid n-1\) and \(n<q^3\). Every proposed candidate still needs verification, including when there are more than two hits and the reading may alias. [Certificate and witness analysis](grid_radial_order_tree.md#certificate)

## A single correlation

Let \(L=mt=5500000,\ M=L+1,\ \zeta=\exp(2\pi i/M)\). Define \(F_3(p)=(p-1)^3\) on primes, extended by \(F_3(ab)=F_3(a)+F_3(b)\) and \(F_3(1)=0\). Use
\[
 g(h)=\frac{F_3(1+qh)}{(qh)^3},\qquad
 S=\sum_{r=0}^{m-1}\zeta^{tr}\sum_{d=1}^t\zeta^d\, g(c_r+W/d).
\]
All rows share one complex template. A prime gives exactly its unit phase. If \(n=ab\) with a the least prime factor, induction gives \(F_3(n)\le(a-1)^3+(b-1)^3\). After division by \((n-1)^3\) this is at most \(a^{-3}+b^{-3}\). As \(b\ge\sqrt{n}\), all composites together contribute less than \(L(Y^{-3}+X^{-3/2})<1.63\cdot10^{-18}\) in absolute value.

Equivalently, in the expansion over prime powers dividing each n, **every term at a proper divisor can be dropped** within this tolerance. The remaining series requires knowing which n are prime. This identifies exactly what an alternative producer must approximate.

### Decoding the angle and radius

Distinct ranks are always different points on the circle, even if a label is repeated. Empty and singleton readings have radii 0 and 1. A pair with short cyclic gap \(1\le d\le(M-1)/2\), starting at j in the positive direction, has radius \(2\cos(\pi d/M)\) and angle \((2j+d)\pi/M\). Pick the nearest allowed radius by binary search, then the nearest allowed rotation on that circle. Discard rank zero.

Write \(x=\pi/M\). The smallest pair radius is \(2\sin(x/2)\). The pair radius closest to a singleton differs from one by at least \(2\sin(x/6)\), since M is coprime to 3 and \(|d-M/3|\ge1/3\). Distinct pair radii differ by at least \(4\sin(3x/2)\sin(x/2)\). Rotations at a fixed gap differ by at least \(4\sin(x/2)\sin x\). Half the smallest separation is at least \(3.26267795\cdot10^{-13}\), exceeding \(\sqrt2\,2^{-42}+1.63\cdot10^{-18}<3.215566\cdot10^{-13}\). This margin also applies if one uses the exact prime-only input. The numerical checks include near-opposite ranks, adjacent ranks, the singleton boundary, wraparound and 19,256 perturbed full-size address examples.

## Actual cost on a small grid

With \(q=101,\ W=5040,\ t=4\) there are 1,152 admissible translations. The 4,608 positions contain 2,016 distinct numbers. A sieve along \(1+qh\) generated the full cubic input on 10,080 indices. An independent sieve retaining only prime labels agreed with the unit scores. FFT correlation and four direct lookups per shift agreed within \(10^{-13}\).

Pairing shifts in a fixed random permutation gave 25 empty, 159 singleton, 304 double and 664 larger cases. All 488 eligible cases decoded correctly, and all 767 proposed prime appearances passed the order certificate. This control uses \(M=11\) for eight addresses.

| Stage | Median CPU milliseconds |
|---|---:|
| FLINT primality per position | 0.542 |
| FLINT on precomputed unique labels and remap | 0.237 |
| Cubic sieve | 0.569 |
| Prime-only sieve | 0.084 |
| FFT on prepared values | 0.160 |
| Sparse lookups on prepared values | 0.011 |

These are separate stages measured on one low-priority CPU thread over seven repetitions. The small model is dense. At prize size the FFT would require \(2W>2^{221243970}\) input slots. For positions in different independently translated rows, fixing the first shift determines at most one second shift giving equal labels. A union bound gives probability below \(\binom L2/\varphi(W)<2^{-221243919}\) of any repeated label. The reuse from deduplicating the small example disappears.

## Why a short fixed set of frequency masks fails

Consider methods that approximate the desired **coefficient vector on actual prime indices** in \([X,H]\), in Euclidean norm to within \(1/4\). Condition on q, all other rows and independent algorithm randomness. For the row in question allow any linear subspace of dimension r fixed before its shift is known. Coefficients within the subspace may depend on the shift. Fixed additive frequencies are one example.

Let P be its orthogonal projection. For a hit-bearing shift c write \(v_c\) for the desired vector with k unit phases at the k prime positions and zero elsewhere. If it can be approximated,
\[
 k-1/16\le\|Pv_c\|^2\le k\sum_{p\in\operatorname{supp}(v_c)}\|P e_p\|^2 .
\]
Each successful shift costs at least \(15/16\) in the sum on the right after division by k. A prime can appear in at most t shifts since specifying d determines c. As \(\sum_p\|P e_p\|^2=r\), a union bound over m rows gives probability at most \(16Lr/(15\varphi(W))\) that even one hit-bearing row has such an approximation. Reaching 50% requires \(r>2^{221243939}\).

Even giving away \(c\bmod W_0\) before the subspace is chosen leaves \(2^s\) equally likely lifts. If the same prime occurs at two such shifts with denominators d and e, \(2^s(1/d-1/e)\) is integral. The reduced fractions for \(2^s/d\) and \(2^s/e\) must have equal denominators, so the odd parts of d and e agree. There are at most 13 such denominators up to 5,000. The probability upper bound becomes \(16m\cdot13r/(15\cdot2^s)\), requiring \(r>2^{4801955}\) since \(s\ge4801970\).

This restriction is specific to fixed spaces approximating row masks. A scalar algorithm using cancellation, a basis chosen adaptively from the remaining shift bits, or a nonlinear arithmetic method would need a separate analysis.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_template.py
~~~
