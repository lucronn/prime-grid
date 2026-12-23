# Exact smoothing of the prime count

The [trace count](principal_transfer.md) has a neighborhood of shifts in which the only possible signal is at zero. This permits exact averaging with many different weights. Even after that averaging, estimating the answer by sampling individual Fourier terms has enormous variance. Combining all frequencies associated with a divisor before sampling can remove the variance. Determining which groups survive then requires the original modular powers in the current implementation.

[Arithmetic projection and rank checks](principal_transfer_projection.py) · [Fourier and divisor-group experiments](principal_transfer_diffusion.py)

## One common modulus

Let \(A\ge7\) be odd, \(B=2^A,\ T=2A-1\). Use the odd labels \(A\le m\le T\), with \(B_m=5\cdot2^m,\ N_m=B_m+1\). Define
\[
 M=\prod_{j=A}^{T}\frac{1+3^{5\cdot 2^{j-1}}}{2}.
\]
Each factor is odd. Every prime q dividing it has \(v_2(\operatorname{ord}_q3)=j\), so \(q=1\bmod B\). By the [window result](principal_window.md), \(\gcd(N_m,M)\) is \(N_m\) for prime labels and 1 for composites. The replay also checked the odd-modulus formula through \(T=3A-2\) in 44 small batches. The shift proof here uses the shorter interval.

## Isolation of zero

For every integer \(|k|<B/16\) define
\[
 F(k)=\sum_m\frac{\gcd(B_m+1+2k,M)-1}{B_m}.
\]
Then \(F(k)=c[k=0]\), where c is the exact number of primes. The vanishing at nonzero k holds term by term, and so also for arbitrary subintervals, sieve masks and weights.

Write \(u=1+2k\), so \(|u|\le B/8\). If \(q=1+rB\) divides \(B_m+u\) for a prime factor q of M, the cofactor is \(sB+u\), with \(s\ge0\). If \(s\ge1\), then
\[
 5\cdot2^{m-2A}=rs+ru/B+s/B.
\]
The left side is \(5/2\) or at most \(5/8\), by the odd spacing of m. The right side is at least \(7rs/8\). This leaves \(rs\le2\), when the right side is at most \(2+2/8+2/B<5/2\). Thus \(s=0\). Now u must be a positive odd divisor of \(5\cdot2^m\), so it is 1 or 5. The latter would require \(q=1+2^m\), a multiple of 3 greater than 3.

This gives two restrictions on scalar projections.

* The matrix \(F(i-j)\) for \(0\le i,j<B/16\) equals \(cI\). With a hit present, a separated sum of functions of i times functions of j needs at least \(2^{A-4}\) terms over the rationals. This applies to an exponential sum or a fixed linear recurrence reproducing this whole shift range. It holds for the raw unnormalized integer count even with uniform absolute error below one, by strict diagonal dominance. At prize size the bound is \(2^{332192803}\). The proof requires accuracy away from zero.
* Multiplicative variations also have an identity submatrix. Take \(Z=\lfloor\sqrt{B/10}\rfloor\), and u,v coprime to 10 in \((Z/2,Z]\). Replace the gcd argument by \(u+vB_m\). A diagonal entry recovers the original gcd. For \(u\ne v\), the cofactor equation when \(s\ge1\) gives \(5v2^{m-A}=rsB+ru+s\), with \(ru+s\) a positive multiple of \(2^{m-A}\). For \(m>A\), \(rsu\ge ru+s-1\) would force \(5uv\ge B(1-2^{A-m})\ge3B/4\), contradicting \(5uv\le B/2\). At \(m=A\) already \(5v<B\). For \(s=0\), \(u\mid v\) is impossible. This excludes a small separated expression preserving these rational probes.

The replay checked 5,451 additive probes, 708 rational probes and five rank calculations of size through 256. At \(A=13\) there are three prime hits. The rank calculation removes the common power of three in the weighted signal before reducing modulo three.

## Sampling individual Fourier terms

Take any real smoothing weights \(h(k)\) on the isolated interval with \(h(0)=1\). Then \(\sum_k h(k)F(k)=c\). Put \(g(B_m+1+2k)=h(k)/B_m\) and zero elsewhere on residues modulo M. These positions are distinct and in \((0,M/2)\) for the full M. Let \(f(x)=\gcd(x,M)-1\). With the Fourier transform of g unnormalized, the answer is
\[
 c=\sum_{r\bmod M}a_r R_r,\qquad
 R_r=\operatorname{Re}\widehat g(r),\qquad
 a_r=\sum_{\substack{d\mid M,\ d>1\\ M/d\mid r}}\frac{\varphi(d)}d
 \ \ge\frac{\varphi(M)}M .
\]
This follows from \(f(x)=\sum_{d\mid M,\ d>1}\varphi(d)[d\mid x]\) and additive orthogonality.

Let \(b=\max|g(x)|\ge1/(5B)\) and \(s=4|\operatorname{supp} h|/3\). Then \(\sum|g(x)|\le sb\) by the geometric sequence in m. Inverting the real transform recovers \((g(x)+g(-x))/2\). The two supports are disjoint. Thus \(\sum|R_r|\ge Mb/2\). Since \(g(0)=0\), the positive and negative masses of R are each at least \(Mb/4\).

Allow d₀ individual frequencies to be evaluated exactly first. They remove at most \(d_0sb\) from either mass. If \(P,Q\) are the positive and absolute negative masses of the remaining weighted terms \(a_rR_r\), each is at least \((\varphi(M)/M)(M/4-d_0s)b\). For independent sampling with replacement using any importance distribution covering all nonzero terms, the minimum variance of one draw is \((P+Q)^2-(P-Q)^2=4PQ\), achieved by sampling proportional to absolute magnitude. For \(d_0s\le M/4\) and n draws,
\[
 \mathrm{RMS}^2\ge \frac{\varphi(M)^2}{100B^2 n}
                          (1-4d_0s/M)^2 .
\]
For odd M, \(\varphi(M)\ge\sqrt M\) prime power by prime power. Already the last factor gives \(M>2^{5\cdot2^{T-1}-1}\). This rules out useful accuracy by this sampling method even with the optimal distribution and a small panel of exact terms. For a sieve subset use \(2^{\min m}\) in place of B in the variance denominator. A deliberately regrouped calculation can evade the bound.

### Tests with projected moduli

For small checks replace M by a known divisor retaining all prime labels. The exact FFT and the independent divisor expansion agreed to within \(10^{-10}\) on the coefficients. The table gives the best single-draw RMS in units of the prime count. The walk uses the binomial distribution of a symmetric walk after an even number of steps, divided by its central weight.

| A, T | Projected modulus | Hits | Point | Triangle | Walk |
|---|---:|---:|---:|---:|---:|
| 7, 11 | \(257\cdot641=164737\) | 1 | 166.950 | 167.953 | 167.419 |
| 9, 11 | 59393 | 0 | 15.001 | 15.129 | 15.114 |
| 13, 13 | 40961 | 1 | 0 | 0 | 0 |

The last control uses the prime itself as the entire modulus. Its support wraps around zero, outside the disjoint-support hypothesis. These projected moduli test the algebra with known factors.

## What cancels before any factorization

In the expansion of \(a_r\), sum all frequencies for one divisor d together. Their contribution is \(\varphi(d)\sum_{d\mid x}g(x)\). In particular every \(d>X=5\cdot2^T+1+2(B/16-1)\) contributes exactly zero. Removing the group for the entire modulus in the first control reduces the point, triangle and walk RMS values to 0.766, 0.742 and 0.755. This removes contributions spread across all frequencies. It is outside the individual-frequency bound.

For the full M, the number of divisor groups is at least \(2^{2A}-1\). Each j supplies two coprime nontrivial factors \((z+1)/2\) and \((z^5+1)/(z+1)\) with \(z=3^{2^{j-1}}\). Their gcd divides 5 and \(z=1\bmod5\). Different j have disjoint prime supports by the order condition. Yet every relevant d through X is a **prime**. Indeed \(q=1\bmod B\) and \(B+1\) is composite, so \(q\ge2B+1\) and \((2B+1)^2>X\). By the isolation argument, only \(d=N_m\) at \(k=0\) can contribute.

The full-modulus checks enumerated the candidate divisors through X at step B, by remainders of M without factoring it. They tested every shift against each surviving divisor.

| A | Bits of M | Divisors between 2 and X | Exponents with a surviving group |
|---:|---:|---|---|
| 5 | 3,926 | 257, 641 | 7 |
| 7 | 64,406 | 257, 641, 7681, 12289, 15361, 40961 | 7, 13 |
| 9 | 1,036,684 | 12289, 40961, 59393, 65537, 163841, 286721 | 13, 15 |

At the prize scale these cancellations leave at most 166,096,404 possible groups for the first interval, or 15,167,584 after the existing sieve. The remaining membership condition is \(N_m\mid M\). By the order argument it reduces to \(3^{5\cdot2^{m-1}}=-1\bmod N_m\), the individual Proth criterion. The outstanding computation is to resolve those memberships together without the long power chain for each candidate.
