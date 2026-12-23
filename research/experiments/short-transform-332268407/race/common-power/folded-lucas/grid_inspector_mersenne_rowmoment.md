# Real half-window tests of the signed Mersenne square row

For prime exponent \(332192831\le p<10^9\), let \(M=2^p-1\)
and \(H=(M-1)/2\). For a cyclic interval \(I_t=[t,t+H)\) put
\[
 C_u(t)=\#\{x\bmod M: ux^2\bmod M\in I_t\}-H.
\]
Take a uniform shift t and independent uniform nonzero residues u,v.
Skip a draw if either Jacobi symbol is zero. The score
\[
 Z=\left(\frac uM\right)C_u(t)-\left(\frac vM\right)C_v(t)
\]
is zero at a prime. At a composite it satisfies
\[
             \Pr(|Z|>M^{1/4}/20)>0.08.
\]
This gives an alternative to obtaining individual parity coefficients.
Certified absolute error at most \(M^{1/4}/100\) in each count suffices.
Reject when the approximate score has absolute value above \(M^{1/4}/50\).

The count is still expensive. A direct calculation at \(p=23\) cost
49.27 ms for one pair, versus 1.894 µs for Lucas–Lehmer. The sampling
bound below also excludes estimating the counts cheaply from independent
window-membership bits. A faster aggregate evaluator remains open.
[Replay](grid_inspector_mersenne_rowmoment.py) ·
[Binary subset identity](grid_inspector_mersenne_subset.md) ·
[Earlier fixed intervals](principal_mersenne_quarter.md)

## Real rows and collisions

Write \(F_u(y)=\#\{x:ux^2=y\bmod M\}\) and
\(R_u=(F_u+F_{-u})/2\). Pairing x and \(-x\) shows \(R_u\) is
integral. At \(u=1\) its reduction modulo two is exactly the subset
row. Its mass is M. If the parity row has density \(\delta\), the
integer inequality \(r^2\ge2r-[r\text{ odd}]\) gives
\[
 \frac1M\sum_y R_1(y)^2\ge2-\delta .
\]
A prime has \(R_1(y)=1\) everywhere. The exact second moment is
\[
 \frac1M\sum_y R_u(y)^2
   =\sum_{\substack{d\mid M\\d\equiv1\bmod4}}\varphi(d)/d .
\]
Indeed the unnormalized Fourier transform of \(F_u\) at frequency
\(aM/d\) with \((a,d)=1\) is \(M G_d(ua)/d\), where
\(G_d(a)=\sum_{x\bmod d}\exp(2\pi i a x^2/d)\).
Its magnitude is \(M/\sqrt d\), and changing u from one to a unit
multiplies by \(\chi_d(u)=(u/d)\). Averaging the two signs keeps just
\(d\equiv1\bmod4\). Parseval gives the formula.
[Gauss identities](grid_inspector_mersenne_field.md#from-one-complete-square-sum-to-two-bits)

Draw addresses independently from \(R_1/M\) by sampling a uniform
square and a random sign. Collision probability is the displayed
moment divided by M. Every prime divisor q of M is one modulo \(2p\)
by the order of two. Hence the number of prime divisors with
multiplicity is below \(p/29\), so the moment is at most
\(\tau(M)<2^{p/29}\). Even with \(2^{160368950}\) draws, a union
bound puts the probability of any equal pair below 0.02. This bound
concerns a method reading just the equality pattern.

## Variance under a cyclic shift

Condition on unit dilations for the proof. Group the Fourier expansion
of \(C_1(t)\) by exact frequency denominator d, writing its contribution
as the real function \(f_d(t)\). The mean has been removed. Thus
\[
 C_u(t)=\sum_{1<d\mid M}\chi_d(u) f_d(t).
\]
These functions are orthogonal for uniform t. At the frequency with
numerator a the coefficient magnitude in \(f_d\) is
\[
 d^{-1/2}\left|\sum_{j=0}^{H-1}e^{2\pi i a j/d}\right|.
\]
Since H reduces to \((d-1)/2\bmod d\), the coefficient at \(a=1\)
has magnitude \(1/(2\sqrt d\sin(\pi/(2d)))\ge\sqrt d/\pi\).
A single Fourier coefficient is bounded by the mean absolute value.
For the second moment, the sum of squared geometric-sum magnitudes
over all nonzero frequencies modulo d is \((d^2-1)/4\) by Parseval.
Grouping them by reduced denominator and inverting the divisor sum
gives the Jordan totient \(J_2(d)=d^2\prod_{q\mid d}(1-q^{-2})\),
where q ranges over distinct primes. Therefore
\[
     \mathbb E_t|f_d|\ge\sqrt d/\pi,\qquad
     \mathbb E_t f_d^2=J_2(d)/(4d)\le d/4.
\]
A signed-row count \(S_u=(C_u+C_{-u})/2\) has variance equal to the
sum of these second moments over \(d>1\) congruent to one modulo four.
The raw count uses all \(d>1\). Neither variance depends on u.

## A large discrepancy with constant probability

The following argument covers both Z and the signed-row statistic
\(\chi_M(u)S_u\). Put \(g=M/d\) and use
\(\chi_M(u)\chi_d(u)=\chi_g(u)\). For Z the weight of
\(f_{M/g}\) is \(\chi_g(u)-\chi_g(v)\), and only \(1<g<M\)
remain. For the signed statistic it is \(\chi_g(u)\) at
\(1<g<M,\ g\equiv3\bmod4\), zero otherwise. This proves both
prime identities immediately.

For a composite let c be 2 or 1 respectively and let A be the sum
of \(1/q\) over the admissible prime indices g. Write
\(\epsilon=\sum_{q\mid M}1/q\) over all distinct primes.
Ordering them gives \(q_i\ge 2pi+1\), so
\(\epsilon\le(1+\log p)/(2p)<3.2\cdot10^{-8}\).
All logarithms here are natural. For the signed statistic a prime
index exists since \(M\equiv3\bmod4\).

Call the whole score W and the sum over prime g only L. At fixed t
the latter is a sum of independent fair signs times the real weights
\(f_{M/q}(t)\), each used c times. This follows by the Chinese
remainder theorem, including on repeated prime powers. For such a
sum the fourth moment is at most three times the squared second
moment, so Hölder gives a mean absolute value at least its root mean
square divided by \(\sqrt3\). Average over t, use convexity of the
Euclidean norm on the vector of absolute values, and obtain
\[
         \mathbb E|L|\ge\frac{\sqrt{cMA}}{\sqrt3\,\pi}.
\]

Every remaining composite g contains an admissible prime q. Summing
over \(g=qh,\ h>1\) bounds their reciprocal sum by
\(A\epsilon/(1-\epsilon)\), since the sum over h with j prime
factors counted with multiplicity is at most \(\epsilon^j\).
Each random weight has second moment at most c. Orthogonality in t
therefore gives
\[
 \mathbb E(W-L)^2\le\frac{cMA\epsilon}{4(1-\epsilon)},\qquad
 \mathbb E W^2\le\frac{cMA}{4(1-\epsilon)}.
\]
Subtract the tail root mean square from \(\mathbb E|L|\) and use
\(\mathbb E|W|\le b+\sqrt{\mathbb EW^2\Pr(|W|>b)}\)
at \(b=\sqrt{MA}/20\). The probability of drawing the required
units is at least \((1-\epsilon)^c\), including when zero is omitted
from the sampling range. Including skipped draws, the lower bound is
\[
 (1-\epsilon)^c \frac{4(1-\epsilon)}c
 \left(\frac{\sqrt{c/3}}{\pi}
 -\sqrt{\frac{c\epsilon}{4(1-\epsilon)}}-\frac1{20}\right)^2 .
\]
It exceeds 0.088 for Z and 0.071 for the signed row. For Z, a composite
has a prime divisor at most \(\sqrt M\), so \(MA\ge\sqrt M\).
For the signed row the recorded trial depths imply \(MA\ge2^{76}\)
on the selected cohort since every complementary divisor is nontrivial.

At the conservative 0.08 rate, 300 independent pairs leave a miss
probability below \(1.37\cdot10^{-11}\) per composite. A union bound
over 2,032,620 candidates gives less than \(2.79\cdot10^{-5}\).
The 13.28-second budget would allow **22.13 ms per count** for 600
counts, before any overhead. A surviving candidate still needs a proof.
[Schedule](grid_inspector_mersenne_budget.md)

## Why independent sample counts are too expensive

Consider an observer choosing arbitrary unit u and shift t adaptively
and receiving only \([ux^2\in I_t]\) at a fresh uniform x per query.
For each d bound the geometric sum at numerator a by
\(d/(2\min(a,d-a))\). Summing the coefficient magnitudes gives
\(\|f_d\|_\infty\le\sqrt d(1+\log d)\).
There are at most \(p/29\) distinct primes. The ordering bound gives
\[
 \sum_{q\mid M}q^{-1/2}\le\sqrt{2/29},\qquad
 \prod_{q\mid M}(1-q^{-1/2})^{-1}<1.31.
\]
Consequently \(\sum_{d\mid M}\sqrt d<1.31\sqrt M\).
Each answer differs in probability from a fair bit by at most
\(2(1+\log M)/\sqrt M\), including the rounding of H.

The relative entropy to a fair bit is at most four times the squared
bias by the chi-square bound. By the chain rule and Pinsker's inequality
the distance in total variation to the same adaptive procedure with
fresh fair replies is at most \(\sqrt{8s}(1+\log M)/\sqrt M\) at
s queries. It stays below \(1/6\) through \(2^{p-70}\) queries since
\(1+\log M<2^{30}\). This is an oracle bound for independent indicator
samples. It allows a direct arithmetic calculation of the aggregate
to do better.

## Measured controls

For each modulus the replay selected 32 independent unit pairs with
a fixed pseudorandom seed and evaluated every interval start by prefix
sums. A separate sign-pair loop checked three counts per pair. The row
energy and both window variances agreed across all dilations for all
ten controls, which also included 7, 31, 127, 8,191 and 131,071.
The prime controls gave zero for both scores. The reduced examples
63 and 343 exercise repeated prime powers.

| M | Signed energy per address | Signed variance | Signed nonzero | Pair above threshold |
|---:|---:|---:|---:|---:|
| 63 | 2.23810 | 6.57143 | 85.42% | 55.80% |
| 343 | 1.85714 | 12.00000 | 100.00% | 59.38% |
| 511 | 1.98630 | 18.24658 | 91.78% | 68.67% |
| 2,047 | 1.98876 | 22.24719 | 88.76% | 54.04% |
| 32,767 | 3.64229 | 1,480.91433 | 99.31% | 98.40% |

For timing at \(p=23\) the direct loop visited one representative
from every opposite pair for each dilation. The draw
\((u,v,t)=(5230080,1146240,7586098)\) scored zero on the composite.
Lucas–Lehmer time was averaged over 10,000 calls. Enumeration already
takes \(2^{p-1}-1\) nonzero visits per count.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_rowmoment.py
~~~
