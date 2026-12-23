# Sieving one interval of translations

Choose a uniform start and a uniform invertible step on the primorial
wheel. This puts the small-factor exclusions for all 5,000 columns
on one interval of offsets. A **32 MiB mask** covers \(2^{28}\)
offsets. Draw from its survivors uniformly with replacement.

| Offsets | Packed mask | Rows for any hit | Probability above | Rows for one or two hits | Probability above |
|---:|---:|---:|---:|---:|---:|
| \(2^{28}\) | 32 MiB | 958 | 50.01464069% | 1,100 | 50.01056537% |
| \(2^{27}\) | 16 MiB | 959 | 50.02546607% | 1,102 | 50.01655187% |
| \(2^{26}\) | 8 MiB | 960 | 50.01082853% | 1,105 | 50.00573397% |

These lower bounds include the prime step and proof witnesses over
the full random experiment. The 958-row prefix uses 4,790,000
candidate positions. The main locator uses 5,500,000. Its complex
reading still requires evaluation. [Probability replay](grid_reciprocal_strip_bounds.py)
· [Primorial progression](grid_reciprocal_flat.md) · [Locator](grid_reciprocal_template.md#a-single-correlation)

## One set of forbidden residues

Use the primorial progression's q and
\(W=\prod_{p\le y}p\), with y minimal for \(qW\ge2^{332192810}\).
Independently given q, draw z uniformly modulo W and u uniformly
among units modulo W. For \(0\le t<M\) set
\[
 c_t=(z+ut)\bmod W,\qquad n_{t,d}=1+q(c_t+Wd),\quad 1\le d\le5000.
\]
Keep t if \(\gcd(1+qc_t,W)=1\). The forbidden offsets for each
\(p\mid W\) are exactly
\[
                 t\equiv -(1+qz)(qu)^{-1}\pmod p.
\]
Thus one can mark a single progression per p. Equivalently choose
a uniform residue R modulo W independently of u, then use
\(z=-q^{-1}-uR\bmod W\) and strike \(t=R\bmod p\). The Chinese
remainder theorem allows drawing R by independent uniform residues
at the primes. An empty mask counts as failure. Otherwise sample the
required number of offsets independently from the surviving set.
Repeated positions count by rank.

## Averaged Fourier bound

For any function f on the residues modulo W define
\[
 T_u f(z)=M^{-1}\sum_{0\le t<M}f(z+ut).
\]
For every \(1\le M\le2^{28}\),
\[
 \mathbb E_{u,z}|T_u f(z)-\bar f|^2
   \le \frac{3.272}{M}\operatorname{Var}(f),
\]
with the mean and variance taken under the uniform distribution
on all residues. The constant uses the small number of prime
factors possible at low orders.

A nonconstant character has order \(s>1\) dividing W. Since W is
squarefree, u reduces to a uniform unit modulo s by the Chinese
remainder theorem. Multiplying by the character's reduced frequency
permutes these units. Write
\[
 D_l(a)=\sum_{0\le t<l}\exp(2\pi\mathrm{i}at/s),\qquad
 \lambda_s=\frac{\sum_{(a,s)=1}|D_M(a)|^2}{M^2\varphi(s)},
\]
where a ranges over residues modulo s. Parseval in z eliminates
cross terms for each fixed u. Averaging the squared multipliers in
u leaves \(\lambda_s\) on every frequency of order s.

### Up to ten odd prime factors

Put \(r=M\bmod s\). On all nonzero frequencies \(D_M=D_r\) since
a complete period sums to zero. Summing \(|D_r|^2\) over **all**
frequencies gives \(sr\) by orthogonality since \(r<s\).
For even s, the even frequencies include zero and satisfy
\[
 \sum_{b=0}^{s/2-1}|D_r(2b)|^2
 =\frac{s}{2}\#\{0\le i,j<r:i\equiv j\bmod s/2\}
 =\frac{s}{2}\big(r+2\max(0,r-s/2)\big)\ge sr/2.
\]
Every unit is odd in this case. Subtracting the even-frequency sum
leaves at most \(sr/2\) for the units. Both sums here use the
length-r kernel, including at zero. For odd s simply use \(sr\).
Since \(r\le M\), either way
\[
 M\lambda_s\le\prod_{\substack{p\mid s\\p>2}}\frac{p}{p-1}
 \le\prod_{3\le p\le31}\frac{p}{p-1}<3.272
\]
when there are at most ten odd prime factors.

### At least eleven odd prime factors

For \(d\mid s\) let \(r_d=M\bmod d\). The sum over frequencies
whose order divides d counts equal residues of two offsets modulo d.
It equals
\[
 d\sum_{j\bmod d}\#\{0\le t<M:t\equiv j\bmod d\}^2
 =M^2+r_d(d-r_d)=dM+E_d.
\]
The diagonal gives \(E_d\ge0\), and \(r_d\le M\) gives
\(E_d\le M^2\). Möbius inversion isolates the characters of exact
order s. With \(\omega(s)\) distinct primes,
\[
 \lambda_s\le\frac1M+\frac{2^{\omega(s)}}{\varphi(s)}.
\]
Each prime factor contributes \(2/(p-1)\) to the last ratio.
With at least eleven odd primes its maximum is bounded by taking
2 and the eleven smallest odd primes. Hence
\[
 M\lambda_s\le1+\frac{2^{28}2^{12}}{\prod_{3\le p\le37}(p-1)}
 <1.997 .
\]
This completes the bound for every order.

## The law after selecting survivors

Fix a good q. For one uniformly admissible shift let D count its
prime positions. Use the [progression moments](grid_reciprocal_flat.md#one-independently-translated-row)
\[
 \mu\le\mathbb E D\le U<0.00073,\qquad
 \mathbb E[D(D-1)]\le F<9.589\cdot10^{-6}.
\]
Write \(h=\Pr(D>0)\), \(p_2=\Pr(D=2)\) and \(p_3=\Pr(D\ge3)\).
Then \(h\le U,\ p_2+p_3\le F/2\).

Let I indicate admissibility, \(a=\bar I=\varphi(W)/W\), and
\(b=T_u I(z)\) be the fraction of survivors. Put
\[
 \tau=0.87,\qquad G=\{b\ge\tau a\},\qquad
 R_*=33.575\cdot3.272/M.
\]
As \(1/a<33.575\), the Fourier estimate gives
\(\mathbb E[(b-a)^2/a^2]\le R_*\) and
\(\Pr(G^c)\le R_* /(1-\tau)^2\).

For any of the three events with probability \(p=h,p_2,p_3\), let
\(\delta_p\) be the change in its probability when drawing uniformly
from the surviving offsets at fixed \((q,z,u)\). Take \(\delta_p=0\) off G. For
\(g=I(1_{\rm event}-p)\), the random variable \(L=T_u g(z)/a\)
has mean zero and second moment at most \(R_*p\). On G we have
\(\delta_p=aL/b\). It follows that
\[
 \mathbb E[\delta_p^2]\le R_*p/\tau^2,\qquad
 |\mathbb E\delta_p|\le R_*\sqrt p/(\tau(1-\tau)).
\]
For the second bound use
\(\delta_p=L-(b-a)\delta_p/a\) on G. The expectation of L on G
is the negative of its expectation off G. Cauchy–Schwarz bounds the
two contributions by \(R_*\sqrt p/(1-\tau)\) and
\(R_*\sqrt p/\tau\). [Conditioning argument](grid_reciprocal_star_bounds.md#conditioning-on-acceptance)

## Transferring the two events

For m rows define \(\rho=\mu-F/2,\ p_1^*=\mu-F\). The lower bounds
for the independent experiment before sampler and proof losses are
\[
 1-(1-\rho)^m,\qquad
 m\rho(1-\rho)^{m-1}+\binom m2(p_1^*)^2(1-\rho)^{m-2}.
\]
The second uses replacement by a three-point law. The replay checks
the required signs at each row count.
[Replacement proof](grid_reciprocal_template.md#counting-one-or-two-hits)

On G, condition on the full draw \((q,z,u)\), equivalently \((q,R,u)\).
Each surviving offset now has a fixed prime count. Sampling offsets
independently with replacement gives independent row outcomes under
this conditioning. The mask alone hides the common step u. For example,
with \(q=899,\ W=210,\ R=0,\ M=8\) and four columns, only offset 1
survives. Over the 48 choices of u, 39 give a row containing a prime.
The probability that both draws hit is therefore \(13/16\), while
the square of the marginal probability is \(169/256\).

Interpolate the row probability vector from the uniformly admissible
law at fixed q to the conditional law at fixed \((q,z,u)\).
The event probability is a polynomial on this segment.
Its first derivative replaces one row by the signed change. Its
second derivative replaces two rows, with \(m(m-1)\) ordered choices.

For any hit the first derivative at the start is
\(m(1-h)^{m-1}\delta_h\), with \((1-h)^{m-1}\le(1-\rho)^{m-1}<0.51\).
The second derivative is bounded below by
\(-m(m-1)\delta_h^2\).

For one or two hits let \(A_j\) be the chance of j hits among the
other \(m-1\) rows at the start. Changing one row gives
\[
 (A_0-A_2)\delta_h-A_1\delta_2-(A_0+A_1)\delta_3,
\]
where \(\delta_2,\delta_3\) refer to the two and the three-or-more
categories. The replay checks \(A_0\le(1-\rho)^{m-1}<0.46\) and
\(A_2\le((m-1)F+(m-1)(m-2)U^2)/2<0.46\).

For the second derivative let \(B_j\) be the corresponding probabilities
among the other \(m-2\) rows at the current interpolation point.
The signed change on categories \(0,1,2,3+\) is
\((-\delta_h,\delta_h-\delta_2-\delta_3,\delta_2,\delta_3)\).
Multiplying the two changed factors contributes per ordered choice
\[
 (-B_0-B_1+B_2)\delta_h^2+
 2\delta_h((B_1-B_0)\delta_2+B_1\delta_3)
 +B_0(\delta_2+\delta_3)^2.
\]
This is at least \(-\delta_h^2-2|\delta_h|(|\delta_2|+|\delta_3|)\).
Apply Cauchy–Schwarz and
\(\sqrt{p_2}+\sqrt{p_3}\le\sqrt F\). Taylor's remainder has factor
\(1/2\). The resulting loss including the bad masks is at most
\[
 R_*\left(\frac1{(1-\tau)^2}+
 \frac{mL_1}{\tau(1-\tau)}+
 \binom m2\frac{L_2}{\tau^2}\right),
\]
where \((L_1,L_2)=(0.51\sqrt U,U)\) for any hit and
\((0.46\sqrt U+\sqrt F,U+2\sqrt{UF})\) for one or two hits.

Charge another \(2^{-37}\) for the step and certification. Each raw
shift is uniform over z, so the [proof losses](grid_reciprocal_flat.md#shared-powers-and-certification)
for 50,000 proposals scale by at most \(2^{13}\) even covering the
entire strip of M offsets. Adding \(2^{13}(2^{-465}+2^{-456})\)
to \(2^{-38}\) fits this allowance.

## Sampling and decoding details

Drawing raw independent offsets and rejecting marked positions gives
the same row law until a cap is applied. With a joint cap of 50,000
proposals the additional failure allowance is
\(\exp(-(L-m)^2/(2L))\), \(L=50000\tau/33.575\), from the binomial
lower tail on G. For \(M=2^{28}\) the two lower bounds with this cap
are above 0.50014640 and 0.50010526 respectively.

The complex decoder uses period 5,500,001 at 1,100 rows. For the two
smaller masks use period 5,525,003, rejecting unassigned ranks.
Both periods are coprime to 6. The replay checks that half the minimum
separation exceeds the combined composite leakage and the error from
\(2^{-42}\) per coordinate. [Decoder](grid_reciprocal_template.md#decoding-the-angle-and-radius)

## Replay

The script checks 279 order and interval-length cases against explicit
Fourier sums, including even-frequency energy. On a small wheel of 210
with \(q=29\cdot31\), four columns and strips of lengths 8 and 32,
it exhausts 20,160 combinations of length, start and unit step.
The sieve and direct admissibility agree everywhere. Of these masks,
192 are empty. Exact rational arithmetic verifies both Taylor bounds
at all 305 distinct nonempty outcome count vectors.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_strip_bounds.py
~~~
