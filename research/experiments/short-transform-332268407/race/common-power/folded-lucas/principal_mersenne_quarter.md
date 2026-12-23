# A two-bit Mersenne primality criterion and its computational cost

Let \(p\ge3\) be odd and \(M=2^p-1\). Count the integers \(0\le x\le (M-1)/2\)
for which the first two bits of the p-bit word \(x^2\bmod M\) agree. Call
the count C and include zero. Then
\[
  \Delta=2^{p-2}-C,\qquad
  2\Delta=\sum_{\substack{d\mid M,\ d>1\\d\equiv1\bmod8}}h(-4d).
\]
Here \(h(D)\) counts primitive proper classes of discriminant D, including
orders of nonfundamental discriminant. **M is prime exactly when C equals
\(2^{p-2}\)**. The exact block algorithm below still uses at least
\(2^{221461871}\) blocks for one 100-million-digit input. A [heat diffusion
experiment](#heat-diffusion) identifies where the information about
compositeness lies in the Fourier expansion.

[Score checks](principal_mersenne_quarter.py) · [Block sums](principal_mersenne_parity_blocks.py) · [Pair cancellations](principal_mersenne_quarter_arcs.py) · [Heat replay](principal_mersenne_quarter_heat.py) · [Sieve replay](principal_mersenne_quarter_sieve.py)

## Proof of the two-bit criterion

The bit condition means that \(x^2/M\) is within \(1/4\) of an integer.
Opposite residues supply the same square. Counting zero once in the complete sum gives
\[
 S=\sum_{x\bmod M}\operatorname{sgn}\cos(2\pi x^2/M)
   =4C-M-2=-1-4\Delta .
\]
There are no quarter-period ties. Expand the sign using cosine coefficients
\(4\chi_{-4}(k)/(\pi k)\) for \(k\ge1\), where \(\chi_D\) denotes the
Kronecker character. Group frequencies by \(g=(k,M),\ d=M/g,\ k=g\ell\).
For a unit v modulo M the quadratic Gauss sum is
\[
 G_M(vk)=\sum_{x\bmod M} e^{2\pi i vkx^2/M}
       =g\epsilon_d\sqrt d\left(\frac{v\ell}{d}\right),
 \qquad \epsilon_d=
 \begin{cases}1&d\equiv1\bmod4\\ i&d\equiv3\bmod4.\end{cases}
\]
This includes \(d=1\). The grouping is finite over divisors and preserves
the frequency order within each group. Only \(d\equiv1\bmod4\) contributes
to the real part, in which case \(\chi_{-4}(g)=-1\). Reciprocity gives
\[
 S=-\frac4\pi\sum_{\substack{d\mid M\\d\equiv1\bmod4}}
       \sqrt d\,L(1,\chi_{-4d}).
\]
The term \(d=1\) is \(-1\). For the other terms the order class number
formula gives \(L(1,\chi_D)=\pi h(D)/\sqrt{|D|}\). Every prime divisor of
M is \(1\) or \(7\bmod8\) because 2 has odd order and hence is a square.
For a composite M, either one prime divisor is \(1\bmod8\), or the product
of two prime divisors counted with multiplicity is \(1\bmod8\).
This proves the formula and strict positivity for all composites.

There is a second expression using signed, ordered triples of squares.
Write \(r_3(n)\) for their representation count. Then
\[
  24\Delta+6=\sum_{t\mid M}\mu^2(t)r_3(M/t).
\]
For \(n\equiv7\bmod8\) the count is zero. For \(n\equiv1\bmod8\) the
three-square class number formula gives
\(r_3(n)=12\sum_{b^2\mid n}h(-4n/b^2)-6[n\text{ square}]\).
Each eligible d occurs once by the unique decomposition \(M/d=tb^2\)
with t squarefree. The adjusted \(d=1\) term contributes six.
The [lag calculation](principal_mersenne_quarter_lags.md) also recovers
\(\Delta/2\bmod2\) for \(p\ge5\). At \(p=23\) the deficit is 288, so
this bit alone misses a composite.

## Six sums with a larger guaranteed signal

For the rest of the score construction take p prime, \(5\le p\le500000000\).
Then \((M,35)=1\). Use \(B(t)=1/2-\{t\}\) away from integers and zero
at integers. Let \(u\) be a unit modulo M and \(\lambda_r(a)=(a/r)\)
the Jacobi symbol. Define
\[
 H_1(u)=\sum_{x\bmod M} B(ux^2/M),\qquad
 H_r(u)=\lambda_r(M)\sum_{x\bmod M}\sum_{a=1}^{r-1}
   \lambda_r(a)B(rux^2/M+a/r),\quad r\in\{5,7\}.
\]
For the inner sum the index is \(j=\lfloor r\{rux^2/M\}\rfloor\).
The integer weights in increasing j are \((0,1,0,-1,0)\) and
\((1,0,-1,0,-1,0,1)\). Coprimality rules out internal boundary ties.
Also \(H_1(u)=\tfrac12\sum_x\operatorname{sgn}\sin(2\pi ux^2/M)\).
Indeed \(2B(t)-B(2t)=\tfrac12\operatorname{sgn}\sin(2\pi t)\), and
multiplying x by \(2^{(p+1)/2}\) permutes the residues and doubles the square.

The Fourier series of B has sine coefficients \(1/(\pi k)\). Summing the
shifts against the quadratic character introduces \(\sqrt5\lambda_5(k)\)
times a sine or \(\sqrt7\lambda_7(k)\) times a cosine. Grouping by g as
above, the factor \(\lambda_r(M)\lambda_r(g)\lambda_d(r)\) equals one
on the contributing d by reciprocity. The class number formula yields
\[
 \begin{aligned}
 H_7(1)&=\sum_{d\mid M,\ d\equiv1\bmod8}h(-7d),\\
 H_1(u)&=\sum_{d\mid M,\ d\equiv7\bmod8}\lambda_d(u)h(-d),\\
 H_5(u)&=\sum_{d\mid M,\ d\equiv7\bmod8}\lambda_d(u)h(-5d).
 \end{aligned}
\]
The first includes \(h(-7)=1\). Set
\[
 Z(u)=2\Delta+H_7(1)-1+H_1(1)+H_5(1)
             -\lambda_M(u)\big(H_1(u)+H_5(u)\big).
\]
For \(d>1,\ d\equiv1\bmod8\) the contribution is \(h(-4d)+h(-7d)\).
For \(d\equiv7\bmod8\) it is
\((1-\lambda_{M/d}(u))(h(-d)+h(-5d))\). This uses multiplicativity
even when d and \(M/d\) overlap. The \(d=M\) contribution vanishes.
All terms are nonnegative, and the original criterion implies that Z
vanishes precisely at primes for every unit u.

## A bound on the required absolute accuracy

For an active pair write \(\psi_1,\psi_2\) for the two discriminant
characters. Put \(T=\log(7M)\), \(\eta=1/(24T^4)\), \(s=1+\eta\).
The logarithm of each local Euler product has nonnegative coefficients
because \((1+\psi_1(q)^j)(1+\psi_2(q)^j)\ge0\). Thus
\[
  \zeta(s)L(s,\psi_1)L(s,\psi_2)L(s,\psi_1\psi_2)\ge1.
\]
The product character is \(\chi_{28}\) or \(\chi_5\) with Euler factors
at primes dividing d deleted. The primitive prefix sums have absolute
bounds 2 and 1 over a period, respectively. Summation by parts bounds
the product L-function by
\(2\prod_{q\mid d}(1+1/q)<3\). Indeed each \(q\ge2p+1\) and
\(\omega(M)<p/\log_2(2p+1)\).

Each component has period at most \(7M\). For real \(s\ge1\) bound its
derivative in absolute value through \(7M\) by integrating
\((\log x)/x\) and adding one for its maximum. The tail is at most T
by partial summation, since every interval sum of the character is bounded
by its period. Thus \(|L'(s)|\le T^2/2+1+T\le T^2\).
As \(\zeta(1+\eta)\le2/\eta\),
\[
 \max_i L(1,\psi_i)\ge \sqrt{\eta/6}-\eta T^2=1/(24T^2).
\]
Each active pair therefore contributes at least \(\sqrt d/(12\pi T^2)\),
including the factor two for an active \(d\equiv7\bmod8\).
For the stated p range \(T<347000002\) and \(12\pi T^2<2^{62}\).

If M is composite, take any prime \(q\mid M\) with \(q\le\sqrt M\)
and \(d=M/q\). For \(q\equiv7\bmod8\) the pair always contributes.
For \(q\equiv1\bmod8\) it contributes exactly when \(\lambda_q(u)=-1\).
For uniform random units these signs are independent across distinct
primes by the Chinese remainder theorem. A nontrivial gcd during sampling
already certifies compositeness. With probability at least one half,
\[
 Z(u)>2^{\lfloor p/4\rfloor-62}.
\]
If each of the six quantities starting with \(2\Delta\) can be computed
with **certified absolute error** at most \(2^{\lfloor p/4\rfloor-67}\),
a threshold of \(2^{\lfloor p/4\rfloor-64}\) separates zero from that
signal. With 87 independent trials per candidate a union bound over
7,410,663 inputs gives miss probability below \(2^{-64}\). The bound is
conditional on the specified accuracy. The sums have order M input terms,
so this still demands exponentially small error in their averages.
A surviving candidate requires a primality proof.

## Heat diffusion

Apply the multiplier \(e^{-s k^2}\) to the common positive Fourier
index k of the six series, before evaluating the phases at their
respective multiples of k. Remove the entire \(g=M\) group first,
which implements the two constant corrections at zero heat time.
Let \(Z_s\) denote this smoothed, centered score. For \(g=(k,M)\),
\(d=M/g,\ \ell=k/g\), its coefficient before smoothing is zero when
\(g=1\) or \(g=M\). Otherwise it equals
\[
 A_u(k)=\frac{\sqrt d}{\pi\ell}\lambda_d(\ell)
 \begin{cases}
   2\chi_{-4}(\ell)+\sqrt7\lambda_7(\ell),& d\equiv1\bmod8,\\
   (1-\lambda_g(u))(1+\sqrt5\lambda_5(\ell)),& d\equiv7\bmod8.
 \end{cases}
\]
This follows term by term from the Gauss sums above. Every nonzero
coefficient exposes a proper divisor through \(\gcd(k,M)\).
In particular a truncation below the smallest prime divisor gives
exactly zero at both primes and composites.

For the screened list put \(Q=30p+1\). Every proper divisor \(g>1\) is
at least Q. At \(s=1/Q^2\) each active group has positive leading term
at \(k=g\). Its remaining absolute mass relative to that term is at most
\[
 \sum_{\ell\ge2} e^{-(\ell^2-1)}/\ell
 \le 1/(2(e^3-1)) <0.027 .
\]
The bound uses \(\ell^2-1\ge3(\ell-1)\) and the coefficient bound
\(|A_u(g\ell)|\le A_u(g)/\ell\) within the group. Every inactive group
vanishes. An active prime divisor \(q\le Q\sqrt{p/8}\) therefore contributes
more than \(\sqrt{M/q}\,e^{-p/8}>2^{p/4}\), since \(q<2^{47}\) and
\(\log 2>2/3\) throughout this list.

Conversely \(|A_u(k)|\le3M/k\). For \(K=Q\sqrt p\), monotonicity and
an integral bound give
\[
 \sum_{k>K}|A_u(k)| e^{-(k/Q)^2}
 \le 3M e^{-p}(1/K+1/(2p))<1.
\]
This cutoff is below \(Q^2\). Hence every contributing g up to K is a
prime of the form \(2jp+1\). At the endpoints of the exponent interval
there are 274,753 and 335,396 possible j values before congruence and
primality filters. Directly testing the corresponding divisors already
certifies every exclusion available from these frequencies. At the
stronger smoothing \(s=p/Q^2\) the same tail estimate starting at Q
bounds the *entire* score by one in absolute value. This rules out a
short low-frequency evaluation of this particular score as a replacement
for deep screening. It places no restriction on other representations.

The [heat replay](principal_mersenne_quarter_heat.py) computed modular-square
histograms independently, Fourier transformed them, and checked **81,848**
coefficients at \(p=5,7,11,13,17\) and \(u=1,3,5,7\). It also checked
216 proper-divisor groups through \(p=79\), of which 155 were active.
On the small controls it used \(Q=2p+1\). At \(p=11,\ u=3\) the first
nonzero frequency was 23, already a divisor of 2047. Raising s from
\(1/23^2\) to \(11/23^2\) lowered the score from 5.205572 to 0.000233.

## Exact block algorithms

Set \(B_0=2^{\lfloor p/3\rfloor}\). In a block \(x=o+t,\ 0\le t<B_0\),
take the last continued fraction convergent \(a/q\) to \(2o/M\) with
\(q\le B_0\). Then \(|L|=|2oq-aM|\le M/B_0\). Write
\(q(o^2+c)=KM+r,\ 0\le r<M\). The identity
\[
 q((o+t)^2+c)=M(K+at)+F(t),\qquad F(t)=r+Lt+qt^2
\]
gives \(-M<F(t)<3M\). Sum \(\lfloor(K+at)/q\rfloor\) by Euclidean
floor summation. Subtract one when \(F<0,\ K+at\equiv0\bmod q\).
For each \(h=1,2\) add one when \(F\ge hM,\ K+at\equiv-h\bmod q\).
Each adjustment counts a single residue class in a quadratic inequality
using integer square roots. Subtract the floor sum with
\(c=-\lfloor M/4\rfloor-1\) from the one with \(c=\lfloor M/4\rfloor\).
This gives C in \(2^{p-1-\lfloor p/3\rfloor}\) blocks.

The [six-sum implementation](principal_mersenne_quarter.py) also shares
one approximation across the multipliers \(1,3,5,7,15\) at fixed \(u=3\).
Use width \(2^{\lfloor(p-8)/3\rfloor}\) and a denominator bound of 15
times the width. Reduce \(Aa/q\) for each multiplier A. The step from
bin \(j-1\) to j is \(\lambda_r(-j)\), so each kernel needs \(r-1\)
shifted floors. This fixed multiplier check has no random-unit guarantee.

The [pair method](principal_mersenne_quarter_arcs.py) uses blocks of
length \(q\lfloor B_0/q\rfloor\ge B_0/2\) and evaluates the last short
block directly. Within each q-period order t by
\(at\equiv j_0+j\bmod q\) where \(j_0=\lceil q(1/4-o^2/M)\rceil\).
The phase relative to \(1/4\), scaled by q, is \(w+j+\epsilon\)
modulo q, with \(0\le w<1\) and \(-1<\epsilon<2\). Put \(m=\lfloor q/2\rfloor\).
For \(2\le j\le m-3\) the pair \(j,m+j\) lies strictly in opposite
semicircles. At most nine terms remain per period. For fixed q, the
separation of origins bounds their count by
\((q+1)(1+2M/(qB_0^2))\le18B_0\). Summing over q bounds the retained
terms by \(162 B_0^2(1+\log B_0)+B_0\). Even the block count is exponential.

One family cancels symbolically. Write \(p=3w+r,\ r\in\{1,2\}\) and
\(B_0=2^w\ge16\). Take \(x=a2^{p-w-1}+t\) for odd \(0<a<B_0\) and
\(0\le t<B_0\). The phase modulo one is
\[
 at/B_0+a^2/(4B_0^2)+(t+a/(2B_0))^2/M.
\]
After scaling by \(B_0\) the last term is below \(2^{-r}\).
Whenever \(a^2\bmod4B_0<4B_0(1-2^{-r})\), this term cannot change
the leading bit pair. The first term permutes all grid points.
The odd a in this range of representatives give each square class
\(1\bmod8\) modulo \(4B_0\) once, by the four roots of each odd square.
Thus exactly \((2^r-1)2^{2w-r-1}\) terms belong to these selected
balanced blocks.

## Checks and candidate list

- The block replay checked 8,480 floor sums, 1,696 forced boundaries and
  248 threshold counts. The two-bit decision agreed with direct counting
  and Lucas–Lehmer for all twelve odd exponents from 3 through 25.
- The score replay checked 142 identities against class numbers, including
  repeated factors, and seven signed three-square counts. Shared blocks
  matched literal scores for \(p=11,13,17\). At \(p=11\) the four values
  \(2\Delta,H_7(1)-1,H_1(1),H_5(1)\) were 12, 22, 21 and 30.
- The arc replay individually checked 89,108 cancelling pairs and the
  symbolic family through \(p=31\). At \(p=23\) it retained 1,144,506 of
  4,194,304 terms, with half-interval sign sum \(-576\). The block
  algorithm gave \(C=2096864\) in 32,768 blocks.
- Related reductions include the [quarter-length prefix test](principal_mersenne_run_units.md),
  [three-position transforms](principal_mersenne_triple_transform.md) and
  [bounds for samples of hidden squares](principal_mersenne_triple_samples.md).

Starting with the [previous 7,427,607 exponents](principal_mersenne_triples.md),
the next possible prime divisor \(q=26p+1\) requires \(p\equiv11\bmod12\)
and \(q\equiv23\bmod24\). Of 219,592 eligible pairs, **16,944** passed
\(2^p\equiv1\bmod q\). All hits passed primality checks for p and q,
a separate Lucas trace check and exponentiation modulo \(q^2\) confirming
multiplicity one. The first three exponents are 335546531, 335550647 and
335564927. Each complementary divisor is \(17\bmod24\), so its contribution
is active for every unit u. Exclusions used the small divisors directly.
The next form \(28p+1\) is \(5\bmod8\), giving coverage through \(q<30p+1\).

The checksum replay reconstructed the full chain. Sorted little-endian
unsigned 32-bit exponents gave these results.

| List | Count | SHA-256 |
|---|---:|---|
| Additional exclusions | 16,944 | 677a985fa28ad3f6e5b783faf82f5986c5ae4c5a32b8836800a4d23cb78585b7 |
| Remaining exponents | 7,410,663 | 52ea05b4d842867a3778f1c58fef5dc1897cff2af21a9207c0c1b61c0bb12282 |

The remaining exponents sum to 3,094,211,061,136,141. This sieve depth is
already covered in the [T4 discovery estimate](../../broad-screen/cuda/summary.json).
The [earlier learned diffusion experiment](principal_mersenne_nine.md)
tested selection against a single divisor family. Its held-out survivor
gain was 0.35%, or 1.14 standard deviations. Neither diffusion result
establishes an improvement in the rate of discovering primes.

All linked Python replays use Python 3.12, python-flint 0.9.0 and NumPy
2.5.5 with assertions enabled. For example, from this directory run

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_quarter_heat.py
~~~
