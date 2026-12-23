# Three localized Bernoulli values and one 75-bit readout

One 75-bit nearest-integer residue would give the exact number of
prime labels on each side of the [balanced grid](grid_parallel_sqcross.md).
When their sum is one, the residue also gives its position.
Computing the small local residues took 0.0016 CPU seconds, but
**the ordinary rounding is still unknown**. The Taylor expansion
below shows where an input truncation loses the prime contributions.
[Replay](grid_parallel_sqbernoulli.py)

## Localizing the denominator at the grid product

Take P to be the product of all 52,397,582 labels. For positive even n,
put
\[
 F_n(Q)=(Q^n-1)\mathcal B_n,\qquad Q=14738587619\,P .
\]
The [short product](grid_parallel_sqraw.py) gives
\(P=221922479\bmod5^{14}\), so \(Q=1\bmod5^{14}\). Both products
are coprime to six. By von Staudt–Clausen,
\[
 F_n(Q)\equiv\sum_{\substack{p\mid Q\\p-1\mid n}}\frac1p\pmod1 .
\]
A prime absent from Q has its Bernoulli pole cancelled by Fermat's
theorem. At primes present, the sign reverses. Multiplicities in Q
do not matter.

Use \(s=166096510,\ t=104795194,\ A=332192810,\ B=209590330\),
and set
\[
 E_0=2^{s-1}3^{t-1},\quad E_2=2^A3^{t-1},\quad E=2^A3^B,\qquad
 D_2=F_{E_2}(Q)-F_{E_0}(Q),\quad D_3=F_E(Q)-F_{E_2}(Q).
\]
The [cross exclusions](grid_parallel_sqcross.md) imply that
\(D_\ell-\sum_{p\in S_\ell}1/p\) is an integer, where \(S_2,S_3\)
are exactly the prime labels on the binary and ternary sides.
Indeed a new predecessor acquires at least one cutoff power. No
proper prime divisor of a label, or divisor of the small scale, has
that property. Each prime label crosses at its own side, and the
21 gap positions have known divisors. Hence the reduced denominator
of \(D_2+D_3\) is the product of all prime labels.

Each of the three F values is zero locally modulo
\(M=2^{22}3^{14}5^{13}=24488801280000000000000\).
At two and three use lifting the exponent on \(Q^2\) and the large
powers in n. At five use \(Q=1\bmod5^{14}\). Bernoulli denominators
lose at most one digit at each base. Choose
\[
 u=19481016320000000000001,\qquad v=7244113660081787109376.
\]
Their residues at the three respective prime powers are \((1,0,1)\)
and \((0,1,1)\). The desired ordinary readout is
\[
 W=-\left\lfloor uD_2+vD_3+\tfrac12\right\rfloor\bmod M.
\]
The sum of weighted reciprocal corrections is less than
\(2^{75+26-332192817}<1/2\). Thus
\[
 W\bmod2^{22}=|S_2|,\qquad W\bmod3^{14}=|S_3|,
 \qquad W\bmod5^{13}=\sum_{p\in S_2\cup S_3}p^{-1}\bmod5^{13}.
\]
The [70 million screen](grid_parallel_sqholdout.md) bounds the
first two counts by 3,416,509 and 3,418,387. If the total is one,
invert the final residue and apply the [singleton map](grid_parallel_sqlow.md).
Direct local arithmetic on the unrounded expression gives zero for
every selection with this normalization.

## A small calculation that does work at full height

For \(n\ge16,\ 4\mid n\), Bernoulli distribution gives
\[
 5\mathcal B_n\equiv
 \sum_{j=0}^{14}\binom nj5^j\mathcal B_j
             \sum_{a=1}^4 a^{n-j}\pmod{5^{14}}.
\]
The omitted factor \(1-5^{n-1}\) is one at this precision. Terms with
\(j\ge15\) vanish by von Staudt–Clausen. For these small j, replacing
n by its residue modulo \(4\cdot5^{20}\) preserves the binomials
and unit powers to the required precision, since \(v_5(14!)=2\).
Multiply by \(P^n-1\) and divide out five. The three values
\(F_{E_0}(P),F_{E_2}(P),F_E(P)\) modulo \(5^{13}\) were
**264520691, 182690302, 131586666**. With Q all were zero.

## A Taylor series with one pole per prime

For any positive odd Q define
\[
 G(z)=\frac{(1+z)^Q-1}{Qz},\qquad
 H(z)=(1+z)\log(1+z)\frac{G'(z)}{G(z)},\qquad
 A_k=k![z^k]H(z).
\]
Then for \(k\ge1\)
\[
 A_k\bmod1=
  \begin{cases}
   1/(k+1)& k+1\text{ prime and dividing } Q,\\
   0&\text{otherwise.}
  \end{cases}
\]
Substitution of \(z=e^x-1\) gives the exponential generating function
of \(F_n(Q)\), with first term \((Q-1)x/2\). Odd terms above one
vanish. Inverting by signed Stirling numbers of the first kind gives
\(A_k=\sum_j s(k,j) F_j(Q)\) with this first-term convention. At
\(p\mid Q\) the coefficient of \(1/p\) is
\[
 \sum_{\substack{j>0\\p-1\mid j}}s(k,j)
   \equiv-\sum_{x\bmod p}x(x-1)\cdots(x-k+1)\pmod p .
\]
It vanishes for \(k<p-1\) by the empty sum on the left and for
\(k\ge p\) by the zero products on the right. At \(k=p-1\) it is one.

## Exactly what a truncated input returns

Here take Q to be the product of any selection from the 70 million
screen. Put \(K=2^{332192817}\). All selected labels lie strictly
between K and \(512K\). Let \(G_R\) discard terms of degree above R
in G and compute \(A_k^{(R)}\) by the same formula with full reciprocal
and logarithm precision. For **every** \(R\ge K/65536\) and every
\(K\le k<512K,\ 46656\mid k\),
\[
 A_k^{(R)}\equiv
 \frac{[k\le R]\,[k+1\text{ is a selected prime label}]}{k+1}\pmod1 .
\]
Consequently the negative nearest integer of
\(\sum_k ((k+1)\bmod 5^{13})A_k^{(R)}\), reduced modulo \(5^{13}\),
counts exactly the selected prime labels through \(R+1\).
Using \((k+1)^2\bmod5^{13}\) instead gives their sum at that precision.
All positions have \(46656=2^63^6\mid N-1\). The total reciprocal
correction is tiny. The unrounded terms vanish locally at five
because \(G_R\) has coefficients in \(\mathbf Z[1/Q]\), constant one,
and the k! normalization gives valuation at least
\(v_5(k!)-\lfloor\log_5 k\rfloor\) using the coefficients
\(1,\ (-1)^j/(j(j-1))\) of \((1+z)\log(1+z)\).

**Proof of the cutoff.** Consider \(p\mid Q\). The degree j coefficient
of G is \(\binom{Q-1}j/(j+1)\), of valuation at least
\(-v_p(j+1)\ge-j/(p-1)\). When \(R<p-1\) all input coefficients are
p-integral and the normalized output is p-integral. Otherwise,
each term of the difference of logarithmic derivatives contains a
discarded coefficient. Writing \(s_p(k)\) for the base-p digit sum,
this gives
\[
 v_p(A_k-A_k^{(R)})\ge
   \min_{R<j\le k}\left(\frac{j}{p-1}-v_p(j+1)\right)
            -\frac{s_p(k)}{p-1}.
\]
Indeed products of input coefficients and formal inverses add the
degree costs \(j/(p-1)\). Differentiation loses one degree, restored
by the logarithm factor, whose degree i coefficient has valuation at
least \(-(i-1)/(p-1)\). Legendre's factorial formula gives the last
term. If \(R\ge k\) equality of the two outputs is immediate.

At a marked p the minimum is at least one, since \(j\ge p\) and
\(k<p^2\). Also \(s_p(k)\le p-1+511\), and
\(s_p(k)\equiv k=0\bmod46656\), giving \(s_p(k)\le p-1\).
Every other p is below \(512K/70000000<R/2\), since the other
factor of its label exceeds 70 million. For \(p\ge\sqrt{512K}\)
we have \(k<p^2,\ s_p(k)\le2(p-1)\), and \(j>2p\) gives minimum
at least two. For smaller p the bound follows from
\(R/\sqrt{512K}>2\log_2(512K)+2\) and
\(s_p(k)/(p-1)\le1+\log_2 k\).
Outside Q the normalized coefficients are integral by the same
argument used at five. This proves the congruence. In particular,
even cutting just before K gives zero independent of the prime hits.
Much shorter cuts may create spurious poles at small primes.

## Why reciprocal reflection alone cannot restore the tail

The geometric polynomial satisfies
\(G(z)=(1+z)^{Q-1}G(-z/(1+z))\). Consequently
\[
 H(z)-H(-z/(1+z))=(Q-1)\log(1+z).
\]
At each even degree the unknown coefficient cancels. More explicitly,
for any odd \(p\mid Q\) prime the series
\[
             -\frac1p\left(\frac{z^2}{1+z}\right)^{(p-1)/2}
\]
is invariant under reflection. Adding it preserves every coefficient
below \(p-1\) and the local valuation bounds away from Q. Its
factorial-normalized fractional parts are zero except at \(p-1\),
where Wilson gives \(1/p\). This shows what information the reflection
identity and divisibility constraints alone omit.

## Tests

* With \(E_0=72,E_2=576,E=15552\), take
  \(Q=(13^2\cdot37\prod p)^5\) for all 16 subsets of
  \(193,577,163,487\). Exact Bernoulli rationals verified both
  denominators, both counts and the reciprocal sum using modulus 60
  and weights 21 and 16. Direct rationals also checked the short
  expansion 48 times.
* Signed Stirling and reflection tests passed 320 coefficients.
  At \(Q=15,R=2\) the truncated series has false denominators three
  at degree 17 and nine at degree 53.
* At \(Q=13^2\cdot37\cdot97\cdot157\cdot277\cdot337\cdot397\),
  use degrees 96 through 419 in steps of twelve, modulus 25.
  The cuts \(80,95,96,155,156,275,276,335,336,395,396,419\)
  gave counts \(0,0,1,1,2,2,3,3,4,4,5,5\). All 324 individual
  fractional parts agreed. For each cut the two weighted sums both
  gave zero locally at 25 before rounding. After rounding they recovered
  the count and sum of the included primes modulo 25. A full replay
  took 0.90 CPU seconds.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqbernoulli.py
~~~
