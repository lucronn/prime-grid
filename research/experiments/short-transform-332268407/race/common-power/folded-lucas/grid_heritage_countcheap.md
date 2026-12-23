# Cancelling all composite periods in one prime count

The number of primes among the [127-grid candidates](grid_heritage_crossstep.md) equals a single analytic value at zero. A single real value rounded to **28 fractional bits** distinguishes zero, one or multiple primes and gives the exponent of a singleton. A different real argument returns the full **8 MiB** bitmap.

The [replay](grid_heritage_countcheap.py) reproduced the count in 57 smaller panels including 31 prime occurrences. Direct evaluation by a convergent weighted sum cost 0.278 CPU seconds against 0.000084 seconds for individual Proth tests. At prize size, the last surviving position first affects the paired series at index \(2^{134217726}\). A fast way to evaluate the continuation is still missing.

## Ordinary returns with an exact cancellation

Take \(P=127,\ L=332192803,\ H=L+2^{27}=466410531\). Use any subset of the even j between L and H, and put \(N_j=1+P2^j\). Choose \(116612736\le b\le L\). Define
\[
 f(u)=\sum_j [N_j\mid 3^{P2^b u}-1],\qquad d_j=\operatorname{ord}_{N_j}(3^{P2^b}).
\]
Then \(f(u)=\sum_j[d_j\mid u]\). At a prime, \(N_j\equiv5\bmod12\), so three is a nonsquare. Its order has two-part \(2^j\) and odd part dividing P. Hence \(d_j=2^{j-b}\).

Every composite has **odd** \(d_j\). For \(b=L\) this follows from the elementary size bound. A prime divisor q congruent to one modulo \(2^{L+1}\) has a complementary divisor also one modulo \(2^{L+1}\). Their product would exceed the label if both exceeded one. Lifting the order to odd prime powers preserves its two-part.

For the smaller cutoff, apply the [odd multiplier descent](suffix.md#divisor-exclusion) with \(a=116612737,\ s=\min(a,\lfloor j/3\rfloor)\). The test has \(h=4s-j\ge40418\) and \(j-3s\le H-1-3a\). Depth 2,886 verifies its two inequalities for all j, since
\[
 2^{40418}\ge64\cdot127^{5773},\qquad
 2886(40418-15)\ge H-1-3a+9.
\]
The cube exception is impossible since 127 occurs once in \(P2^j\). Thus no proper prime divisor is one modulo \(2^a\), as it would be one modulo \(2^s\).

For all \(u\ge1\) this proves the identity
\[
 g(u)=f(2u)-f(u)=[\,b+1+v_2(u)\text{ is a selected exponent with a prime label}\,].
\]
The odd periods cancel at every index. A prime period is a power of two, so its contribution is exactly the indicator of a single valuation. Different selected exponents have distinct valuations.

## A count at zero and a map at minus one half

Let \(\chi\) be the nontrivial character modulo three. Start in \(\Re s>1\) and form
\[
 D(s)=\sum_{u\ge1}\frac{\chi(u)(1+2^s[2\mid u])f(u)}{u^s}.
\]
For the multiples of any odd d, the weighted extra term on the even multiples is \(2^s\chi(2)2^{-s}=-1\) times the original term. At even d the extra multiplier is constant. Consequently
\[
 D(s)=(1+2^s)L(s,\chi)(-1)^b Z(s),\qquad
 Z(s)=\sum_{j:\ N_j\ {\rm prime}} 2^{-(j-b)s},
\]
where every sum uses the selected subset. This gives an entire continuation of D. The normalized quotient Z extends through any zeros of the known factors.

Since \(L(0,\chi)=1/3\), the count equals \(3(-1)^bD(0)/2\). Equivalently, take the Abel limit of the raw series at zero, inserting \(r^u\) and taking \(r\uparrow1\). For a period d the weights at \(u=dk\) repeat every six k with zero sum. The limit is minus their first moment divided by six. The replay checked this including 57 composite periods divisible by three.

For \(b=L\) one gets
\[
 Z(-1/2)/\sqrt2=\sum_{j:\ N_j\ {\rm prime}}2^{(j-L-1)/2}.
\]
All 67,108,864 positions occur without a carry. This uses one bit per even j. The [Bernoulli windows](grid_heritage_binary.md) used both parities.

For a small readout let \(W=H-L,\ \theta=\log(3/2)/W,\ s=\theta/\log2\), retaining \(b=L\). Every term \(e^{-(j-L)\theta}\) lies between \(2/3\) and one. Two or more sum to at least \(4/3\). Round \(Z(s)\) to the nearest multiple of \(2^{-28}\), then use thresholds \(1/2\) and \(7/6\) to distinguish zero, one and multiple terms. In the singleton case take the even integer nearest \(L-\log Z(s)/\theta\) using the rounded value. Throughout \([L,H]\) the absolute derivative of the singleton measurement in j is at least \((2/3)\theta>2^{-29}\). Rounding cannot move the input as far as either neighboring odd exponent. The replay checked 26 synthetic cases at the actual width. An identified candidate would still receive a [deterministic Proth proof](grid_heritage_binary.md#trial-screen-and-price-of-direct-testing).

## Where direct summation runs out

A second Abel formula follows by keeping the odd multiples of each \(w=2^{j-b-1}\) in g. With \(r=e^{-\delta}\), \(h(y)=1/(1+2\cosh y)\), it is
\[
 \tfrac32(-1)^{b+1}\sum_{u\ge1}\chi(u)g(u)r^u
   =\tfrac32\sum_{j:\ N_j\ {\rm prime}}\big(h(w\delta)+h(2w\delta)\big).
\]
Each term tends to one. The smaller panels directly iterated powers modulo every label, using the difference of the two divisibility checks on the left. At each panel \(\delta=1/(32\cdot 2^{j_{\max}-b})\). The omitted tail was below \(10^{-9}\) and every observed count error was less than 0.01. FLINT and separate Proth powers verified the answers on 101 positions, counting repeats across panels. The Abel sums used 2,475,685 modular updates.

For \(b=L\) the last position \(H-1\) survived [trial division through 689,261](grid_heritage_crossstep.md). Its first possible appearance in g is \(u=2^{H-L-2}\), and in f one index doubling later. Every shorter initial sum discards that term entirely. Even as analytic functions on \(\Re s\ge1\), normalized Z values for two proposed masks differing at that position differ by at most \(2^{-134217727}\). The count and locator require a method using more information than low-precision samples in the absolutely convergent region. These restrictions concern prefix summation and those samples, leaving direct evaluation at special arguments open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_countcheap.py
~~~
