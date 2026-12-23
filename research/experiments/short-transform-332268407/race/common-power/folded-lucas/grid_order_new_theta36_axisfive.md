# A 612-byte address seed for a 50-bit prime locator

A single binary matrix generates **33,554,431 screened addresses**.
Each column of the matrix is a 96-bit word. The same field coordinates
that select the addresses also locate a prime when one or two positions
are marked. This skips the deep prime sweep and the rejection of raw
addresses. At the smaller of two tested wheels the whole index domain
fits in 33 bits.

At the larger wheel the success bound is **52.9007% conditional on
computing one exact 50-bit coefficient and performing the final proof**.
The certificate and the [prime estimates](grid_order_new_theta36_axisparity.md#narrowing-the-progression)
still require a fresh certified q. The 612 bytes cover address
randomness only. The coefficient belongs to a series with more than
\(2^{166096404}\) terms in its first explicit factor. The practical
cost of obtaining that answer is the unresolved part of the search.

The [direct benchmark](grid_order_new_theta36_axisbatch.md) compares
the corrected calculation with a progression sieve. An
[exact positive series](grid_order_new_theta36_axispositive.md)
removes the cutoff error. Two proposed shortcuts face limits from
[cancellation after addressing](grid_order_new_theta36_axistags.md)
and the [rank after splitting both inputs](grid_order_new_theta36_axissplit.md).

With a list of final proofs, [projected sums](grid_order_new_theta36_axislist.md)
can use fewer bits. A separate calculation limits
[predictors using compressed matrix data](grid_order_new_theta36_axisapprox.md).
On a different sample the [adaptive binary search](grid_order_new_theta36_axisprefix.md)
uses one common prefix series for every decision.

[Interval and reduced replay](grid_order_new_theta36_axisfive.py) ·
[Streaming generator](grid_order_new_theta36_axisstream.md) ·
[Parity identity](grid_order_new_theta36_axisparity.md#one-selector-for-each-odd-integer)

| Wheel | Index domain T | Occurrences r | Ideal five-moment term | Lower bound after losses |
|---|---:|---:|---:|---:|
| \(29\#\) | 6,469,693,230 | 33,554,431 | 0.52953328 | 0.50328544 |
| \(37\#\) | 7,420,738,134,810 | 30,000,000 | 0.51990379 | 0.51167359 |
| \(37\#\) | 7,420,738,134,810 | 33,554,431 | 0.53898012 | 0.52900705 |

## Address calculation

Use the [shorter slope](grid_order_new_theta36_axisparity.md#narrowing-the-progression)
with \(N=332192810,\ X=2^N,\ D=\lceil X/q\rceil\) and
\(V\) uniform from 1 to \(R=\lfloor D/2^{106}\rfloor\).
Set \(T=Y\#=\prod_{p\le Y}p\), taking \(Y=29\) or 37.
Keep V, draw Z uniformly in \([0,D)\) and require
\(H=[\gcd(A,V,T)=1]\), with 4,096 attempts, where
\[
 A=1+q(D+Z),\qquad B=qV,\qquad n_i=A+iB,\quad 0\le i<T .
\]
Write \(C=\prod_{p\le Y}p/(p-1)\) and
\(C_0=\prod_{p\mid V,p\le Y}p/(p-1)\). The accepted line has exactly
\(S=T C_0/C\) addresses surviving the screen. Modulo a prime p
dividing V, every index is allowed. Otherwise skip the single
residue \(-A/B\bmod p\). Enumerate allowed residues in increasing
order for each p. Expand a rank \(0\le k<S\) in mixed radix, using
the smallest prime first, and combine the selected residues by the
Chinese remainder theorem. This bijection needs only A and B modulo T.

Use \(K=\mathbf F_2[x]/(x^{25}+x^3+1)\). Interpret \(1\le j\le r\)
as nonzero field elements by binary coefficients, constant bit first.
Let \(b_j=(j,j^3)\) and \(u_j=(1,b_j)\) in binary coordinates. Choose
a uniform \(96\times51\) binary matrix M. Compute the rank from
the 96-bit integer \(M u_j\) modulo S and denote its address by \(i_j\).
The order of j is fixed. Repeated addresses count separately.

Any five distinct \(u_j\) are linearly independent. The leading bit
rules out odd dependencies, and distinct j rule out pairs. For a
pair \(a,b\) of distinct elements the two sums \(s=a+b,\ c=a^3+b^3\)
determine the pair, since \(s\ne0\) and \(ab=(c+s^3)/s\).
Two disjoint pairs with the same sums are impossible. Thus any five
96-bit outputs are independent and uniform. To compare with exact
uniform ranks, replace any output in the last incomplete block of S
by an independent uniform rank. This preserves five-wise independence.
The chance of any replacement is at most \(rT/2^{96}\).

## Reading and checking a position

With \(L=n_{T-1}\) and the [common Laurent product](grid_order_new_theta36_axisparity.md#a-common-product-and-an-exact-alternative)
\(F\), read the 50 binary coordinates at a single degree
\[
 [t^L]\, F(t)\sum_{j=1}^r b_j t^{L-n_{i_j}} .
\]
The coefficient adds the tags of marked occurrences by XOR. For a
single tag recover j from the first coordinate. For a double, solve
the quadratic with sum s and product \((c+s^3)/s\) in K.
A zero first coordinate cannot encode one or two distinct nonzero
slots. Reject invalid indices and check any decoded pair by adding its
tags. Try one decoded position using an independent uniform base for
the [order proof and discriminant](grid_order_new_theta36_reuse.md#one-leaf-per-distinct-prime).
Only that final proof can return success. More than two marked slots
may decode to an unrelated proposal.

## Probability from five moments

Let P count primes on the line and \(a=1/(N\log 2)\). In the exact
uniform-rank comparison, conditional on the line, the number J of prime
occurrences has the first five factorial moments of a binomial with
parameters \(r,P/S\). Set \(\mu=raC,\ U=P/(TaC_0)\) and
\(\lambda=rP/S=\mu U\). At every nonnegative integer J,
\[
 [J=1\text{ or }2]\ \ge\
 J-\binom J2+2\binom J4-5\binom J5
 =-\frac{J^2(J-3)(J-4)(J-5)}{24}.
\]
Its mean is at least \(h(\lambda)=\lambda(2-\lambda)(1/2+\lambda^3/24)\).
Indeed the two falling-factorial deficits
\(1-\prod_{i=1}^k(1-i/r)\) for \(k=3,4\) are respectively at most
\(6/r\) and at least \(9/r\) for the tabulated r. The finite correction
is at least \((\lambda^2/r)(1/2-\lambda^2/2+3\lambda^3/8)\),
nonnegative by the minimum at \(8/9\) of the parenthesis on
\([0,\infty)\).

For \(0<\mu<1\), the quadratic
\[
 Q(x)=h(\mu)+h'(\mu)(x-\mu)-(1/2+\mu^3/6)(x-\mu)^2
\]
lies below h on \([0,2]\), since
\(h(x)-Q(x)=(2-x)(x-\mu)^2(x^2+2x\mu+3\mu^2)/24\).
For larger x, Q decreases from zero and the true success probability
is nonnegative. It suffices to use the first two moments of U.

## Controlling the slope

Use the [axis moment argument](grid_order_new_theta36_axis.md#why-a-common-slope-can-work)
separately on even and odd V, initially with Z unconditioned.
Put \(G=\prod_{2<p\le Y}(1+1/(p(p-1)))\). In the two classes
\(E C_0\) equals \(2G,G\) respectively up to \(2^{-800}\) by
periodicity modulo T. At fixed V, the single-position estimate gives
\(E[P/(Ta)]\) between \(1-2^{-26}\) and \(1+2^{-52}\).
Also \(P=0\) off H and \(C_0\Pr(H\mid V)=1\) up to \(2^{-800}\).
The latter follows by counting complete periods of Z and using
\(CT/D<2^{-820}\).

For \(i<j\), put \(d=j-i\). As before, change Z to \(k=D+Z+iV\)
and enlarge the range to \([D,2D+iR)\). At a fixed prime \(1+qk\)
the second value varies in a class modulo \(2qd\). Its interval
length is at least \(qd(R-2)>X/2^{107}\). With
\(1+\epsilon=(1+2^{43-105})(1+2^{-52})(1+2^{-33})\), the ordinary
upper bound for the pair probability divided by \(a^2\) is
\[
 (1+\epsilon)\frac{2d}{\varphi(2d)}
 \begin{cases}1 & V\text{ even},\\ [2\mid d] & V\text{ odd}.\end{cases}
\]
For odd V and odd d the second label is even. In the remaining cases
its class is reduced. The bounds on q and on the shorter interval are
checked in the [slope calculation](grid_order_new_theta36_axisparity.py).
If the possible exceptional conductor \(f>25878772920\) divides \(2d\),
use the Brun–Titchmarsh multiplier below four. This never occurs for
\(29\#\), and the other case costs at most
\(E_f=8 C_+(2^{44})/25878772920\) in either class.

Over ordered distinct addresses with denominator \(T^2\), expand the
odd part of \(2d/\varphi(2d)\) over odd squarefree divisors e. The
frequency of \(e\mid d\) is at most \(1/e\), and of \(2e\mid d\)
at most \(1/(2e)\). Hence the ordinary means before inflation are
at most \(2G(1+\tau),G(1+\tau)\), where
\[
 \delta=\frac{\pi^2}{6}\prod_{p\le Y}(1-p^{-2})-1,\qquad
 \tau=\exp((1+1/Y)\delta)-1 .
\]
Indeed \(\sum_{p>Y}1/(p(p-1))\le(1+1/Y)\sum_{p>Y}1/p^2\)
and \(\delta\) includes all those squares.

Expand \(E(P/(Ta)-C_0H)^2\) in each parity class. The cross and
last terms contribute at most \((-1+2\cdot2^{-26})E C_0\)
up to rounding. After conditioning Z on H at fixed V, the contribution
to \(E(U-1)^2\) divides by \(C_0^2\Pr(H\mid V)\), at least
\(2(1-2^{-800})\) for even V and \(1-2^{-800}\) for odd V.
Each class has probability \(1/2\) up to \(1/R\). This gives
\[
 D_P=\frac{3(1+2^{-52})}{4Ta}
 +G(\epsilon+2\cdot2^{-26}+(1+\epsilon)\tau)+E_f+2^{-600}
 \ \ge\ E(U-1)^2 .
\]
Use \(E_f=0\) in the smaller case. Also \(E U\ge1-2^{-26}\)
up to \(2^{-600}\).

## Extra marks and final bound

The [shifted prime calculation](grid_order_new_theta36_axisparity.md#a-single-60-bit-screening-modulus)
bounds the probability of a spurious \(p m^2\) with m coprime to T,
a square, or a common-cutoff error at each fixed V and address over
unconditioned Z by
\[
 e=(1+2^{-20})a\delta+2^{-64}+2\cdot2^{(N+2)/2-221243946}
      +\operatorname{strip\_bound}(43).
\]
The last term uses \(T<2^{43}\). For the direct sample, average the
sum of the error indicators over all T addresses and divide by
\(S\Pr(H\mid V)\ge T(1-2^{-800})/C\). This remains valid even though
the actual address set depends on Z. The loss for all occurrences is
therefore at most \(rCe/(1-2^{-800})\).

Combining the bounds gives
\[
 h(\mu)-h'(\mu)\mu2^{-26}-(1/2+\mu^3/6)\mu^2D_P
 -rCe/(1-2^{-800})-rT2^{-96}-2^{-39}.
\]
The last allowance covers the [certified setup](grid_order_new_theta36_screenyield.md),
exceptional q, failed redraws, rounding, and one missed witness.
At \(37\#\) and maximum r the three main terms are 0.53898012437,
a moment loss of 0.00460204854 and a mark loss of 0.00537102204.

## Checks

I checked the [native stream](grid_order_new_theta36_axisstream.md)
against this replay's rank, field and CRT functions at 6,528 addresses
across six choices of the coefficients, including a zero step modulo T.
In a separate full comparison the two native paths produced identical
digests for all 33,554,431 addresses. The timing input uses synthetic
residues for the progression.

The replay checked every subset of up to five of the 15 nonzero
four-bit field elements, all 576 admissible pairs of residues modulo
30 and the counting polynomial through 1,024. On 256 reduced lines
with seven occurrences each, the 1,792 occurrences included 413 repeated
addresses and 594 prime positions. All 133 cases with at most two
common-product marks decoded correctly. Of 136 proof attempts, 101
returned a prime independently verified by FLINT. The toy line used
a much wider relative slope and a smaller screen. There were 15 changed
cutoff bits and 53 extra marks in the exact series. These experiments
check the algorithms. The probability calculation uses the prize-size
bounds above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisfive.py
~~~
