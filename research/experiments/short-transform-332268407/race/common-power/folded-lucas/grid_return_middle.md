# Reading primality from the middle digits of a reciprocal

Write \(1/n\) in base three. Keep each 1, replace every 2 with 0 and
call the resulting fraction B. On the [screened grid](grid_return_blocks.md)
the reduced denominator of B has **exactly 332,192,811 factors of two**
at a prime and at most **110,731,055** at a composite. Thus a single
bit of a scaled rational gives a primality test. A small polynomial
can combine the results before decoding the prime count and positions.

The direct digit loop agreed with FLINT and Proth tests on 21 primes
and 37 composites. On four inputs it took 2.27 ms versus 0.00135 ms
for direct tests in one run. Its running residue is short, but the
digit period at a prime is at least \(2^{332192810}\). The prize-size
residues are unknown. [Replay](grid_return_middle.py)

## Why the denominator distinguishes primes

Take \(m=332192810,\ n=1+d2^m\) on the [Proth grid](grid_return_supply.md).
Write \(L=\operatorname{ord}_n(3)\), let \(x_j\) be the least residue
of \(3^j\) modulo n and set
\[
 a_j=\lfloor 3x_j/n\rfloor,\qquad
 B=\sum_{j\ge0}[a_j=1]\,3^{-j-1},\qquad Z=2^{m+1}B.
\]
The L-digit mask repeated forever gives \(B=A/(3^L-1)\), where A is
its base-three integer. The number of ones is even. Indeed
\(x_{j+1}=3x_j-na_j\) changes parity exactly at the middle digit and
returns to its starting value. Thus A is even.

At a prime, \(v_2(L)=m\) because 3 is a nonsquare. The residue after
half a period is \(-1\), so the second half of the ternary expansion
complements the first, digit by digit. Both halves give the same mask.
The first half has an odd number of ones because the endpoints 1 and
\(n-1\) have opposite parity. The masked half therefore has odd numerator
over \(3^{L/2}-1\), whose two-adic valuation is \(m+1\) by lifting
the exponent. This makes Z an odd rational with odd denominator.

At a composite the [order bound](grid_return_cycle.md) gives
\(v_2(L)\le t=110731054\). For completeness, put \(V=2^{t+1}\).
A prime divisor congruent to one modulo V would give
\(n=(1+Vu)(1+Vv)\) with \(u,v>0\). Since \(V^2\mid n-1\), we have
\(V\mid u+v\), hence \(uv\ge V-1\) and \(n\ge1+V^3\), above the grid.
Lifting orders at odd prime powers preserves their two-part. Now
\(v_2(3^L-1)\le t+2\), and the even numerator removes at least one
factor of two. Consequently \(Z=0\bmod 2^{m-t}\) at every composite.

The replay accumulates A modulo \(2^{r+1}\) for an r-bit read.
Write \(v=v_2(3^L-1)\). Reducing the odd part of the denominator by
modular powering gives
\[
 Z=(A/2)2^{m+2-v}\left((3^L-1)/2^v\right)^{-1}\pmod{2^r}.
\]
The inverse is of an odd integer. This also works on smaller grids
where the gap in valuations is shorter.

## A polynomial for the aggregate

For \(s\ge1\) let
\[
 P_s(X)=1-\prod_{j=0}^{s-1}\left(1-\frac{X}{2j+1}\right).
\]
At \(X=0\bmod 2^r\) its value is zero modulo \(2^r\). At every odd
2-adic X it gives one, provided \(s+v_2(s!)\ge r\). The product of
the s numerators is, up to sign, \(2^s s!\binom{(X-1)/2}{s}\), and
the binomial is 2-adically integral by continuity.

The degree is minimal for this interpolation problem. For a degree-s
polynomial Q with \(Q(0)\) odd and \(Q(1),Q(3),\ldots,Q(2s+1)\)
zero modulo \(2^r\), use forward differences of \(Q(1+2Y)\) at zero.
Each difference is divisible by \(2^r\). Evaluating the Newton series
at \(Y=-1/2\) loses at most \(j+v_2(j!)\) bits on term j. If
\(s+v_2(s!)<r\), the result would be even. Apply this to one minus
any proposed selector.

* **Count.** Use \(s=14,\ r=24\). The sum of \(P_s(Z_n)\) modulo
  \(2^{24}\) is the exact number of primes, since fewer than \(2^{24}\)
  positions remain.
* **Count and locations.** Use \(s=64,\ r=126\). Keep the original
  [ordinal weights](grid_return_blocks.md#encoding-the-positions),
  replacing their factor \(3^{15}\) by \(2^{24}\). With \(p=11459311\)
  and \(A_0=4p\), we have \(2^{24}A_0^4<2^{126}\). The low 24 bits
  of the weighted sum give the count in all cases. Up to four hits fit
  without carries, so the same power sums and Newton decoder give their
  ordinals. This was checked on 300 synthetic sets with zero to five
  hits. The other checks covered every odd residue for widths 1 to 12.

## How big is the exact fraction at a prime?

For any prime p in this grid write the reduced denominator as
\(2^{m+1}Q\), Q odd. For **each** \(k=0,\ldots,14\) there is a
distinct prime \(q_k\mid Q\) for which
\[
               v_2(\operatorname{ord}_{q_k}3)=m-1-k.
\]
In particular \(q_k\ge2^{m-1-k}+1\). The first three have at least
100 million decimal digits since \(2^{m-3}>10^{99999999}\). All
are different from p because \(Q\mid3^{L/2}-1\) whereas
\(3^{L/2}=-1\bmod p\). The denominator has at least
**5,315,084,842 bits**, by summing \(m+1\) and the fifteen exponents.
This is conditional on an actual prime input. It gives no explicit
values of those primes and places a size bound on reconstructing the
whole denominator. Computing only the low bits of Z is a different task.

### Pairing the shifts

Write \(B(x)\) for the same digit replacement applied to a fraction
\(0\le x<1\), using terminating expansions when available. For
\(d'=2^k,\ h=L/(2d')\), set
\[
 C_j=\sum_{a=0}^{d'-1}B(\{3^{j+ah}/p\}),\qquad
 C_j\equiv3^j B(1/p)\sum_{a=0}^{d'-1}3^{ah}\pmod1 .
\]
The geometric sum has two-adic valuation k because h is even. It
removes every odd prime-power component of Q whose order has two-part
strictly larger than \(2^{m-1-k}\). Indeed the component divides
\(3^{L/2}-1\) and its prime does not divide \(3^h-1\), since the
two-part of the order cannot change on lifting. If the claimed level
were absent, the reduced denominator of \(C_0\) would be
\(2^{m+1-k}Q'\), and the order of 3 on \(Q'\) would have two-part
at most \(2^{m-2-k}\).

In that case multiplication by \(3^{h/2}\) fixes the odd denominator
component and equals \(1+2^{m-k}\bmod2^{m+1-k}\) on the dyadic
component. The first fact uses \(\operatorname{ord}_{Q'}3\mid L/2\)
and the indicated two-part. The second follows by lifting the exponent.
Hence \(C_{j+h/2}=C_j+1/2\bmod1\), so the mean of
\(\exp(2\pi i C_j)\) over a period is zero.

### Why that mean cannot vanish

Let \(e(x)=\exp(2\pi i x),\ f(x)=e(B(x)),\ J=\langle3\rangle\)
in the nonzero residues modulo p, and \(\xi=3^h\bmod p\) of order
\(2d'\). The mean is
\[
 \frac1L\sum_{x\in J}\prod_{a=0}^{d'-1} f\!\left(\frac{[x\xi^a]_p}p\right).
\]
It differs from \(\mu^{d'}\), with \(\mu=\int_0^1 f(x)\,dx\), by
less than \(2^{-17000}\). Independent ternary digits give
\[
 |\mu|^2=\prod_{j\ge1}\left(1-\frac89\sin^2(\pi/3^j)\right)
 \ge (1-\pi^2/81)/3>1/4.
\]
Here the first factor is \(1/3\), and the sum of the deficits in
later factors is at most \(\pi^2/81\). Thus the main term exceeds
\(2^{-16384}\) in magnitude. The following estimates prove the error
bound.

1. Put \(K=2^{18000},\ u=18000\). On the p-point grid convolve f with
   the probability kernel
   \(K_p(y)=|\sum_{r=0}^{K-1}e(ry/p)|^2/(pK)\).
   The resulting function F has norm at most one and frequencies of
   absolute value below K. For a shift y of least absolute size
   \(|y|\), at most \(3^j|y|\) grid points can change their j-th
   trit, by counting crossings of the \(3^j\) circular boundaries.
   Summing the weighted errors for the first u digits and the tail,
   the mean change of f is at most
   \(2\pi(u|y|/p+3^{-u}/2)\). For \(y\ne0\),
   \(K_p(y)\le p/(4K|y|^2)\), so its mean \(|y|/p\) is at most
   \((1+\ln p)/(2K)\). The full-grid mean absolute smoothing error
   is at most \(8u(1+\ln p)/K\). Restricting to J costs a factor
   \(p/L<2^{353}\). Each factor in the product sees J uniformly,
   so telescoping costs at most \(d'2^{353}8u(1+\ln p)/K\).
2. The constant coefficient of F equals the grid mean of f. Comparing
   each grid point to its following interval of length \(1/p\) by the
   same digit-boundary argument gives error at most
   \(2\pi(u/p+3^{-u}/2)\) from \(\mu\). Replacing its \(d'\)-th
   power costs less than \(8d'u/K\).
3. No nonzero frequency vector with \(|r_a|<K\) has
   \(\sum_a r_a\xi^a=0\bmod p\). Otherwise the resultant of
   \(\sum_a r_a X^a\) with \(X^{d'}+1\) would be divisible by p.
   It is a nonzero integer by cyclotomic irreducibility, and has size
   at most \((d'K)^{d'}<2^m<p\) by evaluating on the unit circle.
   Every nonconstant additive frequency therefore averages to at most
   \(\sqrt p/L\) in absolute value on J by the multiplicative Gauss
   sum estimate. The Fourier coefficients of F have absolute sum at
   most \(\sqrt{2K}\) by Parseval and Cauchy–Schwarz. The total error
   is at most \((2K)^{d'/2}\sqrt p/L\).

Each of these three errors is below \(2^{-17002}\), using
\(1+\ln p<2^{28}\), \(L\ge2^m\) and \(p<2^{m+353}\).
This contradicts the zero mean and proves the fifteen order levels.

## Checks and remaining work

Literal rational expansions of 113, 449, 257, 3329 and 13313 showed
all order levels from \(m-1\) through 2. The small prime 17 had only
level 3 in that range. The fifteen-level calculation uses the large
size assumptions above. The small examples check the arithmetic and
show why a size condition matters.

In a second check I formed \((3^L-1)/n\) exactly, replaced its base-three
twos by zeros and reduced the resulting fraction. All 126 bits of Z
agreed with the streaming version on 22 primes and 26 composites.
This comparison covered \(3\le m\le11\) and odd \(d<\min(40,2^m)\)
with \(n=2\bmod 3\).

The timed group used \(m=8,\ d=1,7,13,91\) with four-bit tags
1, 2, 4 and 8. The digit method and direct tests gave 13. The timing
includes reading the entire period for each digit calculation. The
126-bit selector requires the large valuation gap, while the four-bit
example uses its actual smaller gap. The unresolved step is extracting
the scaled residue directly without traversing the period.

[Frequency approach](grid_return_spectrum.md) · [Cyclic polynomial](grid_return_near.md)

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_middle.py
~~~
