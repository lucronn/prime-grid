# Prime detection from one column of a diffusion matrix

The first Fourier coefficient of a log probability in
[multiplication diffusion](proth_cm58wrapkernel.md) gives a prime
test. A weighted sum over a common interval works for a whole group
of different moduli. The cost is reading the entries in that sum.

On twelve small candidates, the common calculation located all six
primes without supplied factors. The median CPU time in five runs
was **12.188 ms** versus **0.007 ms** for twelve direct Proth
tests. The direct calculation needs exponentially many entries at
prize size. [Replay](proth_cm58wraplogwindow.py)

## Which frequency carries primality?

Take one step multiplying a residue x modulo n by a uniformly random
residue. The chance of reaching zero is gcd(n,x)/n. Write
\[
 F_n(x)=\log_2(n\,\Pr(0\mid x))=\log_2\gcd(n,x)
       =\sum_{p^j\mid n,\ p^j\mid x,\ j\ge1}\log_2 p .
\]
Here p always denotes a prime. Each summand lives on a regular grid.
Its cosine sum cancels except on a grid with only one point, so
\[
 \sum_{x=0}^{n-1}F_n(x)\cos(2\pi x/n)
 =
 \begin{cases}\log_2 p & n=p^a,\\ 0 & \text{otherwise.}\end{cases}
\]
This is the von Mangoldt function in bits. The [current family](proth_cm58wrapbitlength.md)
excludes proper powers. Each modulus is 2 modulo 3, ruling out
squares, and an odd power would have base 1 modulo \(2^M\) by the
odd geometric sum, too large for its cube to fit.

Two polynomial versions use \(P_1(u)=1-6u(1-u)\) and
\(P_2(u)=1-30u^2(1-u)^2\). More generally,
\(P_r(u)=B_{2r}(u)/B_{2r}(0)\) for the Bernoulli polynomials.
The multiplication identity gives
\(\sum_{j=0}^{b-1}P_r(j/b)=b^{1-2r}\), so
\[
 A_r(n)=\sum_{x=0}^{n-1}P_r(x/n) F_n(x)
       =\sum_{p^j\mid n,\ j\ge1}(p^j/n)^{2r-1}\log_2 p .
\]
Every prime contributes exactly its log. For a composite each
\(p^j/n\) is below \(1/B\) with the sieve limit \(B=948967414\).
The log weights before scaling sum to \(\log_2 n\).
For \(N=11186716\) candidates, the error of summing
\(A_r(n)/\log_2 n\) in place of the prime count is bounded by
\(N/B^{2r-1}\), below 0.01179 and \(1.31\cdot10^{-20}\)
respectively. At \(r=2\) the unnormalized total is within
\(4.35\cdot10^{-12}\) of the sum of prime logs in bits.

## A single interval for many different moduli

Use \(M=332192807,\ n_i=1+29(3073+6i)^2 2^M\). Form H from
any subset of the pairwise coprime live moduli with multiplier
in \([2^l,2^{l+18})\) for \(l=28\) or 46. Set \(X=2^{M+l}\)
and \(m=X/8\). The following symmetric weights apply eight rounds
of convolution by the difference of two uniform box draws, then
a discrete second difference with reversed sign. The omitted
normalization cancels in the ratio.
\[
 U_m(z)=1+\cdots+z^{m-1},\quad
 \sum_j w_m(j)z^j=(2-z-z^{-1})(U_m(z)U_m(z^{-1}))^8,\qquad
 S=\frac{\sum_j w_m(j)F_H(j)}{w_m(0)} .
\]
The radius is \(8m-7\). Each prime label exceeds that radius,
so its contribution to S is exactly its log. Each prime power q
of a composite label is below \(2^{18}X/B<m/256\).

For any q, summing coefficients on its grid gives
\[
 C_q(m)=\sum_{q\mid j} w_m(j)
       =\frac{4}{q}\sum_{a=1}^{q-1}
         \frac{\sin^{16}(\pi ma/q)}{\sin^{14}(\pi a/q)}
       \quad\text{with}\quad
 0\le C_q(m)\le\frac{8\zeta(14)}{2^{14}}q^{13}<q^{13}/1024.
\]
The equality averages the polynomial over the q-th roots of
unity. Use \(\sin(\pi a/q)\ge2a/q\) up to the midpoint.
To bound the center, take \(L=8m-7\) and let \(c_j\) be the
coefficients of \((1-z)U_m(z)^8\). Then
\(\sum_{j=0}^L(L/2-j)c_j=m^8\) by differentiation at one.
Cauchy–Schwarz gives
\[
 w_m(0)=\sum c_j^2\ge\frac{12m^{16}}{L(L+1)(L+2)}
 >3m^{13}/128 .
\]
Therefore for every subset of either band
\[
 0\le S-\sum_{\text{prime }n_i}\log_2 n_i
 <\frac{N(M+64)}{24\cdot256^{13}}<7.64\cdot10^{-18}.
\]

## Recovering the indices

Round \(S/(M+l+9)\) to get the prime count h. The maximum
error from using the central size is \(9N/(M+l+9)<0.304\).
With \(D=2^{36}\), a single estimate of \(DS\) within ten units
gives both the count and the location score by subtracting
\(hD(M+l-4)\). The [mean-split decoder](proth_cm58wrapbitlength.md)
uses the same observation for both of its thresholds. The
component spacing exceeds 2,954 units and the total error from
composites is below one millionth of a unit. For one to twelve
primes this needs h distinct measurements, including the first,
or one for an empty group. Computing a measurement remains the
costly part. Proth testing can certify any recovered index.

## What can be compressed?

For a supplied q, let \(r=\min(m\bmod q,(-m)\bmod q)\).
The sine expression is unchanged on replacing m by r. As
\(8r-7<4q\), just seven coefficients suffice, counted with
reflection. For \(r=0\) the answer is zero. Otherwise
\[
 C_q(m)=w_r(0)+2\sum_{b=1}^3 w_r(bq),\qquad
 w_r(j)=\sum_{a=0}^8(-1)^{a+1}{16\choose a}
             {(8-a)r+6-|j|\choose13}.
\]
Binomials below degree 13 vanish. This follows by expanding
\(-z^{-(8r-7)}(1-z^r)^{16}/(1-z)^{14}\). The replay uses this
shortcut only for checks with supplied components.

Without the components, reflection and \(F_H(2x)=F_H(x)\)
combine all terms with the same odd part. The remaining loop
visits \(2^{M+l-1}-3\) odd arguments. Every nonzero correction
to an individual label exhibits a proper divisor of that label,
because the window radius is smaller than every label.

There is a lower bound on sparsifying this particular type of
filter. Suppose a fixed weighted list of ordinary GCD arguments
has coefficient one at zero and uses nonzero integers of magnitude
below X. Require it to suppress the contribution of **every**
prime \(B<p\le T=X/4096\) to a fraction strictly below one.
Each such p must divide some nonzero argument. Otherwise only
the center contributes. Thus even arbitrary signed coefficients
require the product of the absolute nonzero arguments to contain
all these primes.

For a concrete bound, the central binomial coefficient
\({T\choose T/2}\) divides the least common multiple through T,
by the factorial valuation formula, and is at least \(2^T/(T+1)\).
Prime powers above the first contribute at most
\(\sqrt T\log_2 T\) bits to the latter log, and small primes
at most \(B\log_2 T\) more. The required product has more than
\(T/2\) bits of logarithm at both target sizes. This requires
more than \(2^{M+l-42}\) nonzero arguments. The bound assumes
universal suppression of the indicated primes with an explicit
list. It leaves open a specialized identity for this progression
or an implicit calculation bypassing the individual entries.

## Checks

* Direct cosine sums matched on 68 odd moduli. Exact prime
  coefficients agreed for 136 polynomial sums. An independent
  implementation verified 174 coefficient identities.
* Polynomial expansion checked 32 windows and 4,128 sums on
  grids of multiples. A second calculation tested 451 grids.
* The timed run took the first [small pool](proth_cm58wrapmoment.py)
  at exponent 11 with sieve through 64. Its twelve labels lie
  between \(8m\) and \(32m\) for \(m=16384\). Thus composite
  components are below \(m/2\), giving total error below
  \(12\cdot19/(24\cdot2^{13})<0.002\). The sum of positive
  deviations from 18 bits and the magnitude of the negative
  deviations each stay below eight bits for the entire list.
  Dividing by 18 and rounding works for any subset. One scan
  used 65,533 odd positions, 24 distinct nontrivial GCDs and
  had actual absolute error \(1.81\cdot10^{-18}\). Both Proth
  and FLINT agreed on all labels.
* With known components at exponent 67, all 510 nonempty
  within-band subsets recovered their indices with each sign
  of a nine-unit perturbation. There were 2,108 distinct
  readings across 1,020 recoveries.
* The real exponent check used 14 [previously known divisors](proth_cm58wrapchirp.md).
  Modular powers gave the window width modulo each prime and
  the corresponding integer grid sums had 318–402 bits. The
  live list still has 11,186,716 unresolved candidates. The
  prize-size pooled sums have yet to be evaluated.

The recorded replay took 0.1713 internal CPU seconds, 0.51 seconds
elapsed and 67,190,784 peak resident bytes. The independent
checks were separate. All used low-priority CPU work.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogwindow.py
~~~
