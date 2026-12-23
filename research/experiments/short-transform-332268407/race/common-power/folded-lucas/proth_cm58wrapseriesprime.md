# Truncated central-binomial return probabilities

Put
\[
 c_j=4^{-j}\binom{2j}{j},\quad F_h(x)=\sum_{0\le j<h}c_jx^j,\quad
 S_h(A)=F_h(1-A).
\]
Take odd \(n>1\) with \(-58\) a nonzero square at each prime
divisor. This holds for the [quadratic list](proth_diffusion_fareypool.md)
since \(n=1+58W^2\). A test samples a uniform unit \(t\bmod n\)
and asks whether \(S_h(-58t^2)=1\bmod n\).

* A verified 1,118-bit squarefree Proth composite with least
  prime factor **67,108,879** passes at \(h=n\) for **every**
  unit \(t\). Its multiplier is general. The specific prize
  list has a more restrictive multiplier.
* The shorter \(h=(n+1)/2\) bounds this example's pass
  probability below 0.381 and every split semiprime's by
  \(1/2\). This is the earliest nonconstant truncation that
  passes every unit on a prime.
* A local polynomial GCD gives the exact encounter probability,
  including repeated prime factors. Consecutive truncations
  at two explicit units reproduce the base-three Proth test.

[Controls and witness](proth_cm58wrapseriesprime.py)

## Exact local probability

Fix \(p^e\parallel n,\ H=(p-1)/2,\ m=n/p^e\).
As \(t\) varies over units modulo \(p\), the arguments \(x=1+58t^2\)
are precisely the \(H\) distinct roots of \((1-x)^H=1\), twice each.
For \(0\le j<p\), \(c_j=(-1)^j\binom Hj\bmod p\), with zero
above \(H\). It follows that \(F_p(x)=F_{H+1}(x)=1\) on this set.

By Lucas' theorem \(c_{ap+b}=c_a c_b\bmod p\) for \(0\le b<p\).
A carry in doubling the last digit gives zero on both sides.
Thus, on the given set,
\[
           F_{ap+b}(x)=F_a(x)+c_a x^a F_b(x).
\]
Here \(F_0=0\). Taking \(b=0\) or \(H+1\) repeatedly gives
\[
 F_n(x)=F_m(x),\qquad
 F_{(n+1)/2}(x)=F_{(m+1)/2}(x)\pmod p.
\]
The corresponding shorter length is denoted by \(\ell\). Set
\[
 R_p=\deg\gcd_{\mathbf F_p[x]}(F_\ell(x)-1,(1-x)^H-1).
\]
A single pass has probability
\[
                \boxed{\prod_{p^e\parallel n}\frac{R_p}{H p^{e-1}}}.
\]
In particular universal exceptions are exactly the squarefree
inputs with every local GCD of full degree. The formula uses the
factorization to analyze the probability.

For the lifting step, direct differentiation and
\(2(j+1)c_{j+1}=(2j+1)c_j\) give
\[
 \frac{d}{dt}\big(t S_h(-58t^2)\big)
        =(2h-1)c_{h-1}(1+58t^2)^{h-1}.
\]
At \(h=n\), the low digit \(p-1\) of \(n-1\) kills \(c_{n-1}\)
modulo \(p\). At \(h=(n+1)/2\), the factor \(2h-1=n\) vanishes.
Hence every unit root of \(S_h(-58t^2)-1\) has derivative
\(-1/t\bmod p\). Each of the \(2R_p\) roots lifts uniquely to
\(p^e\). The Chinese remainder theorem gives the product above.

## Bounds on semiprimes and shorter prefixes

For \(2\le\ell\le H\), \(F_\ell-1\) has degree \(\ell-1\)
and vanishes at zero. On the given set it also equals
\(-\sum_{j=\ell}^H c_j x^j\), whose nonzero roots number at
most \(H-\ell\). Thus
\[
          R_p\le\min(\ell-1,H-\ell+1)\le H/2.                  \tag{1}
\]
This proves minimality of the half-length for a prime.
In a composite, if \(1<m<p\), applying (1) at the half-length
already gives a pass probability at most \(1/2\).

Take \(n=pq\) with distinct split primes \(p<q\). The latter
bound always applies at \(q\). For the full length, \(q>2p\)
again gives at most \(1/2\) at \(q\). For \(p<q<2p\) the
\(q\) side accepts every unit. Write \(q=p+r\).
At \(p\) the condition is \(xF_r(x)=0\) by the digit identity.
If \(r>H\) only zero passes. For \(r<H\) the direct degree bound
gives at most \(r\) successes. On the nonzero arguments
\[
              F_r(x)=1-(-x)^H F_{H-r+1}(1/x).
\]
Since \((-x)^H=\pm1\), each of two equations in \(1/x\) has
degree \(H-r\), and the plus equation has a root at zero
which cannot occur as an inverse. Including \(x=0\), this
gives at most \(\min(r,2H-2r)\le2H/3\) successes.

If \(r=H\), then \(H\) is even. For \(x\ne0\) success requires
both \(1-x\) and \(-x\) to be nonzero squares. There are
\((p-5)/4\) such arguments by counting \(u^2-v^2=1\) with both
coordinates nonzero. Indeed \(u-v\) is an arbitrary unit with
\(u+v\) its inverse, and four pairs have a zero coordinate.
Adding \(x=0\) gives \(H/2\) successes.

## Exact exceptions for two base-p digits

For \(1<m<p^2\) with \(p\nmid m\), the full cutoff passes every
unit modulo \(p\) exactly when
\[
       H<m<p,\qquad m=Hp+1,\qquad\text{or}\qquad p^2/2<m<p^2 .
\]
For \(m<p\) this follows from (1) and saturation above \(H\).
Otherwise write \(m=ap+b\), \(1\le a,b<p\). If \(a>H\)
all terms are included. At \(a=H\), subtracting one in the
digit formula gives \(c_H x^H(F_b(x)-1)\), so \(b=1\) or
\(b>H\) works. At \(a<H,\ b>H\) the value is \(F_{a+1}\).

In the remaining case \(a<H,\ b\le H\), passing every unit
would require
\[
         F_b(x)=\sum_{j=0}^{H-a}(c_{a+j}/c_a)x^j
\]
on every nonzero argument, and both sides also agree at zero.
The degrees are below \(H\), so they would coincide as polynomials.
The right linear coefficient is \((2a+1)/(2a+2)\), different
from either zero or \(1/2\). This proves the classification.

For odd \(m\) in that range both lengths pass universally modulo
\(p\) exactly at \(m=p^2-p+1\). Indeed \(m>p\) must satisfy
\(m\ge Hp+1\), placing \((m+1)/2\) strictly above \(p\) and
below \(p^2/2\) for split primes here. If this integer is a
multiple of \(p\), its quotient is in \([2,H]\), excluded by
(1). The only remaining choice is \((m+1)/2=Hp+1\).

Consequently a composite Proth input with some \(p\ge n^{1/3}\)
cannot pass both lengths for all units. Repeated factors are
already excluded by lifting. Otherwise \(m=n/p<p^2\).
The exceptional value would give \(n-1=(p-1)(p^2+1)\).
The power of two dividing \(n-1\) would be at most \(2(p-1)\),
below \(\sqrt n\), in conflict with the Proth condition.

## A universal false positive for the full length

Define the following integers using floor roots and the least
nonnegative modular residue:
\[
 \begin{aligned}
 p&=67\,108\,879,\qquad v=p^{43},\\
 q&=\lfloor v^{1/7}\rfloor+139,\\
 r&=\lfloor v^{1/3}\rfloor+1+68\,193\cdot2^{280},\\
 s&=(1+2^{559})(pqr)^{-1}\bmod2^{560},\qquad n=pqrs .
 \end{aligned}
\]
FLINT certifies the four distinct primes, of bit lengths
27, 160, 373 and 560, and their split conditions. The input
has \(n=17\bmod48\), bit length 1,118 and \(2^{559}\parallel n-1\).
It exceeds the 26-bit sieve threshold in every prime factor.
Direct integer comparisons give \(n<P^k<2n\) for
\((P,k)=(p,43),(q,7),(r,3),(s,2)\).
The construction targeted nearly equal powers with these
exponents, then varied the third prime and solved for the last
factor modulo \(2^{560}\).

At each \(P\), a nonzero coefficient \(c_j\bmod P\) for
\(j<P^k\) needs every digit at most \((P-1)/2\). Thus
\(j\le(P^k-1)/2<n\). It follows that \(F_n=F_{P^k}=1\)
on the whole local set. This proves universal passage
modulo \(n\). At the shorter cutoff, (1) at \(s\) bounds the
pass probability by 0.380564.

The same saturation construction at the prize size would
require at least six prime factors counted with multiplicity.
Indeed if \(n<P^{k_P}<2n\) at every \(P^e\parallel n\), then
\[
            1-\frac1{\log_2(2n)}<\sum_{P^e\parallel n}e/k_P<1.
\]
The largest sum below one of at most five unit fractions is
\(1-1/3263442\), attained by \(2,3,7,43,1807\) as denominators.
The replay checks this over 398 prefixes. For current sum \(A\)
below target \(D=1-1/3263442\), with \(k\) fractions remaining,
the next denominator in nondecreasing order must exceed
\(1/(1-A)\) and be at most \(k/(D-A)\). This argument concerns
saturation and leaves other digit cancellations open.

## Eliminating adjacent sums

For the actual \(n=1+58W^2\), put \(d=(n-1)/2\) and
\(\Delta(t)=S_{d+1}(-58t^2)-S_d(-58t^2)\).
Then
\[
      \Delta(3W)=c_d(-8)^d,\qquad
      \Delta(5W)=c_d(-24)^d\pmod n.
\]
The two conditions \(\gcd(\Delta(3W),n)=1\) and
\(\Delta(5W)+\Delta(3W)=0\bmod n\) are equivalent to primality.
On a prime the first factor is a unit and the ratio is
\(3^d=-1\bmod n\) by Euler's criterion. Conversely that ratio
proves primality by Proth's theorem. Evaluating the ratio
directly recovers the usual modular powering cost.

## Checks and cost

The replay checked 7,956 local cutoffs and all 325 pairs of
distinct split primes below 300. The largest full and half
pass probabilities in that sample were \(2/15\) and \(3/29\).
Direct integer central binomials verified 84 local identities
on \(929\) and \(3713\), including the adjacent-sum test.
At \(31^2=961\) each cutoff gave 30 passing units out of 930,
one above each nonzero residue modulo 31.

The final single-thread nice-19 run took 0.324774 internal CPU
seconds, 0.50 elapsed and 34,816,000 peak resident bytes.
Earlier exploratory checks were additional. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58wrapseriesprime.py
~~~
