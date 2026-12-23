# Estimating the pooled count from polynomial coefficients

For the [binary-length test](proth_cm58wrapbitlength.md), a
single coefficient at the high-degree end suffices for prime
presence, even with multiplicative uncertainty by a factor of
\(2^{30}\). Computing that coefficient economically from the
unfactored pool remains open. At the known point \(z=1\), the
diagonal Padé approximation to the pooled log needs order
greater than \(2^{664385611}\) for ten-bit accuracy on any pool
containing a composite. [Replay](proth_cm58wrappade.py)

## The two ends of the polynomial

Use one multiplier band \(2^\ell\le k_i<2^{\ell+18}\),
\(\ell=28\) or \(46\), \(n_i=1+k_i2^M\), \(M=332192807\).
The live labels are pairwise coprime. Put \(H=\prod_i n_i\)
over a selected subset and let \(q\) run through the maximal
prime powers of \(H\), one per distinct prime. Set
\[
 d=8,\quad t=d(M+\ell-4),\qquad
 P(z)=\prod_q (q^d-1+z),\quad P(1)=H^d .
\]
The desired count is \(P(2^t)\). Write \(\omega=\deg P\).

Consider the reversed polynomial
\[
 Q(y)=y^\omega P(1/y)=\sum_j c_j y^j,\qquad
 c_1=\sum_q(q^d-1).
\]
At \(y=2^{-t}\) the factor for \(q\) is \(1+\alpha_q\) with
\(\alpha_q=(q^d-1)y\). As in the binary-length calculation,
every composite contains at least two full prime powers, all
above \(2^{29}\). Split its components into two nonempty groups.
Within each group the sum of eighth powers is bounded by the
eighth power of its product, and each product is below
\(n_i/2^{29}\). Consequently
\[
 \sum_{q\text{ on composites}}\alpha_q
       <2\cdot11186716\cdot2^{-56}<2^{-31}.
\]
Each prime label contributes more than \(2^{32}-2^{-t}>2^{31}\).
Comparing an estimate of \(c_1\) with \(2^t\) therefore decides
prime presence under the stated multiplicative error. The
estimate can be reused for any threshold with the same separation.

For at most \(h\) prime labels, let \(Q_h\) keep degrees through
\(h\). It includes every monomial formed solely from those labels.
All other terms are nonnegative. Hence
\[
 \prod_{\rm prime}(1+\alpha_q)\le Q_h(2^{-t})\le Q(2^{-t})
 \le \prod_{\rm prime}(1+\alpha_q)\exp(2^{-31}).
\]
The binary log error is below \(2^{-30}\). Thus with at most
twelve primes, knowing \(c_1,\ldots,c_{12}\) each within a
factor \(2^9\), with missing coefficients zero, suffices for
ten-bit accuracy in the exponent modulo \(t\).
The unknown \(\omega t\) cancels in that readout.

At the other end, even the first exact derivative at the
arithmetic base point gives a complete pool decision. In fact,
\[
 P'(1)=\sum_q(H/q)^d,\qquad
 P'(1)(H/n_i)^{-d}\bmod n_i^d
       =\sum_{q\parallel n_i}(n_i/q)^d .                         \tag{1}
\]
Here the sum on the right uses only maximal prime powers.
The other terms vanish modulo \(n_i^d\) and the displayed sum
is the least residue because \(\sum_{j\ge2}j^{-d}<1\).
It equals one precisely for prime-power labels, which in this
family are all prime. For \(n_i=pr\) with distinct primes, (1)
gives \(p^d+r^d\). Together with the known product \(n_i^d\)
this determines both powers by a quadratic equation. Integer
roots give the factors.

## Saturation of the pooled Padé approximation

Take \(x=2^t-1\) and approximate the log from \(x=0\). Throughout
this section \(\log\) denotes the natural log.
\[
 L(x)=\log(P(1+x)/H^d)=\sum_q\log(1+x/q^d)
      =x\int\frac{d\nu(u)}{1+xu},\qquad
 d\nu=\sum_q [0\le u\le q^{-d}]\,du .
\]
The earlier [Stieltjes calculation](proth_divisor_zeta.md)
concerns a different measure. Here overlapping intervals permit
a bound on the single rational approximant to their sum.

For \(x>0\) and a nonempty pool its diagonal \([m/m]\) Padé
approximant is
\[
 R_m(x)=x\max_{\deg p<m}\int (2p-(1+xu)p^2)\,d\nu.                \tag{2}
\]
The maximizing coefficients solve an \(m\)-dimensional positive
definite linear system with entries affine in \(x\) and constant
right side. The optimal value, including the factor \(x\), has
numerator and denominator degrees at most \(m\). Subtracting
the objective from \(L\) gives the nonnegative error
\(x\int(1-(1+xu)p)^2/(1+xu)\,d\nu\).
The trial polynomial \(\sum_{j=0}^{m-1}(-xu)^j\) bounds the
minimum error by \(O(x^{2m+1})\) at zero. This proves (2).

Optimizing independently on the intervals can only increase
(2), with each interval still bounded by its true log. On a
single interval \([0,b]\), substitute \(h=xp\) and drop the
negative term \(-h^2/x\). This upper bounds the result by
\[
 \max_{\deg h<m}\int_0^b(2h-uh^2)\,du=2\sum_{j=1}^m 1/j .
\]
Indeed with \(P_m\) the Legendre polynomial normalized at 1,
the optimizer is \(h=(1-P_m(1-2u/b))/u\). Orthogonality to
polynomials of degree below \(m\) makes every first variation
zero and the second variation is negative. The value equals
\(\int h\,du=\int_{-1}^1(1-P_m(v))/(1-v)\,dv\).
Consecutive values differ by \(2/m\) by
\(m(P_{m-1}-P_m)/(1-v)=P_m'+P_{m-1}'\).

On any composite label there is a \(q\le\sqrt{n_i}\). Its
contribution in bits satisfies
\[
 \log_2(1+x/q^d)>t-d\log_2 q
 >4(M+\ell)-104\ge1328771236.
\]
The interval approximation contributes at most
\(2\log_2 m+2/\log 2\) bits. At \(m\le2^{664385611}\) the
gap exceeds 11 bits, even granting exact moments and exact
addition of \(d\log_2 H\). All other intervals have nonnegative
errors. This bound addresses absolute log accuracy for the
specified approximation. A different statistic could still
support the circular decision.

## A slit-plane change of variable

For any \(0<B\le\min q^d\) take \(x=4Br/(1-r)^2\), \(0<r<1\).
Writing \(\cos\theta=1-2B/q^d\), one component becomes
\[
       \sum_{j\ge1} 2(1-\cos(j\theta))r^j/j .
\]
Every omitted term is nonnegative. Bound the first \(m\) terms
by setting \(r=1\) in them, then compare with the infinite
series at \(\rho=1-1/(2m)\). The difference from damping the
first \(m\) terms costs at most \(4m(1-\rho)=2\). The infinite
series is at most \(2\log((1+\rho)/(1-\rho))\le 2\log(4m)\).
The same small component thus forces an error above 11 bits
for \(m\le2^{664385609}\) in this transformed Taylor sum.

## Controls

The replay compared exact rational Taylor matching to (2) in
72 cases and checked the slit-plane estimates independently.
For \(H=105,d=2,m=8\) it gave the following normalized logs.

| \(t\) | Exact log in bits | Padé in bits |
|---:|---:|---:|
| 8 | 10.9931 | 10.9571 |
| 64 | 178.5715 | 19.8743 |
| 512 | 1,522.5715 | 19.8743 |

A divisor sweep on eight coprime inputs supplied the derivative
for (1). On the sixteen exponent-67 controls the replay built
the polynomials with known factors, decoded both groups by (1)
and recovered each semiprime's factors. All 510 nonempty subsets
passed the first-coefficient presence test. Truncation at the
actual prime count lost at most \(5.26\cdot10^{-25}\) bits.
One low-priority thread took 0.359 internal CPU seconds and
1.05 seconds elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrappade.py
~~~
