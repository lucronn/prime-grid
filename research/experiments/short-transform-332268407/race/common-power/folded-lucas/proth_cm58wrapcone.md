# How much can exact multiplicative returns add to the sieve?

Consider all the [two-base zero probes](proth_cm58wrapcollision.md),
extended to any number of squarings, either sign, and arbitrary
odd powers supported on the small primes used in the shared
exponent. The independent trial-factor model bounds the gain in
prime density from these exclusions alone by **47.294 times**.
Even admitting every mixture \(2^a3^b\) with both exponents up to
\(2^{1024}\) in magnitude gives a bound of **428.562 times**.
[Arithmetic checks](proth_cm58wrapcone.py)

The inequalities below bound a product over primes. Converting this
product to an enrichment estimate assumes independently uniform
residues at those primes. Correlated hits on the finite list could
behave differently. The calculation only models removing candidates
with proper factors. Direct identification of a prime from the final
power, the information in nonzero Jacobi signs and diffusion on
different operations are outside this estimate.

## Family of returns

Fix \(B=2^{26},\ S=402656251,\ Y=169709\). For each \(d\)
allow rational bases \(x=2^a3^b\), \(|a|,|b|\le R=2^d\), omitting
\((0,0)\). Allow positive powers \(m\) supported on all primes
through \(Y\) except 3, together with at most one extra prime
through \(S\) to exponent at most two. Powers of 2 are unrestricted.
This contains \(k_i2^j\), \(D_Y2^j\) and their divisors for all
\(j\ge0\), since \(s_i=3073+6i\) is prime to six and \(Y^2>S\).

A multiplicative random walk with steps built from these two bases
can visit the same point twice or reach its negative. Dividing the
two values gives a relation \(x^m=\pm1\bmod p\) when the difference
of their exponent vectors is \(m(a,b)\). Allow every such difference
in the stated range, even if no practical walk would try it. If
\(p>B\) divides a candidate then \(\chi(p)=(-58/p)=1\).
For the set \(\mathcal P\) of these split primes admitting a relation,
use the sieve multiplier
\[
                    G=\prod_{p\in\mathcal P}(1-2/p)^{-1}.
\]
Both roots give simple index residues at each split prime. This
explains the local factor for the independent model. Taking the
union of all eligible primes permits every candidate to benefit
from every available exclusion in that model.

## Split by order before counting prime factors

Put \(e=\operatorname{ord}_p(x)\). Since \(e\mid2m\), it has the
same allowed prime support and exponent restriction. Write \(x=u/v\)
in lowest terms. Each applicable prime divides the nonzero integer
\(u^e-v^e\). The binary logarithm of its absolute value is bounded by
\(eR(1+\log_2 3)\). There are at most \(9R^2\) bases, so at fixed
\(e\) fewer than \(e2^{3d+5}\) distinct primes can occur.

For \(e\le2^t\), \(t=176\), summing this last bound gives fewer
than \(2^H\) primes, \(H=3d+5+2t\). For larger \(e\), every
such prime has the form \(1+je\). The first possible positive
indices maximize the reciprocal sum. At this order the total
is therefore at most
\[
                   \frac{1+(3d+5)\log 2+\log e}{e}.
\]
Here and below logs without subscripts are natural. With
\(A=1+(3d+5)\log 2\), the function
\((A+\log x)x^{-1/4}\) decreases past \(2^t\). Thus the
reciprocal sum at all larger orders is bounded by
\[
 T_d=(A+t\log 2)2^{26-t/4}.
\]
Indeed the sum of \(e^{-3/4}\) over all allowed orders is at most
\[
 \prod_{\substack{q\le Y\ {\rm prime}\\q\ne3}}(1-q^{-3/4})^{-1}
 \left(1+\sum_{j=2}^S(j^{-3/4}+j^{-3/2})\right)<2^{16}2^{10}.
\]
Interval arithmetic gives 42,933.762 as an upper bound for the
first factor. Integration bounds the second by \(1+4(S^{1/4}-1)+2\).
Each logarithmic sieve contribution is at most
\(2/(p-2)\le(2+6/B)/p\).

## The small-order part

Set \(Z=2^{H+26}\), \(\epsilon=1/(2\log Z)\), \(s=1+\epsilon\).
The at most \(2^H\) primes above \(Z\) contribute at most
\(2^{H+1}/(Z-2)\) to the logarithm. For \(B<p\le Z\) take
all split primes. Compared with their factors in the Euler
product \(\zeta(1)L(1,\chi)\) truncated at \(Z\), the logarithmic
correction per prime is
\[
 \log\frac{(1-1/p)^2}{1-2/p}
       \le\frac1{p(p-2)}.
\]
Over all integers above \(B\) its sum is at most
\((1/(B-1)+1/B)/2\), by telescoping. With the tail above \(Z\)
this costs less than \(4/B\).

Let \(P_z(s)\) be the finite Euler product for \(\zeta(s)L(s,\chi)\)
through \(z\), with \(\chi=(-232/\cdot)\). Its local factors
at real \(s\ge1\) are at least one. The derivative of its logarithm
has magnitude at most \(2\sum_{p\le z}\log p/(p-1)\).
At \(z=Z\) the latter sum without the 2 is at most \(\log Z+3\).
Indeed the elementary bound \(\theta(Z)\le2Z\log2\) follows from
the central binomial coefficients on successive dyadic intervals.
Using \(\lfloor Z/p\rfloor\) in \(\log(Z!)\) bounds
\(\sum_{p\le Z}\log p/p\) by \(\log Z+2\log2\).
For the correction use
\[
 \sum_{j\ge2}\frac{\log j}{j(j-1)}
 =\sum_{r\ge1}\frac{\log(1+1/r)}{r}
 \le\log2+\tfrac14+\sum_{r\ge3}\frac1{r(r-1)}
 =\log2+\tfrac34.
\]
Thus \(P_Z(1)\le\zeta(s)L(s,\chi)\exp(2\epsilon(\log Z+3))\).
The replay bounds \(P_B(1)>13\) by taking Euler factors through
65,536 and rounding each remaining split contribution \(2/p\)
down to a multiple of \(2^{-48}\). Also \(\zeta(s)\le1+1/\epsilon\).
The sum for \(L(s,\chi)\) through 16 periods plus \(8/(16\cdot232)\)
is below 0.42 in all three cases. Complete periods sum to zero,
and all partial sums starting at a period boundary have magnitude
at most eight.

## Combined bound and checks

Putting these estimates together gives
\[
 \log G\le
 \log((1+1/\epsilon)\cdot0.42/13)
 +2\epsilon(\log Z+3)+4/B+(2+6/B)T_d.
\]

| \(d\) | \(H\) | \(T_d\) upper | \(G\) upper |
|---:|---:|---:|---:|
| 0 | 357 | 0.000483 | 47.294 |
| 63 | 546 | 0.000983 | 70.395 |
| 1,024 | 3,429 | 0.008606 | 428.562 |

On the updated prior \(1.78825/12796732\), even multiplying that
probability by 428.562 gives a sum of less than 0.072% over twelve
attempts. This assumes applicability of the local sieve model
and grants all the indicated factor tests for free.

The replay matched 4,800 reduced signed-return checks, including
298 hits. An independent calculation used Euler factors through
4,096, a denominator \(2^{43}\) thereafter, ten periods for the
\(L\)-values, and integer square roots rounding \(p^{3/4}\) down
to five decimal places. It found \(P_B(1)>13.24085\), upper
\(L\)-values below 0.41625, and an upper Rankin product of
42,933.940. All three final rounded bounds agreed. The main
replay used 0.303 internal CPU seconds and a single thread.
No GPU or Colab was used.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapcone.py
~~~
