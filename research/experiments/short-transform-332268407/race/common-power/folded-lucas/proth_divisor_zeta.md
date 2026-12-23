# Where a zeta digit calculation encounters the prime count

The [divisor search](proth_divisor_count.md) needs the low 28 bits
of the nearest integer to
\[
 C(w)=\mathcal B_s-\mathcal B_{s/2},\qquad
 s=2^m w,\quad m=332192808,\quad w\mid W,\quad W<2^{178}.
\]
The finite Hasse expansion isolates the answer one summand at a
time. A derivative of that same polynomial gives the count **above
any multiplier cutoff**. Integer exponential weights all reduce to
one scalar for the fractional readout.

For the real zeta integral, the usual Euler–Maclaurin correction fails
at every truncation order if the initial sum ends before \(s/18\).
Even replacing the correction kernel by piecewise rational functions
of degree up to \(2^{332192768}\) leaves an enormous integrated
absolute error. These estimates concern ordinary real error. They do
not settle methods that prove cancellation modulo \(2^{28}\).
[Exact replay](proth_divisor_zeta.py)

## A finite zeta polynomial with a movable cutoff

For \(0\le k\le s\) let
\[
 h_k=\frac1{k+1}\sum_{j=0}^k(-1)^j\binom kj
                 (j^s-j^{s/2}),\qquad H(X)=\sum_k h_k X^k.
\]
Then \(H(1)=C(w)\). Indeed, for exponent \(d>0\) the corresponding
exponential generating function in \(d\) is
\[
 \sum_{k\ge0}\frac{X^k(1-e^t)^k}{k+1}
  =\frac{\log(1+X(e^t-1))}{X(e^t-1)} .
\]
At \(X=1\) this is \(t/(e^t-1)\). Terms after \(k=d\) have zero
coefficient. This is also the finite-difference form of the Hasse
expansion at negative integer arguments using
\(\mathcal B_d=-d\,\zeta(1-d)\) for even \(d\).

For **each term** the following is an exact ordinary congruence,
meaning that the difference is an integer multiple of \(2^{28}\):
\[
 h_k\equiv
 \begin{cases}
 1-1/(k+1)& k=2^m v,\ v\mid w,\ k+1\text{ prime},\\
 0&\text{otherwise}.
 \end{cases}                                                       \tag{1}
\]
The numerator is divisible by \(k!\), by counting surjections in
each power difference. For composite \(k+1\ne4\), this factorial
is divisible by \(k+1\). For prime \(p=k+1\), the signed binomial
coefficients are one modulo \(p\). The complete power sums over
the field give numerator
\(-[k\mid s]+[k\mid s/2]\bmod p\). Only the indices in (1) leave
a fractional part.

For \(k\ge40\) the 2-adic valuation of the summand is at least
\(k-2\log_2(k+1)>28\), by the factorial valuation formula. For
\(k<40\), each power difference vanishes modulo \(2^{m+1}\).
For odd \(j\) use \(j^2\equiv1\bmod8\) and repeated squaring,
and for even \(j\) use the exponent itself. Division loses at most
five bits. This also disposes of \(k+1=4\). At the exceptional
prime indices \(1-1/(k+1)\) has valuation \(m\), proving (1).

For any \(0\le r\le s\), the nearest integer to
\[
                 \frac{(-1)^r}{r!}H^{(r)}(1)
\]
modulo \(2^{28}\) counts exactly the primes at indices \(k\ge r\).
At the active terms the integer weight
\((-1)^r\binom{k}{r}\) vanishes for \(k<r\) and equals one
modulo \(k+1\) otherwise. Multiplying (1) by that weight leaves
the same right side when \(k\ge r\), since \(2^{28}\mid k\).
The total reciprocal correction is below \(2^{27-m}\).
Differencing cutoff counts gives any interval count. The derivative
orders required to move the cutoff are enormous.

More generally replace the derivative weight by
\[
             f(k)=\sum_j g_j(k)a_j^k,\qquad
             g_j\in\mathbb Z[X],\quad 0<|a_j|<2^m ,
\]
with integer bases. At each active \(k\), Fermat's theorem gives
\(f(k)\equiv f_*=\sum_j g_j(-1)\bmod k+1\). Consequently
\[
                 \sum_k f(k)h_k\equiv f_* C(w)\pmod{2^{28}}
\]
as an ordinary congruence of rationals. Thus evaluation and integer
polynomial differentiation weights at many small nonzero integer
bases access scalar multiples of the same signal. Dividing by
\(r!\) in the cutoff formula escapes this restriction. For an
arbitrarily large \(f_*\) the reciprocal correction scales too.

## Real zeta tails and the scale of the required accuracy

For \(d=s\) or \(s/2\), both divisible by four, put
\(A_d=-\mathcal B_d=2d!\,\zeta(d)/(2\pi)^d\).
Take the terms before the positive integer \(x\) exactly. The
remaining tail is
\[
            2d\int_0^\infty
            \frac{y^{d-1}e^{-2\pi xy}}{1-e^{-2\pi y}}\,dy.
\]
The partial fraction expansion of the hyperbolic cotangent gives
\[
 \frac1{1-e^{-2\pi y}}=\frac1{2\pi y}+\frac12+\frac y\pi S(y^2),
 \qquad S(z)=\sum_{j\ge1}\frac1{z+j^2}.
\]
This follows by logarithmic differentiation of the infinite product
for \(\sinh(\pi y)/(\pi y)\). Allow the first two terms for free.
With a common replacement \(R\) for \(S\), the error in \(A_s-A_{s/2}\)
is the integral of
\[
 \frac{2s}\pi \big(y^s-\tfrac12y^{s/2}\big)e^{-2\pi xy}
                         \big(S(y^2)-R(y^2)\big).                 \tag{2}
\]
Take \(x\le s/18\) and \(J=[59/8,15/2]\). For \(z=y^2\in J\)
we have \(2.70<y<2.75\), so
\[
     y^s e^{-2\pi xy} > 2^{s/22}.
\]
The replay checks \(\log(2.70)-5.5\pi/18>(\log2)/22\).
On this interval \(y^s-\tfrac12 y^{s/2}\ge y^s/2\) and
\(dy/dz>2/11\). Thus the integral of the absolute value of (2)
is at least
\[
               (s/18)\,2^{s/22}\int_J |S(z)-R(z)|\,dz .          \tag{3}
\]
The same lower bound applies to the error integral for \(A_s\)
alone, with \(s\) replaced throughout by any index \(d\ge2^{m-1}\)
and \(x\le d/18\).

For Euler–Maclaurin with \(r\ge0\) Bernoulli corrections the exact
kernel error is
\[
 S(z)-\sum_{i=0}^{r-1}(-z)^i\zeta(2i+2)
        =(-z)^r\sum_{j\ge1}\frac{j^{-2r}}{z+j^2}.
\]
Its sign is fixed. Its magnitude is at least \(1/(1+z)\) on \(J\)
even when the order grows arbitrarily. On \(0<y<1\) the error
is at most \(S(0)<2\) in magnitude, so the negative part of the
prefactor in (2) can cancel less than two in the integral. Thus
ordinary truncation has a large **signed** error as well.

## Rational accelerations on the same kernel

Allow \(R\) to be any piecewise real rational function of \(z=y^2\)
on \(J\), with at most \(p\) interval pieces, numerator and
denominator degrees at most \(r\), and finite absolute error integral.
We show
\[
  \int_J|S-R|\,dz
  \ \ge\ [8(r+1)]^{-(10r+8)}p^{-(2r+2)}.                       \tag{4}
\]
On a piece of length at least \(1/(8p)\) write \(R=P/Q\) with
\(\max |Q|=1\) on its closure. Set \(l=2r+1\) and
\(F=Q^2S-PQ\). At any \(l+1\) distinct nodes \(z_i\) on this piece,
the divided difference satisfies
\[
 |F[z_0,\ldots,z_l]|
       =\sum_{j\ge1}\frac{Q(-j^2)^2}{\prod_{i=0}^l(z_i+j^2)}.
\]
Indeed the polynomial term vanishes, and division of \(Q^2\) by
\(z+j^2\) leaves remainder \(Q(-j^2)^2\). The divided differences
of the reciprocal terms have the same sign. One may apply this
identity to partial sums first and then take the limit.

Put \(D=(r+1)^2+8\). Interpolating \(Q\) at the negative squares
of \(1,\ldots,r+1\) gives some \(j\) there with
\(|Q(-j^2)|\ge1/((r+1)D^r)\). Each interpolation denominator has
magnitude at least one and each numerator at the maximum point has
magnitude at most \(D^r\). That single term bounds the divided
difference below by \(1/((r+1)^2 D^{4r+2})\).

With \(a\) the left endpoint and \(h=1/(16p(l+1))\), take
\(z_i=a+2ih+t\) for \(0<t<h\). The divided difference is at most
\((2h)^{-l}\sum_i |S(z_i)-R(z_i)|\), since \(|Q|\le1\).
Integrate with respect to \(t\). These intervals are disjoint, giving
the lower bound \(h(2h)^l/((r+1)^2D^{4r+2})\).
Using \(D\le9(r+1)^2\) yields (4).

Even for \(p\le2^{m+178}\) and \(r\le2^{m-40}\), the base-two
logarithmic loss in (4) is at most
\[
 (12r+10)\,2^{29}\le13\cdot2^{m-40+29}\le 13s/1024.
\]
As \(1/22-13/1024>1/34\), the integrated absolute error exceeds
\(2^{s/34}\). The same conclusion applies with \(d=s/2\) replacing
\(s\) for a separate evaluation with \(x\le d/18\).

For example, Gaussian quadrature of the positive measure
\(\sum_{j\ge1}j^{-2}\delta_{1/j^2}\) for the function
\((1+zt)^{-1}\) gives a nonnegative rational lower approximation
to \(S(z)\), the usual subdiagonal Padé approximant at zero.
For its degree-\(r\) monic orthogonal polynomial \(P_r\), the error is
\[
  \int\frac{P_r(t)^2}{(1+zt)P_r(-1/z)^2}\,d\mu(t).
\]
Subtract this integrand from \((1+zt)^{-1}\). The difference is a
polynomial of degree at most \(2r-1\), integrated exactly by the
rule, and the subtracted term vanishes at its nodes. This proves
the error formula and fixed sign. As for Euler–Maclaurin, the
region \(y<1\) can cancel less than two. General rational functions
could instead arrange cancellations within the integral. A separate
argument would be needed to control the error of those cancellations
or its residue modulo the desired power of two.

## Exact controls

Seven small inputs used \(m=4,6,8\), \(w=1,7,13\) in the
combinations in the replay. At a two-bit modulus, the same valuation
proof splits at \(k=8\) instead of 40. Direct finite differences
verified all 1,943 summands, six active cases, 35 exponential weights
and 48 derivative cutoffs. These include the two primes 17 and 113
in the \(m=4,w=7\) family. Finite positive measures supplied 63
exact divided-difference checks and 55 exact Euler and Gaussian
error checks. The target-scale inequalities use rational arithmetic.

    rtk proxy nice -n 19 python3 -B proth_divisor_zeta.py
