# Removing every harmonic cancellation in 23 exact stages

The [75-million grid](grid_eisenstein_wheel.md) admits a deterministic
sequence of **23 weighted binomial comparisons** that would decide
primality of every label in any batch. Each stage identifies the
product of the distinct prime divisors in its interval. The first
stage expands to **45,594,560** different binomials. The final stage
requires more than \(2^{56\,371\,805}\) terms in this expansion.
Even allowing reused partial sums with integer dilations leaves more
than \(2^{56\,371\,780}\) dilation gates in the model below.

[Offline replay](grid_eisenstein_harmonic.py) · [Earlier harmonic screen](proth_eta_harmonic.md)

## A weighted test

Let P be the product of one or more labels that survived trial division
through X. They may share divisors and include prime powers. Take
integers \(1<X<Y<X^2\), put \(D=\lfloor Y/(X+1)\rfloor\), and compute
modulo \(P^2\)
\[
 B(k)=1-(-1)^k\binom{P^2-1}{k},\qquad
 C=\sum_{j=1}^{D}\frac{\mu(j)}{j}\,B(\lfloor Y/j\rfloor).
\]
Here \(\mu\) is the Möbius function. All j in the sum are invertible
because \(D<X\). Then
\[
 C\equiv\sum_{\substack{p\mid P,\ p\le Y\\p\ {\rm prime}}}\frac{P^2}p
       \pmod{P^2},\qquad
 R=\frac{P^2}{\gcd(P^2,C)}
   =\prod_{\substack{p\mid P,\ p\le Y\\p\ {\rm prime}}}p .
\]
Keep each label n for which \(\gcd(n,R)=1\). In this application Y
stays below every label, so an exclusion proves compositeness.

Indeed, let \(p^e\parallel P\). In the product
\(1-B(k)=\prod_{i=1}^k(1-P^2/i)\) for \(k\le Y\), the correction
terms have p-adic valuation at least \(2e-1\) since \(Y<p^2\).
Products of two corrections vanish modulo \(p^{2e}\), as do the
single corrections with \(p\nmid i\). This gives
\[
 B(k)\equiv(P^2/p)H_{\lfloor k/p\rfloor}\pmod{p^{2e}},
 \qquad H_s=\sum_{i=1}^s 1/i,\quad H_0=0.
\]
For \(d=\lfloor Y/p\rfloor\le D\), the remaining coefficient is
\[
 \sum_{j=1}^D\frac{\mu(j)}j H_{\lfloor d/j\rfloor}
   =\sum_{r=1}^d\frac{1}{r}\sum_{j\mid r}\mu(j)
   =[d>0].
\]
Thus every p in range loses exactly one copy in the gcd, including
when several labels contain it.

For \(X=8,\ Y=36,\ P=473=11\cdot43\), the unweighted \(B(36)\)
vanishes modulo 223,729 because \(H_3=11/6\). The weighted value
\(B(36)-B(18)/2-B(12)/3=20\,339\bmod223\,729\) gives \(R=11\).
For \(P=11^2\cdot13\cdot43\) the unweighted test yields 13 and the
weighted test yields 143.

## Cost on the prize grid

The grid has \(N=1+Z(Z+1)a^2/d\), with \(Z=3^{70490349}A^2F\)
as in the [wheel construction](grid_eisenstein_wheel.md#construction-and-proof).
That construction gives \(10^{100000000}<N<10^{100000011}\) and
excludes all divisors through \(X_0=75\,000\,000\).
Use \(X_{i+1}=X_i^2-1\) for 22 stages, with Y equal to the next
cutoff each time. Since
\[
 (X_0-1)^{2^i}\le X_i\le X_0^{2^i},
 \qquad 2^{109724616}<X_{22}<2^{109724617},
\]
the last stage may take \(Y=2^{166096424}<X_{22}^2\).
Its square exceeds every N, so every survivor would be prime.
The replay bounds both logarithms by rational series with explicit
tails. It uses the grid bounds without constructing the full batch.

The weights are unique if we require a fixed rational linear
combination of \(H_{\lfloor d/j\rfloor}\) to give 1 at **every**
\(1\le d\le D\). Subtract the equation at \(d-1\) from the one at
d, taking the response at 0 to be zero. Multiplication by d gives
\(\sum_{j\mid d}j c_j=[d=1]\), which forces \(c_j=\mu(j)/j\).
The binomial indices are distinct since \(D^2<Y\). Their nonzero
count is the number of squarefree integers through D,
\(\sum_{r\le\sqrt D}\mu(r)\lfloor D/r^2\rfloor>D/4\),
using \(\sum_{r\ge2}r^{-2}<3/4\).
The first stage has \(D=74\,999\,999\), and the last has
\(2^{56\,371\,807}\le D<2^{56\,371\,808}\).

Even with reuse, consider circuits starting from \(H_d\) and using
addition, rational scaling and integer dilations
\(T_j f(d)=f(\lfloor d/j\rfloor)\) for fixed positive j.
Each path contributes a multiple of \(T_{\prod j}H_d\).
For every prime \(\ell\le D\), the required coefficient of
\(T_\ell H_d\) is \(-1/\ell\). Such a path has to contain a
\(T_\ell\) gate. With \(k=\lfloor D/2\rfloor\), each prime power
in \(\binom{2k}k\) is at most D by the factorial valuation formula.
Thus \(D^{\pi(D)}\ge\binom{2k}k\ge2^{D-1}/(D+1)\).
At the final stage \(\log_2D<2^{26}\), giving the stated gate bound.
A different response, a transform outside these operations, or
using the particular residue classes of the grid could change the cost.

## Verification

Exact binomials agreed with the predicted residue and divisor product
in 3,549 small cases with repeated prime factors. The replay checks the
first 128 weight equations independently by triangular substitution.
It also uses all four solutions for \(d=7\cdot13\) with positive odd
a and b, \(A=\operatorname{lcm}(5,d,1,11,17,19)\), \(F=1\),
and \(m=1,\ldots,32\) in \(Z=3^m A^2F\). For \(X=8,\ Y=63\),
the tests excluded the same 22 of 128 labels as direct division.

~~~sh
rtk proxy nice -n 19 python3 -B grid_eisenstein_harmonic.py
~~~
