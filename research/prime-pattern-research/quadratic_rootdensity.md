# How much density can quadratic coefficients buy after a 61-bit sieve?

## Scope

Use positive odd \(D\), even \(n\ge2\) and an affine family
\[
 N(z)=1+D\,2^n(a+bz)^2,\qquad
 D,\ |b|<2^{166096500},\qquad b\ne0 .
\]
The bounds allow a choice of progression for each coefficient.
For \(y=a+bz>0\) with \(Dy^2<2^n\) and \(N<2^{332193000}\),
one has \(Dy^2<\sqrt N\). Thus the coefficient cap covers the
100-million-digit threshold, and the step cap holds whenever
the progression contains two such positive inputs.

Set \(B=2^{61}\), let \(r_p\) count roots in \(z\bmod p\), and
use the residual Bateman–Horn factor
\[
 C(B)=\prod_{p>B}\frac{1-r_p/p}{1-1/p}.
\]
Assume GRH for Dirichlet \(L\)-functions, including RH for
\(\zeta\). The [exact rational replay](quadratic_rootdensity.py)
gives the following bounds.

* **Uniformly, \(C(B)\le1.0054660337<1.0056\)**, including
  coefficients selected deliberately.
* For a uniform coefficient drawn from an arithmetic progression
  of length at least \(2^{2048}\) and step coprime to every
  prime in \((2^{61},2^{124}]\), the chance of
  \(C(B)>1+10^{-6}\) is at most \(6.918\cdot10^{-35}\).
  For \(2^{60}\) such draws, the union bound is
  \(7.976\cdot10^{-17}\). The progression must consist of
  admissible odd coefficients. Independence between draws is
  unnecessary if each has the stated marginal law. The same
  argument works for draws with the stated conditional law given
  all previous results.

The factor measures the correction to a unit residual model
after complete local screening. Applying Bateman–Horn to actual
prime counts in a short interval requires a further hypothesis.
The ratio of complete-period sieve survival to observed survival
on that interval also matters. These bounds give no exclusion
of an individual candidate and no speedup for a search.
[Density normalization and field estimates](polynomial.md)

## Reduction to a character tail

First take \(b=1\). Scaling by \(2^{n/2}\) is invertible modulo
every odd prime. For \(p\nmid D\) the number of roots is
\(1+(-D/p)\) using the Legendre symbol. For \(p\mid D\) there
are zero roots. Let \(\chi\) be the primitive odd quadratic
character of \(\mathbb Q(\sqrt{-D})\) with conductor \(f\le4D\).
It agrees with \((-D/p)\) off \(2D\).

Write \(h_p=r_p-1\). For the unscaled progression \(|h_p|\le1\).
The local factor is \(1-h_p/(p-1)\), and
\[
 \left|\log(1-h_p/(p-1))+h_p/p\right|
 \le\frac1{p(p-1)}+\frac1{2(p-1)(p-2)}.
\]
Summing over integers above \(B\) costs less than \(2/(B-2)\).
Replacing \(h_p\) by \(\chi(p)\) costs at most
\(2\log D/(B\log B)\), since each exceptional prime divides
\(D\). Replacing it by \((-D/p)\) costs only half that bound.

An affine step \(b\) preserves the root count at \(p\nmid b\).
At \(p\mid b\), either every input is struck or none is.
A fixed divisor above \(B\) makes \(C(B)=0\). Otherwise the
extra log contribution is at most
\[
 \sum_{p\mid b,\ p>B}\log\!\frac p{p-2}
 \le\frac{2\log|b|}{(B-2)\log B}.
\]
This estimate applies even if the step depends on \(D\).

## Smoothed explicit formula

Write \(L=\log B,\ \delta=2/15,\ T=L-\delta\). Replace
\(1_{t>L}\) by the continuous ramp \(R(t)\) which rises linearly
from zero at \(T\) to one at \(L+\delta\). We bound
\[
 \sum_{m\ge2}\frac{\Lambda(m)\chi(m)}{m\log m}R(\log m),
\]
with \(\Lambda\) the von Mangoldt function. For \(\sigma>1\)
and \(1<c<\sigma\), use inverse Mellin on \(\Re s=c\) with
\[
 K_\sigma(s)=-\frac{e^{(s-\sigma)(L+\delta)}
                         -e^{(s-\sigma)(L-\delta)}}
                       {2\delta(s-\sigma)^2}.
\]
Indeed, integrating \(m^{-s}K_\sigma(s)\) gives
\(m^{-\sigma}R(\log m)\) by subtracting the two positive-part
functions at the ramp endpoints. Shift the integral of
\(-L'/L(s,\chi)K_\sigma(s)\) left. The kernel pole at
\(\sigma\) stays to the right. Only the nontrivial zeros and
the trivial zeros \(-1,-3,\ldots\) contribute. As in the
[earlier character estimate](cubic_short.md#uniformity-calculation),
quadratic vertical decay permits horizontal segments at heights
avoiding the zeros. On vertical lines at negative even integers
the functional equation bounds the logarithmic derivative by
\(O(\log(f(2+|s|)))\), and \(e^{T\Re s}\) removes the left edge.

For \(\rho=1/2+i\gamma\), set \(u=\sigma-1/2\) and
\(r=|\sigma-\rho|\). Integrating the numerator over the ramp
or bounding its two endpoints separately gives
\[
 |K_\sigma(\rho)|\le e^{-uT}
 \min\!\left(\frac1r,\frac1{\delta r^2}\right)
 \le\frac{8e^{-uT}}{4+\gamma^2}.
\]
For the last inequality use \(4+\gamma^2\le r^2+15/4\).
On \([1/2,15/2]\) the maximum of \(r+15/(4r)\) is 8,
and for \(r\ge15/2\) use the second term.

The functional equation and the Hadamard product for the
completed character function, pairing zeros about \(1/2\),
give at \(5/2\)
\[
 \sum_\rho\frac{2}{4+\gamma^2}
 =\frac12\log(f/\pi)+\frac12\frac{\Gamma'}{\Gamma}(7/4)
      +\frac{L'}{L}(5/2,\chi)
 \le\frac{\log f+4}{2}.
\]
Here \(\Gamma'/\Gamma(7/4)<\Gamma'/\Gamma(2)<1\) and
\(|L'/L(5/2,\chi)|\le-\zeta'/\zeta(2)<1\).
Integrate \(\sigma\) from 1 to infinity. The nontrivial zeros
cost at most \(2(\log f+4)e^{-T/2}/T\). For the trivial zeros
sum \(e^{-(\sigma+1+2j)T}/(\sigma+1+2j)\) over \(j\ge0\),
giving less than \(e^{-2T}/T\) after integration.
The zero bounds are absolutely integrable. On the series side
one can start at \(1+\epsilon\) and take the limit by partial
summation. Under the stated GRH, the difference of the quadratic
field and rational Chebyshev estimates gives
\(\sum_{m\le x}\Lambda(m)\chi(m)=O_f(\sqrt x\log^2 x)\)
from \(\zeta_K=\zeta L(s,\chi)\).

## Returning to primes

The difference between ramp and step in absolute value is the
triangle \(w(t)=\max(0,1-|t-L|/\delta)/2\). Its ordinary integral
against \(dt/t\) is at most \(\delta/(2T)\). To account for the
von Mangoldt weights, use
\[
 E=e^{(L+\delta)/2}\big((L+\delta)^2/24+2\big)
\]
as an upper bound on \(|\psi(x)-x|\) throughout the transition,
by the rational case of the [field bound](polynomial.md#conditional-bound).
The function \(w(\log x)/(x\log x)\) rises to \(1/(2BL)\)
and then falls to zero. Its total variation is \(1/(BL)\),
so integration by parts adds at most \(E/(BL)\).

The prime powers \(p^j>B,\ j\ge2\) carry weights \(1/(j p^j)\).
For each \(p\le\sqrt B\) their sum is at most \(1/B\) by a
geometric series. For larger bases it is at most \(1/p^2\).
Their combined contribution is bounded by \(2/\lfloor\sqrt B\rfloor\).

Combining all terms including the affine correction gives
\(|\log C(B)|\le .0054363186\) when \(C(B)>0\).
For the multiplier the replay applies \(e^x\le1/(1-x)\) to
the unrounded rational upper bound on \(|\log C(B)|\).
It bounds \(\log2\) by the first ten terms of
\(2\operatorname{atanh}(1/3)\) with a geometric remainder.

## Rare coefficients under long uniform draws

Set \(U=2^{124}\). For the base polynomial \(Dy^2+1\) after
removing the dyadic scaling, the discriminant is \(-4D\).
Use the [quadratic field tail](polynomial.py) at \(U\) with
log discriminant budget \(X=166096502\log2\) and exceptional
log budget \(2X\). It gives \(|\log C_{\rm base}(U)|\le
1.4344\cdot10^{-11}\). Including the series remainder, the
Legendre-symbol exceptions and the full affine charge gives
\[
 \left|\log C(B)+S(D)\right|\le 1.7887\cdot10^{-11},
 \qquad S(D)=\sum_{B<p\le U}\frac{(-D/p)}p
\]
whenever \(C(B)>0\).

Let \(M\ge2^{2048}\) be the number of coefficients in the
progression. Expand \(S^{12}\) into ordered prime tuples.
If every multiplicity is even, pairing the twelve slots bounds
the total by \(11!!(\sum_{p>B}p^{-2})^6\). Otherwise CRT makes
the mean over one period zero, since at least one prime has
a nontrivial character and the progression step is a unit.
The period divides the product of the distinct primes. The
incomplete period costs at most that product divided by \(M\),
which after the tuple weight is at most \(1/M\). Thus
\[
 \mathbb E S^{12}\le\frac{10395}{(B-1)^6}+\frac{U^{12}}M.
\]
Since \(\log(1+10^{-6})>.999999\cdot10^{-6}\), divide by
\((.999999\cdot10^{-6}-1.7887\cdot10^{-11})^{12}\)
for the stated single-draw ceiling. The bound on rare draws
requires the specified sampling law. An adversarial choice
of \(D\) still obeys the uniform estimate.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /usr/bin/python3 -B quadratic_rootdensity.py
~~~

The [replay](quadratic_rootdensity.py) uses rational arithmetic.
Direct enumeration checked 11,200 local root counts including
760 fixed divisors, 5,240 constant nonzero classes and 634
coefficient exceptions. A two-prime control checked 26 complete
and partial-period multiplicity cases. One low-priority M4
thread used .06 CPU and .08 wall seconds, peak RSS 13,942,784
bytes. No target powers, candidate labels or GPU time entered
the calculation.
