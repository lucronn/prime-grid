# Smoothing the primitive cyclotomic product

The [diffusion Fourier coefficient](proth_cm58wraplogwindow.md) can
be read from three values of the primitive cyclotomic polynomial
strictly inside the unit disk. The aggregate analytic error is below
\(2.09\cdot10^{-29}\) bits on any subset of the sieved family.
The difficult step is projecting onto primitive roots.

The [replay](proth_cm58wrapcyclonorm.py) explicitly selected primitive
roots by GCD on the twelve small labels from the Fourier experiment.
It identified all six primes in 103.501 ms of median CPU time.
Direct Proth testing took 0.013 ms.

## Gamma products and unit ratios

Let \(n>1\) be odd, \(\zeta=\exp(2\pi i/n)\), \(U_n\) the units modulo
n and \(\Lambda(n)=\log\Phi_n(1)\), using natural logarithms.
Euler reflection pairs j with \(n-j\), giving
\[
 \prod_{j\in U_n}\frac{\Gamma(j/n)}{\sqrt{2\pi}}
 =\Phi_n(1)^{-1/2},\qquad
 \prod_{j=1}^{n-1}\frac{\Gamma(j/n)}{\sqrt{2\pi}}=n^{-1/2}.
\]
Indeed the factors \(2\sin(\pi j/n)=|1-\zeta^j|\) over the
two sets multiply to \(\Phi_n(1)\) and n respectively. Thus the
second product always gives the answer expected for a prime.

For a unit a, multiplication by a permutes each set. The product of
\((1-\zeta^{aj})/(1-\zeta^j)\) over either set is exactly one.
For \(1<g=\gcd(a,n)<n\), the numerator over the second set vanishes.
Over the first it is \(\Phi_{n/g}(1)^{\varphi(n)/\varphi(n/g)}\)
by the surjective reduction of unit groups. The GCD already supplies
a divisor in this case. When \(g=n\) both numerators vanish.

## Moving inside the disk

For \(r=\exp(-x/n)\), \(x>0\), set
\[
 C(x)=\log\left(\frac{\tanh(x/2)}{x/2}\right),\qquad
 T_n(x)=\log\frac{\Phi_n(r)}{\Phi_n(-r)}-C(x).
\]
Since n is odd, the Möbius product reduces the log ratio to
\(\sum_{d\mid n}\mu(d)\log\tanh(x/(2d))\).
Use \(\sum_{d\mid n}\mu(d)=0\) and
\(-\sum_{d\mid n}\mu(d)\log d=\Lambda(n)\) to get
\[
 T_n(x)=\Lambda(n)+\sum_{d\mid n,\ d>1}\mu(d)\,C(x/d).
\]
The singular log term is essential. A dyadic unit quotient alone
has \(\Phi_n(r^2)/\Phi_n(r)=\Phi_n(-r)\) since squaring permutes
the primitive roots. Its log satisfies
\[
 \log\Phi_n(-r)-\log\frac{1+e^{-x}}2
 =\frac{x}{2}\left(1-\frac{\varphi(n)}{n}\right)
   +\sum_{d\mid n,\ d>1}\mu(d)\log\cosh\frac{x}{2d}.
\]
This follows by expanding \(\log(1+e^{-x/d})\) into its constant,
linear and log-cosh parts. The remainder is bounded in magnitude by
\((x^2/8)\sum_{d\mid n,d>1}d^{-2}\), since
\(\log\cosh y\le y^2/2\). For a triprime with least prime P the
displayed difference is at most \(3x/(2P)+7x^2/(8P^2)\) in magnitude.

For error bounds on T, use the products for sinh and cosh to write
\[
 C(x)=\sum_{k\ge1}
 \left[\log\left(1+\frac{x^2}{(2k\pi)^2}\right)
 -\log\left(1+\frac{x^2}{((2k-1)\pi)^2}\right)\right].
\]
The differences lie between their linearizations in \(x^2\) and
zero, giving \(-x^2/12\le C(x)\le0\). Summing
\(0\le u-\log(1+u)\le u^2/2\) over all denominators gives
\(|C(x)+x^2/12|\le x^4/180\). Thus
\[
 A_n=\frac{4T_n(1)-T_n(2)}{3},\qquad
 |A_n-\Lambda(n)|\le\sum_{d\mid n,\ d>1}\frac1{27d^4}.
\]
The dyadic identity allows both T values to use just
\(\Phi_n(r),\Phi_n(r^2),\Phi_n(r^4)\) with \(r=e^{-1/n}\).

The [sieved family](proth_cm58wraplogwindow.md) has pairwise
coprime labels and no proper powers. Every nontrivial divisor exceeds
\(B=948967414\), and each occurs for at most one label. Hence
on every subset the sum of absolute errors in bits is bounded by
\[
 \sum_n\frac{|T_n(1)-\Lambda(n)|}{\log2}
 \le \frac1{12B\log2},\qquad
 \sum_n\frac{|A_n-\Lambda(n)|}{\log2}
 \le \frac1{81B^3\log2}.
\]
These follow by the integral bounds for the tails of \(d^{-2}\)
and \(d^{-4}\). The first costs at most 8.707 of the ten available
[decoder units](proth_cm58wrapbitlength.md), each \(2^{-36}\) bits.
The second is below \(2.09\cdot10^{-29}\) bits. Both bounds cover
analytic truncation only. Numerical evaluation has its own error.

## Which information disappears in a short expansion?

Compare the cheap all-root polynomial \(G_n(z)=(1-z^n)/(1-z)\)
to the primitive polynomial. For distinct primes \(P<Q<R\) with
\(n=PQR\), Möbius inversion gives
\[
 \frac{\Phi_n(z)}{G_n(z)}
 =\frac{(1-z^P)(1-z^Q)(1-z^R)}
 {(1-z^{PQ})(1-z^{PR})(1-z^{QR})}.
\]
The two polynomials first differ at degree P, by minus one.
The agreement through degree \(P-1\) survives products, reciprocals
of units and substitutions \(z\mapsto e^{i\theta}z^a\) for positive
integers a. In the open disk, with analytic logs zero at the origin,
\[
 |\log\Phi_n(z)-\log G_n(z)|\le \frac{6|z|^P}{1-|z|^P}.
\]
This follows termwise from the log series. On \(|z|\le\rho<1\)
any weighted log comparison using the same substitutions and total
absolute coefficient mass W has error at most
\(6W\rho^P/(1-\rho^P)\) on replacing the primitive terms by their
all-root counterparts.

For a concrete reduced example \(M=43,\ i=0\),
\[
 n=1+29\cdot3073^2\,2^{43}
  =1833749\cdot2775697\cdot473261293.
\]
The first 1,833,749 coefficients agree. At \(x=1\) the true
T reading is \(5.14\cdot10^{-14}\) bits. Substituting \(G_n\)
is equivalent to keeping only the divisors 1 and n with signs
+1 and −1, giving \((\log n-C(1/n))/\log2\), about 71.03 bits.
For a hypothetical triprime with \(P\ge n^{1/3}/2\) in the target
family, the first difference would occur beyond
\(2^{110730944}\). This is conditional on the factor sizes.
The bounds concern short series and bounded-precision interior
comparisons. They leave open a separate identity near the boundary.

## Replay

* Direct polynomial, gamma, radial, dyadic and error identities
  passed for 127 odd moduli through 255. There were 1,635 unit
  and 333 nonunit norm checks.
* The explicit trial folded conjugate roots and visited 2,107,392
  positions. Each retained pair contributed
  \(\log[(\delta+\sin^2(\pi j/n))/(\delta+\cos^2(\pi j/n))]\)
  with \(\delta=\sinh^2(x/(2n))\). The maximum floating-point error
  relative to an independent divisor calculation was
  \(6.51\cdot10^{-10}\) natural log units. Proth and FLINT agreed.
* On 16 reduced labels with exponent 67, the check with supplied
  factors and 320-bit interval arithmetic gave absolute errors
  summing to \(1.13\cdot10^{-19}\) bits or less at one scale,
  \(2.45\cdot10^{-38}\) or less at two. Explicit root selection
  still takes exponentially many positions at prize size.

The first replay used 0.5457 internal CPU seconds, 1.26 elapsed seconds
and 91,455,488 peak resident bytes. A second replay with an explicit
surrogate check took 0.5001 CPU seconds and gave 100.332 ms for the
roots versus 0.012 ms for Proth. Both ran on one low-priority CPU
thread, offline.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapcyclonorm.py
~~~
