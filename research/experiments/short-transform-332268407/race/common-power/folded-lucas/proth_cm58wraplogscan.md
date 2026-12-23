# Locating an isolated prime from one residue and a Gaussian scan

The [finite heat transform](proth_cm58wraplogflow.md) uses a
different residue for each position. All positions can instead
share a single residue. A short Möbius correction and a scan in
logarithmic size recover the first prime under a spacing condition.
The [replay](proth_cm58wraplogscan.py) recovered the first prime
on each of three small lists with both settings. It also evaluated
the correction on the first 262,144 actual candidates.

| Width σ | Required multiplier ratio | Complex samples | Modeled recovery floor | Bound on index error |
|---|---:|---:|---:|---:|
| 1/21 | 1.78 | 2,305 | 53.6474% | 0.01191 |
| 1/64 | 1.21 | 7,041 | 78.9248% | 0.00323 |

The percentages assume accurate samples and the previous density
model. They give no wall-clock forecast. The first setting uses
\(2305\cdot2^{332192807}\) character evaluations, a factor
of 116,458 fewer than one transform on the wide residue group.
The remaining cost is exponential. On the three reduced lists
the first setting took about 200 ms, and direct Proth tests
through the first successes took about 0.0042 ms.

## What the finite transform omits

Set \(M=332192807,\ Q=2^M,\ D=3Q,\ a=1+2Q,\ Z=2^{28}\).
Write \(n_i=a+iD,\ x_i=n_i/D,\ y_i=\log x_i\). All logs here
are natural. In the formal algebra with basis \([d][e]=[de]\)
put
\[
 A=\sum_{(d,6)=1}[d],\quad A_D=\sum_{d<D,\ (d,6)=1}[d],
 \quad U=A-A_D,\quad b_i=[n_i]\log A_D.
\]
As in the [Dirichlet logarithm](proth_cm58wraplogtrace.md),
\([n]\log A\) is \(1/e\) on prime powers \(p^e\) for \(p>3\),
and zero elsewhere. The first Z candidates cannot be proper
prime powers. They are 2 modulo 3, so an exponent would have to
be odd. An odd power equal to 1 modulo Q forces the base to be
1 modulo Q, making its cube too large.

On these positions \(n_i<D^2\). In
\(\log A_D=\log A-\sum_{j\ge1}(UA^{-1})^j/j\) only the first
omitted term can contribute. The inverse coefficients on units
are the Möbius function. Since \(\lfloor n_i/D\rfloor=i\),
\[
 \boxed{\quad b_i+c_i=[n_i\text{ prime}],\qquad
 c_i=\sum_{d\mid n_i,\ d\le i}\mu(d).\quad}
\]
All corrections can be generated with small integers. Each
squarefree \(d<Z\) coprime to six contributes at
\(i\equiv-(2+2^{-M})/3\bmod d\) starting at \(i\ge d\).
The special case \(d=1\) contributes at every positive index.
This takes \(O(Z\log Z)\) additions or fewer, plus one modular
root per d. In particular the correction is independent of the
frequency and of any unknown large factor. The full correction
was unnecessary for the small replays.

## Fourier readout

Let \(L=56,\ s_h=2+2\pi ih/L\), and use one residue coefficient
on the unit group modulo D:
\[
 F_h=\frac{D^{s_h}}Q\sum_{\chi\bmod D}\overline{\chi(a)}
          \log\left(\sum_{d<D,\ (d,6)=1}\chi(d)d^{-s_h}\right)
     =\sum_{i\ge0} b_i x_i^{-s_h}.
\]
The norm off the identity is at most \(\pi^2/9-1<0.1\), so
the principal logarithm gives the absolutely convergent expansion.
The implementation uses two sign axes, modulo 3 and 4, and
the exponent of 5 on the remaining cyclic axis. The desired
coefficient is at (1,0,0) in these coordinates. One signed
mean suffices after the forward FFT.

Let \(G(v)=\exp(-v^2/(2\sigma^2))\). At grid points \(u=j\sigma\)
starting at \(-1-\sigma\), compute
\[
 R(u)=e^{2u}\left[
 \frac{\sigma\sqrt{2\pi}}{L}
   \sum_{h=-H}^H e^{-(2\pi\sigma h/L)^2/2}e^{2\pi ihu/L}F_h
 +\sum_{i<Z} c_i x_i^{-2}G(u-y_i)\right].
\]
Here \(H=2304\) or 7040 and \(F_{-h}=\overline{F_h}\).
All grid points share the same samples. The replay folds h
modulo \(L/\sigma\) before one small inverse FFT.

At the first \(u\ge-1\) with \(R(u)\ge1/2\), estimate
\[
 \widehat y=u-\sigma/2+\sigma\left(
           \log(R(u)/R(u-\sigma))-2\sigma\right),\qquad
 \widehat i=\operatorname{round}(\exp(\widehat y)-a/D).
\]
The ratio is exact for a single Gaussian. A proposed label
still requires a base-three Proth proof and an independent check.

## Uniform error before the crossing

Write \(r=5/4,\ r_0=33/32\). For \(v>1\) set
\(\alpha=\zeta(v)(1-2^{-v})(1-3^{-v})\) and
\(V=(D-6)^{1-v}/(3(v-1))\).
The [projected tail estimate](proth_cm58wraplogflow.md) at time
zero gives
\[
 \sum_i |b_i| x_i^{-v}
 \le (3/2)^v+\zeta(v)\left(1+\frac{\alpha}{1-\alpha V}\right).
\]
Indeed the infinite logarithm contributes at most
\((3/2)^v+\zeta(v)\). In each term \((UA^{-1})^j/j\)
fix all factors except one copy of U. The remaining factor is in
one residue modulo D and exceeds D, giving a scaled norm at most
\(\zeta(v)\). The other factors cost at most \(V^{j-1}\alpha^j\).
The resulting bounds are below 8 at 2, 32 at r and 512 at
\(r_0\) for the actual modulus. Replacing the first Z coefficients
by prime indicators keeps the r norm below 40.

Suppose the first prime has \(y_*\le\log Z-12\sigma\) and every
later prime in the list has \(y_i\ge y_*+12\sigma\). Use
\(-1-\sigma\le u\le y_*+\sigma/2\). Poisson summation extends
the Fourier part to the periodic sum of G. Bound the error in
\(R(u)\) relative to the single term \(e^{2(u-y_*)}G(u-y_*)\)
in **absolute** units as follows.

* All other central terms, including indices beyond the list,
  have \(y_i-u\ge11.5\sigma\). Their total magnitude is at most
  \(40 Z^r e^{-11.5^2/2}\).
* For copies centered at \(u+jL,\ j\ge1\), consider
  \(y_i-u\ge L-1\). Their Gaussian sum at any point is below
  two by spacing. Their weighted total is at most
  \(1024 Z^{r_0}e^{-(2-r_0)(L-1)}\).
  Outside this range every such copy is at distance at least one.
  All negative copies are also at distance at least one since
  \(y_i\ge\log(2/3)\) and \(u<20\). The remaining images contribute
  below \(320 Z^2 e^{-1/(2\sigma^2)}\) by the spacing and the norm at 2.
* The discarded Fourier tail, bounded by the integral beyond H,
  contributes below \(80 Z^2 e^{-(2\pi\sigma H/L)^2/2}\).
  Require absolute errors at most \(2^{-100}\) per **scaled** \(F_h\).
  The sum of absolute Fourier weights is less than two. Allow
  another \(2Z^2 2^{-100}\) for correction and readout errors.

Together these give \(\epsilon<2^{-37}\). This entails absolute
accuracy about \(2^{-2M-104}\) in the unscaled character mean.
The binary64 implementation serves only as a reduced experiment.

Before \(y_*-2\sigma\) the single peak is below half by
more than the error. At the nearest grid point to \(y_*\) it
exceeds \(e^{-1/8-\sigma}\). Thus the first crossing lies between
\(y_*-2\sigma\) and \(y_*+\sigma/2\). Both participating true
values exceed \(B=e^{-4.5-6\sigma}>0.008\). The error in
\(\widehat y\) is bounded by \(2\sigma\epsilon/(B-\epsilon)\).
Multiplying the resulting relative error in x by Z gives the
index bounds above.

The [original supply model](proth_cm58wraplogroot.md) uses marginal
bounds of \(149\cdot10^{-9}\) and \(151\cdot10^{-9}\) on its
specified sets and bounds on joint events through order thirteen.
For a multiplier ratio g, allow the first index only in complete
32,768-slot blocks ending by \(Z/g\). For block b numbered from
one, exclude other primes through block \(\lceil gb\rceil\).
This guarantees both log gaps because \(x_i\in(i,i+1)\) and
\(\log g>12\sigma\). Summing the same disjoint first-prime
bounds used 13,089,921 and 19,255,907 clean first positions
respectively. The assumptions apply to the original mask before
the [later exclusions](proth_cm58wraplogarchive.md).

## Can direct sampling replace the character sum?

I tested smoothing first, then sampling characters on the positive
infinite logarithm with its principal term supplied exactly.
This grants an ideal, unperiodized Gaussian at a chosen u.
For the real part of this estimator, independent sampling with
replacement requires **more than \(2^{332192771}\) draws** to
attain root mean square error below one. This bound pertains to
the positive series. The signed coefficients of the finite
transform and structured deterministic quadrature have different
error behavior.

Set \(X=De^u,\ C=\sigma X/\log X\) and
\(w(t)=(X/t)^2G(\log(t/X))\). Let \(B_v\) sum \(w(p^j)/j\)
over prime powers congruent to v modulo D for each unit v.
For \(u\in[-1-\sigma,\log Z-11.5\sigma]\),
\[
 \sum_v B_v\le2.52C,\qquad
 \sum_v B_v^2\ge\sum_{p>3}w(p)^2\ge1.77C,
 \qquad 2^{-34}<C/Q<0.097.
\]
To verify the prime sums let \(l=\log X\). On \([X/e,eX]\),
\(\lvert\pi(t)-t/l\rvert\le7X/l^2\) by the explicit prime
counting inequalities. For \(j=1,2\), the endpoint values
plus total variation of \(w^j\) are at most
\(2e^{2j\sigma^2}<2.02\) by unimodality. Partial summation
therefore incurs less than \(50X/l^2\) error. Proper powers in
the interval number at most \(\sqrt{eX}\log_2(eX)\). Below the
interval, bound all integers by the weight at \(X/e\). Above it
use the decreasing integral plus the endpoint. In log coordinates
the upper integrand is \(X e^{-(2j-1)y-jy^2/(2\sigma^2)}\)
for \(y\ge1\). All tails and the proper powers together cost
less than \(2^{-80}C\). The complete integral divided by \(lC\)
is \(\sqrt{2\pi/j}\exp((2j-1)^2\sigma^2/(2j))\).
[Dusart, Theorem 6.9 (6.6)](https://arxiv.org/pdf/1002.0442#page=9)

For uniform \(\chi\), write \(R_\chi=\Re\sum_v B_v\chi(v/a)\).
Orthogonality gives \(\mathbb E R_\chi=B_a\) and
\(\mathbb E R_\chi^2\ge\sum_v B_v^2/2\), since the inverse cross
terms are nonnegative. Let \(S=\sum B_v\). When the principal
term is given, the variance of a scaled nonprincipal draw is
\[
 (1-1/Q)(\mathbb E R_\chi^2-S^2/Q)-(B_a-S/Q)^2.
\]
The quantity in parentheses exceeds \(0.26C\). The mean
correction is below \(0.001C\) since \(B_a<8Z^2\). The variance
exceeds \(C/4>Q/2^{36}\). This is a limitation on mean square
accuracy of the specified estimator.

## Measurements

Each reduced group used \(2^{m-2}\) labels. All six estimates
rounded to the correct first index. Direct FLINT labels checked
the Gaussian shape across the interior of the scan. Each direct
time uses the median of nine blocks of 200 searches.

| m | Labels | First index | Scan ms, 1/21 | Scan ms, 1/64 | Direct ms, first run |
|---:|---:|---:|---:|---:|---:|
| 7 | 32 | 0 | 14.610 | 33.005 | 0.000335 |
| 9 | 128 | 7 | 38.748 | 115.067 | 0.001970 |
| 11 | 512 | 6 | 147.109 | 449.222 | 0.001925 |

At m=9 the first two multipliers are 23 and 26, closer than the
guaranteed separation for either setting. The coarser estimate
was 7.001299. Without the correction it rounded to 29.

In a separate check all prime powers through \(Xe^{16\sigma}\)
supplied the positive series near each first peak. For m=11
at width 1/21 the true value was 1.00244. The root mean square
error of 32 draws was 1.94739 from the exact empirical population
and 1.98164 in 4,096 trials. In 2,468 trials the measured value
exceeded half.

At the real M, two independent small-cofactor calculations agreed
entry by entry on the first 262,144 corrections. Of these 110,380
were nonzero, from −10 through 14. Their little-endian signed
32-bit SHA-256 was
~~~text
a0b52b940cb2065f05a6c3a8607d878ab25b459d993f93ee7a1edca3078b89da
~~~
The first calculation used 0.150 CPU seconds. The entire replay
used one low-priority CPU thread, with no GPU work.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogscan.py
~~~
