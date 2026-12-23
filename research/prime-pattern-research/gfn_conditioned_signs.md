# Checking persistent deviations with the measured quadratic signs

## Protocol · December 21, 2026

Revisit the [intensity stress](gfn_size_conditioning.md#a-one-sided-test-of-persistent-intensity-changes)
on exactly the same original 3,600,000 sorted 40-bit
survivors. Preserve **every actual quadratic sign**
for progression primes in the 40–44 interval. Keep
the established independent higher-lift model. A
mismatch has zero strike probability. On a match
replace \(p=1/k\) by \(1-(1-p)^a\) with independent
additional thinning of strikes or survivors.

* Before observing any sampled-row sign sums, take
  24,576 iid ranks with replacement by NumPy
  PCG64(202612210531), one uint32 array. Reuse the
  40-bit census and validate its survivor hash.
  Rebuild all progression primes through 44 bits
  in the specified band. Use signed prime masks
  and integer binary weights rounded down at \(2^{40}\).
  Check every sign on the first and last row against
  direct Jacobi and one position for every other row.
  Check a sample of weighted sums by direct enumeration.
  Publish input and output hashes, moments and extrema.
* For \(a=.206,.99,1,1.006533,1.007247,1.01\) test
  whether the mean final survival probability is
  within .000075 of the random-unit forecast at that
  a. Use fixed bets of ±9 for the bounded observations,
  at most \(10^{-5}\) per tail, with a simultaneous
  charge of .00012. Do not change the bets after
  seeing the sample. Charge all sampling risks on
  top of the one-sided model tails.
* For off-diagonal variance use the maximum over
  the admissible minor gcds of the integrated
  \((\gcd(g,k)-1)/k^2\) terms on identical supports.
  Use the old small-g neighbor caps, with a
  totient-divisor sum to compute all weights.
  Require independent reproduction of the variance
  constant. Compare to using 34,912 throughout.
  For positive excess use Freedman, for negative
  excess use Cantelli. Require a one-sided bound
  below .05 at both .99 and 1.007247 after sampling.
  Report the other scenarios even on failure.
  This checks persistence across the two observed
  bands. It does not test the remaining physical
  prime labels. No model-based exclusion, time
  credit or new GPU work. One low-priority thread.

## Measuring the actual signs

Use [the original ascending census](gfn_shift_four.md#inventory-and-the-shared-calculation)
and [sign masks](gfn_progression_marks.py). A 40-bit survivor
is a distinct primitive product D, with base \(B=16D\).
For \(q=1+2^{24}k\), allow a strike if
\((D/q)=(-1)^k\). For this fixed row write
\[
 L_i=-\sum_{q:\ {\rm match}}\log(1-1/k),\quad
 h=-\sum_q\log(1-1/(2k)),\quad S_i(a)=e^{-aL_i}.
\]
These survival probabilities through 44 bits condition
on the specified signs and random higher lifts. With
\(R=2^{40}\), use integer weights \(\lfloor R/k\rfloor\)
on matching positions. Represent each bit plane of
these weights as a packed mask. Intersect with each
row's match mask and count set bits. This gives
\(x_i=\sum_{\rm match}\lfloor R/k\rfloor/R\). Uniformly
\[
 0\le L_i-x_i\le
 \epsilon=\#q/R+\frac{K}{2(K-1)}\sum_q1/k^2
 <5.622\cdot10^{-7},\qquad K=65,548.
\]
Bound all terms beyond the linear one in the log
series by \(1/(2k(k-1))\). Also \(L_i\le2h+\epsilon\)
for every row.

The [replay](gfn_conditioned_signs.py) rebuilt 66,689
prime positions, \(65,548\le k\le1,048,560\).
It used 305 distinct masks including two and verified
157,952 signs directly. The first and last weighted
sums matched direct enumeration. SHA-256 of ascending
k as little-endian uint64, sampled ranks as uint32,
products and weighted sums as uint64, respectively

~~~text
880494a2da0ec1352d5277d38b3173ddb5e3a2fccb90bb4f59093dffea55b717
8174d686619230ddf66b1560836215610f20efbfe7889835adcd66556f089283
547d1cdb850c1477cd386723c708646d76e3a87e7f8efb3e64a44a8cc0b08d6f
6ddbd8ffe2757d373ca3ddd0ac69d13bab97129db1b84c856e71bcb2572a93d9
~~~

Sum, sum of squares, minimum and maximum of \(Rx_i\)

~~~text
2582841567028689 271453962162849093383741083 102970167688 107423392071
~~~

### Bounding the population mean

Write \(\delta_i=x_i-h,\ d=\overline\delta\) and
\(v=\overline{\delta^2}\) on the sample. The observed
d and v are −.000004672311 and .000000249299 to the
digits shown. Put \(s=e^{-ah}\) and \(\eta=.000075\).
The tangent and the second derivative bound for
\(e^{-ax}\) at nonnegative x give
\[
 l=-as d-a\epsilon\le\overline{S_i}-s
 \le-as d+a^2v/2=h_+ .
\]
For either \(m=s\pm\eta\) the empirical mean squared
distance of \(S_i\) from m is at most
\(V_s=2a^2v+2(a\epsilon+\eta)^2\).

Under population mean at most \(s-\eta\), the product
of \(1+9(S_i-(s-\eta))\) over the iid draws has expectation
at most one. For mean at least \(s+\eta\) reverse the
sign of the bet about that endpoint. The factors are
nonnegative on the **entire** possible range
\([e^{-a(2h+\epsilon)},1]\). In the observed sample
the argument added to one has absolute value below .1
by the extrema above. Thus \(\log(1+x)\ge x-x^2/1.8\)
gives lower bounds for the two log products
\[
 24576\left(9(\eta+y)-81 V_s/1.8\right),
 \qquad y=l,\ -h_+ .
\]
All twelve exceeded 15.03, above \(\log 10^5\).
By Markov and a union bound the charge for all twelve
tails is at most .00012 under the sampling law. Each
mean survival estimate is within 270 rows of
\(3,600,000s\). At a=1 that interval contains the
observed 3,271,642. The sample controls the mean
exposure under the lift model, independently of
its agreement with the final labels.

## Integrating the covariance at the measured primes

Write g for the gcd of the two-row minors. The
[conditional lift law](gfn_sign_prefix.md#conditional-law-and-variance)
gives joint strike probability at most
\(\gcd(g,k)/k^2\) on two compatible rows by the Smith
factors \(1,g\) after fixing parity. Otherwise covariance
is zero. Independent thinning of strikes or survivors
can only decrease a positive covariance. In bounding
the predictable variance, drop the alive, compatibility
and future survival multipliers on positive cross terms.
This allows summation over **fixed original row pairs**
before maximizing over g. For each g compute
\[
 W(g)=\sum_q\frac{\gcd(g,k)-1}{k^2}
 =\sum_{d\mid g,\ d>1}\varphi(d)\sum_{q:\ d\mid k}1/k^2.
\]
Round \(1/k^2\) up at \(10^{24}\). With the
[small-g caps](gfn_shift_four.md#supply-beyond-40-bits)
the integrated contribution per row through 15 is at
most .002847469690. For \(g\ge16\) the two supports
coincide. The possible support sizes two through six
give ceilings 84, 229, 374, 363 and 224 including the
row itself, and g at most 153, 95, 76, 44 and 27.
Larger supports cannot reach 16. Within the five
ranges the maxima occur at 120, 90, 60, 42 and 24.
The largest contribution is \(373W(60)\le.002656086447\).
The [independent](gfn_size_conditioning.md#a-one-sided-test-of-persistent-intensity-changes)
prime-researcher calculation agreed on the integer
sum 5503556136405813893836 at scale \(10^{24}\).
Use \(A=.005503556136405813893836\) in place of
\(34912\sum_q1/k^2=.03501451378\) rounded here.

Let M be 3,600,000. The diagonal variance telescopes
separately to at most \((1-S_i(a)^2)/2\) for each
row. Jensen gives total predictable variance at most
\(M[(1-(s-\eta)^2)/2+A]\). For positive excess the
maximum increment is \(Ma/K\) since \(a>1\) in the
tested upper tails. Use the predeclared one-sided
bounds with distance to the closer mean endpoint.

| a | Minimum absolute gap | Variance upper | Using 34,912 | Integrated |
| ---: | ---: | ---: | ---: | ---: |
| .206 | 257,892.57 | 89,589 | .000123 | .000122 |
| .99 | 3,031.85 | 330,440 | .045472 | .034821 |
| 1.006533 | 1,599.69 | 335,140 | .066166 | .030041 |
| 1.007247 | 1,822.85 | 335,343 | .030432 | .011197 |
| 1.01 | 2,683.14 | 336,124 | .000785 | .000209 |

Each final column gives an individual one-sided tail
rounded upward including the .00012 sampling charge.
Both specified tests pass. At a=1.006533 the integrated
sum also moves the bound below .05. This is sensitivity
under an alternative law for a persistent effect.
The observations are retrospective, the thresholds
are related, and the same a beyond 44 bits remains
untested. The sampled uncertainty here is separate
from the campaign budget.

## Cost and next test

The low-priority M4 run took 4.66 CPU / 4.90 wall
seconds with peak RSS 304,955,392 bytes, including
rebuilding the 40-bit census. Independent variance
work used .44 CPU / .47 wall seconds. No new target
prime, full power, GPU or cloud work. Retain
[112,541.954 projected T4-years](gfn_warp_soak.md#repricing-the-campaign)
at .500087958319 modeled success with both proof
paths. At 79–83 the cross term is already tiny.
A larger saving could come from controlling the chance
of losing a prime on an overfull list instead of
charging every overfull list as a complete failure.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_conditioned_signs.py
~~~
