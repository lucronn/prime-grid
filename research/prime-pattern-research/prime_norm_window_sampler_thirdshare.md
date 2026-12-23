# A larger observable share of the third band

On the original [768-segment draw](prime_norm_window_sampler_meter.md)
with one common initial intercept, allow the
[early forecast information](prime_norm_window_sampler_forecast.md)
with 100,000 leading and trailing intercept bits in total. This
includes all displacements and wraps, the three other coefficients,
the early residues and the record of first strikes through \(2^{32}\).
For each separate extension below, the chance of returning a prime
in two proposals has the stated unconditional upper bound.

| Additional observations | Two-proposal ceiling |
| --- | ---: |
| First strike or blank through \(2^{40}\) on 88,000 adaptive slots | .025818 |
| Same on 100,000 adaptive slots | .049364 |
| Same on 120,000 adaptive slots | .429665 |
| Full strikes at up to 106,000 adaptive slots per prime through \(2^{40}\) | .416357 |
| Full strikes on **every survivor** at 14,500,000 adaptive prime coordinates | .356034 |

In the last row the selector chooses distinct primes in
\((2^{32},2^{40}]\), seeing each whole answer before choosing
the next prime. The complete interval through 4,613,734,400
contains 14,348,181 additional primes. In particular the bound
allows the anonymous occupancy bitmap at this intermediate cutoff.
The anonymous bitmap at \(2^{40}\) on every survivor remains open.
The other rows use the [adaptive continuation rules](prime_norm_window_sampler_afterhit.md),
including binary feedback on failed proposals.

## Euler mass and a different tangent on every interval

Retain the previous record proof and its conditioning conventions.
Write \(W=2^{20}, P=2^{24}, Z=2^{32}, S=768, w=16384, N=Sw\)
and \(t_p=\log_2p\). The true compensator is bounded using
\(3r-2r^2\le(3-4v)r+2v^2\) at the fraction \(r\) of live roots.
The new \(v\) is constant on each interval
\(I=(Z/(k+1),Z/k]\), \(1\le k\le255\).

Use the exact prime moments and quartic Chebyshev enclosure
of the [forecast replay](prime_norm_window_sampler_forecast.py).
Extend the reciprocal-mass calculation to \(k=4095\) and visit
the intervals in ascending prime order. Put \(n=\pi(I)\),
\(R=\sum_I1/p\) and \(A_p=\prod_{W<l<p}(1-1/l)\) over primes.
The negative log survival change over a slice with lower endpoint
\(x\) is between \(R\) and \(R(1+1/(x-1))\). Accumulate both
endpoints, writing \(U\) for an upper bound on survival entering
a slice, \(L\) for a lower bound leaving it and \(D\) for the
upper log change. Total survival from \(W\) through \(Z\) lies
in \((.62499,.62515)\).

Under weights proportional to \(1/p\) on a slice, \(A_p\)
decreases and \(t_p\) increases. Their covariance is nonpositive.
The weighted mean of \(t_p\) is at most \(\log_2(n/R)\) by
concavity, and \(\sum_I A_p/p\) telescopes. Thus
\[
   B_1=N\sum_I t_p A_p/p
       \le NU(1-e^{-D})\log_2(n/R)=:b_1 .
\]
For the pair correction, \(z^2\log_2(1/z)\) is increasing and
convex on the reciprocal range. Jensen gives
\[
   B_2=\binom w2 S^2\sum_I t_p A_p^2/p^2
       \ge \binom w2 S^2 L^2 R^2\log_2(n/R)/n=:b_2 .
\]
Use the lower reciprocal endpoint in both expressions. For
\(B_3\) use \(b_3=N^3 U^3(\max t_p)\sum_I p^{-3}/6\), using
the interval endpoint and the chord for the cube. Similarly
bound \(B_2\) above for the variance. With
\(\Theta\) the upper bound on \(\sum_I t_p\) from concavity of
the log at the ordinary mean prime, set
\[
       b=b_1-b_2+b_3,\qquad v=b/\Theta.
\]
The replay verifies \(0<v<3/4\). The contribution to the
mean before flat-segment and repeated-index adjustments is at
most \((3-4v)b+2v^2\Theta\). In all the following moments use
\(c_p=t_p(3-4v)\).

## Two changes to the collision variance

For different collision primes retain both earlier survival
conditions on a repeated index across two tuples of size \(r\),
where \(r=2,3\). Freeze the translations and wrap boxes for the
four-coefficient complete-residue comparison. At each earlier
prime \(l\), let \(\chi_l\) count repeated-index pairs whose two
roots agree. A repeated-index pair having different roots cannot
be hit simultaneously. Distinct indices have joint hit probability
\(1/l^2\). Thus with \(m\le6\) survival conditions the Bonferroni
upper bound is
\[
 1-m/l+\binom m2/l^2+\chi_l/l .
\]
Relative to \((1-1/l)^m\), this costs at most
\(\exp(22/l^3+1.001\chi_l/l)\). The two collision conditions
retain their original complete-residue probabilities even with
the translations fixed. At the smaller collision prime drop the
other survival conditions as before. This gives the previous
\(1+4/P\) multiplier times a new factor \(e^{1.001X}\), with
\(X=\sum_l\chi_l/l\). The same order-200 Bonferroni comparison
from the forecast covers the finite cells.

Now average over the actual boxes, translations and independent
uniform tuples. There are at most \(r\) repeated-index pairs, so
\(X\le1.5\). Across the \(r^2\) possible pairs the identical-slot
probability is \(1/N\). Different segments with matching index
cost at most \(1/w\) in frequency and have mean agreement
probability at most \(1/l+1/K+\lambda\) by the segment walk
covariance bound. Since the reciprocal mass is under .5,
\[
 \mathbb E e^{1.001X}\le1+2.33\,\mathbb E X
 \le 1+2.33r^2\left(\frac{.5}N+\frac{1/W+\lambda}{w}\right).
\]
This uses the endpoint chord for the exponential.

For the same collision prime, write \(Y_s\le3\) for the clipped
segment count at a fixed residue, as in the forecast. With
\(D_{sj}=\binom{Y_s}j,\ j=1,2,3\), the Vandermonde bound gives
\(u_j=\binom wj(1/p+1/K)^j\ge\mathbb E D_{sj}\).
For consecutive chosen segments of orders \(i,j\) the walk
sandwich has operator norm at most
\[
       \sqrt{u_i u_j}+3\lambda
       \le\sqrt{(u_i+3\lambda)(u_j+3\lambda)} .
\]
The outer factors cost at most \(\sqrt{u_j}\) at either end.
Expand \(\prod_s(1+\sum_{j=1}^3D_{sj}z^j)\) and take expectations.
The resulting factorial moments are bounded coefficientwise by
\(\exp(S\sum_{j=1}^3(u_j+3\lambda)z^j)\).
Use its orders two through five in the original diagonal bound.

The new pre-continuation constants are 215,975,815 for the mean,
61,900 for the standard deviation, and 585 for the mean repeated
triple correction. The missed-square variance is at most
2,845,000,000 by summing \(Nt_p^2/p\). The centered reference
variance is at most 2,224,000,000 by maximizing
\(t_p^2r(1-r)(1-2r)^2\) over \(r\le N/p\). The first maximum
occurs at \((1-1/\sqrt2)/2\).

## Continuation and checks

Apply the [stopped continuation bound](prime_norm_window_sampler_afterhit.md)
with those constants. Replace the two-sided product ratio at
32 by the newly enclosed survival times \(V_\pm\), keeping the
original Rosser–Schoenfeld bounds at the later endpoint. Use
\(2+1/(1-120000/Z)\) for the charge multiplier. The per-slot
charges are at most 21.525346 for a first report and 24.330227
for complete reports. In thousands of bits use \((e,h,d,u)\)
equal to \((55,50,190,105),(45,35,180,60),(30,10,140,10)\)
for the three first-strike rows, and the third setting for
the complete per-prime row.

For the all-survivor case cap the live count at 7,900,000.
Its expectation is below \(.62568N\) and its variance below
\(.251N\) by within-segment occupancy and the walk norm. Charge
overflow once by Cantelli, below .004275. Truncate the reference
policy on the same condition. At a fresh chosen prime the whole
answer specifies either one distinct root or a blank. Conditional
mean cost is at most \(3t_p r\), with \(r\le7900000/p\).
Since \(t_p/p\) decreases, use the total allowance
\[
       A=3\cdot7900000\cdot14500000\cdot32/Z .
\]
Add \(40A/3\) to the missed-square variance and \(40A\) to the
centered variance, use jump 40 in the exponential bound, and take
\((e,h,d,u)=(30,10,150,15)\) in thousands. The fixed loss in
the original continuation already charges the counter wraps,
movement tape and flat-segment exceptions.

The [160-bit replay](prime_norm_window_sampler_thirdshare.py)
checked the two weighted mean bounds on 1,013 miniature prime
sets and counted the additional interval by the integer quotient
recurrence. One low-priority run used 2.49 CPU seconds, 2.58
elapsed and 117,587,968 bytes peak RSS.
