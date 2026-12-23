# Smaller source cutoffs from a finite two-sided sieve

For the [shared-step selection rule](prime_norm_window_sampler_rotate.md)
the three-row, six-million-position design can stop screening at
\(2^{60000000}\). The two-row design can stop at \(2^{62000000}\).
Both remove **12 million bits of cutoff exponent** from their earlier
sufficient schedules. The source still lies far above the measured
range of the explicit generator.

Use the no-hit marks, the original modular prefix comparisons and
the same conditional proof calendar. Both probability columns use
the cutoff in their row. The prior column uses the
[single smooth denominator bound](prime_norm_window_sampler_smooth.md).
The last column combines upper and lower bounds by the first hit
after a smaller cutoff. All entries are rounded down and conditional
on Dirichlet GRH and timely acquisition.

| Trials | Positions per trial | Count modulus | Cutoff exponent | Prior floor | New floor |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 4,194,304 | 6 | 46,000,000 | .49011549 | .50244708 |
| 3 | 7,000,000 | 10 | 54,000,000 | .47935356 | .50079264 |
| 3 | 6,700,000 | 8 | 55,000,000 | .48011112 | .50077459 |
| 3 | 6,000,000 | 8 | 60,000,000 | .48182182 | .50066047 |
| 2 | 67,108,864 | 64 | 62,000,000 | .47127253 | .50338786 |

The finite recursion is an analytical estimate. A screen would
supply the same prefix comparisons, limiting its mark definition
to the displayed cutoff. No prime-hit positions or actual candidate
data enter the [replay](prime_norm_window_sampler_mix.py).

## Interval problem

Fix a prime at slot \(i\) and another position \(j\) as in the
[common-step proof](prime_norm_window_sampler_rotate.md). Freeze
\(x+iy\). On the resulting interval of slopes, position \(j\)
advances by \(m(j-i)\). Let \(M\) be the original wheel modulus
times the possible single prime \(p>W=2^{20}\) in the gap. Every
label under consideration is a unit modulo \(M\). Put
\(V'=\varphi(M)/M\), so \(V/V'\le1+2^{-20}\). All primes of \(M\)
are at most \(2^{26}\).

For exponent \(h\) let \(S(h)\) count the labels avoiding all
eligible hits through \(2^h\) on an interval of length \(J\).
The eligible primes exclude the support of \(M\). Write
\[
 A(h)=\prod_{p\le 2^h,\ p\nmid M}(1-1/p),\qquad
 c=\frac{e^{-\gamma}}{V'\ln 2}.
\]
At each step the progression step is coprime to every eligible
prime through the current cutoff. It may contain larger primes
from previous hits.

Start with budget exponent \(D_*=218999000\). Descending through
a hit at prime \(p\) changes \(D\) to \(D-\log_2p\). A descent
is allowed only for \(D/h\ge2\), hence \(D\ge D_*/2^{12}\)
through twelve levels. Always take \(1\le s=D/h\le80\).
In particular \(h\ln2>463\). The [Rosser–Schoenfeld product
bounds](quadratic_line_radius_strip_square_budget.md) give
\[
 (1-\delta)c/h\le A(h)\le(1+\delta)c/h,\qquad
 \delta=3\cdot10^{-6}.
\]

We bound \(S(h)\) on either side by
\(J A(h)(1+E^+(s))\) and \(J A(h)(1-E^-(s))\), allowing
a uniform additive interval error on each side. The bounds apply
to arbitrarily short intervals. The last section sums the errors.

## Terminal estimates

Use \(E^-=1\) and the following decreasing upper estimates.

| Ratio \(s\) | \(E^+\) |
| --- | ---: |
| \([1,2)\) | \(3.564/s-1\) |
| \([2,4)\) | .782 |
| \([4,8)\) | .105 |
| \([8,80]\) | .002 |

For the first interval, apply the
[Ramanujan square](prime_norm_window_sampler_smooth.md) with all
denominators through \(2^{D/2}\) coprime to \(M\). Its reciprocal
mass is at least \(V'(D/2)\ln2\). For the second interval use
denominators through \(2^h\). For the third and fourth intervals
take \(2^h\)-smooth denominators through \(2^{rh}\), for \(r=2,4\)
respectively. In every case the largest denominator \(R\) is
at most \(2^{D/2}\).

For the smooth cases put \(a=h\ln2\) and use the integrals
\(I_j,J_j\) of the smooth denominator proof. The harmonic mass
before the \(V'\) factor is at least
\[
 a\left(r+\sum_{j=1}^3(-1)^j I_j(r)\right)
 +\gamma\left(1+\sum_{j=1}^3(-1)^jJ_j(r)\right)-.1 .
\]
The second parenthesis is positive. The replay checks the error
\((1/a+4/a^2)8/3+10(4a+1)/a^2+2(4a+1)e^{-a}<.1\)
at the smallest permitted \(a\). Here \(H_x\ge\log x\) holds
also for nonintegral endpoints. For the leading harmonic term
at \(R\), the \(1/R\) error of the nonintegral endpoint fits
within the slack to .1. Dividing the reciprocal estimates by
the product lower bound gives the table.

At the anchor \(h_0=D/80\), use Bonferroni orders 78 and 79.
The full-product probability gap is at most \(17^{79}/79!\)
because the eligible reciprocal prime sum is at most
\(-\ln A(h_0)<17\). The gap is below \(10^{-7}A(h_0)\)
throughout the stated range. Every term uses a distinct integer
through \(2^{79D/80}\). One endpoint unit per term suffices.

## Alternating the bound at each first hit

Write \(S_p(p^-)\) for the number of labels hit at \(p\) and
clear at all smaller eligible primes. Then
\[
 S(h)=S(h_0)-\sum_{2^{h_0}<p\le2^h} S_p(p^-).
\]
The identity partitions all losses by their first hit. Each
summand is a new interval of length within one of \(J/p\).
Its ratio is \(D/\log_2p-1\), in \([1,79]\) when a descent is
allowed. The strict endpoint can be obtained as a left limit
in the cutoff. The original product has the parallel identity
\[
 A(h)=A(h_0)-\sum_{2^{h_0}<p\le2^h} A(p^-)/p
\]
where \(A(p^-)\) denotes the product immediately before \(p\).
Thus the upper error at the parent uses the lower errors of the
children, and conversely. The prime sums here are proof devices.

Use mesh \(m_0=1024\), \(b=80m_0\), \(j=\lfloor m_0 s\rfloor\).
Store decreasing nonnegative \(E_j^\pm\) as integer ceilings in
units \(10^{-7}\). The current upper and lower arrays always
remain available. At \(j=b\) use the anchor. For \(2m_0\le j<b\)
take the smaller of the old error and the new bound
\[
 \frac{(1+\delta)\big(10^{-7} b+
                    \sum_{k=j}^{b-1}E_{k-m_0}^{\mp}\big)
                   +2\delta j E_{j-m_0}^{\mp}}
      {(1-\delta)j}.
\]
To see this, put \(A_k=A(Dm_0/k)\). Extend the positive error
sum to the entire first cell. In cell \(k\) the child has ratio
at least \((k-m_0)/m_0\) and the product mass is
\(A_{k+1}-A_k\). The weights \(e_k=E_{k-m_0}^{\mp}\) are
nonincreasing. In \(\sum e_k(A_{k+1}-A_k)\) all coefficients
except the initial one are nonnegative. Take the upper product
endpoints \((1+\delta)ck/(Dm_0)\) and the lower endpoint at
\(j\). This gives the sum and the \(2\delta j e_j\) correction.
Use the upper anchor for its own error and the lower bound at
\(j\) for the denominator. The recurrence uses integer arithmetic
and rounds each result up. The replay verifies monotonicity after
every pass.

## Charging all clipped intervals

The terminal separated-frequency estimate contributes at most
\((1+2\log R)R^2\) per interval since its reciprocal normalization
is at most one. This and the anchor endpoints fit in
\(C_0 2^D\) with \(C_0=2+2D_*\). At each descent the child
endpoint debit is \(C_i 2^D/p\). The substitution \(J/p\)
for the new interval length adds at most four per prime, since
the upper multiplicative bound is at most 3.564. Sum using
\(\sum 1/p<17\) and at most \(2^D\) primes. Including the
anchor, \(C_{i+1}=20C_i\) suffices. Thus \(C_{12}<2^{90}\).

With \(K=2^{219000000}\), \(T=K/2^{40}\), there are at most
\(K+NT\) frozen intervals. The prime probability is above
\(2^{-24}\). The conditional endpoint contribution is at most
\[
 (1+N2^{-40})2^{D_*+90+40+24-219000000}<2^{-800}.
\]
Use the following mark bound given a different prime slot in
the existing [integer interpolation](prime_norm_window_sampler_rotate.md),
with \(V_-=.04049846092781\) and the final \(E^+\) array.
\[
 c_{\rm mark}=
 \frac{(1+2^{-20})(1+E_j^+)e^{-\gamma}}
 {V_-h\ln2\,(1-1/(2(h\ln2)^2))}+2^{-800}.
\]
The probability calculation charges the walk, finite rank, tape,
arithmetic and execution allowances. It uses the existing 192-bit
interval replay of the chord certificate.

## Controls

The synthetic check verified the first-hit identity and both
small-order anchor brackets on 5,120 binary patterns and pivot
choices. At 144 grid positions direct integration over constant
steps reproduced the integer recurrence exactly. The exploratory
calculations and four replays used 3.15 CPU seconds and 3.56 summed
wall seconds, with peak RSS 84,623,360 bytes. In the first replay
the support chord failed at a trial cutoff below the reported
two-row range. The final replay begins that row at 60 million
and uses only certificates passing all chord checks.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_mix.py
~~~
