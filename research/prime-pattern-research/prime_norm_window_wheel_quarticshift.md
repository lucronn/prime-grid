# Joint TF18 survival under one translation of a finite strip

## Protocol · December 20, 2026

Can the common exponent across trial primes generate
materially different shortfall risk from separate random
phases? The [marginal ceiling](prime_norm_window_wheel_quarticwheelcap.md)
does not control that dependence. Use the 317 physical
rows with the actual width caps through bin 53 of the
[nine releases](prime_norm_window_wheel_quarticmargin.md).
Check the nine prefixes within their respective depth
streams, and also the whole strip. Retain every TF17
sieve decision. Give every position the **same** random
translation \(W_0 z\) of its exponent, where
\(W_0=\operatorname{lcm}_{3\le p<2^{17}}(p-1)\).
Take \(z\) uniform modulo the joint residual period
of all primes between TF17 and TF18. This diagnostic
slides the modular sieve masks over fixed candidate
slots. The actual panel corresponds to \(z=0\).
It does not randomize primality or price a search
on longer exponents.

1. Establish the first possible obstruction to a
   product over separate prime-power coordinates of
   \(z\). Compute the two smallest missing base powers
   and test every actual TF18 residual period. Check
   that distinct primes on the same coordinate can
   force both positive and negative dependence.
2. Reproduce the known overall 9,117,194 TF17 and
   8,611,931 TF18 totals including clipping. Include
   the deterministic hits at residual period one in a
   fixed mask. For each remaining prime charge its
   true mean number of strikes conditional on the
   fixed mask, counting overlaps for a lower bound
   on joint survival. For a second moment upper
   bound find the maximum number of raw strikes
   under translation of each finite interval using
   circular arcs. Share the same random variable
   across all primes on a common coordinate.
   Compare the resulting variance-to-mean upper
   bounds with the previous assumption of 100 and
   the mean lower bound with .90 times \(17/18\)
   of the starting population. Require every prefix
   to pass both thresholds for a positive result.
3. Independently enumerate small joint distributions
   on overlapping and disjoint residual periods.
   Check interval endpoints, arbitrary clip widths,
   repeated hits, the constant coordinate and the
   shared-shift variance bound. Require exact integer
   agreement at small size, independent scalar checks
   on actual trial primes and the old actual counts.
   Report any unsuccessful bound before refining it.

The earlier [phase mixture](prime_norm_window_wheel_quarticlifts.md)
studied averaging within a much smaller wheel for the
strike probability of one label. Here the statistic
is the size of a whole translated, filtered queue.
The TF18 labels are known. No new predictive holdout,
no credit toward TF52–60 without a transfer argument,
no GPU, cloud or long powers. Target eight additional
CPU seconds on one low-priority Apple M4 thread.

### Conditional gain over the single-prime model

The support census before evaluating hits found 2,058
moving primes on 1,862 coordinates, with at most five
primes on one coordinate. Check whether each residual
modulus is prime. For each shared prime coordinate,
count pairs of root progressions of different primes
agreeing modulo the gcd of their periods. Charge every
such coincidence as a possible duplicate at any
compatible anchor and bound the greatest possible
upward ratio of joint survival to separate conditional
marginal survival. Compare each multiplier and parity
separately. Report the worst bound even if attained
outside the physical window. A uniform upper gain
below 1% retires within-band coincidence as a source
of a 1% discovery improvement in the conditional
phase model. Compare with an actual short negative
control, check direct CRT intersections and obtain
an independent bound on downward errors. No numerical
extrapolation of the one-band gain to later primes.

## Result

For each fixed multiplier and starting phase modulo
\(W_0\), **none** of the 17,354 compatible pairs of
progressions on shared coordinates can strike together.
The exact joint conditional TF18 survival is at most
the product of the conditional one-prime fractions.
The downward relative error from replacing the product
by the exact value is below .03651%. This result holds
at every phase, including phases well outside the
physical strip. It concerns the ratio at a fixed phase
where the product is positive. A deterministic strike
gives zero survival in both calculations.

For the common translation of the whole physical strip,
all nine stream prefixes pass the .90 mean and 100
variance-to-mean requirements in this band. The
weakest certified relative mean is .99926156 to the
shown precision. The largest variance-to-mean upper
bound on a prefix is 2.490. The test uses TF18 and
provides no such certificate at TF52–60.

### Why a shared phase decomposes

Use the smallest even period
\(D_p=2\operatorname{ord}_p(4)\) and
\(d_p=\gcd(W_0,D_p),\ m_p=D_p/d_p\).
Both \(D_p\) and \(\operatorname{ord}_p(-2)\)
divide \(p-1\). The even period is the latter
order with parity imposed. An orbit hit at offset
\(h\bmod D_p\) can strike offset \(j\) under
\(W_0z\) precisely when \(j=h\bmod d_p\), in
which case it determines a single residue of
\(z\bmod m_p\). This follows by dividing the
linear congruence by \(d_p\) and inverting the
remaining coefficient. It works even when
\(d_p\) and \(m_p\) share a prime.

A prime \(\ell\mid m_p\) requires
\(\ell^{1+\nu_\ell(W_0)}\mid p-1\).
The two smallest such powers on distinct bases
are \(61^2=3721\) and 3833. Their product is
14,262,593. Thus every period dividing \(p-1\)
below that product has at most one outside prime
base. This is a sufficient threshold, with no
assertion that the product plus one is prime.

Of the 10,749 primes between TF17 and TF18, 8,691
had \(m_p=1\). All 2,058 other residual moduli were
themselves prime. They used 1,862 distinct coordinates
of \(z\), 166 of them shared by multiple primes.
The smallest residual prime was 37 and the largest
group had five primes. Conditional on the starting
offset, the groups are independent by CRT. The same
is true of the **entire hit masks across all rows**
on different coordinates. It need not hold for
different labels on the same coordinate.

### Testing for simultaneous strikes

Let the primes \(p,q\) share \(\ell=m_p=m_q\).
Two hits \(h,k\) for the same row are jointly
compatible with some anchor if and only if
\(h=k\bmod\gcd(d_p,d_q)\). On such an anchor
the two prescribed coordinates of \(z\) coincide
if and only if
\[
 h=k\bmod\gcd(D_p,D_q),\qquad
 \gcd(D_p,D_q)=\ell\gcd(d_p,d_q).
\]
Indeed one needs a common solution to the two
period congruences and the anchor modulo \(W_0\).
The generalized CRT requires and suffices with
these three pairwise agreements.

For example \(p=132233,q=198349,v=16\) have
offsets 3278 and 1534. They agree modulo two and
differ modulo 33058. The two tests therefore compete
for different values of the same outside coordinate.
The [paired replay](prime_norm_window_wheel_quarticshift.py)
found 17,354 compatible pairs and zero coincident
pairs, and the [expanded replay](prime_norm_window_wheel_quarticshiftdual.md)
checked these again using explicit common solutions
as well as scalar scans of all the shared periods.

For fixed \(j,v\) let \(u_p\) be the fraction of
\(z\) striking at \(p\). With no coincident pairs
the conditional survival for a group of \(g\) primes
is \(J=1-\sum_p u_p\), while the marginal product
is \(P=\prod_p(1-u_p)\). At fixed parity there are
at most four roots since the orbit of four visits
each element once. Thus \(J\ge1-4g/\ell>0\).
The second Bonferroni bound gives
\[
 0\le\log(P/J)\le\frac{\sum_{p<q}u_pu_q}{1-4g/\ell}.
\]
Every eligible pair of hits costs at most
\(1/(\ell(\ell-4g))\). The sum over **all** compatible
pairs for a given multiplier and parity, including
those belonging to mutually exclusive anchors, is
a uniform upper bound. Taking the largest and converting
from log space gives at most .000365011 relative
downward change. In particular there is no upward
gain to price. If coincidences were present one
could remove duplicate atoms after their first use,
at a log cost of at most \(1/(\ell-4)\) each for
the increase in the marginal product.

### Remaining population on the translated interval

Remove the initial TF17 eliminations and all deterministic
TF18 strikes first. Write \(F\) for the number left.
For a moving prime let \(H_p\) be the number of its
hits on those \(F\) positions. Its expectation is the
sum, over its listed orbit hits \(h\), of the counts
of positions in that row at \(h\bmod d_p\), divided
by \(m_p\). Grouping positions into histograms makes
this cheap at \(d_p\le64\). Larger divisors use
strided bit tests directly. The [native driver](prime_norm_window_wheel_quarticshift.c)
restarts each stream on its actual boundary.

For a raw interval \([a,b)\), the number of hits of
a progression under shift \(r\) modulo \(D_p\) is
\(\lfloor(b-a)/D_p\rfloor\) plus one if \(r\) is
in the circular interval of length
\((b-a)\bmod D_p\) ending at \(h-a\), inclusive.
Keep only multiples of \(d_p\). A sweep over sorted
arc endpoints, processing departures before arrivals,
maximizes the sum over rows, including all width
clips, for one common translation. The result \(K_p\)
bounds \(H_p\) even after masking. Put
\[
 H_\ell=\sum_{m_p=\ell}H_p,\quad
 K_\ell=\sum_{m_p=\ell}K_p,\quad
 \mu_\ell=E H_\ell .
\]
The random variables \(H_\ell\) are independent.
For the final number \(S\) surviving the union,
\[
 E S\ge L=F-\sum_\ell\mu_\ell,\qquad
 \operatorname{Var} S\le V=\sum_\ell K_\ell\mu_\ell .
\]
For the second inequality, Efron–Stein bounds the
variance by the sum of expected conditional variances
when resampling one coordinate. Holding the rest fixed,
omitting that coordinate gives a constant whose difference
from \(S\) is between zero and \(H_\ell\). Its mean
square dominates the conditional variance and is at
most \(K_\ell E H_\ell\) after averaging. This allows
arbitrary overlapping hits across the translated strip.
Each mean charge is rounded up to the next billionth
before computing both bounds.

| Stream bins | TF17 | Fixed-mask survivors | Actual TF18 | Joint mean floor | Upper \(V/L\) rounded up |
|---|---:|---:|---:|---:|---:|
| 1 | 186,255 | 177,695 | 175,814 | 175,777 | .196 |
| 2–3 | 369,731 | 352,989 | 349,291 | 349,181 | .310 |
| 4–7 | 732,435 | 699,420 | 691,940 | 691,875 | .515 |
| 4–14 | 1,991,326 | 1,901,434 | 1,881,150 | 1,880,928 | 1.175 |
| 4–25 | 3,918,123 | 3,741,095 | 3,701,088 | 3,700,748 | 2.146 |
| 26–35 | 1,700,771 | 1,624,012 | 1,606,616 | 1,606,500 | 1.016 |
| 26–43 | 3,024,456 | 2,887,892 | 2,856,842 | 2,856,751 | 1.682 |
| 26–49 | 4,000,623 | 3,819,990 | 3,778,862 | 3,778,800 | 2.171 |
| 26–53 | 4,643,085 | 4,433,431 | 4,385,738 | 4,385,626 | 2.490 |
| All | 9,117,194 | 8,705,210 | 8,611,931 | 8,611,334 | 4.745 |

After the primary checks, Bernstein on the independent
\(H_\ell\) gives a lower-tail bound
\(\exp(-t^2/(2(V+t\max_\ell K_\ell/3)))\)
at \(S\le L-t\). Indeed a shortfall requires the sum
of the \(H_\ell\) to exceed its own mean by at least
\(t\). Taking a union over all ten counts, using
the printed integer floors and rounding \(V/L\) up
in the replay, gives less than \(4.63\cdot10^{-9}\)
for any count below .99 times \(17/18\) of TF17.
At .995 the upper bound is .003906. These probabilities
are over the common translation only. At the real
origin the counts in the fourth column are known.

### Checks, price and replay

All 408 circular maxima agreed with direct enumeration.
Of 200 small joint distributions, 70 had greater
mean survival than the individual product, 97 had
less and 33 were equal. Every exact group product,
mean lower bound and variance inequality passed.
The first syntax check caught an unused timer, now
used for the native timing. The first integrated run
stopped at the previous driver's statistics line.
After handling that record the complete run reproduced
both pre-existing totals. The initial native scan took
2.753 CPU seconds with 43 independent full scalar
periods in the successful run. The final driver
also checks all shared periods.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticshift.py
~~~

The support census, two integrated runs using the
known even widths and a small post-check of both
panels' tails used 8.10 CPU and 8.79 wall seconds,
peak RSS 72,695,808 bytes. This exceeded the target
by .10 CPU seconds. The command regenerates the widths.
No GPU, cloud or new candidate labels. Keep the
[updated schedule](prime_norm_window_wheel_quarticdual.md)
at 304,639.45 modeled years including independent
verification. The next question is how much of the
argument survives at deeper prime bands once a single
period can involve several outside coordinates.

After adding the second sign mode, the original mode
was rerun at 404 scalar checks. It reproduced all
counts, the pair comparisons, the three tail estimates
and the ten dispersion bounds. This regression used
4.29 CPU and 4.66 wall seconds on the M4. The combined
original-mode total is 12.39 CPU and 13.45 wall
seconds, peak RSS 72,695,808 bytes.
