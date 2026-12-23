# Charging the actual bit lengths of low-price survivors

## Replication protocol · December 21, 2026

A prime-researcher pilot suggested a 38-year nominal improvement
using a single price prefix. The agent also obtained a confirmation
sample, with its results known before this replication. Reconstruct
its two simultaneous tests by direct primality of the proposed
positions, reverse quadratic reciprocity and an integer calculation
of prefix weights. Check the independent moments and quotas.
Use the existing [sign model](gfn_sign_prefix.md), with harmonic
upper 1.901667 and the simultaneous .3712 prefix floor.

Use the agent's fresh harmonic proposal seed 20261221930 for
262,144 draws and NumPy default_rng(20261221931) for ranks.
Reproduce cutoffs 359 and 365 in that order. Require upper
survival fractions .460 and .450 and weighted mean sign match
fraction at most .515 at both cutoffs. Charge an additional
\(10^{-10}\) to each campaign. Use the 365 cutoff for pricing.
Reject the transfer if any test fails, if the harmonic lower
endpoint 1.655 fails, or if the per-rate saving at the new
protected prices is under 25 years. Use the original inventory,
quotas adjusted solely for the revised score, 79-bit screen,
proof and independent replay. Include the existing incident
allowances and the [verified handoff charges](gfn_transition_budget.md).
Check the adjacent lower quota, rising incident rate, extra
100 ms per export and a deliberately broken two-rank control.
This tests a bound within the existing model and supplies no
new target prime labels.

## Two independent positions for the same input

Let \(s_i=H^{-1}\sum_{q\text{ compatible}}1/k\) be the
fraction of harmonic mass compatible with input i. Here
\(H=\sum_q1/k\) for primes \(q=1+2^{24}k\),
\(256\le k<2^{55}\). The [fresh-lift model](gfn_sign_prefix.md)
gives survival \(\pi_i=\prod_{q\text{ compatible}}(1-1/k)\).
For \(1.655\le H\le1.901667\) the bounds are
\[
 \exp(-1.901667s_i-1/510)\le\pi_i\le f(s_i),
 \qquad f(s)=\exp(-1.655s).
\]
The upper bound on the prefix survival count is needed to
limit how many of its shortest members could fall **outside**
the old packed list.

Draw two independent harmonic positions and use the same
candidate for both. Give zero, one or two compatible signs
proxy scores 1, .237 and .277 respectively. The mean is
\[
 (1-s)^2+2(.237)s(1-s)+.277s^2\ge f(s).
\]
Indeed the quadratic interpolating f at zero and matching
its value and derivative at one half has error
\(f'''(\xi)s(s-1/2)^2/6\le0\) for f minus the quadratic.
With \(c=1.655\) its three Bernstein coefficients are
\(1,(2+c/2)e^{-c/2}-1,1-ce^{-c/2}\). Rounding both
nontrivial coefficients upwards gives the stated bound.
An independent-rank shortcut fails. For two equally likely
rows with exposures 0 and 1 it gives .43775, below the
required .595546, while the correct mean is .6385.

Use the original harmonic sampler with fresh proposals. Each
accepted prime has probability proportional to \(1/k\).
Conditionally on the accepted count, successive primes are
independent with this law. Within each cutoff use 32 uniform
input ranks per consecutive disjoint pair. Average the proxy
over those ranks to give a single observation X per pair.
A second test uses 32 fresh ranks sampled proportionally to
the lower width savings w for each individual position and
takes their mean match fraction Y. Sampling is with replacement
using increasing D within each price prefix. A whole pair
or position, including all its ranks, is one independent unit
within each test. Neither test needs independence from the other.

For upper endpoint u under the null \(E[X]\ge u\), the
product of \(1+.9(u-X)\) has expectation at most one.
Use \(u=.460,.450\) in order. For Y use
\(1+.8(.515-Y)\). All increments x are at least \(-.495\),
so \(\log(1+x)\ge x-x^2\) applies. A lower log sum at least
26 rejects each null at cost \(e^{-26}\). The simultaneous
error includes both prefixes. Applying Jensen with the
weight-normalized sign mean gives
\[
 E\sum_{\text{prefix survivors}}w_i
 \ge \exp(-.515\cdot1.901667-1/510)\sum_i w_i.
\]

## Covering overflow before claiming a width gain

Let \(B=333192839\) be the height ceiling and \(G=1000032\)
its range. With the [original bin notation](gfn_valuation_order.md#price-construction)
each candidate saves at least
\[
 w_i=\max(0,\lfloor G+(Pa_i-16b_i)/r\rfloor)
\]
bits from B. In the 365 prefix let X now count deep survivors
and put \(M=.450\cdot3660605\). Under the sign model
\(E X\le M,\ \operatorname{Var}(X)\le E X\). At most
\((X-n)_++n-T\) of them can be missing from the old packed
list of size T because they precede all higher bins.
Cauchy–Schwarz and monotonicity in mean and variance give
\[
 E(X-n)_+\le (\sqrt{(n-M)^2+M}-(n-M))/2.
\]
Subtract G times this bound and G times the previous expected
shortage from the weighted expectation to get a lower bound
\(W_0\) for the expected sum of saved bits on the list.
This subtraction covers even the most favorable dropped jobs.

At nominal or stressed marginal p for height B and \(q=1-p\),
the extra log hazard for saving w bits is at least
\(uw\), \(u=p/(Bq)\), by convexity. Use the original fill
floor \(f\le E T/n\) for the basic discovery probability.
In the extra term use \(q^T\ge q^n\) and the chord of
\(1-e^{-uW}\) on \(0\le W\le nG\). This gives gross floor
\[
 (1-q^n)f+q^n(1-e^{-unG}) W_0/(nG).
\]
The [first-prime charges](gfn_prefix_recovery.md) apply to
this revised gross value. Pay separately for any later
truncation at the protected handoff budget and for the
single post-screen replacement error. This replaces the
earlier inverse-height gain on the same jobs.

## Replicated sign tests

Of 262,144 harmonic proposals, 10,026 gave prime q. The
one-sided binomial KL exponent against \(1.655/47\) was
34.558601. With the four log tests the extra error budget
used is at most \(2.044\cdot10^{-11}\). Retain the original
upper mass charge. The [replication](gfn_weighted_signs.py)
proved proposed q directly with FLINT and evaluated
\((q/d)\) with d the odd part of D. The prior implementation
applied the base-two filter first and evaluated \((D/q)\).
Both reproduced the same ordered k and rank digests and
all four log values.

| Last price bin | Shallow size | Lower width sum | Paired log floor | Weighted log floor |
| ---: | ---: | ---: | ---: | ---: |
| 359 | 3,576,250 | 2,118,919,049,093 | 92.110363 | 76.437706 |
| 365 | 3,660,605 | 2,149,294,394,204 | 38.945883 | 55.267581 |

At 365 the paired integer sums, with divisor 32,000, are
70,300,875 and 1,003,003,564,717 for the first and second
moments. The sign counts with divisor 32 sum to 160,943
and their squares to 2,664,707. The weighted survival floor
is .3748162814048172, giving at least 805,590,532,479
expected saved bits before overflow and shortages.
The driver also verified 9,072 truncated-list cases and the
wrong-rank control. The corresponding q and input samples
are evidence about the chosen model's means. Physical
primality at the target size remains unknown.

## Matched 50% comparison

Use the primary model and 99% rate case with
\(p=1.781072417990198\cdot79/B\) times the prime-rate factor.
The model draws independent higher logarithms given the exact
Legendre signs. Beyond the screen it requires the inverse-height
prime marginal and the [joint replacement bound](gfn_prime_dependence.md).
Keep all 6,413,294 shallow survivors and the 2,727.500696-year
79-bit screen. Include both execution allowances, all 41 extra
pairs, terminal and slow limits, independent verification and
the 100-year proof reserve. The 365 prefix contains at most
1,647,272.25 expected deep survivors. Overflow bounds are 63.395
and 17.767 jobs rounded up, respectively.

| Quantity | Nominal | 99% rate |
| --- | ---: | ---: |
| Full-test quota | 1,653,705 | 1,670,434 |
| Retry cap | 3,288,910 | 3,322,154 |
| Slow retry cap | 1,056,473 | 1,065,767 |
| Expected missing jobs upper | 2.775605 | 2.810562 |
| Expected saved bits lower | 805,524,360,527 | 805,569,954,794 |
| Score one below | .500087510517 | .500087379317 |
| Net modeled score | .500087720344 | .500087587037 |
| Original six-field total | 109,789.802846 | 110,872.347325 |
| Revised six-field total | **109,747.990470** | **110,830.792307** |

At the same threshold .500087571661 the two quotas decline
by 646 and 642. The model gains precision about the jobs
already selected, with zero measured increase in prime yield.

The [protected phase rates](gfn_transition_budget.md) yield
a nonpositive valuation coefficient. Consequently the whole
packed list is retained with the same adjacent decisions at
the displayed precision, paying the extra lifting risk once.
At the frozen caps the last passing incident increases are
185 and 29 ppm. The next ppm fails in each case.

| Protected pricing | Nominal | 99% rate |
| --- | ---: | ---: |
| Prior years | 101,320.679890 | 102,317.473340 |
| Fractional ceiling, years | 101,282.361015 | 102,279.394840 |
| Both phase prices, years | **101,282.179564** | **102,279.209995** |
| Plus 100 ms per export | 102,429.487272 | 103,438.123890 |
| Time saved | 38.500326 | 38.263345 |
| Reduction | .037998% | .037397% |
| Speedup | 1.000380× | 1.000374× |

The 25-year test passes. Raising the assumed delivery risk
or reducing actual prime density can eliminate this margin.
The [smaller-grid test](gfn_private_prefix.md) regenerates
all sign statistics after deleting some terminal seeds.

## Reproduction

The first command uses the original six-field engine and
the second validates both additional timing receipts.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_weighted_signs.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_weighted_signs.py 319498f0e02b4a078d21b224b3e44ec4 f0152f1858fb42c7935e690e4675e37c
~~~

The two commands used 3.92 CPU / 3.98 wall seconds on a
low-priority Apple M4 core, peak RSS 461,094,912 bytes. The
agent's two sign samples took 1.58 and 1.63 CPU seconds with
peak RSS up to 467,533,824 bytes. No new cloud jobs.





