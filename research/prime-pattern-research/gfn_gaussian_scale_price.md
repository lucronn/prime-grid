# Spending scale slack on the odd witnesses

## Protocol before calibrated delivery · December 21, 2026

The [screened scale grid](gfn_gaussian_scale_screen.md)
has a large margin in \(F/G^m\). A prime-researcher
suggested allowing some loss of p-adic order at the
odd scale primes, using the [earlier companion
idea](gfn_phi6.md). Set \(e_p\) minimal with
\(p^{e_p}\ge2^{24}\), \(W=\prod p^{e_p}\),
\(R=\prod p^{e_p-1}\), over odd p dividing D.
Check that \(W\mid F\) and \(F>4R^3G^m\) for the
whole grid. Use a shared power and one order test
per p with an alternate witness path. Require
deterministic equivalence with fallback. Check the
pilot prime with a failed ordinary witness and exact
small cases at m=8, \(18\le a\le22\), \(0<b<a\),
primitive odd squarefree norms, D=5,7,25,35, powers
at least 25, least h satisfying the new margin.
Require FLINT equality. Deliberately lower the
p-order of passing witnesses by powering on true
primes, and verify recovery. No exclusion on a
failed odd witness alone.

* Price the two fixed lists of 1,570,382 and
  1,586,320 jobs at the nominal and .99 density
  assumptions. Require matching or exceeding the
  [previous scores](gfn_joint_exposure.md#repricing-at-a-slower-measured-control)
  .500088250031 and .500088407582 before reporting
  any conditional saving. Assume the same marginal
  prime heuristic, post-screen fresh lifts followed
  by independent thinning, conditional uniform odd
  components for three on the first true prime, and
  the existing [incident law](gfn_prefix_recovery.md#incident-and-retry-bounds).
  Charge failure of any odd test on that prime in full.
  Ignore potential fallback success when scoring.
  Use supply debits .000036 and .000040 from the
  preceding bounds. Keep the old residual allowances.
* An exploratory capacity check gave retry caps
  3,128,327 and 3,160,000 and full-list incident
  risks below .000032. Verify with the existing
  non-phase-specific MASS rule and 5,000 extra starts
  at both endpoints. Transfer the old tariff for
  setup, checks, terminal work, replay, recovery,
  audits and proof. Charge 65,536 additional mixed
  steps per job for tail operations and gcd checks,
  an extra 20 whole jobs for alternate proof work
  and independent replay, and three additional days.
  Cover all 318 intervals even for shortened jobs.
  These fees are sensitivities. Require an explicit
  ceiling on tail multiplications and quantify remaining
  risk and time margins, including .5% mixed-step drift,
  a 1% density reduction and 25% higher screen cost.
  Keep the earlier reference pending actual arithmetic,
  prime-density and device evidence.

## An order certificate with slack

Use the [scale notation](gfn_gaussian_scale.md#a-scale-with-odd-prime-factors)
and write \(t_p=p^{e_p},\ S=F/R\). On the selected
grid \(W\mid D^{11}\mid F\) and \(2W\mid N-1\).
Compute
\[
 Y=3^{(N-1)/(2W)}\bmod N,\qquad Y^W=-1\bmod N.
\]
For each odd \(p\mid D\), require
\(\gcd(1+Y^{W/t_p},N)=1\), or supply an alternate
base a satisfying \(a^{N-1}=1\bmod N\) and
\(\gcd(a^{(N-1)/t_p}-1,N)=1\). Check each identity
and gcd again on replay.

For every prime \(q\mid N\), the minus sign forces
the order of three modulo q to contain the full
two-part of \(N-1\). Put \(z=Y^{W/t_p}\). Since
\(z^{t_p}=-1\bmod q\) and \(t_p\) is odd,
\(z\ne1\bmod q\). The gcd also rules out −1. Thus
\(3^{(N-1)/t_p}=z^2\ne1\bmod q\). For either
witness the p-adic order valuation is at least
\(v_p(N-1)-e_p+1\). Consequently \(S\mid q-1\).

The margin \(F>4R^3G^m\) gives
\(S>(1+RG^{m/2})^2\). A composite passing N would
be \((1+Su)(1+Sv)\) for positive integers u and v.
Comparing with \(N=S^2R^2G^m+2\sigma SRT+1\) gives
\[
 S(uv-R^2G^m)=2\sigma RT-u-v.
\]
The right side is below S, so \(uv\le R^2G^m\)
and \(u+v\le R^2G^m+1\). Its absolute value is
then below S. Hence \(uv=R^2G^m\), yet
\(u+v=2\sigma RT<2RG^{m/2}\), impossible by AM–GM.
This includes repeated prime factors. Conversely
three passes Euler on every prime in this family
and cyclicity gives alternate witnesses for all
odd parts. A failed Euler identity proves compositeness.
An inconclusive odd witness with gcd N calls for
another base or an unresolved label.

## Witness checks and tail allowance

The [driver](gfn_gaussian_scale_price.py) found
at most six odd factors, 154 bits in W and 132 bits
in R over all 2,400 scales. The minimum
\(\log_2(F/G^m)>117460.97\) easily covers
\(2+3\log_2 R\). Separate binary powers for W and
every \(W/t_p\) together use at most 1,383 products
after Y. The largest \(\sum 1/t_p\) is
\(1.914306614\cdot10^{-7}\) at D=4,060,870.

On 272 distinct fresh small labels, FLINT found
12 primes. The ordinary test needed an alternate on
one. All passed the relaxed test. Raising each
passing Y to the corresponding odd power preserved
the Euler sign while forcing an inconclusive gcd.
All 16 such witness checks recovered. The earlier
minus-sign control at \(m=8,D=5,h=3,\gamma=2+i\)
also passed the relaxed test.

The prime-researcher reported 30 primes in 376
separate m=8 rows with seven ordinary misses and two
relaxed misses at e=2. At m=16 and e=11 the counts
were six primes in 246 rows, four ordinary and zero
relaxed misses. The parent reproduced a relaxed miss
at \(m=8,D=5,h=7,\gamma=3+2i,\sigma=+1,t_5=25\).
For the prime
\(N=8969054128736001058970533888000000001\),
\(Y=-1\bmod N\). Base two supplies the missing
witness. These controls test correctness, and the
target witness frequency still requires a model.

## Conditional probability of a completed proof

Fix the first J delivered survivors in scale-major
order, allowing for early success. Process their
shared powers and short tests before spending the
separate alternate-base reserve on any inconclusive
cases. This prevents an earlier inconclusive composite
from consuming the budget for the first true prime.
Count no discovery credit from alternate bases.

* Use the [screened supply bounds](gfn_gaussian_scale_screen.md#late-survivor-projection),
  then continue the conditional lift model beyond
  \(k_0=5\cdot2^{57}\). For any two labels the four
  possible intersections sum to at most
  \(4\cdot68/(4k)^2=17/k^2\). In the
  [one-position replacement](gfn_prime_dependence.md#replacing-one-progression-prime-at-a-time)
  condition on every other position and independent
  terminal thinning. For at least two remaining
  labels, the probability that one position strikes
  them all is bounded by that same pair ceiling under
  either law. With fewer remaining labels there is
  no change. Charge \(17/(k_0-1)\) once.
* Supply the marginal rate externally as
  \(p=\rho e^{\gamma_{\rm E}}(83+\log_2(5/4))/332911991\)
  rounded down to a multiple of \(10^{-24}\).
  Conditional on the first true prime, assume uniform
  odd components of base three. Each failure then
  costs at most \(1/t_p\), so debit \(6/2^{24}\)
  once by a union bound. This fixed-base heuristic
  does not follow from cyclicity.
* Retain the [conditional incident laws](gfn_prefix_recovery.md#incident-and-retry-bounds)
  with rate and multiplicity (.00622298, 1) or
  (.000169825, 2). Use all 318 intervals, 12,000
  terminal retries, 41 escalation pairs and the
  full-list MASS rule with 5,000 extra starts.
  For incident bound b, supply debit d and residual
  allowance \(a=.0030042202000071055\ldots\), score
  \[
  (1-b)\bigl[1-(1-p)^J\bigr]-a-d-6/2^{24}-17/(k_0-1).
  \]
  The density, lift, witness and fault assumptions
  still need validation for this family.

| Density | J | Retry starts | b | Gross | Net | Excess over matched target |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,570,382 | 3,128,327 | .000027465491 | .503429757123 | .500375352350 | .000287102319 |
| .99 | 1,586,320 | 3,160,000 | .000031201997 | .503446313537 | .500386027179 | .000297619597 |

The minimum fractions of the respective assumed
rates are .999174294 and .999144064 at the fixed
list sizes. An additional relative loss of even
.1% would miss each matched score.

## Transferred costs and break-even tests

Use the [four-shift tariff](gfn_cell_budget.py) with
51,851.492422 seconds overhead per initial job,
4,708.239229 seconds base per retry and a 1.05
premium on a full \(2^{20}\)-step retry at the
slower phase. The original fixed verification,
recovery and audit provision is 119.125625 T4-years.
Add three days, and 20 alternate proof and replay
jobs each priced at three full mixed powers plus
overhead. Charge 332,911,991 steps per original
power including 18,874,368 guaranteed plain steps,
then 65,536 additional mixed steps for the tail,
gcds and preparation. Give no discount for division
by W. The additional steps and replay prices are
allowances, without a hardware upper bound.
Screening costs \(8681/13246\) times 1,953.673724
years by the product proxy.

Use the [paired reference rates](gfn_joint_exposure.md#repricing-at-a-slower-measured-control)
in earlier and slower order. The [separate cooperative
benchmark](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
measures a different arithmetic implementation.
The following are projected T4 GPU-years.

| Density | Rates | Initial | Retries | Screen | Alternate | Fixed | Total | Saving | Speedup |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | Earlier | 109,327.110 | 1,170.709 | 1,280.375 | 4.116 | 119.134 | 111,901.444 | .402461% | 1.004041× |
| 1 | Slower | 122,706.094 | 1,258.326 | 1,280.375 | 4.624 | 119.134 | 125,368.553 | .428427% | 1.004303× |
| .99 | Earlier | 110,436.684 | 1,182.562 | 1,280.375 | 4.116 | 119.134 | 113,022.871 | .394867% | 1.003964× |
| .99 | Slower | 123,951.454 | 1,271.066 | 1,280.375 | 4.624 | 119.134 | 126,626.652 | .422128% | 1.004239× |

| Density | Rates | Mixed headroom | Screen headroom | Total at +.5% mixed | Total at +25% screen |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | Earlier | .445385% | 35.3161% | 112,409.071 | 112,221.538 |
| 1 | Slower | .472510% | 42.1301% | 125,939.359 | 125,688.646 |
| .99 | Earlier | .436893% | 34.9944% | 113,535.650 | 113,342.965 |
| .99 | Slower | .465482% | 41.9246% | 127,203.251 | 126,946.746 |

The independent decimal replay using the aggregate
counts and prior tariff agreed. The nominal gaps
are 452.179 and 539.423 T4-years. A .5% mixed
slowdown erases all four projected gains. The
[Gaussian arithmetic constraints](gfn_gaussian_norm.md#arithmetic-and-cost-limits)
and the screen implementation therefore need separate
checks. Keep the earlier prices as the working
reference. No full candidate test, qualifying proof
or discovery priority was established.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_scale_price.py
~~~

The capacity check, initial price, corrected stress
including the alternate reserve and final witness
controls used 3.98 M4 CPU / 4.96 wall seconds
combined, peak RSS 81,690,624 bytes. Independent
pricing took .74 CPU / .88 wall seconds, peak
75,366,400 bytes, and the disjoint witness check
.64 CPU / .73 wall seconds, peak 39,092,224 bytes.
All local, single-threaded, with no GPU or cloud use.
