# Price limit for perfect screening information on the wider grid

## Protocol before recovering the two opposite signs · December 21, 2026

The [revised schedule](gfn_discovery_survival.md#joint-support-and-revised-50-price)
reduces the allowance by 157 tests. Decide how much more
the same family, screen, delivery rule and tariffs can gain
if **every** remaining sign, compatible mass, final survivor
and width is known for free. Permit arbitrary public
prioritization, binary feedback and stopping. Compare to
112,524.691365 / 113,642.000729 T4-years at the two
achieved scores. Test whether even .25% savings can be
certified from the stated marginal floors. Also report the
stronger .2% test and the count floor at gross half odds.
The result concerns what can be guaranteed under the
model, conditional on the archived sampling events.

* Regenerate the existing J and K sign draws, retain all
  multiplicities and match the six archived hashes, deficit
  sums, peaks and pair totals. Recover the opposite positive
  parts. Use H's archived 6,957,103 and 1,089. Take **no
  new draws**. Require an independent opposite-sign check.
* Use the six counts including the 58,021 newest hits, the
  original complete supports and the original trimmed one.
  For each region r let \(A_r=\sum_i n_i/F_i\) and set
  \(\beta_i=M/(A_r+M t_r/F_i)\) with \(M=27000\),
  \(t=(.100,.008,.0093)\). Multiply the normalized negative
  count bets with the three reverse sign products, using
  stakes .12, .025 and .030 clipped for every possible count.
  Use the first region's disjoint pair moment and the
  two existing late ordered-pair moments. Use .5 as the
  true row ceiling in both late products. Require positive
  coefficients covering the sign costs at 1,540,000 jobs.
  Allocate an additional \(10^{-9}\) tail for this one
  joint product conditional on the ideal sampling laws.
  Check degenerate and dependent finite examples.
* Take the exact floors by thinning, use the all-miss slate,
  then the [individual survival ceiling](gfn_discovery_survival.md#a-worst-row-drawn-before-the-sample)
  .590 on **expected** inclusions. Bound the maximum
  credited width at the expected number of distinct tests,
  allowing arbitrary fine groups and upper 46-bit ranks.
  Check the weighted width price on small dependent slates
  and its dual against explicit subset optimization. Include
  an example where simply plugging in an unweighted mean
  sign exposure understates selection. Keep the recovery
  residual and first pressure term, refund sampling debits
  to the challenger, retain the full capped tariff with
  hazard, retry, proof, audit and independent replay charges.
  Check both sides of each inversion. Use low priority,
  one M4 thread, target ten seconds per reconstruction and
  ten seconds per schedule replay, no accelerator work.

## Refinement after the uniform calculation

The uniform .590 inclusion calculation bounds the two
savings by .200046% and .200293% rounded up. It rules
out .25% and leaves .2% open. Without changing any bets,
debits, prices or calibration, cap every expected width
prefix additionally by the [previous early survival bound](gfn_wave_valuation.md#bounds-on-the-surviving-groups)
and the [three-region survivor chord](gfn_discovery_history_spacing.md#inventory-bounds-for-the-physical-grid).
Retain .590 on individual excess losses. Test whether this
joint use of the existing events excludes .2% at both
densities. Preserve the uniform calculation and verify the
new crossing and price with an independent implementation.
No additional observations.

## Aggregate upper confidence bound

Let \(H_1,H_2,H_3\) be the covered harmonic masses at
[79–83, the quarter and the next three eighths](gfn_wave_fifth.md#what-the-fifth-count-measures),
and \(T=\sum H_j\). Their conservative individual upper
limits \(h_j\) are .101087296434, .008053088075 and
.00932001100056. Let \(d_j\) average
\((f_{ij}-1/2)_+\) over \(N_j=3600000,5760000,5760000\)
positions respectively, with \(f_{ij}\) the compatible
fraction in a region. The averages include the same
multiplicities as the earlier estimates.

The [opposite orientation](gfn_quarter_sample.py) keeps the
original ranks, positions and pair draws. With +1 on a
match, the J and K positive row sums were 2,062,595
and 2,043,992, maxima 801 and 755. The earlier negative
parts were 2,078,505 and 2,042,778. The two signed totals
were −15,910 and 1,214. Independent regeneration matched
all six input hashes, the pair moments, these four sums
and the SHA-256 hashes of signed little-endian int32 rows.

~~~text
J e51b7170b28ef2a3be35df65880ff93f8a8f62870b43b3c9093cdb31a7538629
K 62b322b315bb982362448bc84c0d64a1f8f0dc7539eb1cf913083d7ab26eaa9e
~~~

Use the [five count streams](gfn_wave_fifth.py) and the
[additional 58,021 hits](gfn_discovery_survival_count.py).
For one observation \(z_i\) in \(n_i\) trials with
probability \(u_i/F_i\), the normalized product
\[
 (1-\beta_i)^{z_i}/(1-\beta_i u_i/F_i)^{n_i}
\]
has expectation one including at either degenerate law.
Its log is convex in \(u_i\), with derivative at the
protocol's contact point \(t_j\) equal to
\(M n_i/(F_i A_j)\). These slopes sum to M per region.
In the trimmed H stream only, \(u_i\) can fall short of
\(H_1\), by at most \(4(2^{55}\bmod15015)/2^{55}\).
The sum of the tangent bounds is therefore at least
\(MT-3130.039456246\), including the trimmed correction.

Multiply by the three reverse sign products. Their pair
bounds are invariant to the sign change. For H use the
[conditional row product](gfn_joint_exposure.md#a-conditional-product-for-the-signs)
with \(m=71719,\ s=65536,\ \lambda=.12\), and the
[summed pair bound](gfn_wave_sum.md#sharper-costs-from-the-same-observations).
Writing \(v=\lambda/(2s)\), the observed negative log
of its row numerator is at most
\(6957103v/(1-1089v)\) by the recorded maximum. The
column charge is \(m\phi_\lambda V\), where
\(\phi_\lambda=-4(\log(1-\lambda/2)+\lambda/2)\).
The coefficient of \(d_1\) is \(g_1=m\lambda\).

For J and K use the [ordered pair argument](gfn_sign_pairs.md#a-joint-confidence-bound-for-row-and-column-sampling)
with \(s=24576,\ U=1/2\), and the same column charge
formula at the respective stakes. The row-and-column
linear cancellation leaves charge \(\lambda D/(2s)\)
for the newly measured positive sum D. The coefficients
are \(g_j=2s(1-e^{-m\lambda/(2s)})\). The three log
lower bounds total \(\sum g_jd_j-8.980950336\).

The joint expectation follows by integrating each sign
factor given its count in the [archived ideal draw model](gfn_wave_late_signs.md#a-single-test-for-each-hypothesized-population).
For every positive count m use
\(\lambda=\min(\lambda_{\rm protocol},1.95s/m)\).
The protocol stakes are attained at the observed counts.
Use a factor of one at zero. The pairs
supply separate simultaneous events. This is a single
retrospective product on the specified six independent
draw designs, with the later observations fresh under
their stated conditional laws. The one new tail of
\(10^{-9}\) does not cover an arbitrary search over
stake or sampling choices.

Set \(Z=.611\sum h_j N_jd_j,\ n_0=1540000\). The three
coefficient margins \(g_j-2M(.611)h_jN_j/n_0\) exceed
809.53, 129.49 and 146.76. On the joint event, Markov's
inequality and outward evaluation of the unrounded charges give
\[
 T+\frac{2Z}{n_0}
 \le \frac{\log(10^9)+\text{count and sign charges}}M
 \le L=.11702754342290 .
\]
The same inequalities hold for all selectors on these data.

## From individual survival to an upper success probability

Use the [least favorable law](gfn_wave_queries.md#scope-of-the-ceiling)
obtained by independent thinning to the specified conditional
marginal floors at 79 bits. This is one admissible law, so
a guarantee based solely on the floors must work for it.
Condition on the signs and the 46-bit census. Give the
selector the entire later screen through \(k<13\cdot2^{56}\).
Before further tests it can also use every sign, every
width and independent randomness. With binary primality
feedback run its decision rule on a synthetic all-misses
path. Its distinct slate contains a prime exactly when the
real path finds one. Count repeat tests once for success,
retaining the charge for every start. Additional information
from a failed test about other unfinished tests would
require another observation model.

Let \(I_i\) denote inclusion and \(y=\sum E I_i\).
Let \(B=333192839,\ w_*=999742,\ p=1.781072417990198
\cdot79\rho/B\). After conditioning on the realized
screen, the marginal in this law is at most
\[
 p_i^*\le p\,\exp(T/2+10^{-12})\,
 \frac{\exp(z_i)}{1-w_i/B},\qquad
 z_i=\sum_j H_j(f_{ij}-1/2)_+ .
\]
The \(10^{-12}\) includes the two [incomplete wheel tails
and log remainder](gfn_discovery_rank_overlap.md). The
chord slope for \(\exp(z_i)\) up to \(b=\sum h_j/2\)
is \((e^b-1)/b\). Now \(E I_i\le .590\), since selection
requires [survival](gfn_discovery_survival.md#a-worst-row-drawn-before-the-sample).
Multiplying the slope by \(.590/(1-w_*/B)\) gives
.60965231 or less. The distinct products inject once
each into both grids. If \(W(y)\) bounds the expected
included width, it follows by expanding the numerator
as one plus the excess that
\[
 E\sum I_i p_i^*\le
 p\, e^{T/2+10^{-12}}\left(y+\frac{W(y)}{B-w_*}+Z\right).
\]
This sums over all masks before taking an exponential.
For \(v=\max(y,n_0)\) the first two terms after replacing
y by v sum to at least \(n_0\). Use \(1+x\le e^x\)
on the relative excess and the joint bound on L.

For the conditional slate replace the remaining columns by
independent strikes with the same marginals, paying the
[uniform error](gfn_wave_final.md#conditioning-on-the-final-screen)
\(\epsilon=256/(2^{55}-1)\). Every marginal is at most
\(a=p\exp(\sum h_j+10^{-12})/(1-w_*/B)\).
Thus \(-\log(1-p_i^*)\le p_i^*/(1-a)\).
Concavity of one minus the exponential of negative hazard
gives the gross bound
\[
 P(v)=1-\exp\left[-\frac{p e^{L/2+10^{-12}}}{1-a}
       \left(v+\frac{W(v)}{B-w_*}\right)\right]+\epsilon .
\]
At values beyond the profile's total capacity use its
full width. Actual y cannot exceed that capacity. This
argument allows arbitrary dependence of inclusions,
including through all the earlier screen columns.

## Width and the price of vacancies

Use the [641 merged intervals](gfn_wave_ceiling.py) from
64 cuts per original interval plus the 256 archived anchors.
These are upper cumulative 46-bit counts m with widths
rounded up at the left edges. For any width threshold,
expected inclusions cannot exceed either y or the expected
survivor count through that threshold. First give each
prefix \(.590m\) capacity. For the tighter calculation
replace it by
\[
 \min\{.590m,\ h(m)-(1-e^{-b_-})(h(m)-24045)_+\},
\]
where \(h(m)=m-.412062186205(m-2\cdot.015386471596
\max(m,430000))_+\) and \(b_-\) is half the sum of the
three individual lower masses. The late expression is
increasing and concave in the realized 79-bit count,
by the [survivor chord](gfn_discovery_history_spacing.md#inventory-bounds-for-the-physical-grid).
Its value at the upper mean is an upper bound. The full
capacities are 1,846,583.77 and 1,777,754.374 respectively.
Sum the width differences times each cumulative capacity
clipped at y. Equivalently take the first y fractional
positions in the resulting profile. This gives W with
every slope between zero and \(w_*\).

Retain the [original residual and first pressure term](gfn_wave_ceiling.md#a-global-price-lower-bound).
The total weights of the 13 delivery checkpoints cannot
exceed \(1-.000012852088016069\), and every checkpoint
is a subset of the full slate. Even refunding all sampling
debits to the challenger, its certified score is at most
\[
 (1-.000012852088016069)P(v)-.0030042202 .
\]
This applies to the specified delivery accounting. A
different incident model can change the result.

For either density let n be the last failing **integer**
of the increasing bound. Since \(n>n_0\), a pass requires
\(y>n\), hence an integer funded cap \(C\ge n+1\).
For a [hard width budget](gfn_wave_shared.md#how-many-jobs-fit-the-width-budget)
with credit G and vacancy price \(P_0=320000000\),
\[
 G\le W(y)+P_0(C-y)\le W(n)+P_0(C-n).
\]
Require the budget on **every** synthetic history, including
the all-miss slate even if that history has probability zero.
Take expectations of that pathwise bound. Cache repeats or
charge each repeated start at width at most \(w_*\).
Replacing such a start by a vacancy can only increase
the right side since \(P_0>w_*\). Information used to
choose the slate is free.

The [full-cap serial tariff](gfn_skip_slope_price.py)
therefore bounds the price below by the price at n with
credit \(\lceil W(n)\rceil\). Each extra job costs more
mixed steps before credit than \(P_0\), and moved blocks
have positive [net surcharge](gfn_wave_dispatch.py) and
a nondecreasing cap. Both the slow limit and retry budget
are nondecreasing. The former adds nonnegative valuation
intervals and the latter is the least sufficient count
in the [Bernstein bound](gfn_clipped_pool.py) plus fixed
allowances. Its exponent for a fixed feasible retry count
decreases as jobs grow. The scaled [bounded controller](gfn_wave_grant_limit.md#full-budget-bound)
adds a positive per-job charge and reduces the marginal
grant price by less than its fast price floor. Slow grants
cost at least as much. These inequalities apply to the
booked schedule even though recovery scores can jump.
The price at n serves only as a lower bound.

## Matched score limits

The [price replay](gfn_discovery_oracle_cap.py) gives these
crossings. A first open count is the first integer at which
the upper bound permits the target score. Neither a feasible
selector nor an actual discovery is implied.

| Quantity | Nominal | .99 density |
| --- | ---: | ---: |
| Required delivery score | .500088382620094158 | .500088699687075415 |
| Uniform gross first open at .5 | 1,545,429 | 1,561,052 |
| Uniform delivery first open | 1,559,302 | 1,575,067 |
| Uniform lower price, T4-years | 112299.590370 | 113414.383819 |
| Uniform savings ceiling, % | .200045867500 | .200292944614 |
| Joint gross first open at .5 | 1,545,475 | 1,561,100 |
| Joint delivery last failing n | 1,559,349 | 1,575,116 |
| Upper score at n | .500088241474270042 | .500088699322368956 |
| Upper score at n+1 | .500088464135483605 | .500088919752366177 |
| Rounded-up width at n | 877080885124 | 881318235105 |
| Retry starts at n | 3106401 | 3137734 |
| Slow starts at n | 1004051 | 1012811 |
| Moved block limit at n | 8154605 | 8214093 |
| Joint lower price, T4-years | 112306.246042 | 113421.269929 |
| Maximum saving, T4-years | 218.445324 | 220.730800 |
| Maximum saving, % rounded up | .194131014 | .194233469 |
| Speedup ceiling rounded up | 1.001945087× | 1.001946115× |

The upper bounds at n fall below the targets by more than
\(1.41\cdot10^{-7}\) and \(3.64\cdot10^{-10}\).
Both inequalities survive interval evaluation, including
the close stress crossing. Combining the width limits
eliminates the remaining .2% possibility under the stated
score and price assumptions. The screen is the same
3,600,000 shift-four products through 40 bits, 3,129,803
measured through 46 and a conditional mean floor of
1,673,666.78 at the wider cutoff. The unchanged primary
and retry caps, incident protection, proof, independent
replay and audit give the [working 50% prices](gfn_discovery_survival.md#joint-support-and-revised-50-price)
of **112,524.691365 / 113,642.000729 T4-years**. Credit
zero additional saving. No new prime labels entered.

These are limits on a guarantee from these marginal floors
with the specified hard budgets. A calibrated predictor of
the remaining prime labels, different test arithmetic or a
different delivery rule would need its own comparison.
Retire further sampling solely to estimate these signs and
masses for a .2% gain. Separately measure how much of the
budget the existing order would consume on paths with an
early verified success.

## Finite checks and reproduction

The eight exact count laws included success probabilities
zero and one and a count-dependent mark law. All 126
positive-weight paths gave the specified unit expectation
after summation within each law. Dependent inclusion masks
gave 1,150 valid inequalities and attained the five width
vertices. An adversarial choice within either of two
equiprobable masks gets a unit sign reward while the whole
population averages one half. This rejects just substituting
the unconditional sign average for the selected average.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_oracle_cap.py --signs
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_oracle_cap.py
~~~

The archived regeneration and two prices took 14.45 M4
CPU / 15.03 summed elapsed seconds, peak RSS 127,352,832
bytes. The independent sign replay checked 227,676 Jacobi
symbols, in 8.19 CPU / 8.42 elapsed seconds. The independent
65-digit support, 641 width intervals, counts and expanded
tariffs took 3.48 CPU / 3.69 elapsed seconds. Peak RSS across
those independent runs was 104,611,840 bytes. The two
calculations agreed on both orientations, crossing integers
and prices. No additional random sample, accelerator or
paid allocation.
