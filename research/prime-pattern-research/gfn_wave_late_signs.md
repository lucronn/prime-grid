# Charging the two later sign samples to the same likelihood

## Retrospective design before the integrated replay · December 21, 2026

Use the [projected noise controls](gfn_wave_noise.md#matched-campaign-results)
and the same pre-existing quarter and three-eighths observations.
The previous step bounded the two late sign losses separately
at their upper endpoints. A prime-researcher suggested inserting
one more conditional sign product at each of the two observations.
Possible savings in total log exposure from removing all these
losses at the current lower masses are 89.62 / 195.26 at original /
wider depth. The scalar pilot and separate preliminary schedule
check suggest approximately 46 / 101 recoverable and 3.2 / 7.1
T4-years saved. This reuses archived data and the reported scores.
There is no fresh holdout.

* Compare with the earlier plan to strengthen the first row
  discrepancy using the entire empirical magnitude distribution.
  Bound its best possible lift before reconstructing any signs.
  Use the known number of repeated ranks. Test the fractional
  extremum against small exhaustive binary allocations. Skip
  regeneration if the maximum gain at every current quota is
  less than 14 units of log exposure.
* Consider one chronological process through the count and
  sign draws in each successive interval. For each hypothesized
  population activate its sign factor only if that population's
  mean positive deficit is at least .001. Use .027 and .032
  from rounding the earlier-band balancing formula, clipped
  for every possible sample size. Keep the protected 4,200
  depth-83 choices, threshold and all other prior debits.
  Require the new factors to dominate one on the observed
  events whenever active. Test exact finite paths with all
  four activation patterns. Look for an explicit failure
  when activation depends on an observed sign payoff.
* Use the same 224-bit interval checks for the late mass
  floors, sign moments, maxima and tangent coefficients.
  Require a continuous lower bound valid even below the
  boundary, including mixed activity. Verify delivery padding
  at every depth and density. Use the 256 width groups and
  13 incident checkpoints. Charge one T4-day and an extra
  \(10^{-8}\) on top of the noise control at each depth.
  Preserve the four achieved scores including slack. Use
  all 17 offsets, verify the lower neighbor and require at
  least three years saved at original depth and six at wider
  depth under each density. Require independent price checks.
  Include adverse and 10% extra costs. Use one low-priority
  M4 thread and target under ten CPU seconds for the full
  replay. No new GPU, cloud or physical candidate tests.

## How much the older magnitudes could recover

Write \(Y_i=|y_i|/(2m)\) with \(m=71719\) and \(n=65536\).
The [noise argument](gfn_wave_noise.md#recovering-the-lost-term)
gives \(e_i\in\{0,Y_i\}\) and \(\bar e\ge a\), where
\[
 a=\frac{14021544/n-\sqrt{4722334280/n-.727m}}{4m}.
\]
For a given positive stake \(\theta\), the cost per unit
\(\log(1+\theta Y)/Y\) decreases with Y. The minimum of
the linear relaxation of the binary allocation therefore
takes the largest magnitudes first, with at most one
fractional group. The [checker](gfn_wave_late_signs.py)
compared all 2,560 small capacity and target cases to exact
binary minima. The relaxation was strict in 1,536.

Even with complete magnitudes, choose groups of identical
sampled products until reaching the required mass. Each
product occurs at most three times and the maximum magnitude
is \(1089/(2m)\). This gives a feasible allocation for the
magnitude constraints alone with mean below
\(a+3\cdot1089/(2mn)<.000254196\). For this allocation
Jensen bounds the average log by \(\log(1+\theta\bar e)\).
Even ignoring all tail charges, inverting this witness
therefore cannot certify a gap larger than .000254196
using just the binary choices, repeats and mean floor.
The same allocation works simultaneously for all stakes.
With the [existing slopes](gfn_wave_sum.md#one-support-plane-for-all-count-choices)
and old gap .000217 the four cap lifts are each below
13.15, even replacing \(k-D\) by k. We skipped the large
vector replay. Extra constraints on the actual sign
vector can escape this comparison.

## A single test for each hypothesized population

Use \(J,K\) for the two late covered harmonic masses and
\(b_J,b_K\) for their unknown mean positive compatibility
deficits on the full \(2400^2\) grid. The [original quarter](gfn_quarter_band.md#sample-and-covered-positions)
and [wider interval](gfn_wave_extend.md#observations-and-bounds)
use 524,288 proposals each. On each band, conditional on
its count m, the retained positions are iid harmonic
draws and the \(n=24576\) grid rows are independently
sampled with replacement. Repeated positions and products
retain multiplicity. The 65,536 sampled ordered pairs
give the old moment event. All sampling interpretations
refer to this ideal draw model.

For each possible true law, use the fixed rule
\(\delta_j=1_{\{b_j\ge.001\}}\). The population deficit
is a parameter, so for any one law the choice is fixed
before the sign samples. We never need to estimate which
branch applies. Bound the consequence uniformly over both
possibilities below. Use the [normalized sign product](gfn_sign_pairs.md#a-joint-confidence-bound-for-row-and-column-sampling)
\(U_j\) at \(u=.05\) with
\[
 \lambda=\min(\lambda_j,1.95n/m),\qquad
 \rho=(1-\exp(-u m\lambda/n))/u .
\]
At zero count take the product to be one. For all counts,
\(0<\rho<2\) when the count is positive. Integrating
columns given the drawn rows, then the rows, gives
\(E(U_j\mid m)=1\). The count and sample risk events
are applied only after bounding the probability of a
large product.

For a chronological stake specification take the earlier
.13 Gram witness and use \(m_b F_b/N_b\) as a proxy for
the late mass, where \(F_b\) is its wheel normalizer.
Balancing a loss on 5.76 million grid positions against
the original 3.6 million position penalty gives the
following pilot with the late count canceled,
\[
 \lambda_b^*=\frac{11520000}{7200000}
 \frac{.13\cdot71719 F_b}{.09674630136322\cdot524288}.
\]
This gives .0265461466222 and .0318553759467, rounded
to .027 and .032. The formula needs only the previously
defined first region and the design of each later region.
This is one retrospective specification. Its coverage
does not include an arbitrary search over update rules.

For each of the 4,200 protected depth-83 products let
\(E_{v,4}\) denote the earlier signs and counts through
the quarter count. Use the [same fifth likelihood](gfn_wave_fifth.md#one-confidence-charge-for-two-observations-in-time)
\(L_{v,5}\) in log form as before. For each possible
true law take the following sequence, summing over v
at each time,
\[
 E_{v,4},\quad E_{v,4}U_J^{\delta_J},\quad
 E_{v,4}U_J^{\delta_J}e^{L_{v,5}},\quad
 E_{v,4}U_J^{\delta_J}e^{L_{v,5}}U_K^{\delta_K}.
\]
The first sum has expectation at most 4,200. The first
update conditions on the quarter count, the second uses
the later count conditional on the whole earlier history,
and the third conditions on that count. Each conditional
expectation is bounded by the preceding sum. Stopping
at the first crossing of \(10^9\) therefore costs at most
\(4200\cdot10^{-9}\) in total. The depth-82 and pair
allowances still give [the earlier .000008598 family charge](gfn_wave_sum.md#why-one-sum-is-covered).
The four activation patterns refer to different parameter
sets. For each true population only one process is tested.

The observed moment and row maximum events give, for
deficit numerator d and column second moment bound V,
\[
 \log U_j\ge g_j b_j-c_j,\quad
 g_j=n\rho,\qquad c_j=\lambda d/(2n)+m\phi_\lambda V,
 \qquad\phi_\lambda=-4[\log(1-\lambda/2)+\lambda/2].
\]
The program checks the separate mass and moment KL tails,
the observed row maximum against .05, the old .9 stake
deficit ceilings and outward rounding in 224-bit Arb.

| Quantity | Quarter J | Further three eighths K |
| --- | ---: | ---: |
| m | 45,453 | 43,811 |
| d | 2,078,505 | 2,042,778 |
| V ceiling | .000806885489500 | .000813730032250 |
| Mass floor \(h_j\) | .00760143881745 | .00878699945115 |
| Deficit ceiling \(b_j^*\) | .002046745514357 | .00208715416429 |
| \(g_j\) downward | 1225.700194303375 | 1399.954520697794 |
| \(c_j\) upward | 1.155246612956 | 1.348383625895 |
| Lower log at .001 | .070453581347375 | .051570894802794 |

Thus on the observed gates an active product is at least
one. An inactive product contributes exactly one. The
updated process consequently implies all needed earlier
sum and individual bounds here, including the wide ones.
This establishes simultaneous coverage for the current
calculation on its stated gates. It requires no outcome
dependent decision to discard a negative log.

All 64 paths and 33 attained thresholds of the finite
conditional test passed. To see the failure if a choice
depends on the payoff, take independent fair factors
\(3/2,1/2\) at two times. Erasing a first loss after
seeing it and keeping a first win gives probability
\(3/4\) of reaching \(3/2\) by the second time, above
the correct single-process ceiling \(2/3\).

## The gain on any delivered prefix

In [the three-region grouping](gfn_wave_fifth.md#turning-the-bound-into-a-job-count)
let \(D=Q\) at the original depth or \(D=R\) at the
wider cut, \(L=11520000\) and \(x=(k-D)_+/(2M)\).
Use the earlier multipliers M and the [noise affine
expression](gfn_wave_noise.md#recovering-the-lost-term).
For \(k\ge D\) its use of the maximum late deficit
can be corrected by at least \(h_j L(b_j^*-b_j)/2\)
for each included late region. Indeed each k-row set
injects into the grid, hence loses at most \(Lb_j\)
in twice the compatible count. Factoring the likelihood
and retaining the same supporting planes also adds
\(x\delta_j(g_j b_j-c_j)\) to the original expression.

On \(b_j<.001\) retain just \(h_j L(b_j^*-.001)/2\).
On \([.001,b_j^*]\) minimize the affine expression
at its two endpoints. The value at the lower endpoint
is at least the preceding constant. The resulting
uniform correction is
\[
 \Delta_j(k)=\min\{h_jL(b_j^*-.001)/2,\
                         x(g_j b_j^*-c_j)\}.
\]
For \(k<D\) use zero. Add the corrections to the
noise line before taking its maximum with the other
floors. The extension is continuous at D. All slopes
are nonnegative, and the largest padded slope is below
.059978711 even if all corrections rise together.
The 13 delivery checkpoints therefore retain the .06
padding allowance. At the prior caps the improvements
are 45.831006633 for the quarter and another 55.024260739
for the wider cut.

## Results at the same modeled odds

Use the [noise schedules](gfn_wave_noise.md#matched-campaign-results)
as controls. The original 3.6 million distinct products
have 3,129,803 measured 46-bit survivors. Expected supply
at the wider screen is at least 1,673,666.78 under the
adopted survival model. Retain the 256 width groups,
valuation caps, retries, 41 recovery pairs, 164 independent
powers, 100 audit years, deterministic proof, independent
replay and the inherited serial verifier. The mixed and
plain step tariffs are 6.480088699 / 6.519932732 ms.
Charge the 70,383 incomplete wider positions to supply
and work, all previous days and debits, then an extra
T4-day and \(10^{-8}\) at either depth.

| Quantity | Original 1 | Original .99 | Wider 1 | Wider .99 |
| --- | ---: | ---: | ---: | ---: |
| Primary jobs | 1569433 | 1585300 | 1562424 | 1578221 |
| Offset | 0 | −.5 | −.5 | −.25 |
| Width credit | 825264221221 | 828284137337 | 818966386014 | 822182666407 |
| Moved block cap | 8194941 | 8244645 | 8166905 | 8223408 |
| Retry starts | 3126441 | 3157973 | 3112512 | 3143905 |
| Slow cap | 1009654 | 1018469 | 1005760 | 1014536 |
| Expected missing ceiling | 3.233839 | 3.270835 | 3.143897 | 3.543423 |
| Previous neighbor | .500088305979364018 | .500088399960285323 | .500088159880249572 | .500088528268801600 |
| Required score | .500088328146642197 | .500088588849098054 | .500088343233013037 | .500088616396827598 |
| Selected score | .500088366109306193 | .500088598812504819 | .500088362461610258 | .500088676974111191 |
| **New T4-years** | **112680.937743** | **113804.353259** | **112623.480312** | **113741.961589** |
| T4-years saved | 3.221551 | 3.234433 | 7.129699 | 7.128561 |
| Reduction | .002858921% | .002842019% | .006330161% | .006266917% |
| Speedup | 1.0000285900× | 1.0000284210× | 1.0000633056× | 1.0000626731× |

The 17-offset comparisons pass the requested local
crossings. Relative to the new original depth, the
wider screen saves 57.457431 / 62.391670 T4-years,
.050991261% / .054823623% or 1.0005101728× /
1.0005485370×. Those savings become 49.206762 /
54.141001 at the adverse tariff, or 13.674340 /
18.608579 at a 10% surcharge. The break-even increase
is 13.123201% / 14.250175% or 2.251589 / 2.444947
seconds per extra batch of 64 windows.

Against the [original matched control](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
the existing depth saves 24.030487 / 23.757951 years,
.021321586% / .020871778% or 1.0002132613× /
1.0002087614×. The combined wider savings are 81.487918 /
86.149621 years, .072301975% / .075683959% or
1.0007235429× / 1.0007574128×. The wider tariff still
needs physical transfer and timing across the new region.
Survival, the 79-bit conditional marginal, subsequent
independent columns and delivery remain assumptions.
No new elapsed speedup or target label was measured.

## Reproduction and independent checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_late_signs.py
~~~

The [replay](gfn_wave_late_signs.py) checked the two
price routes and every constant in the new bound in
4.52 M4 CPU / 4.56 elapsed seconds, peak 93,454,336
bytes. The initial independent 75-digit scalar check
used .03 CPU / .04 elapsed, peak 17,612,800 bytes.
A second prime-researcher used the [cumulative widths
and differenced delivery grid](gfn_wave_quantile_audit.py)
with the [independent inherited-fee calculation](gfn_wave_prefix_audit.py).
All four schedules, offset choices, lower-neighbor and
selected scores to 18 decimals and all prices within
\(10^{-8}\) year matched in 1.08 CPU / 1.19 elapsed,
peak 76,103,680 bytes. These arithmetic checks use the
same archived recovery law. No new GPU or cloud work.
