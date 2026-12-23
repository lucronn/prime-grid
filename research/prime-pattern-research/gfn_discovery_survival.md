# Charging only the sign deficits that can reach a paid job

## Protocol before the new sample and schedule replay · December 21, 2026

The [wider schedule](gfn_wave_late_signs.md#results-at-the-same-modeled-odds)
allows the entire 40-bit population's compatibility shortfall
to reach every delivered prefix. A paid position must survive
the whole screen. Estimate a **uniform ceiling on individual
survival**. Use that ceiling on the expectation of each shortfall
and check convexity of discovery probability in padded log
exposure over the actual quota range. Contrast with substituting
a mean in the concave part of this function.

* On the same shift-four grid take the first 16,384 accepted
  draws using seed 202612212915 and uniform choice of dyadic
  bands 22 through 59, truncating at \(13\cdot2^{56}\).
  Use the [existing wheel](gfn_wave_supply.py), rejection with
  a common integer normalizer and certified progression primes.
  Stop after 400,000 proposals if necessary. Charge one
  \(10^{-9}\) upper-error tail on the fixed worst true row.
  Require survival at most .590 for every eligible primitive
  product from 46 bits to the wider cut using the previous
  four lower masses.
  Keep duplicates. Check both axes, sign convention, integer
  range, extrema, direct Jacobi comparisons and the law of
  the sampler. Seek an independent reconstruction of the
  sample and extremum. No primality labels or fitted predictor.
* Fix .590 even if a better ceiling passes. Retain the
  [count planes](gfn_wave_sum.md#one-support-plane-for-all-count-choices)
  for the two wider cases and balance the protected first
  sign sum at the earlier quota with the scaled losses.
  Keep the noise gap, both chronological late sign products,
  all earlier sample and incident debits plus \(10^{-8}\)
  and one additional T4-day. Use .07 dummy log lift and
  the union bound. Test with unit survival as a control.
  Check every shorter prefix used by delivery. Require a
  valid lower expectation without row independence, including
  short lists. Include finite dependent examples and a
  failure beyond the convexity range.
* Compare each wider schedule to its achieved score, including
  slack. Use 256 credit groups, 17 offsets, 13 checkpoints,
  adjacent quotas, both serial price routes, and the bounded
  grant controller including the two alarm cases. Require
  ten T4-years saved at each density after all costs and
  independent checks before revising the estimate. Test
  achieved savings separately at the shared adverse screen
  tariff. No inference about actual elapsed search time.
  Use one low-priority offline M4 thread with a target below
  ten CPU seconds for each of the sample and schedule checks.
  No device allocation.

## A worst row drawn before the sample

Keep the [original calibration](gfn_wave_final.md#conditioning-on-the-final-screen)
with prescribed signs, independent higher columns over the
46-bit to final range and independent terminal thinning.
An eligible primitive row surviving 46 bits must pass every compatible gate in
the remaining screen. At \(q=1+2^{24}k\) the gate strikes
with probability \(1/k\) when the Jacobi sign is \((-1)^k\).
Write \(T\) for the sum of \(1/k\) over progression primes
on this interval and \(f_i^*\) for the compatible fraction
of this mass. Then
\[
 P(i\text{ survives})\le\exp(-T f_i^*).
\]
The lower bound on T sums the [46–79 mass](gfn_wave_valuation.md),
[79–83 mass](gfn_wave_final.md#delivery-at-a-short-checkpoint)
and both [covered later masses](gfn_wave_late_signs.md#a-single-test-for-each-hypothesized-population).
These are 1.062268191059, .09674630136322, .00760143881745
and .00878699945115. Dropping the incomplete wheel tails
only from this mass lower bound is conservative.

The [sampler](gfn_discovery_survival_sample.py) uses full wheel
turns rounded up, as in the original 46-bit proposal. Each
band has lower endpoint b and \(c=\lceil b/255255\rceil\)
turns. Given that band, draw a uniform one of 92,160 wheel
residues and a uniform turn. Reject beyond the interval,
then retain with probability \(246723c/k\), then require
primality. Here \(246723=\min_b\lfloor b/c\rfloor\).
For any allowed prime position the probability per proposal
is \(246723/(38\cdot92160 k)\). Each such position occurs
once among the possible turns. The retained columns are iid
harmonic draws in the ideal draw model, including repetitions.
Conditioning on reaching the specified count before the
limit affects waiting times only.

For a fixed underlying sign population choose a row minimizing
\(f_i^*\) among all \(2400^2\) presentations, before sampling.
Hoeffding bounds its empirical compatible fraction minus its
true value by \(\sqrt{\log(10^9)/(2\cdot16384)}\) except
with probability \(10^{-9}\). The empirical minimum over
the grid is at most that empirical fraction. This direction
avoids a multiple-testing factor. No sampled maximum bounds
the population unless its error is accounted for.

There were 195,967 proposals and 16,382 distinct retained
positions. On 5,760,000 products the mismatch range was
7,878–8,525, uniquely worst at product 52,216,500,161.
Four full direct Jacobi rows and one dispersed check on
each column matched the packed calculation. The empirical
minimum .47967529296875 less the .025148039371 error
gives .454527253597 or better. Thus the upper survival
bound is .586107144334, inside the fixed \(u=.590\).
The compatibility estimate covers all presentations. Only
eligible primitive products use the stated gate law.

~~~text
k LE u64      8c28d817af85ab6bd7b9cc675a6b6b94d19b982bad51fe07ce7ade57c2182623
errors LE u16 f9e8f841a701d3d5aee524615b54297beaaf4f5232d569a4cbc7b8bc3948815c
~~~

## Expected lift at a delivered prefix

For checkpoint k let \(d=\min(k,C-T_{\rm paid})\). Follow
the [width rule](gfn_wave_shared.md#how-many-jobs-fit-the-width-budget)
and take the first \(k-d\) paid rows. Use its target credit
\(G_k\), width loss F with \(EF\le U\), and \(Ed\le L\).
At the realized screening history let \(I_i\) indicate selection
in this prefix. Then \(EI_i\le u\), because selection requires
survival. In taking this expectation, keep the signs and
the information through 46 bits fixed and integrate the
remaining screen, including its 46–79 part. The prime
calibration itself is used conditionally at 79 bits.

For the 79–83 region H, write \(a_i=(1/2-f_i)_+\),
\(A=\sum_i a_i/3600000\) over the 40-bit list. Then
\(E\sum I_i a_i\le u\sum a_i\). Likewise each eligible
distinct product injects into the full presentation grid for
the J and K regions. Use their mean positive deficits
\(b_J,b_K\) and \(L_g=11520000\). No independence assumption
between selection indicators enters this inequality.

Append d artificial independent rows with log lift .07.
The sum S of padded log lifts uses \(w_i/B+Hf_i+Jg_i+Kh_i\)
on real rows, with \(B=333192839\). Since
\(.07\ge w_1/B+(H+J+K)/2\) even at the three upper masses,
padding covers both the missing nominal half-exposures and
the missing widths. Hence
\[
 ES\ge(G_k-U)/B+
 [H(k-u\,7200000A)+J(k-uL_g b_J)+K(k-uL_g b_K)]/2 .
\]

Keep the [summed count plane](gfn_wave_sum.md#one-support-plane-for-all-count-choices)
with multiplier M but reevaluate its first sign tangent
at a different point a. For the same count log C, count
points t, derivatives \(g_i\), and sign log function S₀,
use
\[
 s=S_0'(a)/M,\qquad
 I=(C(t)+S_0(a)-aS_0'(a)+\sum g_i t_i-\log(10^9))/M.
\]
This is a deterministic consequence of the same protected
sum, valid for all a. Account for the .000217 noise gap.
With \(P=7200000,\ Q=L_g b_J^*,\ R=L_g b_K^*\)
and \(x=(k-uR)/(2M)>0\), the lower bound on expected
late exposure is the minimum over \(A=0,.002\) of
\[
 \frac{u H_0(Q-PA)+u(I_0+s_0 A)(R-Q)
       +(I+s(A+.000217))(k-uR)}{2}
  + \sum_{j=J,K}\min\{u h_j L_g(b_j^*-.001)/2,\
                           x(g_j b_j^*-c_j)\}.
\]
Here \(I_0,s_0\) are the earlier H+J plane and
\(H_0,h_J,h_K\) the individual mass floors. This follows
by successive differences. First replace the two later
deficits by their maxima. Recover at least
\(u h_j L_g(b_j^*-b_j)/2\) for the smaller actual loss.
The [chronological sign correction](gfn_wave_late_signs.md#the-gain-on-any-delivered-prefix)
is unchanged, with the new x. Minimize the joint correction
on the inactive interval and at the two active endpoints.
All remaining coefficients of the mass bounds are positive.
Set the derivative in A to zero at the old quota by bisection
in a, retaining both endpoints for every actual checkpoint.

## From mean exposure to a probability floor

At a fixed realized prefix the [conditional gate replacement](gfn_wave_final.md#conditioning-on-the-final-screen)
allows the independent surrogate with the original absolute
error. Concavity of \(\log(1-p e^z)\) bounds its padded
success below by \(F_k(S)=1-(1-p e^{S/k})^k\).
Writing \(v=p e^{S/k}\) gives
\[
 F_k''(S)=v(1-v)^{k-2}(1/k-v).
\]
Every individual modeled log lift used here lies in
\([0,.13]\). Even at the largest tested k and density,
\(kp e^{.13}<1\). Thus \(E F_k(S)\ge F_k(ES)\).
The bound holds at the actual random lift before replacing
its expectation by a lower bound. Removing the artificial
rows costs at most \(p e^{.07}L\) by the union bound.
Subtract the same gate replacement error once and keep all
delivery weights and debits. This calculation can lose
coverage at larger quotas where the curvature reverses.

## First comparison

The uniform-survival calculation recovered 111 jobs in
both cases. The bounded policy would save 7.906714 /
7.848117 T4-years. The ten-year threshold failed. Keep the
control as the current estimate at this stage. With u set
to one and the new dummy and charge, the old caps at the old
offsets score .500088223752065848 / .500088555389225299,
both below the original score targets. The new delivery
inequality alone does not explain the projected saving.

## Follow-up protocol before extra count observations

Both the survival and unit-survival versions pay for
uncertainty about H. A new direct count contributes to
the existing chronological likelihood through a single
additional update. Use the same cut, frozen sign sample,
wider quotas, all previous price gates and achieved scores.
Apply the joint formula with the count alone and again with
the .590 bound. Measure savings against the previous working
bounded schedule and the incremental difference from using
both. Require the **combined** calculation to pass the same
ten-year test on both densities with both serial prices.
Charge another T4-day and \(10^{-8}\) for both follow-up
variants. Test the identical adverse screen price. Recheck
all 13 checkpoint margins and the neighbors. These are
conditional price calculations on reused inputs, with one
new independent observation of the progression mass.

Draw exactly \(2^{19}\) proposals using Python 3.12 Random
seed 202612212916. Partition each octave 55 through 58 of k
into eight intervals with boundaries
\(\lfloor2^{e+i/8}\rfloor\), using exact integer eighth
roots. Use a wheel through prime 31 by merging the 255255
wheel and the 19,23,29,31 wheel. Draw a uniform interval,
a uniform allowed k residue per wheel in that order, then
a uniform turn rounded up as in the first experiment.
Reject excess first, then draw uniformly below k and retain
below the common factor times the interval turn count.
Count certified \(1+2^{24}k\) primes. Keep all repetitions.
Check the digest independently. Compare the normalizer to
the earlier four-octave wheel, and check the proposal law
by exact small enumeration. Target less than ten M4 CPU
seconds per sample and avoid any additional draws.

Extend each of the 4,200 already protected depth-83
products by the **same** conditional likelihood ratio
with alternative \(2\log(83/79)\). Keep the same threshold
and all previous crossings. Verify with finite conditional
models including a degenerate law. Start with the original
wider multipliers M. Refit only the H tangent to set the
new combined regional derivative just below M, checking
all individual slopes and recomputing the J and K gradients.
The J and K gradients do not depend on the H point when
the count rounding alternative is fixed, but the weights
of the six alternatives can change. Permit increasing M
to the largest recomputed gradient plus \(10^{-8}\).
Retain positive individual coefficients on all original
streams. Fall back to the preceding calculation if the
combined result cannot pass. No unobserved candidate can
be excluded by this procedure.

## What the new count established

The [refined sampler](gfn_discovery_survival_count.py)
draws from 32 intervals. The allowed k residues modulo
100,280,245,065 number 30,656,102,400. Choose independent
uniform residues from the two wheels and use CRT to combine
them. Each allowed residue therefore has equal probability.
The common factor is 1,107,954,326,496. As in the first
sample each prime in the interval has per-proposal mass
\(1/(Fk)\), with \(F=10218700800/11541190901\).
This increases the expected number of retained columns per
proposal by 1.631115979× against the earlier four-band wheel.
It says nothing about the speed of the full physical screen.

Of 524,288 proposals one failed the interval check, 22,662
failed the weight check and 501,625 reached the prime test.
There were 58,021 hits, all distinct. The octaves contributed
14,853, 14,501, 14,608 and 14,059. The point estimate of H
is .097985170060. An independent calculation generated the
intervals by repeated integer square roots, used gcd wheels,
shifted the CRT turn, then applied GMP and FLINT checks. It
matched the chronological LE u64 digest

~~~text
c1e9d7c49b6f560195152f21c31a38210c92e911416276fa32edad3472e455d6
~~~

Put \(h=2\log(83/79)\), \(z=58021,\ n=524288\).
The update to the [chronological process](gfn_wave_late_signs.md#a-single-test-for-each-hypothesized-population)
is multiplication by
\[
 (h/H)^z [(F-h)/(F-H)]^{n-z}.
\]
Under the stated fresh ideal draw law its conditional
expectation is one for interior H and at most one at the
ends, on the support of the observation. Stopping at the
first crossing, including this step, uses the same earlier
threshold. All previous bounds remain necessary, since
this last factor could be below one. For an H tangent at t,
add the log of the displayed expression at t and add
\(z/t-(n-z)/(F-t)\) to the downward gradient. The old
J and K slopes depend only on their own support points
and observations since their streams occur in every term.
All individual downward derivatives were positive.
The new H points were .0972900933710788971 and
.0972894157772537225. Both fit the original M.

## Matched outcomes on the first two designs

Keep 3,600,000 distinct 40-bit products, 3,129,803 measured
46-bit survivors, the final cut \(k<13\cdot2^{56}\)
and the conditional mean floor 1,673,666.78. All rows
pay for generation, the complete screen, transfer and
setup. Keep the mixed / plain measured rates 6.480088699 /
6.519932732 ms per step, serial verifier prices, retry caps,
41 recovery pairs, 164 independent powers, audit, proof and
independent replay, plus the extra charges above. All results
use the 45-year [bounded retry rule](gfn_wave_grant_limit.md#result)
with the original activation count. Each plan also passed
the direct tariff and exact rational unscaled serial checks.

| Design | Nominal jobs | Stress jobs | Nominal T4-years | Stress T4-years |
| --- | ---: | ---: | ---: | ---: |
| Previous | 1,562,424 | 1,578,221 | 112535.807783 | 113653.136004 |
| Survival only | 1,562,313 | 1,578,110 | 112527.901069 | 113645.287888 |
| Fresh count with u=1 | 1,562,414 | 1,578,211 | 112535.048104 | 113652.375239 |
| Both | 1,562,302 | 1,578,099 | 112527.125686 | 113644.473298 |

| Combined calculation | Nominal | .99 density |
| --- | ---: | ---: |
| Selected offset | .25 | .25 |
| Width credit | 819223197694 | 822350542533 |
| Moved block cap | 8166417 | 8223042 |
| Retry starts | 3112269 | 3143662 |
| Slow cap | 1005692 | 1014468 |
| Best score one below | .500088244294153696 | .500088566954854678 |
| Previous actual score | .500088362461610258 | .500088676974111191 |
| Selected score | .500088395231173015 | .500088714940920387 |
| Unsplit T4-years | 112614.789253 | 113733.289921 |
| Bounded saving, T4-years | 8.682097 | 8.662707 |
| Bounded saving, percent | .007714964% | .007622057% |
| Speedup | 1.000077156× | 1.000076226× |
| Adverse screen total | 112535.376354 | 113652.723966 |

The additional count reduced the survival-only allowance
by another 11 jobs or .775383 / .814590 years. The same
8.682097 / 8.662707 combined savings hold when applying
the adverse tariff to both arms. The combined comparison
also missed ten years. The prior price remains the control.

The [replay](gfn_discovery_survival.py) checked 384 dependent
complement cases, 252 short lists and 206 tight deficit
bounds. With two rows at base probability .6 and equiprobable
geometric multipliers 1 and 1.21, plugging in 1.1 overstates
the mean hit rate. The conditional-count controls included
168 paths and 120 thresholds. An independent 60-digit
calculation reproduced all six plans, neighbors and charges.
Across both alarms, the combined plans' residual headroom
exceeded \(2.52\cdot10^{-14}\) at every one of the 13
checkpoints. Stopping tails were below \(4\cdot10^{-364}\).
The price crossing is local due to integer retry jumps.
The sign and lift model, all-row prime marginal, deep supply,
rate transfer and incident calibration remain assumptions.

## Follow-up protocol for jointly balanced supporting planes

The higher H point with the old M may leave substantial
slack in the likelihood inequality. With **no further
draws**, solve simultaneously for the three positive
regional gradients equal to M, the zero derivative in A
at the old quota, and contact with the protected likelihood
threshold. For both late bands verify that the inactive
constant controls at the old quota, or account for the
remaining active term in the contact equation. Check a
candidate support with outward rounding in Arb, using the
actual rounded coefficients and both endpoints at every
short checkpoint. Retain both earlier comparisons even
if this choice wins. All planes are consequences of one
fixed event. Charge a further T4-day and \(10^{-8}\) for
this calculation. Require the original ten-year comparison
again and check that both alarm margins survive the change
of quota. Check both densities at matched and adverse
screen prices, independent support and schedule verification.
A failure retains the prior estimate. Reuse the first
two experiments' data and their original hypotheses.

## Joint support and revised 50% price

The two [fixed multipliers](gfn_wave_sum.md#one-support-plane-for-all-count-choices)
left the combined log likelihood around 7.74 below the
threshold at their new contact points. The third design
fits a support to that same event. Let \(C_+(t)\) include
the additional log factor, and define
\[
 \beta=\frac{u[P H_0-s_0(R-Q)]}{C_{\rm old}-uR}.
\]
Use the bisection in a for \(S_0'(a)=M\beta\), and choose
t and M for
\[
 -\partial_j C_+(t)=M,\qquad C_+(t)+S_0(a)=\log(10^9).
\]
Each later count is present in every hypothesis, so its
derivative is independent of mixture weights. The count
Hessian is diagonal. For H the second derivative is the
weighted mean of the second derivatives plus the variance
of the first derivatives. For the sign log it is the
variance of the weighted stake coefficients. A Newton
pilot used the three diagonal derivatives and sign slope
to eliminate t and a from the linearized equations. An
independent implementation used exact derivative formulas
and converged in seven steps to residual below \(2\cdot10^{-53}\).

The [numerical certificate](gfn_discovery_survival.py)
uses the following rounded points. It checks the whole sum
with 256-bit Arb, rounds I and s downward to twelve places,
and evaluates endpoint minima at all actual checkpoints.
Only the support inequalities are needed for coverage.

| Quantity | Nominal | .99 density |
| --- | ---: | ---: |
| M | 27089.26240306 | 27101.76156663 |
| H point | .09700291686285895 | .09700234632844024 |
| J point | .007792094160095356 | .007792078898813623 |
| K point | .009004921770693146 | .009004900549850715 |
| Sign point a | .000700147704113391 | .000697848639340165 |
| I | .113614133799 | .113616007325 |
| s | .265371139706 | .262690849424 |
| Extra summed log exposure at prior quota | 157.895651 | 158.147354 |

The minimum of M minus the regional downward gradients
was above \(2.12\cdot10^{-8}\), with absolute log contact
residual below \(3.19\cdot10^{-11}\). The constant late
corrections control at the old quota. The other branch
controls both bands only at the 800,000-job gap. Checking
only the main quota would miss that switch.

| Revised conditional schedule | Nominal | .99 density |
| --- | ---: | ---: |
| Paid cap | 1,562,267 | 1,578,064 |
| Selected offset | −.25 | .25 |
| Width credit | 819028622393 | 822343813503 |
| Moved blocks | 8166277 | 8222937 |
| Retry cap | 3112200 | 3143593 |
| Slow cap | 1005673 | 1014449 |
| Expected shortage ceiling | 3.236946 | 3.839532 |
| Best score one below | .500088161359687472 | .500088551693728692 |
| Required | .500088362461610258 | .500088676974111191 |
| Selected | .500088382620094158 | .500088699687075415 |
| Unsplit T4-years | 112612.352435 | 113730.814854 |
| Unsplit savings | 11.127877 | 11.146735 |
| **Bounded T4-years** | **112524.691365** | **113642.000729** |
| **Saved T4-years** | **11.116417** | **11.135276** |
| Percent saved | .009878116% | .009797596% |
| Speedup | 1.000098791× | 1.000097986× |
| Adverse bounded price | 112532.942034 | 113650.251397 |

The complete change removes 157 primary tests at each
density. Both ten-year gates passed after the three
additional T4-days and \(3\cdot10^{-8}\) total extra debit.
The common adverse screen surcharge leaves savings unchanged.
Using all 13 checkpoints at both alarms, the independent
audit reproduced the selected and adjacent scores to 18
places and both price routes. Permanent-stop protection
requires 359,567 / 362,697 missing grants. The respective
stop tails are at most \(6.387\cdot10^{-405}\) and
\(3.252\cdot10^{-364}\). Remaining probability margins
exceed \(4.39\cdot10^{-14}\) / \(2.58\cdot10^{-14}\).
These small margins certify the arithmetic under the
specified incident ceilings. The actual reliability of
an affordable search installation has yet to be measured.

The improvement comes from reducing uncertainty and the
expected loss allowance on the same fixed order. It gives
no observed prime enrichment or new exclusion rule. The
new timing estimates remain dominated by the number of
full tests. A follow-up should bound the value of even
perfect knowledge of the late masses and row signs before
spending more CPU on drawing progressions.

## Reproduction and resources

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_survival_sample.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_survival_count.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_survival.py
~~~

The two samplers measured 1.86 / 3.17 M4 CPU seconds.
The final full pricing replay took 5.92 CPU / 5.93 elapsed
seconds after sharing the hardware receipts. The first
complete replay used 12.70 CPU seconds because it read
them four times. Development included an empty-product
numeric type error, an early stop on the original ten-year
gate, and an infeasible toy rejection factor corrected
before the count draw. The full parent series here took
39.64 CPU / 40.67 summed elapsed seconds, peak RSS
116,736,000 bytes. The legacy width, grant and alarm
controls passed. A separate researcher reconstructed both
axes by largest prime factors, packed Euler signs, checked
all 32,768 extremal Jacobi values and reproduced the first
sample and its extremal counts. The independent samplers
and pricing audits used 27.01 CPU / 27.39 summed elapsed
seconds, peak 94,420,992 bytes. No GPU or paid compute.
No target-sized prime test or proof was run.
