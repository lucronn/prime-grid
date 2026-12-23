# Can quartic tests replace the least productive Mersenne tests?

## Protocol before the comparison · December 20, 2026

The [previous mix](prime_norm_window_wheel_quarticportfolio.md)
replaced expensive quartic work with cheap 9M Mersenne work.
A harder comparison replaces the tail of a sorted Mersenne
search with quartic slots. While the GPU runs Mersenne tests,
let one CPU thread check their proofs and spend the remaining
time preparing **a single batch at depth 61**. Longer initial
screening can then fit before the first quartic power. Try
one batch ending at any of the eight [existing endpoints](prime_norm_window_wheel_quarticopening.md).
Use the original cumulative 92% quota for that single stream
even when the allocated count is smaller. Require the largest
of the three original floors in all three models. Keep the
full quartic fixed fees, per-slot charges and slower confirmed
square rate. Include the earlier all-quartic price as a control.
The 16-step folded-sign measurement has no timing credit here.

Use the December 20 Mersenne inventory through 450,615,392,
full exponents, free archived screening and the existing modeled
conditional hazards. Presume that those hazards apply on quartic
misses. Compare against a pure Mersenne search with the same
inputs, ordering rule, CPU overlap and allowances. For every
Mersenne candidate charge 1% additional GPU work, one hour
setup and transfer, plus the power-10 native proof and independent
verification at the plan's upper exponent and worst odd count
as in the previous mix. Charge 100 years once for a deterministic
Mersenne proof, audit and independent confirmation on a hit.
Use the Mersenne execution debit .0020021 plus the full quartic
debit whenever both families enter. Use 31,557,600 seconds per year.

Use the slower 9M mean and the stock 11M control from the longest
checked trajectory, the [49,280-step crossover](mersenne_crossover_t4.md).
Separately price the 6,272-step six-way stock control and the
[8,320-step stock control](mersenne_lane_correction.md#integrated-t4-result).
Use each report's projected complete checked span divided by
its own mean span length as a proxy. Also test the faster 9M
mean with the longest 11M trial. All exponents within each plan
receive the same proxy rate. Count no benefit for an experimental
10M implementation. These are archived calibrations, with transfer
to other exponents, exact stock operation, reliable recovery,
power-10 deployment and sustained clock rates assumed.

Rank Mersenne tests by GPU seconds per unit of negative log
failure. Derive a lower bound allowing fractional tests, free
quartic screening, unlimited supply, no shortage, and the
most favorable slot price and probability at depths through
61. Test whether any mixture could save 5% in this model.
Use the fractional price to construct whole-test schedules.
Require feasibility at every score, check one fewer Mersenne
test and the CPU time accounting. Reprice the chosen schedule
at 2 ns per phase and at the older 156.62/48 second independent
CPU price. Report the 99% hazard sensitivity. Treat a reversal
across measured timings as failure of a general speedup claim.
Use a single low-priority local thread, with no new GPU work.

## Additional checks frozen after the first replay

In the longest 11M scenario seven bins saved 1.18%, while the
slower CPU control reversed the direction. Four bins were the
cheapest smaller choice. Recheck both frozen endpoints on the
same fresh CPU sample. Use seeds 20270103117 and 20270104117,
eight primes each from the upper half of TF61, with the earlier
panels excluded. Run three rotating scalar, whole and partitioned
passes on each plus both existing positive controls with the
[CPU oracle](prime_norm_window_wheel_quarticdualtime.c).
Require every strike list to agree and positive control hits.
Count budget misses against 10 microseconds plus 1.6 ns per
phase. Charge the larger of the two vector maxima plus a full
setup and the generation allowance. Also retest both batches at
2 ns and at the older CPU verifier rate. This is a follow-up
sensitivity, with the original timing comparison kept intact.

For the original eight-release order, check the lower bound
provided by the independent reviewer using two prices for the
remaining Mersenne hazard. Also invert the unlimited ideal
quartic bound. Find the least improvement in cost per unit of
hazard necessary to save 5%, 10% or 50% against all-Mersenne.
Repeat after removing the extra mixed execution debit to
isolate its effect on the conclusion.

## Screening question before running the inverse calculation

Use the same Mersenne pool to check whether a candidate selector can
save 10%, 50%, 90% or 99% of elapsed time. Grant its features for free.
For each budget compute the greatest available prior hazard by
fractional knapsack after reserving the winning proof time. Report
the minimum relative increase in conditional hazard needed to recover
the discovery target. Separately bound how many tests fit by selecting
the least expensive exponents regardless of their odds. Compute the
fraction of the original pool's modeled hit events the selector needs
to retain. State the extra assumptions needed to convert this to a
positive-class recall requirement. These are necessary conditions
for future experiments. The exponents in the archive are unlabeled.

## Results at matched odds

A seven-bin batch saves **1.1798%** against all-Mersenne when
the longest archived 11M comparison sets its price. The two
faster 11M controls reverse the direction. Under either faster
price, even ideal quartic tests at the specified depth ceiling
cannot improve the mixed cost with the two debits. Retire the
previous eight-release truncation as a speedup over all-Mersenne.
Retain the single batch as a conditional alternative.

The [cost replay](prime_norm_window_wheel_quarticexchange.py)
reconstructed 2,329,787 exponents and kept the 2,328,340 covered
by the two plans. Price every primary from scratch. For a plan
with limit \(P\) use \(L=\lceil P/1024\rceil\). At checked price
\(t\) seconds per advance and \(v\) CPU seconds per independent
square, the per-test seconds are
\[
 g_p=(1.01p+L+10+96\cdot1033)t+4624,\qquad
 b_p=(L+40+7680)v+11\cdot196.405.
\]
The fixed 4,624 s includes one hour of setup and transfer and
1,024 seconds of proof I/O. The two calibrations for \(v\)
come from [four updates and an older 48-step run](mersenne_proof_power.md).
Both have \(\max b_p<\min g_p\). Every verification can finish
under the next primary. Use preemptible CPU screening whenever a
proof is unavailable. For scan time S and the first m Mersenne
jobs a conservative time to release the quartic batch is
\[
 \max\left(\sum g_p+\max b_p,\ S+\sum b_p\right).
\]
Indeed the last proof requires at most the charged drain. The
previous proofs consume their sum during GPU time. All other
CPU time can be assigned to scanning, including any time needed
after the last replay. With S zero this also prices all-Mersenne.
This assumes concurrent CPU and GPU throughput and timely proof
handoff. The installed power-7 default must be changed to power
10 for this scenario. The 100-year winning reserve is a sensitivity
allowance. A hit still requires deterministic proof, audit and
separate confirmation.

The common probability floor is .500087571661. At that floor the
all-quartic plan needs 60 extra slots at its existing depths,
2,182,785 total, for 259,385.81 years. The Mersenne-only score
is .500087618561 on 2,046,661 exponents including all 727,173
in the 9M range. The maximum is 450,000,029. Each of the three
11M reports passed the pinned digest check and its historical
validator. Their measurements cover short trajectories. Checked
ms below use the projected cost of a complete proof span divided
by the mean number of steps at the measured exponent.

| 9M ms | 11M ms | M only, years | Ideal mixed floor | One batch, years | Saving vs M only |
|---:|---:|---:|---:|---:|---:|
| 7.261895 | 8.794308 | 209,440.84 | 206,887.81 | 206,969.77 | 1.17984% |
| 7.261895 | 7.862353 | 193,579.96 | 194,978.60 | 195,016.71 | −0.74220% |
| 7.261895 | 7.603843 | 189,180.39 | 190,619.10 | 190,655.61 | −0.77979% |
| 6.689922 | 8.794308 | 204,764.55 | 202,211.52 | 202,293.48 | 1.20679% |

The first row uses 1,518,131 Mersennes followed by 510,056
quartics, 18,474 fewer primary tests than all-Mersenne. This
saves 2,471.08 years or 1.01194×. Seven bins contain 2,579,625
eligible TF17 and 2,436,596 eligible TF18 positions. Charge the
full 595,259-slot quota for shortages. The minimum joint score
is .500087731252. Removing the last Mersenne yields .500087564572,
and removing a quartic instead yields .500087569119. Both fail
the floor. The independent audit reproduced the two crossings,
all three scores and the elapsed cost. The hit probability
conditional on the other family's misses remains an assumption.
A 1% reduction in both Mersenne hazard and quartic slot probability
lowers the joint minimum to .496597386437 on the frozen lists.

## CPU cost and the shorter alternative

Under the first row, Mersenne primaries and native proofs take
146,342.23 GPU years. Concurrent checking consumes 15,671.32 CPU
years and the seven-bin scan costs 99,502.77 more. The quartic
powers and charges then consume 60,527.52 years. At 2 ns per
phase the first delivery still fits. With the slower CPU verifier,
the same mix takes 224,541.01 years at 1.6 ns and 244,889.71
at 2 ns. The old CPU rate is sufficient to reverse the comparison.

A four-bin alternative uses 341,855 quartics and 1,693,075
Mersenne jobs. Its modeled minimum is .500087606122. At the
same long 11M rate this costs 207,418.04 years and saves
**0.96581%** (1.00975×). Charging both slower CPU rates together
gives 207,418.07 versus 209,440.88 years. It survives that CPU
sensitivity. Both faster 11M prices already defeat the ideal
mixed bound, so neither batch is a universal recommendation.

All three executions on the same 16 fresh high inputs and two
positive controls agreed on every scalar and vector list. The
control hit counts were 78 and 72 for four bins, 138 and 147
for seven. Across all three visits to the panel each width
had 0/288 high vector times over budget. The largest four-bin
and seven-bin times were 31 and 29 microseconds. Charging
each maximum plus 10 microseconds setup and full generation
cost fits with the fast verifier for both widths. The strongest
timing evidence is limited to this one small panel.

## Fractional bound and search algorithm

Let \(h_i=-\log(1-p_i)\) for candidate probability \(p_i\).
The Mersenne archive uses the [existing conditional model](mersenne_transform_schedule.py).
For floor f, Mersenne execution debit d and quartic debit D,
target \(T=-\log(1-f-d-D)\). Set D to zero for Mersenne alone.
Sorting Mersennes by \(g_i/h_i\) gives the least GPU price
\(\Phi(z)\) to purchase hazard z with fractional tests. It is
convex by increasing marginal cost. Rounding the final test up
constructs a list for at most one extra test price.

Give the quartic side unlimited supply, free screening and zero
shortage. At depth up to 61 grant every test the cheapest primary
cost \(c=332192807\cdot .01126881273587\) seconds and the greatest
modeled probability \(61(1.781072425)/332192809\), with hazard
\(h_*\). This is an explicit ceiling on credited hazard. For
each \(0\le\lambda\le c/h_*\), required GPU seconds are at least
\[
 \lambda T-\sum_i\max(0,\lambda h_i-g_i).
\]
Each Mersenne can contribute its discount once. Each quartic costs
at least its credited hazard times the multiplier. Choose the
smaller of \(c/h_*\) and the marginal Mersenne price at T and add
the winning reserve. This gives the ideal mixed column above.
An independent calculation directly summed the discounts and
agreed to .00001 year. If the original eight-release quartic
prefix is required, evaluate the two supporting lines at the
all-Mersenne marginal and \(c/h_*\) against the remaining hazard.
The maximum plus prefix cost is piecewise linear. Check every
release boundary and the two lines' intersection. Even in row
one this costs at least 209,682.73 years, above all-Mersenne.

For the single batch keep its entire quota in the shortage
penalties. Compute the maximum multiplier \(1+w\) across the
exponential and both rational checks, and the smaller slot hazard
h. At n quartic slots a sufficient Mersenne hazard is
\(z=T+\log(1+w)-nh\). Linear interpolation in Mersenne prefix
hazard gives the fractional CPU and GPU prices. With the quartic
primary cost added, the GPU branch is convex and the CPU branch
is increasing because the CPU verification price per Mersenne
hazard is below the quartic GPU price per hazard. Their maximum
is unimodal. Search it at integer n, round Mersenne work up
and recheck the boundary using all three decimal scores at the
actual endpoint. The resulting whole list is feasible under the
model. The reported ideal bound covers any ordering under its
assumptions. Numerical thresholds use floating-point archive
probabilities and are reported to limited precision.

Inverting the bound gives these necessary improvements in
**quartic hazard per GPU second** over the ideal TF61 price,
even with free screening and unrestricted supply.

| 11M price with slower 9M | Save 5% | Save 10% | Save 50% |
|---|---:|---:|---:|
| 8.794308 ms | 1.10460× | 1.21296× | 2.43148× |
| 7.862353 ms | 1.23979× | 1.36415× | 2.63091× |
| 7.603843 ms | 1.28334× | 1.41298× | 2.69216× |

Omitting D lowers the 10% gates to 1.20110×, 1.35105× and
1.39948×. A faster square alone would need to reach roughly
9.29 ms in the first row or 7.98 ms in the third even with D
and those favorable supply assumptions.

## What a predictor would have to retain

The two-plan inventory has prior total hazard .7799922132.
Under the independent model a successful selection event implies
the archive has a hit. To deliver probability \(f+d\) before
execution losses it must retain at least **92.7065% of pool-hit
events**, since \((f+d)/(1-\exp(-.7799922132))=.9270653\).
This concerns at least one discovery in a pool. With independent
retained-hit indicators and per-prime conditional retention \(r_i\),
convexity gives \(-\log(1-r_i p_i)\le r_i h_i\). Thus the
hazard-weighted mean of \(r_i\) must reach at least 89.4029%.
No additional independence assumption is needed for the event ratio
once the prior probability of any hit is specified.

Under a hard time budget, grant all predictive features for free.
Let S include those features and any independent policy randomness.
Consider the list the policy would follow if every test failed,
using only binary outcomes after S is fixed. Its prior hazard is
at most the fractional knapsack optimum H for that GPU budget.
If \(F(S)\) is the true conditional chance of missing on that list,
Jensen's inequality requires
\(E[-\log F(S)]\ge-\log E[F(S)]\ge-\log(1-f-d)\).
Dividing the last quantity by H gives a necessary lift over the
best prior hazard. A separate count ceiling selects the cheapest
tests irrespective of their probabilities. The two ceilings can
describe different lists. Deduct the fixed 100-year reserve in each.

| Time saved in row one | At most this many tests | Maximum pool fraction | Best prior hit chance | Minimum hazard lift |
|---|---:|---:|---:|---:|
| 10% | 1,874,599 | 80.51% | 47.56% | 1.0803× |
| 50% | 1,148,298 | 49.32% | 33.92% | 1.6832× |
| 90% | 263,602 | 11.32% | 9.66% | 6.8654× |
| 99% | 25,683 | 1.10% | 1.04% | 66.7241× |

At the faster 7.603843 ms control, 90% savings would allow
238,426 tests, requiring 7.5721× lift. These are rejection
thresholds for testing new information, with no predictive credit
in the calendar. The archived candidates remain unresolved and
unreserved. Transfer from a different family would need validation.

The three main local passes used 5.00, 5.34 and 5.45 CPU seconds,
5.24, 5.59 and 5.74 wall seconds, peak RSS 380,010,496 bytes.
The extra CPU panel pilot used 1.03 CPU and 1.11 wall seconds.
The two independent inventory checks used 4.79 and 5.10 CPU
seconds. All calculations used a low-priority M4 thread and
archived GPU records.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticexchange.py
~~~

## Matched timing update fixed before joint repricing

After the T4 service recovered, both folded-sign trials passed
the prespecified timing and arithmetic gates. Reprice both
same-assignment arms with the same Mersenne inputs, floors and
screening model. Preserve all earlier tables above. Compare the
two winning single-batch times at each rate, and also retain
pure Mersenne as an option at both rates. Use the same older
eight-release prefix for the prefix lower bound. Separate the
effect of the matched code change from between-trial variation.

## Folded signs applied to the search

The [new T4 rates](prime_norm_window_wheel_quarticfold.md#long-confirmation)
put the two matched all-quartic schedules at 254,725.91 and
253,337.84 years at the common .500087571661 floor. Across
the two families, use each arm's measured slower mean in
the same single-batch solver. Include Mersenne alone as an
available choice. Apply no separate speed multiplier.

| 9M ms | 11M ms | M only | Best batch before | Best batch after | Matched saving with M option |
|---|---:|---:|---:|---:|---:|
| 7.261895 | 8.794308 | 209,440.84 | 205,793.95 | 205,406.41 | 0.18831% |
| 7.261895 | 7.862353 | 193,579.96 | 194,774.92 | 194,669.61 | 0% |
| 7.261895 | 7.603843 | 189,180.39 | 190,651.24 | 190,632.32 | 0% |
| 6.689922 | 8.794308 | 204,764.55 | 201,117.66 | 200,730.12 | 0.19269% |

The long 11M control gives **205,406.41 years** at .500087675932
with the slower 9M input, down 4,034.43 years or 1.92629%
(1.01964×) from Mersenne alone. Folding itself accounts for
387.54 years of matched savings (1.00189×). The two lists have
1,439,156 then 1,435,852 Mersennes and 587,331 then 590,581
quartics. Both use seven bins. Removing the final Mersenne in
the folded plan yields .500087516400, below the floor. Reducing
both assumed rates by 1% gives .496597331263. The ideal mixed
lower bound is 205,319.45 years, just 86.96 years lower.
The slower M4 verification calibration increases the frozen
seven-bin price to 228,611.93 years. The four-bin fallback
costs 206,451.78 years under both slower CPU charges, saving
1.42718% against the corresponding Mersenne control.

At the faster two 11M timings, even the new ideal mixed bounds
of 194,628.06 and 190,595.51 exceed their respective Mersenne
controls. A 10% saving at the current modeled hazard still
requires at least 1.18406× the new quartic efficiency under the
long control or 1.37931× under the fastest control. The previous
prefix lower bounds are specific to the original square price.
Their new values for the longest and fastest 11M timings are
208,221.74 and 190,616.83 years with the slow 9M price.

A separate exact rational enumeration matched the fractional
discount formula in 972 four-job cases. A direct simulation
agreed with the CPU prioritization clock on 18,225 three-job
cases. The matched rerun and final original-price regression
cost 5.55 and 5.67 CPU seconds and 5.74 and 5.88 wall seconds.
Both repeated the earlier CPU panel, again without timing
misses. They provide no new independent inputs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticexchange.py --fold
~~~

An independent inventory pass recomputed both receipt prices,
all six scores, the dual floors and the two nominal mixed
totals to .00001 year. Removing one quartic also fails at
.500087513799 for the folded plan. Its fixed lists break even
against pure Mersenne near 8.30397 ms per 11M step with the
nominal CPU. The CPU begins delaying that batch above 2.04517
ns per phase at the long calibration. Independent replay cost
4.98 CPU seconds, 5.07 wall seconds, peak RSS 264,617,984 bytes.
