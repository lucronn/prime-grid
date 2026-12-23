# Repricing the GFN list with both measured phase gains

## Protocol · December 21, 2026

Two [archived T4 trials](gfn_dither_device.md#replicated-t4-results--december-21-2026)
give different calibrated step savings for mixed and plain
arithmetic. The earlier transfer used the smaller gain and a
2.1-million-second uniform price ceiling. Use the same paired
engine, protected state assumptions, incident bounds, prefix
quotas and 79-bit screen. Reuse the measurements. No device
or cloud work. Test the following two transfers.

* Keep every selected list, including shortages, under the
  [original prefix recovery budget](gfn_prefix_recovery.md).
  Use the 7,071 occupied valuation and price bins. Maximize
  the remaining initial charge as a fractional knapsack over
  the old budget. An independent preliminary calculation put
  the binding bin at valuation three, price level 528 nominally
  and 535 under stress. Verify the dual and compare with the
  simpler analytic bound at valuation three. Require savings
  of 600 years at both rates over the old paired transfer.
* In a separate policy allow a suffix to be dropped on price
  overflow. Bound the sum of selected valuations via the
  28 cheap price prefixes where each valuation threshold
  is impossible. Set each target 40,000 below its mean floor,
  clipped to [0,n]. Add a minimum repriced job to cover integer
  rounding. Charge the expected number of additional dropped
  jobs at the highest thinned marginal probability and subtract
  the independent draw risk. Require the original probability
  floor at both quotas and at least 20 additional years saved.
  Check both policies on small lists with exhaustive survival
  patterns, including a counterexample to using the mean alone.
* Rebuild both price lists and original scores. Use the same
  conservative operation calibration, worst measured refresh,
  5% premium on incremental retry costs, full proof and replay
  budgets. Report estimates at 0 and 100 additional ms per
  conversion and the break-even tariff. Show the unmeasured
  assumptions and separate the gain from changing the budget
  calculation from the measured device timing.

## Reuse of the measurements

Both [receipt sets](gfn_dither_results.py) replayed and the
paired engine won after refresh in all eight half comparisons.
For mixed and plain phases the upper calibrated paired prices
were 5.348248477 and 5.554901164 ms. The corresponding
reductions from the reference are
\(\alpha=.000539573434845,\ \beta=.000512656244724\)
seconds per step, rounded here for display. These are the same
short-block rate transfers as the earlier comparison. The
observed pooled paired saving including the measured refresh
was 6.609% across the two endpoints. Long-run behavior and
protected input handoff need separate measurements.

Write \(r,s\) for the old mixed and plain rates,
\(L=2^{23},\ P=L(s-r),\ u=16\) seconds and
\(F=2012699.691418\ldots\) seconds. For each shallow input
let \(a=v_2(D)\), and let x be the excess width over 332,192,807
bits. The [verified bin](gfn_valuation_order.md#price-construction)
and its charge are
\[
 b=\left\lceil(rx+Pa)/u\right\rceil,\qquad C=F+ub.
\]
The smallest step count after the order divisor is
\(S=332192650\). There are \(8L-1+aL\) plain steps.
Define
\[
 G_0=\alpha S-(\alpha-\beta)(8L-1),\quad
 K=(\alpha-\beta)L,\quad \lambda=\alpha/r.
\]
Every job saves at least \(G_0+\alpha x-Ka\) initial
seconds before the extra boundary fees. Reprice it conservatively
at \(C-g\) using the bin alone, where
\[
 g=G_0-Ka+\lambda\max(0,u(b-1)-Pa).
\]
The lower bound on x follows from the ceiling. Here
\(G_0=177435.947167\) seconds, \(K=225.797756\) seconds
and \(\lambda=.09164228180\). The driver checks
\(C-g\ge F-G_0>0\) and \(g>0\) on every occupied cell.

## Two transfers preserving the entire original list

Use A for the original hard initial budget. First, for
\(\rho=(G_0-3K)/(F+u+3P)<\lambda\), the per-job inequality
\[
 g\ge\rho C-(K+\rho P)(a-3)
\]
follows by substituting the definition and bounding the
positive part at slope \(\rho\). The sum of \((a-3)_+\)
over the entire shallow population is 2,557,519. Thus every
original list fits
\((1-\rho)A+(K+\rho P)2557519\). This accounts for any
shortfall in the number of jobs.

For the stronger bound let \(m_i\) be the shallow count of
cell i. Maximize \(\sum_i(C_i-g_i)y_i\) subject to
\(0\le y_i\le m_i,\ \sum C_i y_i\le A\). The fractional
relaxation fills in increasing \(g_i/C_i\). At the last
partial cell let \(\rho=g_i/C_i\). The explicit upper bound
\[
 (1-\rho)A+\sum_i m_i(\rho C_i-g_i)_+
\]
equals the fractional value. It holds even for a list that
leaves budget unspent. The two quotas were slack in the
relaxation. At the nominal budget it used 1,649,891.098162
fractional jobs including 721.098162 of 2,325 in the final
cell \((a,b)=(3,528)\). At 99% density it used 1,666,603.812693
including 1,379.812693 of 2,287 at (3,535). The dual matched
to within \(10^{-35}\) seconds in the replay. Independent
rational pricing using the original floor-second budgets
matched the displayed prices to cents.

## An extra saving from the price order

Use the same intended list after screening. Before any prime
tests, take the longest prefix whose \(C-g\) bill fits the
new cap below. Preserve all nominal recovery barriers at their
original job indices, including any beyond the shortened list.
Write V for the sum of valuations on the original packed list.
The bin inequality gives
\[
 \sum(C-g)\le (1-\lambda)A+cn+dV,\qquad
 c=\lambda(F+u)-G_0>0,\quad d=K+\lambda P>0.
\]
Here \(c=7013.911409\) and \(d=363.969631\) seconds. Positivity
of c permits the quota n even under supply shortfall.

For each \(1\le j\le28\), let \(S_j\) count deep survivors of
the shallow prefix \(ub<jP\) of size \(C_j\). Every member has
\(a<j\). If the original list includes any job with \(a\ge j\),
it first includes all \(S_j\) jobs. Thus for every outcome
\[
 V\le\sum_{j=1}^{28}(n-S_j)_+.
\]
The first five shallow sizes were 361,427, 1,221,862, 2,460,088,
3,788,242 and 4,796,675. Use the [sign prefix bounds](gfn_sign_prefix.md)
with \(m_j=.3712C_j\), variance at most .769 times the actual
mean and \(\tau_j=\min(n,\max(0,m_j-40000))\).
Define \(F'=F-G_0\) and the hard cap
\[
 V_*=\sum_j(n-\tau_j)+F'/d,\qquad
 A'=(1-\lambda)A+cn+dV_* .
\]
If Z jobs are dropped then
\[
 F'Z\le d\sum_j(\tau_j-S_j)_+ .
\]
Indeed a positive overrun is at most the right side minus
\(F'\). Removing a final job saves at least \(F'\), so the
extra allowance absorbs rounding up to a whole job. Using
the [one-sided expected shortage](gfn_valuation_order.md)
after scaling each survivor count down to mean \(m_j\) gives
\[
 E Z\le\frac d{F'}\sum_j\min\left(\tau_j,
 \frac{\sqrt{(m_j-\tau_j)^2+.769m_j}-(m_j-\tau_j)}2\right).
\]
No independence between prefixes is used.

Apply the [prefix recovery proof](gfn_prefix_recovery.md)
to the shortened list. In the independent surrogate with
marginals reduced to their inverse-height floors, each
discarded job costs at most \(p_*=pH/332192807\) of
probability by the union bound. The same upper loss applies
to each prefix. Nonnegative checkpoint weights sum to at
most one. Hence subtract \(p_*E Z\) once in addition to
the existing single replacement error. This argument does
not require an upper bound on the actual prime marginals.
Subtract another \(10^{-19}\) for randomized arithmetic
[lifting](gfn_dither.md) under the specified independent
draw and protected transition assumptions.

| Quantity | Nominal | 99% prime rate |
| --- | ---: | ---: |
| Quota | 1,654,351 | 1,671,076 |
| Original gross initial budget, seconds rounded up | 3,336,494,473,886 | 3,370,274,258,817 |
| Valuation allowance | 3,875,349.381249 | 3,942,249.381249 |
| Repriced initial cap, seconds rounded up | 3,043,744,487,926 | 3,074,570,273,524 |
| Expected additional jobs dropped, upper | .006337 | .006498 |
| Extra probability debit, upper | 2.684e−9 | 2.725e−9 |
| Score one job below | .50008742877886 | .50008740866610 |
| Score at quota | .50008763874009 | .50008761639094 |

The original floor .500087571661 still passes in both cases.

## Total cost and sensitivity

Use the [existing hard recovery caps](gfn_prefix_recovery.md),
the 2,727.50069602 T4-year screen, both execution allowances
with the incident adjustment, full proof, dispute resolution
and independent audit costs. Give no step discount on retries.
For \(m=318n+1.05J\) pay
\(m(683\cdot16.310935+684x)/1000\) seconds. The first term
covers the maximum measured draw fixture and refresh. Here x
is the extra milliseconds per conversion including protected
decoding and any extra cost for genuine independent draws.
Use the full quota for fees even if the list is shortened.

| Initial policy | Nominal T4-years at x = 0 | Nominal at 100 ms | 99% rate at x = 0 | 99% rate at 100 ms |
| --- | ---: | ---: | ---: | ---: |
| Six-field reference | 109,789.80 | 109,789.80 | 110,872.35 | 110,872.35 |
| Earlier uniform transfer | 101,402.74 | 102,550.50 | 102,400.37 | 103,559.73 |
| Analytic at valuation three | 100,741.51 | 101,889.27 | 101,732.15 | 102,891.51 |
| Fractional, every original list | 100,740.95 | 101,888.70 | 101,731.58 | 102,890.94 |
| Shortened prefix allowed | **100,700.05** | **101,847.81** | **101,690.88** | **102,850.24** |

The uniform-to-fractional reductions are 661.79 and 668.79
years. Trimming adds 40.90 and 40.70 years. Both predeclared
tests pass. At zero extra charge the nominal reduction from
the six-field projected price is **9,089.75 years** (8.27923%,
1.090266×), and 9,181.47 years (8.28112%, 1.090288×) under
stress. The added tariff breaks even at 791.96 and 791.94 ms.
The nominal improvement over the earlier timing transfer is
702.69 modeled years from the revised budget calculation.

The fixture used deterministic tables. Sustained phase rates,
protected conversion and fresh table costs, prime density,
screen supply and conditional incident rates still require
evidence. Zero extra charge is an optimistic sensitivity.
For the established reference use the six-field column until
the remaining requirements are measured.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_budget.py
~~~

The [driver](gfn_dither_budget.py) checked 2,048 small
survival and quota cases, including 349 positive trims and
627 overruns without the rounding allowance or trimming.
It reproduced the archived phase calibration and inventory,
both original costs and all adjacent scores. Two independent
replays agreed on the fractional bound. A separate compressed
calculation reproduced the valuation allowance, loss, scores
and total charges for the shortened policy. The M4 replay
used 1.45 CPU / 1.47 wall seconds with peak RSS 399,327,232
bytes. Independent work including an alternate weighted
bound and smaller buffer comparisons used about 5.9 CPU
seconds. No new device measurements or prime labels.

## Larger valuation prefixes · follow-up protocol

An independent extension suggested that cheap and expensive
valuations can coexist inside a useful cutoff. For the first
four valuation thresholds allow every larger price prefix.
Choose the largest guaranteed contribution to the count
of low valuations after charging every high-valuation
entry in that prefix as available. Use the stronger of
the original prefix floor plus the individual floor on
new low entries, and the sign-exposure bound of the full
prefix assigned to low entries alone. Cap the target by
the quota minus the high count. Use variance at most the
mean for these subsets. Use a buffer of 4,000 across all
28 targets. Require independent agreement on cutoffs,
both score transitions and a further 15-year projected saving
at both rates. Check the clipping inequality for every small
configuration. Include the effect of 100 ms extra per boundary.

### Follow-up derivation and result

Fix a threshold j and an enlarged prefix containing the original
\(C_j\) entries. Write l for its shallow count with \(a<j\), h
for its remaining count, and Y for the deep survivors among
those l low entries. The number of selected jobs with \(a\ge j\)
is at most \(\max(h,n-Y)\). Either the packed list ends inside
this prefix or it passes every low survivor. Hence for
\(0\le\tau\le n-h\) that number is at most
\(n-\tau+(\tau-Y)_+\). If \(h>n\) take the trivial bound n.

The guaranteed low mean is at least
\[
 m=\max\left(.3712C_j+.1490(l-C_j),\
 l\exp[-.520\cdot1.901667(l+h)/l-1/510]\right).
\]
The first term uses the individual survival floor on additional
low entries. For the second, the sum of nonnegative compatible
exposures on the low subset cannot exceed the sum over the
whole prefix. Apply the existing simultaneous sign bound to
that prefix and Jensen to the l low entries, retaining the
individual logarithm correction. The [covariance row
bound](gfn_sign_prefix.md) gives \(\operatorname{Var}Y\le E Y\)
for any fixed subset, so the shortage bound applies with
variance coefficient one. All cutoffs are functions of the
shallow inventory and simultaneous bounds alone.

For each of the first four thresholds maximize
\(\max(0,\min(n-h,m-4000))\) over cutoffs, using the larger
mean on a tie. For higher thresholds keep the original pure
prefix, reducing the buffer to 4,000. Apply variance coefficient
one throughout and use the same one-job rounding allowance.
All 38,227 small cases through prefix length six passed.

* Nominal inclusive cutoffs were 306, 368, 417 and 433.
  The cap rounds up to 3,043,247,528,043 seconds with expected
  additional omissions below .050932 jobs. The adjacent scores
  .50008740989095 and .50008761985120 bracket the floor.
  Total at zero additional tariff **100,684.30 T4-years**,
  saving 15.75 years over the initial shortened policy and
  9,105.50 years (8.293574%, 1.090436×) against the six-field
  model. At 100 ms the total is **101,832.06**. Break-even
  additional charge 793.33 ms.
* At 99% prime rate the cutoffs were 308, 368, 420 and 437.
  The cap rounds up to 3,074,066,083,190 seconds with expected
  additional omissions below .055279 jobs. The adjacent scores
  .50008738821096 and .50008759593581 bracket the floor.
  Totals are **101,674.90** and **102,834.26** T4-years at
  0 and 100 ms. The first saves 15.98 years over the initial
  shortened policy and 9,197.44 years (8.295526%, 1.090459×)
  against the corresponding six-field model. Break-even
  additional charge 793.32 ms.

Independent compressed pricing reproduced the cutoff bins,
tail bounds, costs, both adjacent scores and finite checks.
The expanded M4 replay used 1.58 CPU / 1.62 wall seconds,
peak RSS 400,064,512 bytes plus .41 independent CPU seconds.
The original quotas and proof reserves apply. At frozen caps
a common increase of 81 ppm in both incident means gives
.500087572323719 nominally, and 82 ppm gives .500087571601133,
below the required floor. At the lower prime rate 44 ppm
gives .500087572097969 and 45 ppm gives .500087571491997.
The incident replay used 1.60 CPU / 1.71 wall seconds at
400,195,584 bytes peak RSS. An independent calculation used
.04 CPU seconds and confirmed both integer transitions.
