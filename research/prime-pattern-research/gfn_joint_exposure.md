# Charging the uncertainty in signs and prime counts together

## Retrospective design · December 21, 2026

The [quarter experiment](gfn_quarter_band.md#cost-at-matched-probability)
protected the four counts separately from the signs.
A prime-researcher proposed a product of count likelihoods
and a sign witness from the existing 71,719-position
sample. Pilot estimates from that agent suggest about
37 T4-years saved at each density. These are reused
data. No new holdout or physical throughput claim.

Use the following primary replay. Require at least 30
T4-years saved in each scenario against the exact scores
on the joint quarter schedule. Preserve both T4-days,
charge one more for the calculation and replay, keep
all old debits and charge another \(10^{-5}\) against
the score. Keep the 79-bit list, lift and recovery laws,
widths, prefix pressures and all other costs. Compare
each selected cap and its predecessor.

* Use all three old count streams and the quarter
  count. For the likelihood alternatives use twice
  the log ratio of ending to starting bit widths in
  each region, divided by the respective normalizer.
  Use the full 83-bit Gram sign data, stake .15
  clipped to \(1.95s/m\), and its disjoint pairs at
  stake .98. Retain the quarter's prior worst shortfall.
  Check the full-support conversion and the endpoint
  reduction before rounding down to a billionth.
* Charge \(10^{-9}\) per likelihood product even
  allowing seven earlier nonempty stream subsets at
  two depths, 100 stakes .01 through 1 and six choices
  of alternatives, the analytic values or those masses
  rounded down to three through seven decimal places.
  The Gram data for the chosen depth enter the sign
  product whether or not its count is used. Allow two
  depths and 99 disjoint-pair stakes .01 through .99
  at the same risk. This finite family costs less than
  the extra debit. It covers these specified alternatives.
  It supplies no confidence guarantee over unrecorded
  alternative research strategies.
* Verify the product by independent finite enumeration
  with nonconstant exposure and column-dependent row
  weights in the sampling step. Check the normalization,
  logarithmic lower bounds and moment inequality.
  Use interval arithmetic for the real certificate,
  and an independent binomial and cost computation.
  No new device trial or large sample.

## A conditional product for the signs

Write \(H\) for the full mass over 79–83 and J for
the covered quarter mass. Use the [old Gram sample](gfn_progression_holdout.md#exact-distribution-of-the-sample)
with \(m=71719\) positions and \(s=65536\) sampled
rows, drawn independently with replacement from
\(C=3600000\) distinct products. Use \(R_{ij}=1\)
on a mismatch and −1 on a match. Under the true
harmonic distribution put
\[
 w_i=[E R_i>0],\quad A=E_i (E R_i)_+/2,\quad
 X_j=E_i(w_iR_{ij})/2,\quad d_i=(\sum_jR_{ij})_+/(2m).
\]
Here \(E_i\) is the full uniform row average.
The weights are fixed by true exposure before the
column sample. Given m, the column scores have mean
A and are independent. Conditional on all columns
the sampled deficits have mean \(D=E_i d_i\).
The pointwise inequality \(\bar X\le D\) follows
by bounding each weighted row sum by its positive
part. Sorting columns for storage has no effect.

Let \(\lambda=\min(.15,1.95s/m)\) and \(\gamma=m\lambda/s\).
Use the product
\[
 W=\prod_{j=1}^m\frac{1-\lambda X_j}{1-\lambda A}
       \prod_{r=1}^s\frac{1-\gamma d_{i_r}}{1-\gamma D}.
\]
Its conditional expectation given the count is one.
Integrate the row draws first, then the columns.
At zero count define W to be one. All factors are
positive since both stakes are below two.
By the chord for the row log, the column log
series and \(-\log(1-t)\ge t\) on \([0,1)\),
\[
 \log W\ge m\lambda A+
 \log(1-\gamma/2)\frac{7064441}{m}-m\phi V,
 \qquad
 \phi=-4[\log(1-\lambda/2)+\lambda/2],
\]
provided \(V\ge\overline{X^2}\). The row numerator
uses \(2\sum_r d_{i_r}=7064441/m\). The two omitted
linear terms sum to \(m\lambda(D-\bar X)\ge0\).

### Moment from disjoint pairs

Let \(C_{il}=m^{-1}\sum_jR_{ij}R_{lj}\).
Expanding the square gives
\(\overline{X^2}\le E_{i,l}(C_{il})_+/4\).
For the \(r=s/2\) disjoint sampled pairs write
\(U=(C_{il})_+\). Given the columns these are iid,
including possible duplicate rows. Their empirical
mean is at most \(\sqrt Q\) and their empirical
second moment at most Q, where the observed
\(Q=2352463704/(rm^2)\) uses **all** squared signs.
With \(\eta=.98\), multiply the normalized factors
\((1-\eta U)/(1-\eta E U)\). Its conditional mean
is one. Use
\(\log(1-\eta u)\ge-\eta u+[\log(1-\eta)+\eta]u^2\)
for \(0\le u\le1\). Markov's inequality at
\(\alpha=10^{-9}\) gives an upper bound outside
that tail,
\[
 V=\frac14\left(\sqrt Q+
 \frac{-\log(1-\eta)-\eta}{\eta}Q+
 \frac{\log(1/\alpha)}{r\eta}\right).
\]
The pair event and the likelihood event use a union
bound because they share row data. The resulting V
is .001105762389966018 rounded upward, and
\(\log W\ge10757.85 A-9.375187441379\).

## A likelihood bound on total exposure

For each stream use the count \(z\), proposals N and
normalizer F from the [sampling laws](gfn_quarter_band.md#simultaneous-mass-bound).
Let u denote the true mass on **that** support and
\(h_*\) twice the log ratio of the bit endpoints,
with the new endpoint \(83+\log_2(5/4)\). The log
ratio of the alternative and true binomial laws is
\[
 {\cal L}(u)=z\log(h_*/u)+(N-z)\log((F-h_*)/(F-u)).
\]
This gives an expectation-one likelihood factor
for each stream for interior probabilities and an
expectation at most one at degenerate probabilities.
The alternative only defines the likelihood.
It imposes no equality between \(h_*\) and u.
Multiply all four factors by W. First integrate
the fresh quarter sample given the original data,
then condition on the original counts for W and
integrate the independent original streams.
The expected product is at most one.

By convexity, at any interior t with
\(g=z/t-(N-z)/(F-t)>0\) we have
\({\cal L}(u)\ge{\cal L}(t)+gt-gu\).
All three old supports have \(u\le H\), including
the trimmed one, and the fourth has \(u=J\).
At \(t=.09685387546610\) in the first region and
.00779525677667 in the second, the respective sums
of g are 24500.000000061 and 24500.000005577
rounded up. With \(M=24500.00001\), subtracting
\(M(H+J)\) is conservative. Tangents can be chosen
after the count observations because they bound the
same likelihood pointwise.

On the likelihood and moment events this yields
\[
 H+J\ge
 \frac{\sum_i[{\cal L}_i(t_i)+g_i t_i]
   -9.375187441379+\log\alpha+10757.85A}{M}.
\]
The [192-bit replay](gfn_joint_exposure.py) evaluates
the charge before rounding. The intercept and slope
are approximately .104138249816028905 and
.439095918188124115. The finite selection debit
covers \(8400+198\) tails of \(10^{-9}\) each
within \(10^{-5}\). The original sample debits of
\(3.6\cdot10^{-8}\) and \(8\cdot10^{-9}\) are retained.

## Matching the earlier scores

We need the full-support shortfall A. Adding back
the omitted old mass changes each exposure fraction
by at most \((4\cdot4223/2^{55})/.09674630136322\).
Thus the old paired bound gives \(0\le A\le.002452\).
Use the [two-region inequality](gfn_quarter_band.md#combining-two-regions-on-the-same-list)
with \(L_0=1-7200000A/n\) and
\(L_1=1-11520000\cdot.002046745514357/n\).
Throughout the interval \(L_0>L_1>0\).
Use the old lower limit .09674630136322 for H
and the new affine expression for \(H+J\). The
resulting removal bound is affine plus a concave
function of A. Its minimum occurs at an endpoint.

| Density | At A=0 | At A=.002452 | Removal floor |
| ---: | ---: | ---: | ---: |
| 1 | .050686647456533 | .050686225431607 | .050686225 |
| .99 | .050687150813382 | .050691865285903 | .050687150 |

Keep the same 3,271,642 actual survivors through
44 bits, 1,677,600 lower mean supply through 79 bits,
higher lifts, prime-density assumptions, ordering,
[cyclic omissions](gfn_cyclic_cap.md#selecting-on-overflow),
width discounts, incident law and sustained device
rates as in the quarter study. Only directly verified
divisors eliminate rows with certainty. The totals
include the complete screen, proof, independent
verification, recovery and audits. Prices use
6.450033048 / 6.313053088 ms per mixed / plain step.

| Quantity | Nominal | .99 density |
| --- | ---: | ---: |
| Intended positions | 1,654,046 | 1,670,831 |
| Paid cap C | 1,570,382 | 1,586,320 |
| Retry starts | 3,128,327 | 3,160,000 |
| Slow allowance | 1,010,181 | 1,019,036 |
| Binomial excess rows | 46.445256686 | 45.496802569 |
| Omission debit | .00002957579458714501 | .00002868074670997758 |
| Score at C−1 | .500088077987665 | .500088240518367 |
| Previous score target | .500088168273785 | .500088379043066 |
| New score | **.500088250030704** | **.500088407581535** |
| Initial T4-years | 109,110.105911 | 110,215.560181 |
| Retry T4-years | 1,170.709444 | 1,182.562387 |
| Fixed T4-years | 119.125625 | 119.125625 |
| Screening and three extra days | 1,953.681937 | 1,953.681937 |
| Prior T4-years | 112,390.704754 | 113,507.801643 |
| New T4-years | **112,353.622917** | **113,470.930130** |
| Saved T4-years | **37.081837** | **36.871513** |
| Saved percentage | .032994% | .032484% |
| Speedup | 1.000330046× | 1.000324942× |

Both 30-year gates pass at the matched scores.
These are smaller modeled reserves for the same
screen. There is no new physical enrichment or
throughput observation. The model uncertainties
in candidate supply, higher lifts, target prime
density, equipment and production faults remain.

## Checks and reproduction

The [driver](gfn_joint_exposure.py) checks 36 finite
count outcomes, 1,792 sign cases with exact rational
expectations and 1,005 log inequalities. A separate
implementation used 16,128 small sign cases and
72-digit decimals. Its binomial recurrence started
at modal scale \(10^{55}\) in both directions,
sharing the prior pressure and price functions.
Both cap crossings and totals agreed. To regenerate
the old counts and signs see the [Gram protocol](gfn_progression_holdout.md#exact-distribution-of-the-sample)
and [paired sampler](gfn_sign_pairs.md#offline-reproduction).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_joint_exposure.py
~~~

Two M4 runs including the count-control addition
used 3.43 CPU / 3.54 wall seconds, peak 77,332,480
bytes. Independent work used 1.60 CPU seconds on the
price replay, .45 on controls including a corrected
zero-row rational initialization, and .22 on pilots
and constants. No fresh prime draws, GPU or cloud work.

Next test sharing powers of common seeds across the two
axes of the progression screen, including composite
control positions and the cost of forming the inverses.

## Repricing at a slower measured control

A [newer shift-four receipt](gfn_warp_variants.md#shift-four-on-a-free-t4)
supplies a second price scenario. Apply the archived
peak-control rule to the earlier reference data and
this released run only. Its mixed and plain paired
prices are 7.252794350 and 7.198244316667 ms,
with draw and export fees of 23.203218 and
7.853344 ms. The original 6.450033048 and
6.313053088 figures above are retained for the
matched comparison. The [replication](gfn_warp_variants.md#shift-one-on-a-second-free-t4)
reports drift outside its stability gate. At this
replay the second receipt still had an unresolved
assignment in its local budget file. This computation
uses only the first fully released new receipt.
No challenger speedup is applied.

| Schedule | Nominal T4-years | .99 density T4-years |
| --- | ---: | ---: |
| Former cyclic 83-bit | 126,040.761825 | 127,300.798871 |
| Quarter with combined mass | 125,949.643468 | 127,204.875510 |
| Joint sign and count likelihood | **125,907.975915** | **127,163.444289** |
| Saved against former cyclic 83-bit | 132.785910 | 137.354582 |
| Saved percentage | .105352% | .107898% |
| Speedup | 1.001054627× | 1.001080142× |

The new nominal price is 12.064% above the same
schedule at the previous phase timings. The net
probabilities remain .500088250031 and .500088407582
under the same incidence assumptions. Direct step
accounting gives 456,567,813,436,966 mixed and
66,045,530,868,146 plain initial steps nominally,
460,932,255,083,830 and 66,981,414,292,336 stressed.
Pricing these together with the common overheads
and mixed-rate retry allowance agreed to \(10^{-40}\)
T4-year with the main price function.

At this faster-of-the-two phase cost applied to
every step, the [ranking stress](gfn_rank_envelope.md#testing-against-the-observed-inventory)
allows at most 13 jobs per year and 166,165 on
one tenth of this nominal price. Both fit within
the earlier, more generous job bounds. The same
462,189-job threshold now corresponds to 35,021.275
T4-years in this sensitivity.

To reproduce the prices, use the local receipt and
the two prior price modules. The operation is read-only.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u - <<'PY'
from decimal import localcontext
from contextlib import redirect_stdout
import gfn_warp_variants_replay as w
with localcontext() as ctx:
    ctx.prec=60
    with redirect_stdout(None):
        four=w.parser.replay("four","3842d64da95c40868804786802073be0")
        rates, draw, export=w.prices([four],w.previous())
    print('Baseline and boundary fees',rates[1],draw,export)
    w.updated_schedules(rates,draw,export)
PY
~~~

The stopped two-receipt replay, first-receipt pricing
and direct step check used 4.36 M4 CPU / 4.44 wall
seconds in total, peak RSS 79,314,944 bytes.

### Closure of the second receipt

The [complete two-run replay](gfn_warp_variants.md#reproduction)
now sees both assignments released. It reproduces
125,907.975915 and 127,163.444289 T4-years for the paired
reference at the slower rates. Neither challenger passed
both gates. This second check used 1.98 M4 CPU / 2.06 wall
seconds, peak RSS 79,183,872 bytes, with no additional device
work. The earlier single-receipt result above is historical.
