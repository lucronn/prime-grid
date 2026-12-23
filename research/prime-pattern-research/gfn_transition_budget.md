# Pricing a search with protected eleven-field handoffs

## Protocol · December 21, 2026

The [short paired projection](gfn_dither_budget.md) used
measured refresh fixtures with zero additional cost for a
protected export or fresh random data. Test whether the two
separate phase prices still reduce the 50% budget once the
[long trial](gfn_dither_export.md) supplies both endpoints.
Use the existing supervised experiments and offline receipts.
Require the original verifier and its positive joint gate,
including a saving on both phases at both endpoints. Require
at least 500 additional modeled T4-years saved at both rates
against its uniform transfer to adopt a more detailed transfer
as a substantial refinement. Report smaller gains directly.

Keep the same shallow population, ordered jobs, moment bounds,
79-bit screening invoice, two execution debits, incident laws,
winner proof and independent verification. Recompute the
adjacent scores and the effects of increasing both incident
means with the frozen recovery limits. Retain all six-field
retry prices and the five percent premium on incremental
retry charges. Test the old uniform rule, the fractional
list-preserving bound over all 7,071 cells and a shortened
prefix rule. Use the lowest passing cap at each quota. Use the
higher of the earlier fixture peak and all actual draw, upload
and refresh times, and the highest protected conversion time
including all starts. Charge 683 draws and 684 exports per
interval. Price 100 ms extra per export as a sensitivity.
Do not combine timing gains with the separate reduced-draw
proposal. Fail closed on missing or inconsistent receipts.

Allow either ordering of the two positive gains. Reuse the
[bin inequality](gfn_dither_budget.md#an-extra-saving-from-the-price-order)
with the positive parts of the two coefficients when bounding
the shortened list. If the valuation coefficient is positive,
keep the four mixed prefixes, 4,000 buffer and variance one.
Use the minimum repriced cell for the rounding allowance.
If the coefficient is nonpositive, drop its term entirely,
preserve the list and omit the rounding allowance. Check
the cap on finite survivor patterns with both gain orders.
Report any failure of the gates and identify which measurement
sets each price. A successful projected price still depends
on sustained throughput, protected scheduling and fresh draws.

## Handling both orders of phase gains

Retain the original job charges \(C=F+16b\), mixed and plain
rates r and s, \(L=2^{23}\), \(P=L(s-r)\), and \(a=v_2(D)\).
For mixed and plain reductions \(\alpha,\beta>0\), let
\[
 \lambda=\alpha/r,\quad K=L(\alpha-\beta),\quad
 G_0=332192650\alpha-(8L-1)(\alpha-\beta).
\]
The plain length is exactly \(8L-1+aL\). The maximum loss of
155 mixed steps to the odd order divisor is already covered in
332192650. At any occupied bin, the guaranteed saving is
\[
 g=G_0-Ka+\lambda\max(0,16(b-1)-Pa).
\]
This holds for either ordering of the two reductions because
only the coefficient of excess width has to be positive.
In particular
\[
 C-g\le (1-\lambda)C+c+da,\qquad
 c=\lambda(F+16)-G_0,\qquad d=K+\lambda P=L(s\alpha/r-\beta).
\]
The sign of d depends on *relative* phase savings. If
\(d\le0\), then for every original packed list of at most n
jobs with invoice at most A, the new invoice fits
\((1-\lambda)A+n\max(c,0)\). This preserves all jobs under
arbitrary shortages. A positive d requires the earlier
valuation bounds and rounding budget if using that policy.

The [driver](gfn_transition_budget.py) checks 6,144 small
survival and quota combinations with both signs of d and
both signs of c. Four require dropping a suffix under a
deliberately restrictive valuation limit. The original
short-block regression also reproduced the 2,048 finite
cases, 38,227 mixed-prefix configurations, prices, adjacent
quotas and incident thresholds. A separate agent checked
the two gain orders and the possible slack in the fractional
budget. A relaxation constrained only by total old price
can use more than n fractional jobs. Its upper bound still
holds for every original list.

## Replay and prices

The [two protected trials](gfn_dither_export.md#reproduction-and-receipts)
passed their release and meter checks. Both showed zero metered
CU. The low report arrived at 158.482 seconds. Its final idle
receipt at 452.891 seconds includes a wait for account reconciliation.
The report hashes, source manifests, timing order, fault injections
and comparisons passed the strict joint replay. Across 12,484
steps per engine, the measured reduction including each transition's
own draw and conversion was 9.784552%. The pricing model instead
takes maxima and includes proof, independent replay, setup, the
79-bit screen, checking and the full previous retry charges.

The low ratio of mixed peaks sets 5.3903609822 ms. The earlier
high short trial sets 5.5549011641 ms for plain steps. The peak
draw and protected export are 19.006243 and 4.154600 ms. Now
\(c=3781.353005\) seconds and \(d=-.079672618\) seconds,
so the allowance for valuation and for extra truncation is zero.
Repricing all 7,071 cells gives the following results.

| At the 50% target | Nominal | 99% prime rate |
| --- | ---: | ---: |
| Original jobs | 1,654,351 | 1,671,076 |
| Net probability one job below | .500087431463 | .500087411391 |
| Net modeled probability | .500087641424 | .500087619116 |
| Six-field years | 109,789.802846 | 110,872.347325 |
| Boundary charges in years | 265.511013 | 268.195237 |
| Uniform years | 101,735.451444 | 102,736.447080 |
| Fractional years | 101,320.861471 | 102,317.658317 |
| Preserved list, both phase prices | **101,320.679890** | **102,317.473340** |
| Preserved list with 100 ms extra | 102,468.435778 | 103,476.832640 |
| Saved vs six-field | 7.713943% | 7.715967% |
| Speedup | 1.083587× | 1.083611× |
| Last passing / next failing incident increase in ppm | 109 / 110 | 79 / 80 |

The refinement saves **414.77 and 418.97 years** over the
uniform transfer, below the 500-year research threshold.
The direction matches the independent calculation. The economic
effect is smaller than predicted because the low mixed peak
increased. With these fees the nominal model is 636.38 years
above the optimistic short-run projection. A [weighted sign
calculation](gfn_weighted_signs.md) and [private row removal](gfn_private_prefix.md)
use this same signed inequality and different recalculated
quotas. Actual prime yield, sustained execution, incident laws,
durable state and the full parallel screen are unmeasured.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_transition_budget.py 319498f0e02b4a078d21b224b3e44ec4 f0152f1858fb42c7935e690e4675e37c
~~~

The strict joint replay and full pricing pass used 2.27 CPU /
2.32 wall seconds on one low-priority M4 thread, peak RSS
398,901,248 bytes. This analysis used archived device runs.


