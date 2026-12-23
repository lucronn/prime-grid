# Matched campaign prices for sustained GFN timings

[The calculator](gfn_ring_campaign_cost.py) prices the split-column
schedule and each control using one paid list per density. Supply,
success model, checkpoint policy, proof, independent verification and
recovery follow the [joint campaign](gfn_joint_exposure.md) and
[46-bit update](gfn_wave_valuation.md). Supply, density and incident
rates are modeling assumptions. A timing comparison needs sustained
mixed and plain rates on both shapes under the same accounting rule.
The [position study](gfn_ring_position.md) alone measures a narrower
part of the computation.

## Inputs and charges

Pass milliseconds per mixed step, plain step, draw and export, preferably
as Decimal values at full receipt precision. Use common draw and export
prices for a matched comparison. They default to 23.203218 and 7.853344.
Each call returns a tuple ordered by nominal density and .99 density.

~~~python
from gfn_ring_campaign_cost import prices, detail

nominal, stressed = prices(mixed_ms, plain_ms, draw_ms, export_ms)
first, second = detail(mixed_ms, plain_ms, draw_ms, export_ms)
~~~

The first pair are total T4-years. The second pair are
[Cost records](gfn_inverse_price.py). The total sums primary jobs,
retries, fixed charges and screen. The phases field already appears in
primary and retries. Screen includes the [wave pricing](gfn_wave.md#projected-cost-at-matched-odds),
lower depths and extra days, totaling 1,517.543111211 T4-years at
both densities. Each retry uses the slower rate and the 1.05 premium.
A 1 ms change to draw or export adds the respective 683 or 684 calls
times \(318C+1.05R\) milliseconds for C paid jobs and R retries.
Archived verification and schedule construction run once per process.

## Both phase orders

Write \(a_i=v_2(D_i)\) and \(L=2^{23}\). A paid subset of size C moves
\(B=3C+\sum_i a_i\) blocks from mixed to plain. For mixed and plain
rates m and p this contributes \(BL(p-m)\) milliseconds relative to
the common base. Maximize the charge over both possible endpoints.
When \(p>m\), the [upper valuation caps](gfn_wave_valuation.md#bounds-on-the-surviving-groups)
give \(B\le3C+\sum_{a=1}^6\min(C,T_a)\). At equal rates the term vanishes.

For \(p<m\), bound the complementary sets with \(a_i<a\) under the same
46-to-79 lift assumptions. Each full 40-bit set contains every member
of its surviving 46-bit subset. Giving all members the same hypothetical
later lifts bounds the actual paid count in that set from above.
The [same count calculation](gfn_wave_valuation.py) yields \(U_a\).

| a | Full count with valuation below a | Cap \(U_a\) |
| ---: | ---: | ---: |
| 1 | 879,313 | 532,655 |
| 2 | 1,841,011 | 1,112,291 |
| 3 | 2,629,139 | 1,586,932 |
| 4 | 3,212,082 | 1,937,883 |
| 5 | 3,470,237 | 2,093,277 |
| 6 | 3,570,241 | 2,153,470 |

At least \(\max(0,C-U_a)\) paid rows have \(a_i\ge a\). Summing gives
\(B\ge3C+\sum_{a=1}^6\max(0,C-U_a)\). Both endpoints increase by at
most nine blocks per extra job. Adding the maximum width increase to
nine blocks still leaves a positive mixed step count per additional
job, so pricing at the paid cap covers any shorter list.
The 15 sample risks, seven width caps, two sets of six valuation caps
and four other tails cost at most
\(15\cdot10^{-9}+(7+6+6+4)\cdot10^{-10}=1.73\cdot10^{-8}\),
inside the existing \(2\cdot10^{-8}\) debit. This one joint event
covers both orders and every timing comparison.

## Offline checks · December 21, 2026

| Quantity | Nominal | .99 density |
| --- | ---: | ---: |
| Paid jobs | 1,570,382 | 1,586,320 |
| Retries | 3,128,327 | 3,160,000 |
| Lower moved blocks | 6,206,964 | 6,286,654 |
| Upper moved blocks | 8,276,067 | 8,339,819 |
| Mixed width credit | 631,394,847,015 | 641,497,212,067 |
| Archived cooperative reference, T4-years | 112,812.853202160 | 113,940.192065571 |
| Synthetic swapped rates, T4-years | 113,286.030168422 | 114,418.204277326 |
| Synthetic tie at mixed rate, T4-years | 112,704.217809322 | 113,830.668623270 |

The reference reproduces [both earlier estimates](gfn_wave_valuation.md#results-at-the-two-matched-budgets)
using full-precision mixed and plain rates of approximately 6.480088699
and 6.519932732 ms. The two synthetic controls exercise the other
branch and the tie. All three cases passed direct endpoint maximization,
independent draw and export perturbations, and a 1% uniform phase
reduction that saved exactly 1% of the phase charge to within
\(10^{-40}\) T4-year. The two block formulas matched 756 small
extremal-list checks. Offline replay used 4.37 CPU / 4.49 wall seconds
on the M4 with 91,947,008 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_campaign_cost.py
~~~
