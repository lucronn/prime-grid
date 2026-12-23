# Price of the plain phase after the 46-bit census

## Design before the combined replay · December 21, 2026

The [wave screen](gfn_wave.md#projected-cost-at-matched-odds)
retained the full 40-bit upper count of expensive plain steps
and its previous width allowance. The measured 46-bit census
permits a tighter conditional budget. A pilot using rounded
rates suggests about 11.6 nominal T4-years from the valuation
bound and .97 from the width update. This study reuses the
same data and assumptions.

* Reproduce the two wave costs at the nominal and .99 densities
  before pricing any change. Reuse both archived device runs,
  the prior arithmetic receipts, matching rule, 25% timing
  premium, full setup per 64 windows, extra day and all earlier
  charges for proof, retries, recovery and replay. Keep the
  same candidates, survivor caps, selection, probability and
  reliability assumptions.
* Recheck the 46-to-79 sample bounds at outward endpoints.
  Use the six upper valuation tails from the existing
  40-bit census as supersets of the 46-bit groups. For small
  groups bound the sum of nonnegative compatibility deficits
  by that of the worst 430,000. Apply one more count bound
  to the last width suffix using that same rule. Report the
  result also with the unrefined small suffix and with all
  small tails left at their original sizes.
* Require the new joint risks to fit the earlier count debit,
  all six old large suffix ceilings to agree, nondecreasing
  charges up to the paid cap, agreement with exact finite
  sublist controls, and a reduction above ten T4-years
  on both matched totals. Reject this valuation credit when
  the plain phase is cheaper. No new GPU trials or census.

## Bounds on the surviving groups

Let \(a_i=v_2(D_i)\) in the original 3,600,000 distinct products,
\(N_i=(16D_i)^{2^{23}}+1\). Each paid row moves \(3+a_i\)
blocks of \(L=2^{23}\) steps from mixed to plain, relative to
the common shift-one charge. The replicated cooperative engine
costs 6.480088699 ms per mixed step and 6.519932732 ms per
plain step. The price function therefore uses an **upper**
bound on moved blocks. The [prior budgets](gfn_progression_budget.py)
controlled the opposite tail for engines with cheaper plain steps.
[Phase price rule](gfn_inverse_price.py) · [Original histogram](gfn_shift_four.md#proof-price-and-phase-ordering)

For \(a=1,\ldots,6\) take the full 40-bit group with \(a_i\ge a\).
The true post-46 group lies inside it. Apply the same 46-to-79
lifts hypothetically to all members, including any already struck
through 46 bits. For every assignment of the lifts, counting
the enlarged group dominates the number available to pay for.
There is no need to assume independence of different groups or
of a survivor and the later selection rule.

For any fixed group of t rows write \(f_i\) for the compatible
fraction of harmonic mass H of the progression primes in this
interval and \(e_i=(1/2-f_i)_+\). The [46-bit replay](gfn_wave_supply.py)
and its [fixed worst subset argument](gfn_progression_holdout.md#one-fixed-worst-subset)
give \(H\ge1.062268191059\) and average deficit at most
\(d=.015386471596\) on every subset of at least \(r=430000\).
In particular the sum on any smaller group is at most rd,
since adding rows to reach r only increases that sum. Conditional
on the prescribed signs and independent higher lifts, each row
is removed with probability at least \(1-e^{-Hf_i}\). The chord
through one half, continued horizontally, now yields
\[
 \text{mean removals}\ \ge .412062186205
       \max(0,t-2d\max(t,r)).
\]
Here .412062186205 rounds \(1-e^{-H/2}\) down at the mass
floor. The extension to r enters only the deficit bound.

Take \(K=2^{22}\). For each group, the [variance and increment
bounds](gfn_progression_holdout.md#joint-count-width-and-recovery-budget)
are \(V\le t(1+34912/(K-1))/2<.505t\) and \(c=t/K\).
With M equal to t minus the lower removal count, set
\(\lambda=\log(10^{10}), z=c\lambda/3\). The cap is the
smaller of t and
\(\lfloor M+z+\sqrt{z^2+2\lambda(.505t)}\rfloor\).
Each cap costs \(10^{-10}\) in tail probability. Use these
on the six valuation groups and the seven real 46-bit width
suffixes. The original 15 sample bounds, these 13 tails and
four other paid-count tails cost at most
\(15\cdot10^{-9}+17\cdot10^{-10}=1.67\cdot10^{-8}\),
within the charged \(2\cdot10^{-8}\). The supply, density
and fault assumptions are those of the earlier calculation.

| Minimum a | Original 40-bit count | Cap without deficit extension | Cap with extension |
| ---: | ---: | ---: | ---: |
| 1 | 2,720,687 | 1,642,053 | 1,642,053 |
| 2 | 1,758,989 | 1,062,879 | 1,062,879 |
| 3 | 970,861 | 587,870 | 587,870 |
| 4 | 387,918 | 387,918 | 236,528 |
| 5 | 129,763 | 129,763 | 83,482 |
| 6 | 29,759 | 29,759 | 23,780 |

For any paid count C the total moved blocks are bounded by
\(B(C)=3C+\sum_{a=1}^6\min(C,T_a)\), using the last column.
Each row contributes one unit to each of its \(a_i\) levels.
The six earlier large suffix caps are 1,626,634, 1,364,828,
1,102,908, 841,154, 578,833 and 316,727. The seventh falls
from 87,062 to 58,062. In the [width formula](gfn_progression_holdout.md#joint-count-width-and-recovery-budget)
the seventh width difference is 44,661, so this last decrease
credits another 1,295,169,000 mixed bits at either paid limit.
The bound applies simultaneously to any paid subset on the
joint event. At each increment in C the extra width credit is
at most 742,662 bits and the block bound grows by at most nine.
Their sum in steps is below the baseline mixed step count per
job. The charge is increasing, so evaluation at the full paid
limit covers a smaller realized list.

## Results at the two matched budgets

The [offline replay](gfn_wave_valuation.py) evaluated the full
price function and checked the change directly. For added width
credit \(\Delta W\), decrease in moved blocks \(\Delta B\)
and step times m and p in milliseconds, saved T4-years equal
\[
  \frac{m\Delta W+(p-m)L\Delta B}{1000\cdot31557600}.
\]
The mixed and plain rates in this expression use the full receipt
precision. Both prices include the 1,458.859898 T4-year high
screen with setup, 58.675 through the earlier widths, the prior
extra days, fixed costs, recovery, retries, proof and independent
confirmation.

| Quantity | Nominal | .99 density |
| --- | ---: | ---: |
| Paid jobs | 1,570,382 | 1,586,320 |
| Discovery and proof probability | .500088250030704 | .500088407581535 |
| Prior upper blocks | 9,370,211 | 9,449,901 |
| Revised upper blocks | 8,276,067 | 8,339,819 |
| Prior mixed bits credited | 626,689,448,622 | 636,791,813,674 |
| Revised mixed bits credited | 631,394,847,015 | 641,497,212,067 |
| Valuation saving without extension, years | 9.431488 | 9.600292 |
| Valuation saving with extension, years | 11.588406 | 11.757210 |
| First six width savings, years | .700262 | .700262 |
| Seventh width saving, years | .265952 | .265952 |
| Reproduced wave budget, years | 112,825.407822 | 113,952.915490 |
| Revised budget, years | **112,812.853202** | **113,940.192066** |
| Incremental saving, years | 12.554620 | 12.723424 |
| Incremental saving % | .011127 | .011166 |
| Incremental speedup | 1.00011129× | 1.00011167× |

Compared with the [pre-wave cooperative budgets](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
of 113,261.546648 and 114,389.054316 T4-years, the combined
savings are 448.693446 and 448.862250 T4-years, .396157% and
.392400%, or 1.00397733× and 1.00393945×. The incremental
change comes entirely from tighter bounds on the same workload.
A full campaign at these prices depends on sustained hardware
performance, the assumed higher lifts and prime density, and
the incident model.

## Reproduction and checks

The driver uses the prior [sample statistics and receipts](gfn_wave.md#resources-and-replay).
It checks the KL inequalities directly at conservative decimal
endpoints, the harmonic chord, all eight mean floors and the
adjacent-integer tail cutoffs with 192-bit Arb arithmetic.
Exact controls covered 20,160 subset choices and 756 checks
of the layer formula. A separate 75-digit Decimal calculation
reproduced the six large suffix counts. An independent inversion
of the inequalities reproduced all 13 caps and both valuations
and widths. Pricing at the displayed nine-place millisecond
rates changed the savings by less than .00000021 T4-year.
The two archived device reports in each experiment
were checked locally. The replay used 4.54 CPU / 4.79 wall
seconds on the M4, peak RSS 93,765,632 bytes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_valuation.py
~~~
