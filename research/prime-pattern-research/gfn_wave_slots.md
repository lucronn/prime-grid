# Holding short-input slots open through the last screen

## Protocol before the check · December 21, 2026

Keep the [46-bit census](gfn_wave.md#conditioning-on-the-46-bit-census),
the two [joint exposure schedules](gfn_joint_exposure.md#matching-the-earlier-scores),
the [wave rates](gfn_wave_valuation.md#results-at-the-two-matched-budgets),
the intended n and paid C at each density, and the conditional
lift, prime, error, verification and incident laws. Change
the packing at 79 bits. Use the original ascending prefixes
and targets \(t_i=\min(n,.466c_i)\), including the last
prefix whose target is n. If the 79-bit counts are \(A_i\),
take the first \(n-\max_i(t_i-A_i)_+\) survivors. Reserve
one extra T4-day for the new counting, decision and replay.

* Predict that this packing costs fewer expected missing
  slots than \(1+J(n,3600000)\) in the original
  [chord bound](gfn_symmetric_budget.md#packing-and-success)
  at variance coefficient one. Require a proof from the
  existing mean floors and the exact diagonal martingale
  variance, with no independence between prefixes. Require
  weakly better width and fill chords, preserving all
  original delivery floors and cyclic omission debits.
* At the 79-bit cut require every suffix to have size
  at most \(n-t_i\). Compare the cost of this deterministic
  limit alone with the earlier 46-bit suffix limits. Then
  bound late removals on each of the seven width suffixes
  and six valuation groups using only the 79–83 mass
  floor and full-list sign deficit from the same study.
  Use the old incident capacities, both phases, all proof
  and replay charges, the old 46-bit upper valuation limits
  and the original risk reserve. Require a saving of at
  least 10 T4-years at both densities including the extra day.
  No speed credit for the new selection code.
* For controls use each 0/1 mask on eight positions with
  four successive pairs, prefix quota one per pair and at
  most four intended jobs. Compare all possible paid
  sublists and all alternative intended subsets to the
  proposed length and width bounds. Seek failures of
  taking all available jobs up to quota without the slot
  rule. Check the exact variance diagonal by enumeration
  on three rows and three successive columns with each
  column hitting either of two arbitrary masks with equal
  probability. Check the physical costs by both layer
  differences and disjoint counts. Reuse aggregate
  receipts and the existing fixed constants only. This
  is a conditional price comparison without new labels,
  feature rankings or empirical throughput assertions.

## A cap on every retained suffix

Use the original 3.6 million products in increasing order.
The eight boundaries \(c_i\) are 500,000 through 3,500,000
in steps of 500,000, then 3,600,000. Use the corresponding
[width savings](gfn_shift_four.md#supply-beyond-40-bits)
\(w_i\) from 742,662 down to 118,580 mixed bits.
At 79 bits set
\[
 D=\max_i(t_i-A_i)_+,\qquad r=n-D .
\]
Here D counts missing slots and is unrelated to the
product label in the earlier studies. Take the first r
survivors. The final boundary ensures \(r\le A_8\), and
the suffix after any boundary i contains at most
\((r-A_i)_+\le n-t_i\) selected rows. This is the
longest admissible selection since even taking every
prefix survivor leaves at most \(A_i+n-t_i\) choices.
Unused candidates stay unresolved. Apply the
[cyclic omissions](gfn_cyclic_cap.md#selecting-on-overflow)
after the late screen, keeping original indices and
requiring each guaranteed elimination to have a verified
divisor. The upper bounds on suffix populations hold for
every sublist, including one terminated on a first prime.

For \(G=nw_8+\sum_{i<8}(w_i-w_{i+1})t_i\), the intended
list earns at least \(G-Dw_1\) bits of width savings.
Indeed the count inside each boundary is at least
\(t_i-D\). In particular the list fits even the
original virtual budget since each missing job frees
at least the price of a full job less \(w_1\) mixed
steps. A loss in count must still be charged to success.

### Cost of a missing slot

Let \(m_i\) be the known 46-bit prefix counts, from
434,726 to 3,129,803. The [existing sign bounds](gfn_wave.md#conditioning-on-the-46-bit-census)
give \(E A_i\ge .565536617754m_i\). Keep all conditioning
on the prescribed signs and fresh higher lifts. For a
fixed group of m rows, the [Doob increment calculation](gfn_progression_holdout.md#joint-count-width-and-recovery-budget)
bounds the off-diagonal sum of conditional covariances
by \(34912/(K-1)\) times the diagonal at every step,
\(K=2^{22}\). For the unconditional variance under this
lift law, take expectations **before** bounding the
sum over time. On each individual row the expectations
of its conditional variances sum to the variance of
the final survival indicator, by orthogonality of
martingale differences. This is at most one quarter.
Consequently
\[
 \operatorname{Var} A_i
 \le \frac{m_i}{4}\left(1+\frac{34912}{K-1}\right)
 < .253m_i .
\]
The factor one quarter here is for expected variance.
The separate Freedman charges below use the original
pathwise factor one half.

Put \(g_i=.565536617754m_i-t_i>0\).
For a centered variable Z the inequality
\((-g-Z)_+\le Z^2/(4g)\) holds whenever \(g>0\).
Taking \(Z=A_i-E A_i\) and bounding the maximum by
the sum gives
\[
             E D\le\sum_i\frac{.253m_i}{4g_i}.
\]
The resulting upper bounds are 16.676128 and 16.964989
rows, respectively. The old missing-job charges were
at least 18.792452 and 62.401950 from the final hinge
and one rounding slot alone. Hence the new fill bound
is larger. For the width chord the old lower bound
subtracts both the old missing-job charge times \(w_1\)
and further nonnegative prefix deficits from G.
The new \(G-w_1 E D\) therefore suffices for that
chord as well.

Both arguments precede the late lifts. The
[marginal model and replacement bound](gfn_prime_dependence.md)
apply on any such sublist. Keep the old score, using
only the previous lower bounds on both chords. Padding
with unused distinct products up to n still dominates
the later count for the omission debit. The [recovery
checkpoints](gfn_prefix_recovery.md) still have at most
\(\min(k,C)\) paid originals through index k, and both
previous bounds on first-prime probability there are
monotone in the two chords. Use the old retries and
independent proof and audit budgets in full.

## Pricing the later screen on those groups

At the 79-bit selection the seven width suffixes now
have deterministic caps \(s_i=n-t_i\). Also take the
six [upper valuation bounds](gfn_wave_valuation.md#bounds-on-the-surviving-groups),
each clipped at n. Their event still costs six tails.
For each group condition on its selected members before
the late lifts. Across the original 3.6 million rows the
[joint exposure bound](gfn_joint_exposure.md#matching-the-earlier-scores)
gives total compatibility deficit at most
\(3600000\cdot.002452\). Thus a group of t selected rows
has expected removals at least
\[
        .0472(t-7200000\cdot.002452)_+ ,
\]
using \(1-e^{-.09674630136322/2}>.0472\) in the
clipped chord for 79 to 83 bits alone. The extra quarter
can only remove more. Write M for t less this lower
bound. With \(K'=2^{55}\), the same predictable variance
and positive increment bounds allow \(V=.501t\) and
\(c=t/K'\). At \(\lambda=\log(10^{10})\), set
\[
  z=c\lambda/3,\qquad
  B(t)=\min\{t,\lfloor M+z+\sqrt{z^2+2V\lambda}\rfloor\}.
\]
Every term defining this cap is nondecreasing in t,
so applying B to the pre-screen upper sizes also covers
a smaller actual group. An empty group has cap zero.
Conditional on the selection and valid sign bounds,
the failure chance for each is at most \(10^{-10}\).
Replace the previous seven early width tails by the
seven late ones. Counting the six early valuation,
thirteen late group and four earlier paid-count tails
with the fifteen sample bounds costs
\(23\cdot10^{-10}+15\cdot10^{-9}=1.73\cdot10^{-8}\),
inside the existing \(2\cdot10^{-8}\) allowance.
Other previously charged likelihood and execution
debits continue to apply.

For T paid rows let \(S_i=B(s_i)\) and \(U_a\)
denote the resulting width and valuation caps. The
guaranteed width saving and the maximum extra plain
block count are
\[
 W(T)=Tw_8+\sum_{i<8}(w_i-w_{i+1})(T-S_i)_+,\qquad
 P(T)=3T+\sum_{a=1}^6\min(T,U_a).
\]
These apply to the same retained rows. With the
replicated plain step more expensive, evaluate both at C.
The price is increasing since one additional job adds
at most \(w_1\) width savings and at most nine blocks of
\(2^{23}\) extra plain steps. The mixed-step component
alone remains increasing. If plain steps become cheaper,
the upper valuation caps no longer earn a saving.

## Matched cost and checks

| Quantity | Nominal density | .99 density |
| --- | ---: | ---: |
| Intended n | 1,654,046 | 1,670,831 |
| Paid C | 1,570,382 | 1,586,320 |
| Retained discovery and proof floor | .500088250030704 | .500088407581535 |
| Old width credit | 631,394,847,015 | 641,497,212,067 |
| Slots at 79 bits alone | 701,327,411,112 | 702,688,741,698 |
| Final width credit | 720,353,240,922 | 722,147,738,571 |
| Old upper plain blocks | 8,276,067 | 8,339,819 |
| Final upper plain blocks | 8,198,737 | 8,247,705 |
| Gross slot saving, T4-years | 14.360066 | 12.565168 |
| Further width saving | 3.906795 | 3.995742 |
| Further phase saving | .819025 | .975607 |
| Extra counting and replay | .002738 | .002738 |
| Previous campaign, T4-years | 112,812.853202 | 113,940.192066 |
| Revised campaign, T4-years | **112,793.770054** | **113,922.658287** |
| Net saving, T4-years | 19.083148 | 17.533779 |
| Net saving, percent | .016916 | .015389 |
| Speedup | 1.00016919× | 1.00015391× |

Use the published 6.480088699 ms mixed and 6.519932732 ms
plain prices. For width increase \(\Delta W\), block
decrease \(\Delta P\) and rates m and p in ms, deduct
\([m\Delta W+(p-m)2^{23}\Delta P]/(1000\cdot31557600)\)
T4-years then add one day. Quoted totals use rounded
baseline receipts. All other charges, including generating
and screening discarded rows, setup, complete tests,
retries, independent proof replay and audit are in the
matched totals. The improvement concerns the modeled
reserve for this schedule. Actual deep supply, conditional
prime hazard, sustained timing and incident calibration
remain unmeasured on a campaign.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_wave_slots.py
~~~

The [small checker](gfn_wave_slots.py) compared 6,561
alternative subsets and 2,851 paid sublists. Taking the
first survivors without the slot limits broke a suffix
cap on 46 masks. The martingale diagonal matched all
262,144 three-row laws. Each physical group bound passed
the adjacent-integer tests. Layer and disjoint width
calculations agreed. The first M4 replay used .03 CPU /
.05 elapsed seconds and 17,694,720 bytes peak RSS.
No GPU, cloud or new prime labels. A [separate replay](gfn_wave_final.md#checks-at-the-original-selection-point)
reconstructed the prices from the receipts and checked
the shortfall, both chords and the integer tail limits.
