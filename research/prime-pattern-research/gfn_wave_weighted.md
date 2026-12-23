# Whole-list pricing from a weighted survival bound

## Protocol before replay · December 21, 2026

Keep the [single-cohort discovery model](gfn_wave_prefix_law.md#single-cohort-comparison-before-pricing),
including uniform permutation, zero discovery credit for height,
the \(5\cdot10^{-8}\) log-rate reduction, population hinge and
all earlier debits. Use the same 3,129,803 rows through
46 bits and the [256 archived rank endpoints](gfn_wave_quantile.txt).
The experiment tests a price bound on those rows. It consumes
no new primality labels and trains no predictor.

* For each of the 256 guaranteed widths H bound the total
  deficit \(\sum_i (H-w_i)_+Y_i\) over the **entire** list
  surviving the final screen. Use the two-stage suffix
  upper means, weighted predictable variance
  \(.505\sum_i(H-w_i)_+^2\), maximum positive increment
  \(\sum_i(H-w_i)_+/2^{22}\) and a one-sided Freedman risk
  of \(10^{-12}\) per H. Charge all 256 tails. Maximize
  the resulting guaranteed mixed-step credit at each cap.
* Check every survival mask and every retained subset on a
  small uneven width profile, including empty and short lists,
  all affordable caps and an adverse average-width control.
  Check weighted path variance and positive increments by
  exact enumeration on a small two-column lift model with
  both positive and negative pair covariance. Compare the
  layer sums to direct formulas for every pivot.
* Preserve the six upper valuation groups and all screening,
  recovery, proof, independent replay and audit costs. Allow
  a sixth additional T4-day for computing and replaying the
  credit. Reprice caps 1,572,256 and 1,588,129 and adjacent
  scores against .500088250030704 and .500088407581535.
  Also compare at the exact previous selected scores, allowing
  one extra job. Reject a saving of 80 T4-years unless that
  net reduction holds in both density scenarios and at both
  comparisons. Compare to the old whole-list price in each
  case. Keep these model projections separate from observed
  hardware timings and prime yield.

## A price bound for every retained subset

For the [shift-four inventory](gfn_wave_quantile.md#two-bounds-from-one-earlier-list)
of \(N=(16D)^{2^{23}}+1\), condition on the ordered 46-bit
screen and the prescribed signs. Each guaranteed mixed-step
saving \(w_i\) comes from the upper product at the end of
the row's rank slice. The weights are fixed before the
remaining lifts. Let \(Y_i\) indicate survival from 46
through \(83+\log_2(5/4)\) bits, and put
\[
 l_i=(H-w_i)_+,\qquad S_H=\sum_i l_iY_i .
\]
For every paid subset A of T survivors,
\(\sum_{i\in A}w_i\ge TH-S_H\). If a job at full width
costs F and a mixed step costs m, then at any \(T\le C\)
the primary charge before the plain surcharge is at most
\[
       T(F-mH)+mS_H\le C(F-mH)+mS_H .
\]
Here \(F>mH\) at every pivot. The [six valuation caps](gfn_wave_final.md#supply-with-a-final-cut)
give the same nondecreasing upper surcharge as before.
Thus \(CH-S_H\) is a credit **against the cap invoice**,
including for short lists. The inequality holds for
the actual paid list in any order. We still draw the
uniform permutation required by the [whole-list delivery
proof](gfn_wave_prefix_law.md#a-single-aggregate-condition).
At each recovery checkpoint k take the first
\(\min(k,\sum_iY_i)\) live jobs in that order. The
selection depends only on count. The same deficit limit
charges at most \(k(F-mH)+mL_H\), plus the cost of
\(3k+\sum_a\min(k,U_a)\) moved blocks at the retained
valuation limits \(U_a\). Both expressions increase
with k, so their values at C cover all the checkpoints
jointly, including a partial last group. The retry and
terminal reserves apply separately as before.
Charge a budget violation as failure by a union bound,
without conditioning the discovery calculation on success
of the price bound.

## One upper tail per pivot

On the existing simultaneous sign events, for any suffix
of t rows the [early removal floor](gfn_wave_valuation.md#bounds-on-the-surviving-groups)
and [late removal floor](gfn_wave_slots.md#pricing-the-later-screen-on-those-groups)
give upper mean maps
\[
 h(t)=t-.412062186205(t-.030772943192\max(t,430000))_+,
 \qquad j(t)=t-.0472(t-17654.4)_+ .
\]
For a random 79-bit suffix count X, \(E X\le h(t)\),
and the late mean conditional on that history is at
most \(j(X)\). The extra quarter-band can only reduce
the count. Increasing concavity of j gives
\(E j(X)\le j(h(t))\). Apply this to the suffix of
size \(n-m_{a-1}\) starting at each rank slice a, with
\(n=3129803\), \(m_0=0\) and \(m_a\) the archived
cumulative size. Writing \(l_a\) for the common deficit
in that slice and \(l_0=0\), the weights increase, so
\[
 E S_H\le M_H=\sum_{a=1}^{256}
       (l_a-l_{a-1}) j(h(n-m_{a-1})) .
\]
The same sign bounds cover all slices.

For clarity, the [measured first inventory](gfn_wave_transfer.md#measured-removals)
already includes all progression primes below \(2^{46}\).
Since \(q=1+2^{24}k\), the next interval is exactly
\(2^{22}\le k<2^{55}\). The [dedicated early sample](gfn_wave_supply.py)
used all 33 dyadic bands starting at \(2^{22}\) with
92,218 accepted positions. The [outward endpoint audit](gfn_wave_valuation.py)
certified harmonic mass at least 1.062268191059 and
average compatibility deficit at most .015386471596
on the worst 430,000 of the original 3,600,000 rows.
Here deficit is \((1/2-f_i)_+\) at compatible fraction
\(f_i\). The worst-average argument extends to larger
sets by averaging their largest deficits. For a smaller
suffix, enlarge it arbitrarily to 430,000 and use
nonnegativity to bound its **sum** of deficits. The
chord below \(1-e^{-1.062268191059f}\) up to \(f=1/2\),
then constant, gives h. For \(2^{55}\le k<2^{59}\)
the [full-support correction](gfn_joint_exposure.md#matching-the-earlier-scores)
gives mass at least .09674630136322 and total deficit at
most \(3600000\cdot.002452\). This bounds the sum on
any surviving sublist even after observing the earlier
lifts. The same chord gives j including the factor two.

Reveal the independent higher lifts one progression prime
at a time across both intervals. At \(q=1+2^{24}k\)
let \(u_i\) be the conditional probability of surviving
all later columns. On active compatible rows the Doob
increment of the weighted count is
\(\sum_i l_i u_i(1/k-X_i)\) for strike indicators \(X_i\).
With \(K=2^{22}\) it is at most \(c=\sum_i l_i/K\).
In the [row covariance estimate](gfn_progression_holdout.md#joint-count-width-and-recovery-budget)
replace each \(u_i\) by \(l_i u_i\). Nonnegativity
preserves the pairwise upper bounds. Using twice the
product bounded by the sum of squares, the same 34,912
neighbor sum bounds positive off-diagonal variance by
\(34912/(K-1)\) times the diagonal. For each row,
extending the diagonal to every compatible column gives
a telescoping bound
\[
 l_i^2u_i^2 p(1-p)
 \le l_i^2(u_i^2-[u_i(1-p)]^2)/2,\qquad p=1/k .
\]
Total predictable variance on every path is at most
\(V=.505\sum_i l_i^2\). With \(\lambda=\log(10^{12})\),
\(z=c\lambda/3\), one-sided Freedman gives the integer
upper limit
\[
 L_H=\min\left(\sum_i l_i,
   \left\lfloor M_H+z+\sqrt{z^2+2V\lambda}\right\rfloor\right).
\]
The zero-weight case holds identically. Charge
\(256\cdot10^{-12}\) over all pivots and take the largest
\(CH-L_H\). This construction uses the same simultaneous
event for every paid checkpoint and for both caps.

## Replay and sensitivity

The [replay](gfn_wave_weighted.py) checked the archived
digest, all 256 layer sums against the equivalent weighted
differences of suffix bounds, and both original scores
and prices. At the stated rates of 6.480088699 mixed
and 6.519932732 plain milliseconds per step it gives
the following conditional projections.

| Quantity | Nominal | .99 density |
| --- | ---: | ---: |
| Paid cap | 1,572,256 | 1,588,129 |
| Pivot H | 749,860 | 757,251 |
| Mean deficit upper | 461,187,208,148.62 | 472,793,962,014.78 |
| Deficit limit | 464,119,244,948 | 475,782,818,074 |
| Mixed-step credit | 714,852,639,212 | 726,829,455,305 |
| Upper extra plain blocks | 8,205,513 | 8,253,132 |
| Retry starts | 3,132,051 | 3,163,595 |
| Slow limit | 1,011,222 | 1,020,041 |
| Score at C−1 | .5000881016830300 | .5000882127174229 |
| Score at C | .5000883228368346 | .5000884316567850 |
| Score at C+1 | .5000885439905406 | .5000886505960505 |
| Previous whole-list T4-years | 113,036.205448 | 114,160.458109 |
| Revised T4-years | **112,927.702692** | **114,049.882512** |
| Net saving in T4-years | 108.502756 | 110.575597 |
| Saving | .095989% | .096860% |
| Speedup | 1.00096082× | 1.00096954× |

The earlier selected scores .5000883230928346 and
.5000884319127850 exceed the required floors. To cover
those exact selected scores after the extra debit, the
C+1 bills are 112,927.773395 / 114,049.953214 T4-years.
They save 108.432053 / 110.504895 years or .095927% /
.096798%, speedups 1.00096019× / 1.00096892×. Both
comparisons cover the 1,517.543111 T4-year screen and
earlier costs, six additional days, all original jobs,
paired retries and the 119.125625 fixed years including
proof, independent replay, recovery and audit. The chosen
caps still require the original conditional density, lift,
incident and sustained-throughput assumptions. These numbers
measure how much conservatism the previous invoice allowed.
The randomized selection and underlying prime yield are
identical at the original caps.

All 21,870 inequalities on six unequal widths passed.
Charging the raw average width failed 374 subset and cap
comparisons. For example, with credits 17, 13, 8, 6, 2
and 1, retaining the last row alone at cap one gives
1 against a raw mean of \(47/6\). All 2,880 two-column
paths including the five pivot choices passed the exact
increment and variance checks. The toy lifts use linear
forms modulo 4 and 6 with both signs of pair covariance.
The remaining practical question is how much a uniform
random paid prefix can improve over this arbitrary-subset
bound. Compare conditional sampling tails with an explicit
charge for a short final list. The larger uncertainty
is whether the aggregate prime-rate condition holds on
new screened populations.

## Scope check before evaluating an upper limit

Fix the same rank widths, full job charge F, nominal and
.99 caps, random permutation, valuation, retry and proof
reserves. Test whether even perfect information about the
random widths and the total surviving count could save 25
additional T4-years through a smaller hard primary invoice.
Use a necessary first-moment inequality after multiplying
the invoice by the random survivor count. Bound the signed
width sum by upper prefix means and lower suffix means from
the existing eight sign witnesses. Check the inequality by
exhausting the uniform paid subsets of the six-row control.
Grant all six extra days free in the optimistic comparison.
The upper limit applies to these binned charges and the same
conditional price risk, with every live job up to the cap
funded even when no prime is found.

### Why a short list cannot hide a large further saving

Condition on the same sign event and earlier census, writing
\(N_0=3129803\). Let n be the random final count, W its
total rank credit, \(T=\min(C,n)\) and \(W_P\) the credit
of the first T live jobs under the uniform permutation.
Conditional on the live set,
\[
          E[nW_P\mid\text{live set}]=TW\le CW ,
\]
also when \(n=0\). Let \(f=F/m\) include the entire
full-width primary fee in mixed steps. A hard primary
invoice with credit Cx must have
\(W_P+f(C-T)\ge Cx\) except on an event of conditional
probability at most \(\delta=256\cdot10^{-12}\). Multiply
by n and take expectations. Since \(n(C-T)\le C(C-n)_+\)
and the left side before multiplication is nonnegative,
a necessary condition for \(x\ge0\) is
\[
       0\le E[W-xn]+f\,E(C-n)_+ + xN_0\delta .
\]
The [population hinge](gfn_wave_shared.md#how-many-jobs-fit-the-width-budget)
uses mean at least \(.5397586675 N_0\) and variance
at most \(.253 N_0\). It charges at most 1.690753 /
1.955910 vacant jobs respectively. To bound the first
term, sum layers of \((w_i-x)_+\) on prefixes with
upper means \(j(h(t))\). Subtract layers of
\((x-w_i)_+\) on suffixes with lower means
\[
 t\exp\left(-\min\left(1.216,\ .61167+
   \min_s(-\log b_s-.61167)\max(1,m_s/t)\right)\right)
\]
for \(t>0\), taking zero at zero. These are the
[eight existing witnesses](gfn_wave_quantile.md#two-bounds-from-one-earlier-list)
on arbitrary sets of size t. The replay rounds those
rates downward to ten places. Differences of successive
cumulative bounds in the code just implement summation
by parts. They need no interpretation as bounds on a
single intervening slice.

At \(x=507444\) / \(507496\), the computed upper sides
are −944,868.77 / −798,241.99. One step lower they
are +792,383.87 / +939,010.65. Failure at x rules
out all larger credits because a larger guarantee also
implies the smaller one. Even waiving the entire six
days, the additional saving is below **17.055518 /
16.267094 T4-years**. This rules out 25 years from
stronger count bounds and random-order pricing alone
at the same caps, tariff, rank endpoints and price risk.
Changing the valuation reserve, requiring a shorter
list or allowing more budget failures would require a
fresh comparison.

The six-row control verified the count-weighted identity
across 921 uniform paid subsets including all masks and
caps. Two low-priority single-thread M4 runs including
the first price calculation took 1.52 CPU and 1.66
elapsed seconds in total, peak RSS 75,890,688 bytes.
The calculation used the archived census with no GPU,
cloud work, additional training or physical prime labels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_wave_weighted.py
~~~
