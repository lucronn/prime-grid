# A shared width budget after the final screen

## Protocol before pricing · December 21, 2026

Use the [all-row conditional model and final cut](gfn_wave_final.md#conditioning-on-the-final-screen),
the same observed prefixes, upper valuation caps, prices,
prime model, incidents, recovery and earlier score floors.
The slot method charges an entire missing test for the worst
unfilled prefix. Test the alternative of taking all affordable
substitutes while retaining the original product order.
Charge three T4-days in total above the pre-slot plan.
At most a few dozen primary jobs plus several billion
width bits look recoverable. Require more than five T4-years
net improvement against the final-slot total at each density,
a deterministic hard-price proof and independent checks.

* For each measured size \(m_i\) replace 430,000 by that
  size in the positive excess bound at 46–79 and 79–83.
  Reuse the same KL endpoints and .05 stake, all prior
  charges and the pessimistic full quarter. Pay an extra
  \(16\cdot10^{-9}\) for the sixteen fixed worst subsets.
  Compare with the uniform .5324394399 mean floor, also
  repricing that control with the same additional debit.
* Use targets \(\min(C,\lfloor b_i m_i+s\sqrt{.253m_i}\rfloor)\)
  for the first seven widths, where \(b_i\) is a conservative
  mean floor. Sweep s from −2 to 2 in steps of .25.
  The final target is C. Require nondecreasing targets.
  Take the longest prefix of up to C available jobs with
  actual guaranteed width credit plus 320 million mixed
  bits per vacant job at least the full target credit.
  Charge each early positive deficit by the width difference
  across its boundary. Apply Cauchy–Schwarz to the hinge
  of each count and charge the final count deficit in jobs.
* Prove the lower width credit at every checkpoint after
  accounting for both the paid length and the weighted
  deficit. Use the derivative of the padded miss probability
  and the earlier union and chord bounds, with the reciprocal
  amplification of any additive miss error included. Check
  all masks on eight positions with varied caps, targets,
  budgets and every checkpoint. Require examples with real
  width trims and examples where the earlier slot rule
  drops an affordable test. Check surrogate probabilities
  against direct products. Check both crossing neighbors
  in a bracket of 500 jobs around the current caps.
  Retain the earlier tariffs, complete screening, proof
  and independent audit costs. No device runs or new labels.

## Prefix survival floors

For each fixed prefix size m in the [46-bit census](gfn_wave.md#conditioning-on-the-46-bit-census),
repeat the [worst subset argument](gfn_progression_holdout.md#one-fixed-worst-subset)
for the m largest true positive compatibility excesses.
The deterministic census size is independent of the random
choice of sampled columns. The witness set may be unknown.
It suffices that its members are defined by true exposure
with ties broken using the original order. For each band
range use the previously checked upper endpoints for the
population mean positive part \(B_+\), pair moment U and
harmonic mass H. With n retained columns and \(a=.05\),
the upper excess is
\[
 d(m)=\frac{1-\exp\!\left(
  [-aB_++(\log(1-a)+a)\sqrt U]\,3600000/m
  +\log(10^{-9})/n\right)}{2a}.
\]
Only the last product tail for each witness is new.
The sixteen additional tails apply simultaneously to
all quotas and targets. As in the [uniform supply calculation](gfn_wave_final.md#supply-with-a-final-cut),
add the average log bounds before applying Jensen.
Use the full upper quarter mass J and the log remainder
over all \(k\ge2^{22}\) once. Round
\[
 \exp\!\left(-\sum_{\text{two ranges}}H(.5+d(m))
             -J-\frac{1}{2(2^{22}-1)}\right)
\]
down to ten places. The two ranges are 46–79 and 79–83.
This gives the following ratios \(b_i\) for the final
survivor counts \(A_i\), with \(E A_i\ge b_i m_i\).

| 46-bit count | Final survival floor | Selected nominal target | .99 target |
| ---: | ---: | ---: | ---: |
| 434,726 | .5325310102 | 231,422 | 231,422 |
| 869,509 | .5367151864 | 466,561 | 466,561 |
| 1,304,368 | .5381178536 | 701,760 | 701,760 |
| 1,738,796 | .5388200680 | 936,732 | 936,732 |
| 2,173,927 | .5392425596 | 1,172,088 | 1,172,088 |
| 2,608,268 | .5395239001 | 1,407,019 | 1,407,019 |
| 3,042,741 | .5397250661 | 1,569,989 | 1,585,854 |
| 3,129,803 | .5397586675 | 1,569,989 | 1,585,854 |

## How many jobs fit the width budget

Use the previous eight guaranteed width savings \(w_i\)
and \(\delta_i=w_i-w_{i+1}\). For \(0\le k\le C\) put
\[
 G_k=w_8 k+\sum_{i<8}\delta_i\min(k,t_i),\qquad
 F=\sum_{i<8}\delta_i(t_i-A_i)_+ .
\]
Write \(W(r)\) for the actual sum of the group credits
of the first r survivors in product order. Keep the longest
prefix of size \(T\le\min(C,A_8)\) satisfying
\[
 W(T)+(C-T)P\ge G_C,\qquad P=320000000.
\]
Each retained job spends \(P-w_i>0\) of the \(PC-G_C\)
available bits. A vacant job saves at least P mixed steps
in the baseline fee before moving blocks. The plain phase
is slower and total moved blocks are bounded by the earlier
formula at C for every sublist, so charging those blocks in
full covers the remaining cost. This proves the price cap
even when an early shortage changes the valuation mixture.
An empty list fits, and increasing T strictly increases
the bit charge. Resolve candidates and incidents in this
fixed order. All rows still pay for the full screen.

For \(r\le\min(k,A_8)\), the exact count at boundary i
is \(\min(r,A_i)\). By the triangle inequality for the
positive part,
\[
 W(r)\ge G_k-w_1(k-r)-F.
\]
In particular dropping \(\lceil F/(P-w_1)\rceil\) jobs
from C suffices for the width requirement whenever that
many vacant positions are needed. With \(D=C-T\),
\[
 D\le\max\!\left((C-A_8)_+,\lceil F/(P-w_1)\rceil\right).
\]
The ceiling may exceed C, in which case the bound follows
from feasibility of the empty list.

For \(g_i=b_i m_i-t_i\), even if negative, let
\[
 L_i=(\sqrt{g_i^2+.253m_i}-g_i)/2 .
\]
Then \(E(t_i-A_i)_+\le L_i\) by writing the positive part
as half the sum of the signed and absolute values, applying
Cauchy–Schwarz to the latter and using the [variance bound](gfn_wave_slots.md#cost-of-a-missing-slot).
The expression decreases with the true mean gap. Thus
\[
 E F\le U=\sum_{i<8}\delta_i L_i,\qquad
 E D\le L=L_8+1+U/(P-w_1).
\]
This argument uses only marginal count moments and the
deterministic layer relation. It requires no joint normal
approximation or independence between nested prefixes.

## Delivery after substitution

Keep the [final-cut conditioning](gfn_wave_final.md#conditioning-on-the-final-screen)
on the 79-bit history, prescribed signs and complete late
screen. All eligible survivors must have the specified
marginal floor through 79 bits and the future lifts and
independent terminal thinning must remain fresh. At each
of the [recovery checkpoints](gfn_wave_final.md#delivery-at-a-short-checkpoint)
use \(d=\min(k,D)\), the first \(k-d\) real rows and
d artificial independent rows with probability
\(a=p\exp(.06)\). Keep B at 333,192,839. Replace the
earlier target width in \(S_k\) by \(G_k\). The inequality
for \(W(k-d)\) leaves total padded log lift at least
\(S_k-F/B\). For \(x\le S_k\), the absolute derivative of
\(M(x)=(1-p\exp(x/k))^k\) is at most
\(p\exp(S_k/k)\le a\).
The independent padded miss is therefore at most
\(m+aF/B\), where \(m=M(S_k)\). Removing the artificial
rows either costs at most ad by a union bound or divides
the padded miss by \((1-a)^d\). With \(R=(1-a)^{-k}\),
use the chord \(1+(R-1)d/k\) on m and the upper endpoint
R on the additive error. After averaging, take the better
of the two lower bounds
\[
 1-m-a(L+U/B),\qquad
 1-m-m(R-1)L/k-aR U/B .
\]
The factor R on the width error avoids an independence
assumption between F and D. Apply all 13 incident weights
and earlier debits, including the real-gate replacement
once after removing the artificial rows. Add the new
\(16\cdot10^{-9}\) debit even in the uniform-floor control.

## Prices at the two crossings

Use the best score across the 17 offsets to bracket each
crossing. At the passing cap compare the score maximizer
with the cheapest passing offset. This reports a local
grid comparison. The price includes three extra days above
the pre-slot schedule, one beyond the final-slot reference.

| Control or result | Nominal | .99 density |
| --- | ---: | ---: |
| Required discovery and proof score | .500088250030704 | .500088407581535 |
| Earlier final-slot jobs | 1,570,087 | 1,585,954 |
| Shared budget with uniform floor, jobs | 1,570,007 | 1,585,872 |
| Uniform floor, least cost in T4-years | 112,761.621384 | 113,885.196210 |
| Separate floors, jobs C | **1,569,989** | **1,585,854** |
| Best score at C−1 | .5000881668629440 | .5000882567684342 |
| Best at C, offset −.75 | .5000883881261366 | .5000884758162326 |
| Cheapest passing at C, offset −.25 | .5000883204100456 | .5000884087764355 |
| Expected missing bits upper U | 138,018,731.43 | 138,052,194.59 |
| Expected missing jobs upper L | 3.090950 | 3.345329 |
| Charged mixed-bit credit | 753,147,829,030 | 755,737,647,495 |
| Extra plain blocks upper | 8,197,165 | 8,246,307 |
| Retry starts | 3,127,546 | 3,159,074 |
| Slow allowance | 1,009,963 | 1,018,777 |
| Initial jobs, T4-years | 109,944.471000 | 111,056.152322 |
| Retries | 1,178.044355 | 1,189.919922 |
| Fixed | 119.125625 | 119.125625 |
| Screening and prior days | 1,517.543111 | 1,517.543111 |
| Final-slot reference, two extra days | 112,770.020571 | 113,893.808080 |
| Shared total, three extra days | **112,759.192304** | **113,882.749193** |
| Incremental saving, T4-years | 10.828267 | 11.058887 |
| Incremental saving, percent | .009602 | .009710 |
| Incremental speedup | 1.00009603× | 1.00009711× |
| Saving vs pre-slot plan, T4-years | 53.660898 | 57.442873 |
| Saving vs pre-slot plan, percent | .047566 | .050415 |
| Speedup vs pre-slot plan | 1.00047589× | 1.00050440× |

At the score-maximizing offset the savings are 10.791945
and 11.022565 T4-years. Moving to −.25 saves another
.036322 year at each density. The .99 case then clears
the original target score by only \(1.195\cdot10^{-9}\).
The full price comparison uses the [replicated rates](gfn_wave_final.md#replayed-prices-and-checks),
6.48008869930816857 and 6.51993273160819188 ms. Both
earlier totals reproduced within \(10^{-8}\) T4-year
before changing the budget. The 41 recovery pairs,
164 independent powers, 100 audit years, proof and
replay reserves stay in the price. All projected gains
depend on the all-row conditional prime model, modeled
deep screening, sustained rates and incident law.
No change in measured prime yield.

## Reproduction and falsification

The [driver](gfn_wave_shared.py) checked 6,144 checkpoint
products against direct enumeration. The hard price trimmed
530 small lists and kept more rows than the old slot
rule in 195. The [separate audit](gfn_wave_shared_audit.py)
used a rationalized hinge, independent KL inversion,
an additional conservative late log remainder and
differenced prefix probabilities at common incident and
fee functions. It matched the eight floors, neighboring
caps, offsets, scores and savings at both densities.
The main and independent runs used 1.22 / .92 M4 CPU
seconds, 1.23 / 1.05 elapsed, peak RSS 78,200,832 /
74,907,648 bytes. No GPU, cloud or physical prime labels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_shared.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_wave_shared_audit.py
~~~

A possible further tightening is to increase selected
surrogate log lifts below .06 by a total of at most F/B
before using the padding bound. Since \(S_k\le .06k\),
the real rows provide sufficient headroom. A coupling
on those real rows costs at most \(aF/B\) after removing
the padding. That replaces the factor R on the error by
one. This prospective improvement has no credit here.
