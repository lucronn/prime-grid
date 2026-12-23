# Charging the widths of a uniform sample

## Protocol before pricing · December 21, 2026

First independently reproduce the [weighted upper tail](gfn_wave_weighted.md)
using reverse cumulative counts and integer inversion. Retain its
256 guaranteed widths, full tariff, population floor and discovery
law requiring only the calibrated aggregate over all survivors
through 79 bits. Match both the original proof floors and the
earlier selected scores. No additional census or labels.

Then test a randomized budget with a deterministic trim chosen
**before ordering** the selected set. For a target credit x
per slot at cap C, let N be the number of survivors through the
full screen, \(T=\min(C,N)\), and A a uniform T-subset of these
survivors. Estimate the signed total width deficit by N times the
average \(x-w_i\) on A, zero if empty. Bound its variance by
the signed survivor covariance calculation and finite-population
sampling. Upper-bound its mean by integrating the existing
upper suffix and lower prefix expectations. Compare this with
common harmonic mass centering across the first two exposure
ranges. Charge the whole quarter-band upper mass on the losing
side of the centered bound. Require no extra sample claims.

* Set the funded job count to the smaller of T and
  \((C-d)_+\) for the rounded-up positive deficit d in whole
  jobs, then use an independent uniform order on A.
  Bound loss at each recovery checkpoint by \(E d/C\).
  Compare the mean hinge plus Cantelli with a shifted hinge.
  Test all nonempty masks, caps, subsets, orders and possible
  numbers of hits on an uneven five-row control, including
  short lists. Check exact sampling variance and the need for
  unbiased order. Verify both signs of covariance and the
  signed variance telescoping inequality on small cyclic gates.
* Optimize the credit in steps of 25 bits over 445,000 to
  510,000, comparing caps from one below through 16 above
  the respective weighted references. Reuse the exact early
  and late sign events, all recovery and valuation reserves
  and the independent replay. Allow seven additional T4-days
  total, one above the weighted schedule. Reject unless each
  stressed and nominal bill saves at least five T4-years at
  both matched comparisons. Check the price for the selected
  charges by direct differences, the adjacent credit and cap
  scores, and the previously reported ceiling as a separate
  sensitivity. The ceiling assumed a fixed full invoice with
  no trimming at the current caps.

## Retained evidence and prior price

Keep the [3.6 million distinct 40-bit products and 3,129,803
known 46-bit survivors](gfn_wave_quantile.md#two-bounds-from-one-earlier-list)
for \(N_i=(16D_i)^{2^{23}}+1\). Assign each survivor a guaranteed
width credit \(w_i\) in one of the 256 rank groups, ranging from
898,489 down to 118,580 mixed steps. The conditional model of
[whole-list calibration](gfn_wave_prefix_law.md#a-single-aggregate-condition)
requires an average conditional prime probability of at least
\(1.781072417990198\cdot79\rho/333192839\) given the full
79-bit screen and prescribed signs, with \(\rho=1,.99\).
Retain the earlier fresh higher-lift columns, independent terminal
thinning, known occupancy and price debits, including the order
and admission comparison. Only witnesses for the count and
width of the final survivors enter the new price argument.

For the [weighted reference](gfn_wave_weighted.md#one-upper-tail-per-pivot)
the endpoint digest, all credits and cumulative counts came from
the prior rank driver. The [replay](gfn_wave_draw.py) differenced
successive upper means of decreasing suffixes, multiplied by
the positive deficits at each pivot H and inverted the tail
inequality by integer bisection. The proof needs only an upper
mean on each suffix. A difference alone need not bound the
corresponding isolated group. At the nominal cap 1,572,256,
H = 749,860, the integer deficit ceiling was 464,119,244,948.
At .99 and 1,588,129, H = 757,251 gave 475,782,818,074.
Adding one job kept both pivots and deficit ceilings. The four
credits, costs and risk-adjusted scores reproduced at full
printed precision, including \(256\cdot10^{-12}\) in probability
and the sixth day. The [independent calculation](gfn_wave_draw_audit.py)
also recovered the untrimmed additional savings limits of
17.055518 and 16.267094 years. The remaining experiment permits
shortening the paid list at a cost in discovery probability.

## Uniform sample and cost guarantee

Let \(Y_i\) be the final survival indicator after the screen
through \(83+\log_2(5/4)\) bits. Write \(N=\sum Y_i\),
\(T=\min(C,N)\), and use the first T live identities of the
original uniform permutation as an **unordered** sample A.
Given all outcomes and labels, this is a simple random sample
from the live list. Its internal order is independently uniform.
It is enough to keep the earlier permutation and ignore its order
until after computing the price.

For a fixed credit x let
\[
 D=\sum_i(x-w_i)Y_i,\qquad
 \widehat D=\frac NT\sum_{i\in A}(x-w_i),\qquad
 r=320000000-898489,\qquad
 d=\left\lceil\frac{(\widehat D)_+}{r}\right\rceil .
\]
Use zero for an empty sample. Pay at most
\(L=\min(T,(C-d)_+)\) rows in the sample order. If the full
primary fee before valuation is f mixed steps, the billed
ceiling is \(C(f-x)\). We have \(f\ge320000000\), including
overhead. Prior to shortening, the excess over the ceiling is
at most \((\widehat D)_+-(C-T)(f-x)\) since \(T/N\le1\).
Missing jobs free at least r each. Each additional omitted
job saves at least \(f-\max w_i\ge r\). With \(d\ge C\)
the empty list fits. These inequalities prove the hard bound
on every ordered sample. Keep the full six valuation reserves
and the original attempt capacities at cap C.

For any original recovery checkpoint k, the event of a lost
hit requires shortening the paid prefix. Given A and all true
labels, if there is a hit in A choose one such identity before
revealing its order. A loss requires this identity to fall
after \(C-d\). At \(d<C,\ C-d<T\) the probability is at most
\[
       (T-C+d)/T\le d/C .
\]
For \(d\ge C\) the bound holds trivially. The same reasoning
covers empty, short and interrupted lists. Take expectations.
The [recovery weights](gfn_wave_final.md#delivery-at-a-short-checkpoint)
are nonnegative and sum to at most one, so subtract \(E d/C\)
once. Retaining each old k's recovery pressure is conservative
for the shorter prefix. Neither labels nor cost have to be
independent of admission. Actual skips convey no composite verdict.

## Two mean bounds on the signed deficit

Let \(U(t)=j(h(t))\) from the [two screening intervals](gfn_wave_weighted.md#one-upper-tail-per-pivot).
For the generic bound, sum layers of \((x-w)_+\) against
U at the corresponding suffix sizes. Subtract layers of
\((w-x)_+\) times the [lower mean count](gfn_wave_quantile.md#two-bounds-from-one-earlier-list)
at their prefix sizes. Summation by parts implements these
bounds with successive differences. Take \(-g\) to be the
resulting upper bound on \(ED=E\widehat D\).

For the second bound retain the common multiplicative survival
factor. Let \(H_1,H_2\) be the true harmonic masses of the
46–79 and 79–83 progression primes, and \(f_{ji}\) the true
compatible fractions. Put
\[
 b=e^{-(H_1+H_2)/2},\qquad
 P_i=\sum_j H_j(1/2-f_{ji})_+,\quad
 R_i=\sum_j H_j(f_{ji}-1/2)_+ .
\]
On the old sign events, the upper masses are
\(h_1=1.10616559472751,\ h_2=.101087296434\).
The [quarter mass and log remainder](gfn_wave_final.md#supply-with-a-final-cut)
together cost \(q=.008053088075+1/[2(2^{22}-1)]\).
For \(s_i=E Y_i\), using the chord of the exponential through
\((h_1+h_2)/2\) and its tangent at zero gives
\[
 1-R_i-q\le s_i/b\le e^{P_i}\le1+1.38 P_i .
\]
Writing \(a_i=x-w_i\), the signed mean therefore satisfies
\[
 ED\le b\left[\sum_i a_i+1.38\sum_i(a_i)_+P_i+
                    \sum_i(-a_i)_+(R_i+q)\right].
\]
Upper-bound each positive P layer of t rows by
\[
 h_1\min(t/2,.015386471596\max(t,430000))
 +h_2\min(t/2,3600000\cdot.002452).
\]
The prior worst-subset and total deficit certificates are
simultaneous. For R layers use the [eight sign witnesses](gfn_wave_shared.md#prefix-survival-floors)
of sizes \(m_j\) and rates \(b_j\). They bound the sum by
\[
 \min\left\{(1.216-.61167)t,
      \min_j(-\log b_j-.61167)\max(t,m_j)\right\}.
\]
This holds before Jensen because
\(.61167<(h_1+h_2)/2+q\) and \(h_1+h_2+q<1.216\).
For a negative bracket multiply by \(e^{-(h_1+h_2)/2}\),
otherwise by one. No new sample event enters this calculation.

## Survival and sampling variance

For signed coefficients the [column calculation](gfn_progression_holdout.md#joint-count-width-and-recovery-budget)
needs a two-sided covariance bound. With compatible rows and
minor gcd \(g_{ij}=1\), the two strike equations are independent.
For \(g_{ij}\ge2\) the difference of joint strike and \(1/k^2\)
is in \([-1,g_{ij}-1]/k^2\), so its absolute value is at most
\((g_{ij}-1)/k^2\). A disabled row contributes zero. The
34,912 neighbor sum bounds the off-diagonal terms by
\(34912/(2^{22}-1)\) times the diagonal using \(2|uv|\le u^2+v^2\).
For each row the sum of **expected** diagonal terms of the
Doob increments is its final variance \(a_i^2 s_i(1-s_i)\)
by orthogonality of that row's increments. Hence
\[
        \operatorname{Var}D\le .253\sum_i a_i^2 .
\]
Taking expectations here allows the factor 1/4 for a Bernoulli
variance. The pathwise one-sided weighted bound used 1/2.

Put \(N_0=3129803\). The total squared spread of all frozen
credits about their mean is
\(R=903210222217242252-1568916956124^2/N_0\).
Any live subset's sum of squares about its own mean is at most R
by least squares. Conditional on the live set, the variance of
\(\widehat D\) vanishes for \(N\le C\) and otherwise equals
that subset spread times \(N(N-C)/(C(N-1))\).
Use \(N/(N-1)\le(C+1)/C\) there. By the
[population shortfall bound](gfn_wave_shared.md#how-many-jobs-fit-the-width-budget)
let \(B_C\) bound \(E(C-N)_+\) at mean floor \(.5397586675 N_0\).
Now \(E(N-C)_+\le U(N_0)-C+B_C\), giving the total variance cap
\[
 V=.253\sum_i a_i^2+(C+1)R[U(N_0)-C+B_C]/C^2 .
\]
No conditioning on a lower bound for N is needed.

For \(H(t)=(\sqrt{t^2+V}-t)/(2r)\), Cauchy–Schwarz on the
absolute value gives \(E(\widehat D)_+/r\le H(g)\).
Round by adding at most one on the positive event, using
Cantelli there, or by first shifting up by r. Thus
\[
 E d\le \min\{H(g)+V/(V+g_+^2),\ H(g-r)\}.
\]
The shifted bound was smaller at all selected offers.

## Matched prices and checks

The [driver](gfn_wave_draw.py) reconstructs the campaign tariff,
the earlier slope and retry reserves and the original 13 weighted
checkpoints. The [audit](gfn_wave_draw_audit.py) integrates the
width layers in the reverse direction, compares squared inequalities
over the full grid and checks price differences in seconds. It uses
the earlier independent checkpoint implementation. Both agree at
the following crossings. The required floors are .500088250030704
and .500088407581535. The stricter comparison covers the prior
whole-list selected scores .5000883230928346 and .5000884319127850.

| Density and target | Cap | Credit x | Net proof floor | T4-years | Saving vs weighted | Percent | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1, required | 1,572,256 | 496,850 | .500088256564 | 112,914.086608 | 13.616084 | .012057 | 1.000120588× |
| 1, stricter | 1,572,257 | 497,025 | .500088339964 | 112,914.100865 | 13.672531 | .012107 | 1.000121088× |
| .99, required | 1,588,130 | 497,025 | .500088451694 | 114,037.120026 | 12.762486 | .011190 | 1.000111915× |
| .99, stricter | 1,588,130 | 497,025 | .500088451694 | 114,037.120026 | 12.833187 | .011252 | 1.000112535× |

For the first two entries and the shared .99 offer, respectively,
g was 629,217,837.88 / 328,473,680.60 / 328,473,680.60 mixed
steps and \(E d\) at most .104601 / .321185 / .316289 jobs.
At x plus 25 the scores fell to .500088248112, .500088294742
and .500088406889. The last misses its required threshold by
\(6.93\cdot10^{-10}\). Reducing C by one at fixed x failed
all four comparisons. The uncentered generic bounds produced
credits 495,100 / 495,275 / 495,275 and prices 112,914.651595 /
112,914.665852 / 114,037.690717. The direct signed estimate
accounts for most of the reduction.

At the required scores the total savings over the [previous
minimum-width invoice](gfn_wave_prefix_law.md#a-single-aggregate-condition)
are **122.118840 / 123.338083 T4-years**, .108035% / .108039%,
or 1.00108152× / 1.00108156×. The .99 case needs one additional
job. At the stricter nominal score the total saving is 122.104584
years. The stronger prefix-calibrated model still costs
185.053760 / 184.744033 years less. The comparison changes the
budget and probability assumptions, with no measured change
in physical throughput or prime yield.

Use the replicated 6.480088699 / 6.519932732 ms mixed and plain
prices as a projection. The three offers keep 8,205,513 / 8,205,516 /
8,253,135 upper plain blocks and 3,132,051 / 3,132,053 / 3,163,597
retry starts. Charge 1,517.543111 earlier years, 119.125625 fixed
years for the proof, replay, disputes and audit, all primary work
and retries, and seven extra days in total. This includes applying
the signed rule to the sampled list, logging it and reproducing it.
The incident, sign, post-79 calibration and sustained-rate assumptions
remain open. All comparisons concern modeled discovery and proof.

The parent checks covered 286 unordered samples, 1,160 orders,
2,335 hit and prefix comparisons with 90 biased-order failures,
and 139,968 paths across 243 signed vectors. The second check
used different widths and affine rows, 155 mask-cap cases, 1,160
orders, 66 biased failures and 576 signed paths. The two low-priority
parent runs used 2.65 M4 CPU / 2.83 elapsed seconds, peak RSS
78,659,584 bytes. Three audit runs used 3.62 CPU / 3.66 elapsed
seconds, peak 75,907,072 bytes. No GPU, cloud or new prime labels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_draw.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_wave_draw_audit.py
~~~
