# Paying for retries through the first prime's block

## Protocol · December 21, 2026

The [inverse-height plan](gfn_height_gain.md) pays a flat .001
for incident pressure inside the two existing execution allowances.
Replace this component by an explicit conditional failure bound
for the prefix ending with the first prime's block. Keep the same
probability floor .500087571661, primary model and post-screen
replacement error. Compare the same nominal and 99% density cases.
Do not change the actual prime list in response to faults.

* Independent pricing proposed 45 recovery pairs, total retries
  equal to the old cap plus 2,642 and a nested terminal cap of
  12,000. Reproduce this full-list control. Then use 41 pairs,
  old cap minus 1,186, same terminal cap and the first-prime
  checkpoints obtained by subtracting 0, 250, 500, 1,000, 2,000,
  4,000, 10,000, 25,000, 50,000, 100,000, 200,000, 400,000
  and 800,000 from quota. These settings came from a 49-point
  engineering comparison using the archived supply model.
  Confirm the independent 109,801.43 and 110,884.09 T4-year
  estimates with Bernstein tails. Compare with a binomial
  mass bound using Robbins' factorial estimates. Check both
  adjacent quotas and require nonnegative prefix weights.
* Separate the price of a paired retry in a guaranteed mixed
  interval from the prior worst phase. Cap retries of all other
  intervals using the same conditional incident bound on the
  predictable subsequence, charging setup and checks in full.
  Use at most 66+8a slow intervals for valuation a and a cap
  of the mean retry demand rounded up plus 10,000. Check all
  valuations, both archived phase rates and the complete
  shallow histogram. Compare with the same schedule charging
  every retry at the slow rate. Give the original two execution
  allowances primary status. Show a separate sensitivity using
  [one active family](gfn_joint_quota.md).
* Enumerate small finite prefix and incident examples, including
  shortages, heterogeneous heights and late winners. Require the
  new risk method to save at least 300 projected T4-years at
  both rates including the 79-bit screen, retries, proof and
  verification. Require another ten years to adopt the paired
  phase refinement as a separate pricing sensitivity. Measure
  the margin in the incident assumption before losing the
  threshold. No candidate tests, accelerators or cloud work.

A pre-run refinement uses the actual boundary of the mixed
phase. The total interval count and the number of full mixed
spans change together, giving at most 65+8a other intervals.
Verify this sharper version for the paired-rate sensitivity.
Use the same number of 12,000 terminal retries in all new
plans. Compare both original full charges with the active-family
sensitivity at exactly the same proof and screen tariffs.

## The event and its budget

Use the [same 6,413,294 shallow survivors](gfn_doubled_order.md)
and 79-bit screen with [actual sign assumptions](gfn_sign_prefix.md).
Form the intended packed list in increasing 16-second price bins
with the existing tie rule. Let its size be \(T\le n\). Pay the
full packed budget regardless of early stopping. Before starting
work on a later block, resolve earlier hits and quarantines in
the intended order. A block boundary past T just ends the list.
Stop the primary search after a confirmed discovery or a cap
failure. Charge the winning proof and independent verification
in advance. A fault never promotes a new candidate into the list.

The [original incident allocation](gfn_stream.md#screen-width-and-matched-costs)
assigned .0005 for primary faults and .0005 for retry capacity
in the immediately preceding calculation. These two components
were retained in the [two-check schedule](gfn_discovery.md)
and [recovery pool](gfn_clipped_recovery.md). Replace just
their sum by the actual upper bound below. This leaves
\[
 D_0=2(.0020021)-.001+2\cdot10^{-8}+2\cdot10^{-10}
     =.0030042202 .
\]
This includes the second family's allowance as in the reference,
residual execution risks, lookup, screen sampling, the fixed-base
inconclusive case and the sign estimate. Retain the additional
post-screen replacement error \(\epsilon=169/(2^{55}-1)\).
The original execution allowances are assumptions.

### First-prime distribution

Let U be the [weighted inverse-height lower bound](gfn_height_gain.md)
on gross discovery for the independent surrogate, before all
debits and replacement error. Conditional on the packed list,
reduce its independent probabilities to exactly \(pH/B_i\)
where \(p=1.781072417990198\cdot79\,r/H,\ H=333192839\),
\(r=1\) or .99. Write \(p_*=pH/332192807\) and let f be the
existing lower bound on \(E T/n\). For a checkpoint \(k=n-g\)
define
\[
 F_k=\max\left(1-\frac{1-U}{(1-p_*)^g},
                       f[1-(1-p)^k]\right).
\]
At most g terms of the independent list are beyond the
checkpoint. Conditional on the list, their probability of
all missing is at least \((1-p_*)^g\). Multiplying by prefix
miss probability and averaging proves the first lower bound.
The second uses the chord for \(\min(T,k)\) and
\(\min(T,k)/k\ge T/n\). This construction needs an upper
endpoint only for the artificially reduced probabilities.
The real modeled marginals can exceed it. Applying the
[one-gate replacement](gfn_prime_dependence.md) to each
prefix gives \(\Pr(\text{first prime by }k)\ge F_k-\epsilon\).

Let \(R_k\) upper-bound failure to deliver the first prime
when it lies in the block ending at k, conditional on the
list and all its prime flags. Use descending endpoints
\(k_1=n>k_2>\cdots>k_s\) and set \(R_{k_0}=1\). Then
\[
 \Pr(\text{discovery and proof})
 \ \ge\ \sum_{i=1}^s(R_{k_{i-1}}-R_{k_i})F_{k_i}-D_0-\epsilon .
\]
Indeed a first prime in block i earns the telescoping weight
\(1-R_{k_i}\) on the actual prefix indicators. All differences
are checked nonnegative and sum to at most one, so one
replacement error suffices. This argument would fail if work
past the block could consume its recovery budget. It relies on
the incident bound holding even given which job is prime.

### Incident and retry bounds

Use the two alternative conditional Poisson domination laws
\((\lambda,d)=(.00622298,1),(.000169825,2)\), with d faults
per incident. Condition on job identities, true flags and
history before dispatch, including the choice of interval.
Let \(u=1-e^{-\lambda},\ j=\lfloor2/d\rfloor+1,\ v=\lambda^j/j!\).
At checkpoint k charge
\[
 318v\sum_{i=0}^7u^i+318k u^8+
 \Pr(\operatorname{Bin}(318k+J,v)>S)
\]
as in the recovery pool. The terms cover the first overload
on the prime, eight consecutive incident attempts on any
unaffected job and more than S overloaded attempts. Apply the
existing eight-term plus geometric tail bound to the last.
Each contaminated seed can force at most seven clean retries.
A job needing escalation absent the eight-incident event has
a distinct overload, so S extra independent replay pairs cover
such jobs. Keep separate dispute and winner reserves.

For a cap C over at most M original intervals add the binomial
upper tail with \(m=M+C,\ l=C-7S+1\) and parameter u at l.
Use \((M,C)=(318k,J),(k,12000)\) and, in the paired case,
\((I(k),J_s)\) below. Reserve the full \(7S\) separately in
every inequality. A cap failure outside the overload event
requires at least l incident-bearing attempts in that
subsequence, counting the rejection that demands an unaffordable
retry. Classify an attempt before its outcome. Each subsequence
therefore retains the conditional upper probability u and can
be padded with zeros to m. Sequential conditional domination
gives the binomial tail without assuming independent pools.
Sum the bounds within each law and maximize across laws.

For the Bernstein comparison use
\(\exp[-(l-mu)^2/(2(mu(1-u)+(l-mu)/3))]\) when \(l>mu\).
For the refined price use the Robbins factorial upper bound
on the first mass and the decreasing ratio of consecutive
masses. With binary relative entropy D in natural units this is
\[
 \sqrt{\frac{m}{2\pi l(m-l)}}\,
 \exp\!\left(\frac1{12m}-mD(l/m\Vert u)\right)
 \frac{(l+1)(1-u)}{l+1-(m+1)u}.
\]
Use one below the mean, cap the result at one, round \(2\pi\)
down to 6.283185307179586 and floor tiny retry bounds at
\(10^{-70}\) to cover exponential underflow. The driver uses
60-digit arithmetic and independently checked decision margins.

### Pricing the three nested caps

Let \(s=2^{20}\) steps. For a job with \(a=v_2(D)\) the plain
suffix has \(P=(64+8a)s-1\) steps because the order divisor W
is odd. Let M be the actual mixed count after division by W,
which shortens the exponent by at most 155 bits. The first
\(\lfloor M/s\rfloor\) full spans are mixed. The [interval
schedule](gfn_checks.py) replaces a final short partial span
and its predecessor by two pieces when needed, preserving
the interval count \(\lceil(M+P)/s\rceil\). The rebalanced
pieces lie in the long plain suffix. At most \(65+8a\)
intervals per job are thus classified slow, including any
mixed-to-plain crossing and the terminal interval. Put
\[
 I(k)=65k+8\sum_{\text{largest k shallow valuations}}a,\qquad
 J_s=\left\lceil I(n)(e^{.00622298}-1)\right\rceil+10000 .
\]
This holds for every possible screened set. The mean-based
formula merely chooses a cap. Its validity is tested by the
tail calculation at every checkpoint.

Charge the [original retry price](gfn_doubled_order.md)
11,707.216672664 seconds on J starts, including 4,625 seconds
setup, the full worst checking charge and the 5% arithmetic
premium. Only 12,000 of those retries can require the three
terminal copies. Subtract \(1.05\cdot3\cdot23.796211\)
seconds for each of the remaining starts. The paired sensitivity
also subtracts \(1.05s(.006309055-.006161534)=162.4213291008\)
seconds per start beyond \(J_s\). This uses the two [archived
paired maxima](gfn_bases.md) for each phase. All possible
unfilled places still count toward the hard bill.

For each extra pair beyond 39 add two generic powers at
5,753,913.594923 seconds each rounded up for display.
Keep the original 82 generic powers, 41 wide runs, initial
generation and ordering hours, the full 2,727.50069602 T4-year
screen and 100 years for proof and independent audit. The
first-prime weighting affects the required quota. It gives
no expected-time discount on the quoted hard budget.

## Results

| Schedule | Nominal jobs | T4-years | Jobs at 99% rate | T4-years |
| --- | ---: | ---: | ---: | ---: |
| Original inverse height | 1,659,085 | 110,115.26 | 1,675,855 | 111,200.93 |
| Full list, 45 pairs and terminal cap | 1,654,353 | 109,804.30 | 1,671,078 | 110,886.96 |
| Blocks, 41 pairs and Bernstein | 1,654,353 | 109,801.43 | 1,671,078 | 110,884.09 |
| Blocks with binomial tail | 1,654,351 | **109,801.30** | 1,671,076 | **110,883.97** |
| Also price mixed retries separately | 1,654,351 | **109,789.80** | 1,671,076 | **110,872.35** |
| Paired with one active-family allowance | 1,644,831 | 109,173.63 | 1,661,460 | 110,249.94 |

Under the prior worst retry phase, the binomial plan saves
313.96 years (.285123%, 1.002859×) nominally and 316.97
(.285040%, 1.002859×) at 99%. Repricing the guaranteed mixed
retries saves another 11.494715 and 11.617951 years, bringing
the modeled savings to **325.46 years** (.295562%, 1.002964×)
and **328.58** (.295487%, 1.002964×). Both gates passed.
The single-family case removes a further .0020021 of assumed
execution risk for the unused family. This accounting choice
alone explains 616.18 and 622.41 years of the change.

At the two paired quotas the initial budgets round up to
3,336,494,473,886 and 3,370,274,258,817 seconds. The fill
floors are .99999832083747 and .99999831763072. The gross
independent floors are .50309943084870 and .50309967132260.
The nominal caps are \(J=3290194,\ J_s=1056832\), with
167,697,391 possible slow originals. Under stress the caps
are 3,323,430 and 1,066,124 on 169,185,916 possible slow
originals. The final block risk bounds are .000707297
and .000711144. The weighted absolute losses are
.000007569225 and .000007832008. Terminal and slow-cap tails
are below \(10^{-33}\) and \(3\cdot10^{-21}\) at both quotas.
The one-fault law dominates at the final checkpoint.

One fewer job and the stated quota give .5000874314627 and
.5000876414239 nominally, .5000874113907 and .5000876191156
under stress. With these exact caps, scaling both incident
means up by 109 ppm still meets .500087571661 nominally and
110 ppm misses it. The corresponding figures are 79 and 80
ppm at 99% rate. These are sensitivities to a tight quota
boundary. Neither incident law has been established on long
device runs. The model also requires the prime marginals,
screen supply and long-run prices in the earlier studies.

## Verification

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_prefix_recovery.py
~~~

The [driver](gfn_prefix_recovery.py) reproduced the old quotas
and prices and passed 2,418 exact small binomial comparisons,
381 finite prefix checks, 174 phase boundaries, the 6,413,294
input valuation histogram and both adjacent tests in all ten
new cases. Independent price replays matched the two-family
totals, caps, quota transitions and ppm tests. A separate
interval construction checked 256 boundary and tail cases.
The single-family sensitivity uses this same driver.

The final low-priority M4 replay took 1.83 CPU / 1.85 wall
seconds, peak RSS 396,869,632 bytes. An initial assertion
compared the generic display rate rounded to nearest with
its published upward rounding. Correcting that comparison
brought the total to 3.24 CPU / 3.35 wall seconds with peak
RSS 397,934,592 bytes. Independent calculations including
alternative schedules used about 6.5 CPU seconds. No new
prime label, device run or cloud expenditure.
