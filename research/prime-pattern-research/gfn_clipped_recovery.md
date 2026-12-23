# Sizing the first-prime recovery budget on the clipped grid

## Protocol · December 21, 2026

Keep the [two direct rows](gfn_discovery.md), all
trust and conditional incident assumptions, the eight
attempts allowed per interval and both execution
debits. Optimize only the recovery capacity and the
upper time charged for a list of distinct jobs.
Freeze the [78-bit screen](gfn_clipped_pool.md),
including confirmation risk, the same admission order
and the original shift-48 pricing convention for
the two-row policy. No target-scale search.

* Protect the first true prime and bound attempts
  over its actual stopping history. Count all
  overloaded attempts, not just damaged candidates.
  Use a binomial tail with eight explicit terms and
  a geometric remainder, plus an independent
  exponential bound on retry capacity. Reserve
  seven additional starts per possible contamination
  episode. Challenge the capacity with the previous
  integer, both incident laws and the two quotas.
  Compare to a direct tiny binomial calculation.
  Independent preliminary estimates indicate 38
  and 39 sufficient overload slots.
* Price each recovery job with a pair of generic
  confirmations, in addition to all prior reserves.
  Restore 80 slots and 3,848,014 retries as a control.
  Evaluate at 1% and 5% premium and under supply
  stress. Preserve the old main floor first.
* Separately use the actual upper mixed and plain
  step counts at the two archived witness-three
  rates and the sum over the longest possible
  lists among the exact deduplicated 32-bit
  survivors. Reproduce the eligibility and first
  mark hashes and both integer prefix sums with
  an independent calculation. No distributional
  assumption on deep-survivor lengths. Keep the
  prior 126 mixed check spans, two plain tail
  caps, setup, premium, slowest retry step and
  both replay budgets.
* Require both risk buckets below .0005 and
  at least 100 T4-years saved against the
  [113,260.32 scenario](gfn_discovery.md) with
  the same 1% premium before any length credit.
  Distinguish the recovered reserve from the
  phase price transfer. No measured speedup
  claimed without a sustained device run.

### Concurrent comparison

The new [matched two-row calculation](gfn_discovery.md#matching-the-hard-cap-and-premium-at-shift-48)
already resizes the retry budget with 80 overload
slots. Reuse its cap procedure, retain the initial
proportional-price control and add the same absolute
premium basis as [the five-row study](gfn_five_direct.md)
as the primary comparison. Show changes due to the
smaller replay reserve, phase transfer and shorter
lists separately. Test the stress law at the chosen
nominal policy and again at its own expanded cap.

## Bounding consumption by the first true prime

Use the [two-row protocol](gfn_discovery.md) with
the same protected inputs, separate row state,
nonzero guard, valid checkpoint encoding and
trusted restart. Freeze the order before testing.
Expose the results of each attempt under the
assumption that the conditional incident count,
given the true candidate list, labels and past,
is dominated by the stated Poisson law. This
assumption matters for a rare positive. Marginal
incident counts do not supply it.

For at most d faults per incident and rate
\(\lambda\), let \(r=\lfloor2/d\rfloor+1\),
\(p=1-\exp(-\lambda)\) and \(q=\lambda^r/r!\).
An overload is an attempt with at least r incidents.
These dominate the threatening events, regardless
of whether an overload actually caused an error.
The two laws are \((d,\lambda)=(1,.00622298)\)
and \((2,.000169825)\), considered separately.

Before the first overload on the first actual
prime, every retry of it requires an incident.
The probability of its first overload on the
\((i+1)\)st attempt of a given interval is
at most \(p^i q\) by repeated conditioning.
If the interval is never reached its contribution
is zero. Interleaving other jobs is allowed under
the same conditional assumption at dispatch.
Thus the prime-loss term is bounded by
\(318q\sum_{i=0}^7p^i\), reducing the earlier
\(2544q\) bound. A prior verified prime already
achieves the event. Charge \(318np^8\) separately
for any quarantine after eight consecutive failures
on a job with no overload.

An accepted overload can leave a contaminated
seed. By the [component argument](gfn_discovery.md#clean-recovery-after-a-contaminated-checkpoint)
the next normal acceptance restores the property
that every prime-power component is zero or a unit.
A clean rejection triggered by that seed can
therefore occur in just one following interval.
There are at most seven retry starts there before
quarantine. Multiple affected intervals need distinct
overloads. Likewise every composite false hit has
an overload in its own job. Each job initializes
from its own protected seed. Process confirmations
in list order, with at most one pair per affected
job. Hold later apparent winners pending resolution
of earlier work. Independent replays, escalation
of disagreements and the original winning proof
remain necessary.

## Joint caps on overloads and retries

For n intended jobs, J retry starts and H extra
confirmation pairs, let \(T=318n+J\). Reserve
\(7H\) clean retry starts within J. Pad stopped
experiments to T. The total number of overloads
is stochastically bounded by a binomial with
parameters T and q, by sequentially coupling
each conditional indicator to a fresh uniform
draw. Similarly the number of incident-bearing
attempts is bounded by a binomial with parameters
T and p. This uses no independence between
overload capacity and retry consumption.

For \(k=H+1\), write \(b_i=\binom Ti q^i(1-q)^{T-i}\)
and \(\rho_i=(T-i)q/((i+1)(1-q))\).
The binomial tail lies between
\[
 \sum_{i=k}^{k+7}b_i
 \quad\text{and}\quad
 \sum_{i=k}^{k+7}b_i+\frac{b_{k+8}}{1-\rho_{k+8}},
\]
since the ratios decrease and \(\rho_{k+8}<1\).
This bracket agreed with 252 tiny direct sums.
The lower endpoint applies to the dominating
binomial, not to the physical fault rate.
Separately require the [Bernstein bound](gfn_clipped_pool.md)
for \(J-7H+1\) incident-bearing attempts to be at
most .0005. Check both adjacent J and the binomial
divergence at the chosen J.

| Quota | H | J | T | Bernstein exponent before / at J |
| --- | ---: | ---: | ---: | ---: |
| 1,682,284 | 38 | 3,346,882 | 538,313,194 | 7.600754 / 7.602879 |
| 1,699,593 | 39 | 3,381,285 | 543,851,859 | 7.599846 / 7.601960 |

The threshold is 7.60090246. Under the one-fault
law the prime term is at most .000012852089 and
the eight-failure term is below \(1.186\cdot10^{-9}\).
The two overload tails are at most .000485307455
and .000311677223 respectively. The sums stay below
.000498161 and .000324531, meeting the other .0005
budget. The two-fault law gives sums below .000004587.
With one fewer pair the **dominating** binomial
lower sums already exceed .00089578 and .00058348.
In particular the smaller nominal provision fails
this certificate under stress. The shortfall and
incident checks pass with separately resized caps.
The two existing .0020021 debits and the \(10^{-8}\)
lookup tail stay in the score.

## Exact exposure to the mixed step rate

For any admitted subset of the [clipped 32-bit survivors](gfn_clipped.md)
the sum of \(\lfloor2^{22}\log_2D\rfloor\)
is bounded by taking the largest D up to quota.
Every actual job has positive price, and retries
are pooled, so filling all places at their maximum
lengths gives an upper bound even when fewer
survive. This grants no enrichment to the order.
The independent sieve and the [driver](gfn_clipped_recovery.py)
reproduced the eligible and first-strike hashes.
The 6,151,504 ascending remaining D, unsigned
32-bit little endian, have SHA-256

~~~text
a285ac3a81fc2ad138611470275c563bd1efdb514d955e566951077e7b25a1d5
~~~

Use the [integer Taylor brackets](gfn_length_price.md)
at width 4,096 on signed 64-bit inputs. Compared
with shift 53 the minimum D is larger, reducing the
cubic remainder and the linear and quadratic terms.
The maximum scaled constant is below \(1.35\cdot10^{18}\),
and the fixed guard still exceeds the decimal rounding
error. Three brackets needed exact outward squaring.
The independent calculation used binary64 logarithms
with directed 128-bit checks within .0001 of an integer
for 309 and 312 entries, plus 52 systematic controls
per list. Both integer sums agreed.

| Jobs | Smallest D in longest list | Mixed steps | Removed from maximum |
| --- | ---: | ---: | ---: |
| 1,682,284 | 2,767,681,379 | 221,563,021,965,497 | 273,453,820,367 |
| 1,699,593 | 2,766,443,983 | 223,840,147,462,223 | 278,801,175,655 |

At the archived phase prices the maximum shifted
job needs 1,997,965.621460 primary seconds, versus
the 2,001,734.948027 floor used before. The suffix
is 201,326,591 steps per job. The original all-inclusive
checking count of 126 mixed spans, 190 plain spans
and two capped tails remains. Each extra replay
pair pays twice 4,126,736.038984 seconds.

## Matched 50% comparison

Keep the full absolute premium .01F per initial
job, 5% on both retry arithmetic components, 4,625 s
setup on every job and retry, 2,753.955071 screen
years and 114.680395 other fixed years. These include
proof and independent replay. Each row below changes
one allowance from the preceding row.

| Modeled T4-years | Central | Supply stress |
| --- | ---: | ---: |
| [Previous matched budget](gfn_discovery.md#matching-the-hard-cap-and-premium-at-shift-48) | 113,173.52 | 114,308.21 |
| Smaller recovery reserve | 113,162.42 | 114,297.38 |
| Transfer both archived phase rates | 112,961.49 | 114,094.38 |
| Charge longest possible lists | **112,910.47** | **114,042.36** |
| Higher checking and new replay prices by 10% | 113,003.92 | 114,136.79 |

The central reduction of 263.05 years is .23243%
(1.00233×) versus the matched 80-pair plan.
Recovery alone saves 11.09 years. The phase split
removes 200.94 and actual length pricing another
51.02. Compared with the earlier 121,671.59 flat
allowance, the combined reduction is 7.201%
(1.07759×). The respective nominal and stressed
scores remain .5000876812263 and .5000876116344.

A separate reproduction of the initial proportional
convention charges 1% on the revised job including
setup, 1% on retry checks and 5% on retry primary.
The control is 113,260.32, the resized plan
113,064.65, and the full length price 112,810.18.
At 5% proportional premium they become 117,575.56,
117,379.85 and 117,115.30. The smaller absolute
cost of a proportional premium after repricing
explains its difference from the matched comparison.
Actual deep supply, conditional prime rates, incident
limits and sustained shift-48 speed remain open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_clipped_recovery.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_length_price.py
~~~

The clipped calculation, older shift-53 regression
and original 4,096-element clipped sample digest
control used 4.65 CPU / 4.74 wall seconds combined
on one low-priority M4 thread. Peak RSS 304,300,032
bytes. The independent inventory calculation used
.79 CPU / .80 wall seconds and 229,048,320 bytes
peak RSS. No accelerator work or new target labels.
