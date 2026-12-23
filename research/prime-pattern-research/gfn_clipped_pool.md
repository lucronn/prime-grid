# A hard retry cap for the clipped GFN search

## Protocol · December 21, 2026

Keep the [clipped inventory](gfn_clipped.md), the
[Euler screen](gfn_position_gate.md) and the
[confirmation allowance](gfn_confirm_bound.md).
Only the execution reserve and verification schedule
change. Independent preliminary arithmetic suggests
about 4,900 projected T4-years of headroom from
pooling and two coded rows. Compare raw reserve,
same-pool and revised-pool prices separately.

* Keep the 1% premium on the entire original slot
  as a fixed allowance even after replacing its
  10% checking and retry provision. Keep the larger
  old primary estimate, full setup on every attempt,
  the slower archived paired step plus 5% on retries
  and extend this 5% to retry checks. Preserve all
  114.68 fixed years including proof and independent
  replay. Do not credit shorter jobs. Recheck all
  three archived operation sources and the maximum
  mixed length. No accelerator or target powers.
* Use the original nine separate checks and the
  seven checks using one and two codes, at their
  published spacings. Replace 106 mixed spans by
  the actual upper bound for this family. Require
  the original 106-span check prices as regressions.
  Validate short-tail rebalancing and extreme lengths.
  Charge a mixed crossing at the all-mixed price.
* Preserve the original two incident scenarios and
  both execution debits. Price the full 3,848,014
  retries and separately compute a new hard cap by
  Bernstein at each quota, including the stressed
  case. Verify both sides of the threshold and both
  overload bounds. Independently check Chernoff
  exponents. Challenge the cap with small exact
  stopping experiments and early exhaustion.
* Reprice the fixed 78-bit plan first. Check depths
  70–82 with the frozen measured screen call counts
  and outward confirmation charges. Deduct the
  additional lookup risk at every depth. Compare
  the .80 supply, variance factor 200, .99 rate
  scenario and 10% higher checking charges. Require
  a 1% reduction versus the same pooled nine-check
  plan and positive savings under checking stress
  before retaining a proposed replacement. Use
  the same conditional prime probabilities and
  proof costs throughout.

## Common work and timing assumptions

Across 6,151,504 distinct unresolved 32-bit survivors
there is a single witness, three. For any deeper
count S run the first \(\min(S,n)\) jobs in the
original order. With nonnegative per-job cost and
one fixed retry pool, the most expensive possible
list has n jobs. Dropping a job releases its entire
price. This avoids a composition assumption for
the cost. The same [shortage bound](gfn_rectangle.md)
applies to the hypothetical correctly executed list.
Subtract the probability of any failure of the
execution assumptions by union bound. Supply and
attempt success need no product assumption here.

The [replay](gfn_clipped_pool.py) checks the screen,
primary and verification receipts. At the calibrated
shift-53 phase rates the new maximum-length split
would cost 1,997,965.62 s. Keep the prior larger
main charge \(M=2,001,734.94802651\) s. Reserve
4,625 s of setup, the checking bound C and an
additional \(.01F\) per initial job, where
\(F=4625+1.10M\). This retains the entire earlier
absolute premium, including its allowance for
verification. Each retry costs
\(4625+1.05(6615.52365568+C_{\max})\) s.
The slower archived paired step times \(2^{20}\)
sets the retry primary price before its 5% addition.

The maximum mixed prefix is 131,866,246 steps and
the suffix has 201,326,591 plain steps. Charge 126
full mixed and 190 full plain intervals and cap two
plain tails. Every full mixed price exceeds the full
plain price, so a prefix ending in interval 125 also
fits. A final gap no longer than one block is
rebalanced with its predecessor. The small replay
checks both width endpoints and every remainder
from zero through block size plus one at this edge.
Tail bounds allow maximum interior count and maximum
first gap together. A retry repeats one of those
same intervals. No generic base-five charge occurs.

| Checks | Initial check seconds | Largest retry check seconds |
| --- | ---: | ---: |
| Nine separate | 139,229.489245 | 608.144450 |
| Seven, one code | 92,437.603768 | 343.677770 |
| Seven, two codes | 84,632.864274 | 302.241247 |

All three schedules use the [previous control and isolation assumptions](gfn_stream.md).
The [two-code method](gfn_coded_pair.md) needs
three independent copies of index two. Only a
short one-code device comparison has been run
among the two coded variants. The rates used
here are conditional on their transfer to
production intervals and the shift-48 carry.

## Hard cap derivation

Let J be the maximum number of **started** extra
attempts for all jobs combined. A scheduler must
reserve capacity atomically before dispatch,
including concurrent retries. Retry from a trusted
boundary. On the event of at most five transition
or check-row faults per attempt, each rejected
interval consumes an incident. An intact direct
row at a unit terminal forces the seed and samples
to be units. On composite prime-power components
an accepted boundary starting from a zero or unit
is again zero or a unit, since a nonunit interior
is raised to an exponent exceeding the bit length
of N. A clean continuation preserves every unit
component. See the [component proof](gfn_stream.md).
A separate nonzero test, protected control and
reliable publication are required.

For \(T=318n+J\) and \(p=1-\exp(-.00622298)\),
pad early stops with zeros. Exhausting J retries
would require at least \(J+1\) incident-bearing
attempts, or an overload. The same bound holds
under conditional domination of incident counts
given the attempted work and history. Use binomial
domination and Bernstein with \(d=J+1-Tp>0\),

\[
 \Pr(\text{retry overflow without overload})\le
 \exp\left(-\frac{d^2}{2(Tp(1-p)+d/3)}\right).
\]

The exponent is increasing once d is positive.
Indeed d increases at rate \(1-p\), and
\(2(1-p)T>d\) for the quotas here. The denominator
is a positive linear combination of T and d.
Check the adjacent cap and the binomial Chernoff
exponent \(T D((J+1)/T\Vert p)\) independently.
All 3,906 small binary histories with one to six
intervals and zero through four retries agreed
with the padded stopping rule.

The overload bound \(T\lambda^r/r!\) uses
\(r=6,\lambda=.00622298\) for at most one
fault per incident or \(r=3,\lambda=.000169825\)
for up to two. These are alternate hypotheses.
The latter also has a smaller p. Overload grows
with J so check it separately. Both tails must
cost at most .0005 each within the existing
debit. The remaining execution risks and the
additional \(10^{-8}\) lookup debit stay charged.

| Plan | Jobs | J | Bernstein before | At J | Overload, one | Overload, two |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Nominal | 1,682,284 | 3,346,614 | 7.600036 | 7.602161 | 4.343e−8 | .000439429 |
| Stressed | 1,699,593 | 3,381,010 | 7.599224 | 7.601338 | 4.387e−8 | .000443950 |

The threshold is \(\log 2000=7.60090246\).
Independent Chernoff exponents at the caps were
7.602231 and 7.601407 respectively.

## Matched projections

Use the [frozen band samples](gfn_position_gate.py),
scalable share .80, added expense .05 and the
[upper confirmation counts](gfn_confirm_bound.md)
rounded up to .001 call. This gives 2,753.955071
screen years and 114.680395 fixed years including
the 41 wide paths, 82 generic confirmations, win
and independent replay. No additional exclusions
or ranking. The 78-bit depth minimizes every central
case below among integer depths 70–82.

| T4-years at 78 bits | 3,848,014 retries | Revised J | Revised J and +10% checks | Supply stress and revised J |
| --- | ---: | ---: | ---: | ---: |
| Nine separate | 119,911.59 | 119,717.59 | 120,466.57 | 120,919.83 |
| Seven, one code | 117,383.33 | 117,193.74 | 117,690.34 | 118,370.02 |
| Seven, two codes | 116,961.96 | 116,773.07 | 117,227.60 | 117,945.02 |

For two codes, initial jobs consume 112,643.67
years and retries 1,260.77. Relative to the flat
121,671.59 price, the reduction is 4,898.52 years
or 4.0260% (1.04195×). Against nine separate with
the revised cap the change is 2.4596% (1.02522×).
The score stays .5000876812263, against .5000874745147
at one fewer job. The .80 supply, dispersion 200
and .99 rate case reaches .5000876116344. Combined
with +10% checks it costs 118,404.23 years.
The implied 78-bit survivor supply, conditional
prime rates, actual incident law and sustained
device speeds are all unmeasured.

The concurrent [two-row discovery study](gfn_discovery.md)
projects a lower cost by protecting the first prime
and reserving extra confirmations for affected jobs.
It needs the incident assumptions conditional on true
labels and history. Here the excessive-fault event
is charged across the complete list and the prior
five-fault interval guarantee is retained.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_clipped_pool.py
~~~

Independent counts reproduced all charges and caps.
The original shift-53 prices and 3,780 small integer
menu controls passed after extracting the common
interval prices. One low-priority M4 replay and one
regression used 1.09 CPU / 1.20 wall seconds, peak
RSS 67,846,144 bytes. Independent timing and price
arithmetic used under .13 CPU seconds. No new device
activity or candidate labels.
