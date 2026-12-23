# Can host preparation still overlap a shortened power attempt?

## Protocol before the dispatcher replay · December 21, 2026

The [two-job dispatcher](gfn_wave_dispatch.md#alternating-two-jobs)
assumed full first attempts. The [midpoint schedule](gfn_wave_bisect.md#trusted-state-and-recovery-decisions)
can stop the first span after half its work. A scalar
pilot suggests that counting 12,000 first-span exceptions
within the existing allowance suffices even at an hour of
host overlap. Test whether both projected savings can
coexist at the **same** quotas and the same unrounded
probability floors.

* Use the original widths and four [split recovery controls](gfn_wave_bisect_price.md#matched-costs).
  Keep the one-host-lane exposure, 60-second extra fee
  per started dispatch, 1,025 serial seconds and 0, 1,800,
  3,300 or 3,600 seconds of stageable preparation out of
  the remaining hour. Test the original deterministic
  allowance of 28,951 cold starts, then a separate
  conjectured ceiling of 400 by conditional domination
  of the last singletons in the 13 blocks. Require at
  least 500 T4-years of net savings in every case with
  an hour stageable. Report host work as well.
* Find a failure of directly charging a whole hour under
  a credited fresh half. Test timing at full and short
  attempts, repair promotion, tail retries, canceled
  standby, denied tickets and quarantine using the
  actual dispatcher on small histories. Require exact
  agreement between paid starts and staged identities,
  allowing canceled work. Recheck all prices independently
  from the previous charges. Charge the two new risk
  tails together at every prefix. Require their sum
  below the tightest old margin at both alarm allowances.
* Test the effect of removing setup merely by assuming
  worker residency. Keep any overlap benefit conditional
  on actual host and transfer rates. No fresh candidate
  labels, large powers, device or cloud use. One
  priority-19 Apple M4 thread and target under one CPU
  second for the integrated arithmetic.

## What setup can be shared

The [earlier allowance](prime_norm_window_wheel_quarticexchange.md)
provided 3,600 seconds for setup and transfer and 1,024
seconds for proof I/O. The [GFN control](gfn_bases.md)
covers builds, preparation, exponent generation,
transfer and checkpoint I/O under the same 4,624 seconds.
[Signed comparison and terminal recovery](gfn_early_sign.md#charging-screening-and-disputes)
added one second. The [recovery budget](gfn_wave_bisect_price.md#operation-charges)
pays the total on every primary and granted retry.

A rejection can leave the worker unavailable for the
next dispatch, even when a trusted copy of the right
checkpoint survives. The incident law constrains damage
counts and contains no lower bound on the fraction of
resident retries. For example, consider a policy in
which every requeue is served by a fresh worker with
the same allowed incident rates. Its in-place saving is
zero. Even removing just the whole hour on every retry
would save at most 355.066393 T4-years on the wider
nominal list. This is a distinct scenario from staging
a second job during the first. Charging the same hour
to both savings would overstate their sum.

Use the [rank-block policy](gfn_wave_dispatch.md#alternating-two-jobs).
A dispatch runs one job from its initial or paid retry
start until a rejection, quarantine or completion.
Alternate two jobs within each block. Maintain at most
one standby, selected before the current first attempt.
Every staged input is a distinct initial rank or an
already granted retry. Finish any diagnosis on its
original attempt before handoff. Stage from immutable
[controller records](gfn_wave_receipts.md) without
using up a retry by speculative execution. Protect
mode, frozen values, job and checkpoint identities
through handoff. Use fresh randomness on actual
dispatch after validating and freezing its input.
Leave tickets and in-order confirmation inside their
respective rank blocks. A canceled standby still
consumes its staging allowance.

The price test requires the host stage to complete
within h seconds on one host lane running alongside
the first attempt, with all other setup including
transfer bounded by \(4625-h\). Keep at least 1,025
seconds serial and allow another 60 seconds per start
for handoff and control, including cancellation.
Retain one additional staging buffer alongside the
two separate job states and deferred reports. If
receipt storage and transfer need a distinct charge,
add that charge separately in full. Staging time and
the underlying GPU timings need joint measurement.

## A full hour against a shorter attempt

Let \(S=2^{20}\), \(m=.00648008869930816857\),
\(c=(S-524801)m\). In the [split accounting](gfn_wave_bisect_price.md#what-earns-a-half-span-credit)
each eligible shortened attempt has c seconds removed
from its full price. The arithmetic component by itself
has the following lower bounds on the **billed upper
allowance**, in seconds.

| First attempt of a dispatch | Step allowance |
| --- | ---: |
| Original with no discount | \(Sm=6794.865487966\) |
| Original discounted for an early left rejection | \(Sm-c=3400.757029486\) |
| Paid retry with the largest discount | \(1.05Sm-c=3740.500303884\) |

The last bound applies even to the terminal tails
because each retry pays the full span before any
discounts. At \(h=3300\) even a discounted original
allows enough time. At \(h=3600\) a legal host stage
lasting 3,600 seconds can exceed the discounted
original step allowance by 199.242971 seconds.
However, a dispatch starting on an unpaid original
must be starting a **fresh job**. An original span
later in that dispatch never has to hide a new stage.
Protect just these first-span early rejections by
charging them a full slot from the exception reserve.

Given the list, true flags and history before a
specific fresh first attempt, an early rejection
needs a hardware incident or counterfactual guard
alarm since its seed is clean. Use
\(p=.00622298+1.8699203787435258\cdot10^{-10}\),
covering both conditional hardware laws and both
alarm ceilings. Among at most 1,600,000 fresh starts
the probability of at least 12,001 such events is
below \(5.016\cdot10^{-86}\). This uses the [same
conditional Bernstein bound](gfn_wave_bisect_price.md#extra-tail-allowances)
at every checkpoint with zero padding. Even
\[
 12000+\max(20000+30000,100000)+16\cdot41
   =112656<130000 .
\]
Hence these exceptions fit alongside the promotion
and contaminated cases. The original 25,000 tail
allowances remain separate. The 155,000 total exception
price stays intact. Coverage is needed only for a granted
ticket earning a discount, since an eighth rejection or
denial needs no diagnostic or new ticket.

If a concurrent stage finishes later than the current
first attempt, wait for the stage. The maximum of
the two durations fits inside the covered attempt
budget. This argument uses an upper envelope on both
durations. An assertion about the actual duration
being bounded below by the quoted GPU price would
be unjustified. Subsequent spans and the full cost
of delayed diagnostics still count at their previous
prices.

## How many starts must be serial

The deterministic cold-start cap is
\(K=13(1+7\cdot318)=28951\). Every block has at
most one first start and can end with only one job
having no standby. After that point only a singleton
rejection followed by a granted retry can require a
new serial start. A shorter probabilistic cap follows
from the same conditional incident law.

Mark a dispatch as a singleton when the standby is
absent before its first attempt and no further rank
is available in the block. If a second job is still
running or pending, the dispatch is outside this
subsequence. Mark each of the singleton's subsequent
attempts before seeing its outcome. There are at most
318 first visits to remaining spans per block, including
a possible first visit already on a paid retry. All
further attempts in the block require tickets from
singleton rejections. Up to the rejection that might
trigger the 388th singleton ticket, this gives at most
\[
 13\cdot318+387=4521
\]
predictable trials. Charge all \(7\cdot41=287\)
possible [clean repeated rejections](gfn_wave_bisect.md#contamination-and-clean-rejections)
to the singleton subsequence. Outside the already
charged overload-cap failure, 388 singleton tickets
then require at least 101 incident or alarm trials.
Bernstein at p gives a probability below
\(1.017\cdot10^{-22}\). Thus \(K=13+387=400\)
suffices with this extra tail. Assign both new tails
in full at each of the 52 checkpoints. Their sum
is below the [minimum prior positive margin](gfn_wave_bisect_price.md#checking-the-old-probability-charges)
of \(2.4132272\cdot10^{-13}\). This argument needs
no independence across prefixes or across ticket
pools. It assumes the stated incident law still
holds given the scheduler and concurrent stage.

For d paid starts the total setup charge becomes at most
\[
 (4625+60)d-h\max(0,d-K).
\]
This is increasing through both pieces. Independently,
padding tickets to J always increases the arithmetic
charge because even \(1.05Sm-c>0\). Thus evaluate the
bound at \(d=C+J\), where C is the initial job quota.
The time reduction from the serial midpoint estimate
is \([h(C+J-K)-60(C+J)]/31557600\) T4-years.
The host can still perform as much as \(h(C+J)\)
seconds of work. This is calendar overlap with a
second resource, and its extra energy and cost depend
on the host.

## Matched prices

Use the 3,600,000 distinct products, 3,129,803 measured
46-bit survivors and the same later screening, supply,
eligibility, 79-bit calibration, higher-column, thinning
and incident models. The wider supply projection remains
at least 1,673,666.78 in expectation. Keep the existing
41 recovery pairs, 164 independent powers, audit, proof,
independent replay and all other charges. Start from the
[serial midpoint schedules](gfn_wave_bisect_price.md#matched-costs).
The prices below precede any separate storage sensitivity.

| Quantity | Original 1 | Original .99 | Wider 1 | Wider .99 |
| --- | ---: | ---: | ---: | ---: |
| Paid starts | 4695874 | 4743273 | 4674936 | 4722126 |
| Discovery and proof | .500088366109 | .500088598813 | .500088362462 | .500088676974 |
| Serial T4-years | 112578.506778 | 113700.730345 | 112521.576692 | 113638.870348 |
| Extra charge at h=0 | 8.928196 | 9.018315 | 8.888387 | 8.978109 |
| Break-even h at K=28951, s | 60.372207 | 60.368465 | 60.373885 | 60.370125 |
| Total h=1800, K=28951 | 112321.240415 | 113440.850530 | 112265.464794 | 113380.156522 |
| Total h=3300, K=28951 | 112099.411617 | 113216.768756 | 112044.631223 | 113157.079909 |
| Total h=3600, K=28951 | 112055.045857 | 113171.952401 | 112000.464509 | 113112.464587 |
| **Total h=3600, K=400** | **112051.788841** | **113168.695386** | **111997.207493** | **113109.207571** |
| Saved at h=3600, K=400 | 526.717937 | 532.034959 | 524.369199 | 529.662777 |
| Saved, percent | .46786723 | .46792572 | .46601658 | .46609296 |
| Speedup | 1.00470067× | 1.00470126× | 1.00468199× | 1.00468276× |
| Max host years at h=3600 | 535.691764 | 541.098905 | 533.303217 | 538.686516 |

The 400-start comparison improves the deterministic
cap by 3.257016 T4-years at h=3600. All four original
cap comparisons already passed the 500-year target
in the hour scenario. Retain the serial midpoint
forecast until the host lane, transfers and actual
incident exposure are measured together. A final
full-speed trial should time individual cold builds,
exponent loading, host-to-device transfer, snapshot
validation and protected restart both alone and during
a short repair. Vary the order, include an abandoned
standby and require unmodified prices for the other
lane. A 60-second charge on every span instead of
every dispatch defeats the economic argument. No
qualifying prime or realized time reduction follows
from the dispatcher test.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_bisect_overlap.py
~~~

The [replay](gfn_wave_bisect_overlap.py) uses the
[actual dispatcher](gfn_wave_dispatch.py), including
all single-job three-attempt and paired two-attempt
histories in the toy split-plus-tail control with
three ticket limits. In 1,509 histories it checked
3,854 starts including 714 early heads, 204 promotions,
492 tail retries, 499 quarantines, 973 denials and 820
canceled stages. Twenty-four complete histories attained
the deterministic cold ceiling. These are coverage
counts. They supply no estimates of actual fault rates.

A separate scalar pilot and direct arithmetic from
the previous check costs matched the deterministic
cap prices within \(10^{-8}\) year. The replay compares
the direct setup bills to the earlier dispatch formula
and checks both extra risks using 224-bit intervals.
The scalar used .03 M4 CPU / .06 elapsed seconds, peak
17,989,632 bytes. Integrated run .93 CPU / 1.02 elapsed,
peak 75,563,008 bytes. No GPU or cloud work.
