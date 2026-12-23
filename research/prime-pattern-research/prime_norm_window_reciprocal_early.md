# Pricing the last available sieve list

## Protocol · December 20, 2026

The [matched calendar](prime_norm_window_reciprocal_matched.py)
requires 2,200,000 seconds per launch and waits for a final
sieve release before issuing a score. The [streamed square](prime_norm_window_reciprocal_stream.md)
makes both limits relevant. Test which constraints follow
from the mathematics and which can be removed by scheduling.

Keep the same 2,219 possible releases, 300 ns premium,
2,200,000 attempts, proof and independent 20M replay,
75 reserve days, one-second handoffs and execution debits.
Keep the same prime-density hypothesis at the final cutoff.
Allow the last test to finish before the deepest list exists.
Use a deterministic CPU service clock, paused by handoffs.
Charge an extra full attempt budget of CPU seconds to every
cumulative release as a conservative upper bound. Charge
each pause even for an empty slot.

Price a full square at 13.3798448, 6.6899224, 6, 5.5 and
5 ms and at the logical byte counts divided by 320 GB/s.
Compute adjacent-day crossings for .50, and adjacent 0.1 ns
price thresholds for the original 50,348,054-day comparison
and the quartic 137,362-year projection. Test sensitivity to
a 5% loss of prime yield. Verify the launch counts against
explicit enumeration on miniature clocks, the original
calendar on its domain, and a second scoring implementation.
Device transfer rates and prime yields are assumptions.

## Finishing with an earlier release

The [nested product proof](prime_near_nested.md) holds for
any nonnegative counts \(m_j\), including \(m_D=0\). Define
\(A_D\) by the full set of public strike conditions whether
or not that list is generated. Every prime in the panel
belongs to \(A_D\). Choosing uniformly from an earlier list
uses only its published data and the previous attempts.
The [deterministic Euler test](prime_norm_window_reciprocal.md#sparse-deterministic-certificates)
can establish primality for any such choice without using
subsequent lists. The [joint sieve bound](prime_norm_window_reciprocal_ten.md#joint-sensitivity)
already charges for the chance an earlier choice lies outside
\(A_D\). Retain the shortage bound, independent final-list
prime model and all penalties even if no launch uses \(A_D\).

Use the existing nominal CPU service clock based on public
prime counts, with all prior padding. Pause this clock for
one second for every scheduled handoff, including a missing
attempt. Charge the full budget of \(C=2,200,000\) such
seconds **again** at each cumulative upper date \(U_j\).
By real time \(U_j+C\), at most \(C\) seconds have been
lost to pauses, so at least \(U_j\) seconds of service are
available. This is a single cumulative allowance. It
requires preemptible CPU work and the original one-second
handoff budget including updates to the two rank trees.
Any release tied with a launch takes effect before the draw.
Publish at actual public-clock boundaries, which depend
only on public information and the fixed launch schedule.
Faster releases can only deepen the available lists.

Let \(E\) be the deadline less the proof replay and reserve.
Write \(s\) for the full attempt including the GPU handoff.
On the all-failure path schedule the latest slots with at
least one guaranteed list. The number using at least list
\(j\) is
\[
 c_j=\max(0,\min(C,\lfloor(E-U_j-C)/s\rfloor)).
\]
Use \(m_j=c_j-c_{j+1}\) and \(m_D=c_D\). At fixed deadline,
decreasing \(s\) increases every \(c_j\) weakly. This moves
existing slots later and may insert an earlier slot, so
the previous monotonicity proof still applies. The 5% lower
density only increases the lower bound on gross improvement
in units of \(p\), and its fixed rank-draw penalty remains
below the stated margin. The CPU may stop after the final
scheduled launch.

## Conditional prices

On one T4 and one concurrent M4 thread use 332,192,807
squares per attempted proof, a separate base-6 replay at
14.8664943 ms per square, one second per handoff and 75
reserve days. The table folds small multipliers into the
step time. Charging an extra 1 ms per addition costs at most
\(\lceil(.720C+1.080)/86400\rceil=19\) more days by
extending every slot and the replay. Keep the 300 ns extra
per sieving prime and 8 MiB queue assumptions.

| Full square ms | Days at .50 | Years | Attempts | Last release used | Years if yield falls 5% |
|---:|---:|---:|---:|---:|---:|
| 13.3798448 | 100,419,763 | 274,934.33 | 1,952,049 | 2,219 | 289,214.19 |
| 6.6899224 | 50,862,519 | 139,253.99 | 1,977,418 | 2,192 | 146,411.17 |
| 6.6875465 | 50,844,867 | 139,205.66 | 1,977,434 | 2,191 | 146,360.37 |
| 6.0000000 | 45,731,530 | 125,206.11 | 1,982,375 | 2,158 | 131,640.01 |
| 5.5000000 | 42,005,254 | 115,004.12 | 1,986,379 | 2,133 | 120,912.74 |
| 5.2358018 | 40,033,445 | 109,605.60 | 1,988,662 | 2,120 | 115,236.26 |
| 5.0000000 | 38,270,997 | 104,780.28 | 1,990,769 | 2,105 | 110,164.77 |

The original 50,348,054-day proxy admits a maximum
6.6206770 ms per full square. An independent decimal replay
agreed on 1,977,889 attempts with zero at final depth,
scores .5000000002574976 and .4999999986364330 on adjacent
0.1 ns ticks. For the tighter 50,171,470-day comparison
the threshold falls to **6.5969118 ms**, or **6.2670705 ms**
at 95% of the assumed yield. At 6 ms the modeled saving is
8.85% or 1.0971×. These are thresholds for complete proof
arithmetic, including the short reduction.

The 6.6875465 and 5.2358018 ms rows use the [logical
byte models](prime_norm_window_reciprocal_stream.md) divided
by 320 GB/s. To reach the 6.5969118 ms threshold would
require about 254 GB/s of logical buffer traffic for the
streamed version alongside all arithmetic, root fetches
and checks. Real cache behavior can move the hardware byte
count in either direction. These two rows are illustrative.

## Adversarial comparison

Keeping the deepest mandatory publication at the 6.6899224 ms
price gives 54,952,398 days. Removing it appears to save
7.44% or 1.0804×. Test the alternative of simply stopping
the original schedule earlier. Choosing \(2^{67}\) as the
final sieve cutoff gives 50,879,470 days. Choosing release
2,192 after seeing the new schedule gives **50,861,696**
days, 823 days ahead of the new bound. These checks reapply
the prime law at each earlier endpoint. The old final
variance bound covers every endpoint at or above \(2^{67}\).
The shorter product uses the same bucket upper masses since
each dropped subtree and its normalization ratio only shrink.
At 5.2358018 ms, enabling closer handoffs and finishing
at \(2^{67}\) gives 40,029,580 days. Reject the apparent
7.44% gain as evidence of a new discovery speedup. The
revised model permits pricing faster squares without the
old 2,200,000-second floor or a compulsory final publication.

The [replay](prime_norm_window_reciprocal_early.py) checked
512 explicit miniature schedules, including 163 with
early launches only. It reproduced the original 100,419,738
days before adding pauses, checked adjacent days and price
ticks and repriced both shorter endpoints. Final run took
2.07 CPU and 2.08 wall seconds, peak RSS 44,023,808 bytes.
Independent checks used .39 CPU and .45 wall seconds.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_early.py
~~~
