# What faster arithmetic changes about trial division

## Protocol · December 20, 2026

Use the slower per-arm prices and larger setup and build of
[the three verified trials](prime_norm_window_wheel_quarticchain.md). Compute the
critical releases over the entire range of faster primary
rates. Hold the older fallback rate, every extra charge and
all eight deliveries fixed in the first comparison.

Then drop one through seven bits from all eight screening
depths together. Keep 26 bins, signs, witness gate and
independent proof. At depth \(k-d\), scale each stream's
cumulative attempted count by \(k/(k-d)\), rounding up
and clipping at the 92% quota based on TF17 supply. Compare
cumulative quotas and mean at each release. Allow increments
of 512 at the last delivery until the TF17 exponential
and rational scores and the TF18 rational score each meet
their respective old values. Discard schedules that run
out of quota. These are design calculations on known counts.
Use separate full CPU passes, without shared-scan discounts,
and verify both directions of the calendar. Compare the
original shared and shallower schedules at 1.6, 1.8 and
2 ns per phase. Vary primary square time by 0, 1, 2, 5, 10,
20, 50, 90 and 99%. For a crossover at the current rate,
check the new one-bit plan against fresh CPU observations
before claiming measured timing support.

Independently bound the best possible depth selection
at today's prices. Extend the [scheduling bound](prime_norm_window_wheel_quarticfloor.md)
to 633 sign rows, 53 bins and 1.6 ns per phase. The former
two-endpoint bound would cost 13,107.2 ns per scan and
exceeds the 10,000 ns setup charge. Test a sharper bound
using the exact maximum occupancy per exponent after eight
small primes. Cover arbitrary contiguous intervals. Report
the conditional upper-rate assumptions separately for the
adaptive and preassigned cases. Check the continuous bound
by an independent exponential estimate and the 61-bit
case by a fractional supply relaxation. No new GPU jobs.

### Crossover checks fixed before fresh CPU observations

The forecast favors the one-bit cut at 1.8 and 2 ns.
Find where it first ties at the measured GPU rate for
screening prices between 1.6 and 1.8 ns. Also find the
primary speed change where the two schedules first tie
at 1.6 ns, bracketing with 2% and 5% reductions.

Use seeds 20261220681 and 20261220682 for the original
depths, 20261220683 and 20261220684 for the one-bit change.
Check 16 new primes of each distinct depth per schedule
with three passes and two positive controls using the
[five physical partitions](prime_norm_window_wheel_quarticcoalesce.md).
Check every strike and report misses above 10 µs plus
1.6 ns per phase. Compare CPU work and both elapsed times
charging peak observed times for relevant windows plus
setup. Samples omit full generation and publication.
A reversal on the peak timings rules out claiming a
measured elapsed gain. Retain the baseline price assumption.

## Results at fixed conditional scores

The [replay](prime_norm_window_wheel_quarticfrontier.py) reverified all three
GPU reports. The 12.629118549 ms price is the slowest
of the three means for the faster arithmetic. With all
eight deliveries fixed at the original depths, the delay
is the maximum of eight lines \(A_i-sW_i\), where \(A_i\)
is publication time and \(W_i\) is prior GPU work in squares.
Every pair of lines was intersected and checked against
the other six. As time per square falls, release four
yields to six at 12.619226847 ms and six yields to eight
at 12.402497052 ms. The final release accounts for only
10.448% of primary squares. Even assigning zero time to the
new optimized squares would leave 257,587.70 years on this
schedule, including all 40 full-price fallback allowances.

Dropping one bit gives depths 51, 55, four 59s and two 60s.
The [original](prime_norm_window_wheel_quarticdual.md) and one-bit counts
are 2,181,282 and 2,218,459 primary slots. All seven
reductions met each of the three original scores without
padding. Dropping one bit gives .500091056 under the TF17
exponential calculation and .500081227 and .500081902 in
the independent rational TF17 and TF18 calculations.
The respective reference scores are .500083251, .500073274
and .500073960. These figures rely on the same conditional
prime probability, thinning and dispersion assumptions
at the newly chosen depths. The 40 fallback bound still
covers every schedule because the physical 26-bin prefix
is identical and every depth exceeds 18.

At 1.6 ns a one-bit cut takes 295,182.02 modeled years.
It reduces M4 work by 48.315% from 257,574.80 to 133,127.90
CPU years and raises primary T4 work by 1.704% from
290,193.57 to 295,139.48 GPU years. Total elapsed time
increases 1.673%. The unmodified shared queue is preferable
for time at this price. At 1.8 ns the one-bit alternative
saves 5.210% (311,408.72 to 295,183.73) and at 2 ns it saves
11.863% (334,916.37 to 295,185.44). The two calendars cross
at **1.661949907 ns per phase** at the present GPU price,
or at **2.749390% less time per square** (12.281895 ms)
with screening fixed at 1.6 ns. These are intersections
for the two specific policies.

| Assumed primary time cut | Fixed years | Best years among eight policies | Bits removed | Total saving vs present |
| ---: | ---: | ---: | ---: | ---: |
| 0% | 290,325 | 290,325 | 0 | 0% |
| 1% | 288,643 | 288,643 | 0 | .579% |
| 2% | 287,295 | 287,295 | 0 | 1.044% |
| 5% | 286,385 | 280,425 | 1 | 3.410% |
| 10% | 284,870 | 265,669 | 1 | 8.493% |
| 20% | 281,838 | 236,155 | 1 | 18.658% |
| 50% | 272,744 | 149,739 | 1 | 48.424% |
| 90% | 260,619 | 31,122 | 4 | 89.280% |
| 99% | 257,891 | 3,302 | 7 | 98.863% |

The hypothetical cuts apply only to the specialized primary
arithmetic. All other charges use today's prices. Both
forward simulation and the reverse calculation agree within
\(10^{-24}\) years. Each alternative pays full unshared setup,
prime generation and scans. Table entries use the updated
slot count for every per-slot charge.

### CPU checks

Scalar, unsplit vector and split vector strike lists agreed
on all 1,940 whole-window comparisons. The positive controls
had 475 and 496 strikes. In the fixed schedule 1 of 1,488
matching-depth timings exceeded the prescribed budget,
reaching 1.432 times it. Thus the universal timing gate failed.
The one-bit schedule passed 1,440 of 1,440 with a peak ratio
of .906. Charging the observed maxima plus full setup gives
212,466.58 CPU years and 290,287.63 elapsed for the original
and 126,488.25 CPU years and 295,199.62 elapsed for the
shallower plan. This sensitivity confirms the CPU tradeoff
and favors the original on elapsed time. Production phase
price remains uncertain.

## How far can depth selection alone go?

For this separate ceiling calculation impose an **upper**
bound \(k e^\gamma/(4a+1)\) on the next conditional prime
probability, even after all information used for selection.
The queue's lower-rate assumption alone cannot justify this
upper bound. Charge full primary work, grant free proof and
no failures, and allow perfect overlap. Use the conditional
hazard and preassignment arguments in the [earlier proof](prime_norm_window_wheel_quarticfloor.md).
In the adaptive version every TF17 position can be selected.
For the preassigned version require disjoint fixed assignments
before deeper outcomes and mean survival at most \(17/k\)
per assigned bin portion. The bounds below concern this
finite panel, full-price tests and this homogeneous rate model.

The TF17 counts before the Jacobi gate total 18,262,181.
Both sieves agreed in every one of the 33,549 row bins.
The smallest and largest bin counts are 319,506 and 372,531.
Charge each label of bin \(i\) weight \(4096/N_i\).
At any exponent \(a\), put \(y=(-2)^a\). For each sign
\(s\) and multiplier \(v\), require
\(v+s y+y^2+y^{-2}\) coprime to the product of
5, 7, 11, 13, 17, 31, 41 and 61. This is necessary since
multiplication by the unit \(y^2\) gives the candidate.
The lcm of the eight \(p-1\) values is 240. Enumerating
all 633 rows over that period gives at most 325 survivors
per exponent, even granting every physical width.

A clipped end of length \(d\) then has weight at most
\(\min(4096,325d\cdot4096/N_i)\). Its excess over \(d\)
peaks at the crossover and is at most \(4096-N_i/325\).
Full bins have zero excess. Hence both ends together
cost at most
\(2(4096-319506/325)\cdot1.6=9961.295\) ns, within the
10,000 ns setup. The replay also checked all 217,141
bin and clipping-length pairs. The charge holds for
overlapping contiguous scans under the stated model.

At depths up through 61, relax CPU work to zero.
The hazard \(h(k)=-\log(1-k e^\gamma/(4a+1))\) and
\(h(k)/k\) are increasing. In the adaptive relaxation a
depth-61 test dominates a shallower test on the same
label. For preassignment replace a test at \(k\) by
\(k/61\) fractional tests at 61. This uses the same
raw supply, at most the GPU work and at least the hazard.
Grant every test the cheapest exponent in its bin. Fill
by decreasing hazard per GPU second up to \(\log 2\).
The final bins are indices 5 and 21 respectively.

For deeper screening retain both resource charges and
allow continuous depths from 17 through 80. The old
supporting-line calculation now uses 1.6 ns per phase
and the dual-sign counts. At depth 80 even setup alone
exceeds the reference calendar. Preassignment uses
\(k/17\) units of raw supply per test. Bounds are in
years for .50 before any additive probability debits.

| Grant | Adaptive | Preassigned |
| --- | ---: | ---: |
| Through 61, free CPU | 281,815.77 | 282,025.91 |
| Continuous through 80, bin tangents | 272,301.68 | 281,078.44 |
| Continuous through 80, independent exponential bound | 272,309.21 | 281,095.63 |

The independent replay used the [exponential formula](prime_norm_window_wheel_quarticfloor_check.py)
with the new counts, square price rounded down to .0126291185485 s,
phase price 1.6 ns and \(e^\gamma\) rounded up to 1.78107242.
Its \((\lambda,\beta,t)\) were
\((1.8890024\cdot10^{-15},7.87330237\cdot10^{-14},63.18124)\)
and \((1.8396234\cdot10^{-15},7.61521958\cdot10^{-14},61.20196)\).
Using the weaker actual-prime count charge from that formula
instead gave 272,147.09 and 280,921.65 years. Both methods
place the remaining opportunity below 3% through depth 61.
A lower per-test cost, a better ranking signal or a different
candidate family changes the comparison.

### Reproduction and next experiment

Run the following with FLINT, NumPy, a C compiler and
the three local archives.

~~~sh
python -B prime_norm_window_wheel_quarticfrontier.py
~~~

The full M4 replay used 10.72 CPU and 11.22 wall seconds,
peak 89,718,784 bytes. The first census used 9.54 CPU seconds
and the exploratory calculation reused it in memory.
The 96-step trial measured .42706 ms recoding and 1.23591 ms
carry per square. Test whether carrying directly into the
next threshold recoding can preserve every digit, including
warp boundary repairs and the signed top. The one-bit switch
requires about .34722 ms less per square from today's
conservative price. Credit a saving only on paired complete
chains and reprice both schedules.
