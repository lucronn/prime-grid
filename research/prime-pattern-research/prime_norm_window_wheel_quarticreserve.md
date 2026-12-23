# A fixed depth schedule for slower phase scans

## Protocol · December 20, 2026

The [19-release check](prime_norm_window_wheel_quarticrampcheck.md)
lost its calendar advantage under simultaneous slow
scans and repeated setup. Test a static allocation
between TF57 and TF58 using only the previous TF17
histogram. The objective is the smallest worst-case
time for a phase cost between .8 and 1 ns per exponent
per prime, with the complete setup charged separately.
Elapsed time is nondecreasing in every scan price,
so design at 1 ns and report both endpoints. This
is a sensitivity range, not a measured upper bound.

Keep the [two opening releases](prime_norm_window_wheel_quarticramp.md)
at TF52 and TF56 for two and four bins. Then try
0, 4, 8, 12, 16, 24, 32, 48, 64 or 96 bins at TF57,
0 through 120 bins in steps of four at TF58, then
TF57 for any remainder. Merge adjacent runs of
the same depth. Give each contiguous depth run a
fresh queue with the same conditional rate, prefix
moment and proof assumptions as before. Test uniform
utilizations .88, .90, .92, .94 and .96 and main
width caps 12, 16, 20, 24 and 32. Use the previous
GPU-slack width rule clipped to the run boundary.
Charge all slots and the initial TF17 grid.

Use the exponential loss bound and decimal check
on the selected plans. Require a saving of at least
1% against 133,710.14 years even at the slow end.
Compare with a TF57-only and TF58-only main run,
the original mixed winner, and the uniform TF57
calendar at both endpoints. Compute the exact
constant scan price at which the chosen fixed
schedule loses the reference advantage. Do not
assume a faster per-phase rate for shorter batches.
No new labels, physical benchmark or cloud work.

### Follow-up after the grid

The winning grid point used 12 releases with
the main TF57 interval before the TF58 interval.
The schedule ends before any shallower tail.
Freeze that order and the 2,267,204 slots.
Validate its two new intervals by a separate TF18
census and rational shortage bound. Time the 12
release widths on eight fresh primes each at 52,
56, 57 and 58 bits, three paired passes, seed
20261220378. Include the two small controls.
Use each release's matching bit band. Charge its
median and maximum plus full additional setup.
Record all violations of the combined 1 ns budget
and any loss of the 133,710.14-year comparison.
This small physical check follows selection and
was excluded from the grid inputs.

## Result

The 12-release plan gives **130,390.42 modeled
years** at a 1 ns phase price and 130,383.73 at
.8 ns. The slower endpoint saves 2.483% against
the 133,710.14-year reference, passing the 1% gate.
The new plan spends about 249 more years than the
19-release winner at .8 ns, but at 1 ns the latter
needs 151,831.65 years. The tested shallower tail
was unnecessary. Two TF57 releases before TF58
provided enough GPU work to cover later screening.

### Comparison at .50

The [search](prime_norm_window_wheel_quarticreserve.py)
priced 7,550 configurations. Batches may be clipped
by a depth boundary or the final target probability,
so some configurations coincide. The two earlier
controls retain their original quotas. The last
three rows are minima over this study's grid.

| Fixed schedule | .8 ns years | 1 ns years |
|---|---:|---:|
| Earlier uniform TF57 | 133,710.14 | 134,918.85 |
| Earlier 19 releases | 130,134.30 | 151,831.65 |
| Opening then TF57 | 132,109.66 | 132,116.35 |
| Opening then TF58 with slow-price width rule | 212,341.05 | 233,402.90 |
| Opening then TF57 and TF58 | 130,383.73 | 130,390.42 |

The TF58-only main rule at 1 ns incurs 55 releases.
Small batches that repeatedly pay setup leave
too little time for the next publication. This
result depends strongly on that width rule.

The selected schedule uses .94 of each depth
stream's .90 nominal lower mean and a 16-bin cap.
The cumulative bin endpoints are 2 at TF52,
6 at TF56, 17 and 18 at TF57, then 30, 43, 57,
71, 85, 98, 109 and 117 at TF58. Each depth has
a fresh queue. It reserves 51,480, 95,305, 273,268
and 1,847,151 slots respectively. Charge the last
full TF58 shortage quota of 1,869,328, for a calendar
with 2,267,204 attempted slots. The preceding
conditional prime-rate, dependence and setup
assumptions apply to these exact queues.

The [mixed-depth bound](prime_norm_window_wheel_quarticramp.md)
gives .500000079714 after a .0008261382 shortage
penalty, the .002002 execution debit and carry
allowance. One fewer slot fails under the same bound.
At .99 prime rate, .88 survival and twice the
variance allowance separately the fixed-plan
scores are .496517, .499580 and .499203.

### Timing and independent checks

For release \(j\), write \(b_j\) for fixed charges,
all CPU setup through that release and the GPU work
from there to the end. Let \(s_j\) be cumulative
scan time through that release at 1 ns. At common
phase price \(x\) in ns the completion time is
\(\max_j(b_j+x s_j)\). For reference budget \(T\)
the maximum allowed \(x\) is
\(\min_j(T-b_j)/s_j\). At 133,710.14 years, release
11 binds at **1.03951553 ns**. The reverse maximum
and direct simulation agreed at both prices.

The plan pays for 755,371,655,512,396 squares,
130,315.06 GPU years at the unmeasured 5.44425 ms
price, and .35482 years for other charges including
independent deterministic proof. From .8 to 1 ns,
CPU publication rises from 103,402.24 to 123,719.43
years. Unhidden time rises from 68.32 to 75.01 years.

The [independent calculation](prime_norm_window_wheel_quarticrampcheck.md)
verified the 256-bin histogram again. Of 9,178,939
TF17 positions through the last release, 8,672,162
survived TF18. On the actual stream prefixes the
minimum and maximum ratios to \(17/18\) were
.999885 and 1.000763. The rational loss bound
gives .5000011463 with TF17 inputs and .5000055208
with the next sieve level observed. The two small
positive controls clipped 587 and 475 strikes to
480 and 402.

Of 288 matched-band timings, none exceeded the
combined setup and 1 ns budget. The largest ratio
was .7273. Replacing the scan term alone by the
measured per-release medians, plus the entire setup,
gives 130,385.56 years. Charging all sampled maxima
simultaneously gives 130,393.72. Individual raw
scan times reached 1.465 ns per exponent on short
batches, so the uniform-price cutoff and this
per-release stress calculation test different cases.
The 19- and 12-release timings used different
samples. The common-rate comparison above controls
the phase price.

Keep 130,134 years as the nominal .8 ns result
and about 130,390 years for a schedule designed
for the slower price. Neither provides evidence
of the assumed full-power throughput. The remaining
GPU cost dominates both calendars. Prioritize a
change to arithmetic or a demonstrated increase
in prime probability per full test over additional
small timing refinements.

## Reproduction

Use the temporary histogram from the six-panel
study and the [paired host](prime_norm_window_wheel_quarticbatch.c).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -std=c11 -Wall -Wextra -Werror -O3 -DDENSE_PANEL -DDENSE_RELEASES=12 prime_norm_window_wheel_quarticbatch.c -o /tmp/prime_norm_window_wheel_quarticreserve
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticreserve.py
~~~

The original grid, compilation and combined replay
used 3.99 CPU and 4.26 wall seconds on one M4
thread, peak RSS 68,845,568 bytes. No GPU,
cloud or qualifying prime.
