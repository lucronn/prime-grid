# Folding signs into the quartic FFT

## Protocol before T4 timing · December 20, 2026

The previous [arithmetic comparison](prime_norm_window_wheel_quarticsingle.md)
is the control, including the identical buffer resets. Both arms use
one-comparison sums, the three-product bridge, the same two fields
per input and the same carry and recovery paths. Only the radix-eight
[butterfly](prime_norm_window_wheel_quarticdevicefft.cuh) changes.
Replace the two internal rotations \(i(b-d)\) with \((d_y-b_y,b_x-d_x)\)
and form \(E\pm iO=(E_x\mp O_y,E_y\pm O_x)\) directly. This avoids
three separate modular negations, with the same output permutations
for both transform directions.

The integrated code passed the [row checks](prime_norm_window_wheel_quarticsingle.py)
with and without --fold, including four fields, dense basis replay,
an independent radix-two calculation and undefined-behavior checks.
The two runs took 6.10 and 6.12 CPU seconds, peak RSS 152,387,584 bytes.
The isolated butterfly dropped from 329 to 320 PTX instructions.
Compiling both complete fixtures offline with Clang 22 for sm_75
gave the following counts on each field. Host syntax passed as well.

| Stage | Control instructions | Fold instructions | Control predicates | Fold predicates | mad.wide.u32 in each |
|---|---:|---:|---:|---:|---:|
| Forward | 3,031 | 3,004 | 309 | 300 | 468 |
| Two-row center | 5,743 | 5,689 | 644 | 626 | 888 |
| Inverse | 3,031 | 3,004 | 309 | 300 | 468 |

The instruction savings are under 1% in each changed kernel. Register
allocation, scheduling and clock variation can outweigh them. Test the
complete square with [the controller](prime_norm_window_wheel_quartict4.py)
using --fold --run on the 16-step input at a = 83,052,291.
Only on a directional pass, repeat with --fold-chain --run on the
96-step input at a = 83,048,220. Use the supervised 150-second work
window, idle account check and verified release for each.

Keep all 16 pairs on each input with ABBA lead order. Require lower
pooled time, median paired ratio below one, lower time in both halves
and each lead order. Require all six GMP checkpoint hashes, digit arrays,
top trits, forced recovery, eight recovery timings and zero natural
retries on each input. Record resource use, spills and sensitivity
to clock differences. A failed timing gate retires this version.

On two passes, [price the comparison](prime_norm_window_wheel_quarticturncost.py)
using --fold --physical with the short and long identifiers. Take the
slower measured mean per arm, the maximum build and setup costs across
comparisons, screening, recovery, reserve, proof and independent replay.
Apply the same three score floors, candidate supply, 28 integer and
3,003 quarter-depth schedules. Use fresh CPU panels with seeds
20261231771 and 20261232771. Report both matched totals and the change
from 259,378.68 projected T4 years. If the new total exceeds that
previous estimate, retain the previous schedule and timing as the
working estimate even if both matched comparisons pass.

## Short input

The first assignment 33f4bd51a01e47c5b849623498610883 timed out
waiting for the watchdog before benchmark launch. Verified release
after 47.489 seconds, .017413 estimated CU and zero metered. The
retry c482413c252a411fa1fab7553fb4a1a4 used the same 19 archived
files. Compilation took 24.111 s, setup 1.158954 s and the trial
10.526 s. The account returned to idle after 43.787 s with 14 meter
checks, .016055 estimated CU and zero metered.

Mean time fell from 10.737793088 to 10.682746947 ms per square,
**0.512639%**. All 16 pairs favored folding. Paired median saving
0.531314%, halves 0.484282% and 0.541001%, lead orders 0.521029%
and 0.504253%. The leave-one-out range was 0.488907% to 0.543748%.
Both fields used 96 to 96 registers for forward, 106 to 108 for the
center and 84 to 80 for inverse, zero spills. Stage times for those
kernels fell by 0.023870 and 0.038632 ms then rose by 0.001338 ms.
All six GMP hashes, arrays, top trits and forced recovery checks
passed with zero natural retries. The four replay increments averaged
39.843960 ms, maximum 40.385569 ms. An independent review reproduced
the results, code paths and release records.

The candidate had higher mean endpoint clocks, 1,274.06 against
1,265.16 MHz. Weighting each visit by mean endpoint MHz reverses the
saving to −0.186445%. Start-only and end-only results were −0.779287%
and +0.513181%. The eight equal-mean pairs saved 0.534666%, and the
14 pairs within 15 MHz saved 0.496084%. The two endpoint samples
leave the intervening clocks unknown. All prespecified time gates passed.

## Long input awaiting a T4

Three requests returned Service Unavailable at assignment. After
reconciliation, all three records showed zero endpoints, no report
and an idle release meter. None reached the timing worker.

| Attempt | Seconds through reconciliation | Conservative CU |
|---|---:|---:|
| ddcadfbd51344ab980fe34a0f6be0be6 | 64.2206 | .02354757 |
| 3142e6482c6b40f38bbf73f54b7f38d8 | 64.4285 | .02362379 |
| 9e1d306c0f60408193a8b0910da3e2dd | 64.3575 | .02359774 |

Across the five attempts the controller estimated .104237 CU,
including time without a runtime. Metered cost was zero. A fresh
account query also returned zero assignments and zero rate.
Syntax checks passed for all 14 driver modes including the earlier
controls. The short benchmark passed offline replay after the last
edits. Its small gain awaits the prespecified 96-step comparison.
Use 259,378.68 years as the quartic baseline until then.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticsingle.py --fold
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quartict4.py --fold --verify c482413c252a411fa1fab7553fb4a1a4
~~~

## Long confirmation

After a cooldown the controller obtained a T4 for trial
8c567783168c4477b5aad0c558a787f7. It compiled in 24.697 s,
set up in 1.233138 s and ran the trial in 44.348 s. All six
GMP hashes passed along with the array, trit and forced replay
checks. There were zero natural replays. Forced recovery added
38.491712 ms on average, peak 39.176863 ms. Only the parameters
changed from the previous short trial. Both fields retained the
same register counts as before with zero spills. Timed stage
savings for forward, center and inverse were 0.025846, 0.031386
and 0.012157 ms. Independent review verified the build, all
timings, controls and releases.

Complete dependent squares went from 11.062836329 to
11.000312567 ms, saving **0.565169%**, with 16/16 wins.
The paired median saved 0.576576%, the halves 0.513280% and
0.616415%, the lead groups 0.501096% and 0.629202%. Leaving
out one pair gave 0.549329% to 0.579842%. Across both trials
the candidate won 32/32 pairs. Each arm ran 1,792 timed
squares covering only 110 distinct transitions. A full power
requires hundreds of millions of transitions.

Mean sampled SM clocks were 1,115.625 and 1,129.6875 MHz.
Weighting each duration by the mean endpoint clock reverses
the long result to a 0.697140% loss. Start-only and end-only
savings were −1.914089% and +0.844418%. The six pairs in
which the folded arm had a lower mean clock saved 0.566152%.
Three pairs within 15 MHz on mean clock saved 0.646209%.
The raw time result is reproducible across these two inputs.
Attribution at equal sustained frequency remains open.

The assignment released after 78.391 s with 25 active meter
checks, .028743 estimated CU and zero metered. All six attempts
reconciled with empty runtime lists, zero assignments and zero
hourly rate. The total conservative charge including unsuccessful
requests was .132980 CU with zero metered.

## Repriced calendar

[Both receipts](prime_norm_window_wheel_quarticturncost.py) passed
the timing gates. Reoptimize 28 whole-depth and 3,003 quarter-depth
sequences with the slower long means and identical previous fees.

| Scenario | ms per square | Whole years | Quarter years |
|---|---:|---:|---:|
| Previous one-comparison | 11.268812736 | 259,845.15 | 259,378.68 |
| Matched one-comparison | 11.062836329 | 255,100.62 | 254,718.92 |
| Fold three signs | 11.000312567 | 253,660.43 | **253,330.88** |
| Smaller matched gain transferred to previous price | 11.213766595 | 258,577.20 | 258,113.01 |

The matched schedule saves 1,388.03 years, **0.544928%**
or 1.005479×. Across allocations the change from the previous
working estimate is 6,047.80 years or 2.331649%, including
different baseline speeds. The folded depths 54, 55, 59, 59.5,
60, 60.25, 60.75, 61 buy 2,183,811 tests and
725,975,306,214,377 squares. The exponential, TF17 and
TF18 scores are .500099701591, .500077887060 and .500078470174.
A 1% reduction in assumed prime rate gives .496616536054 on the
first score. At the largest observed extra recovery time, one
extra recovery per 669 squares erases the measured saving.

CPU checks on 160 fresh high primes and both positive controls
passed all 3,856 list comparisons. No relevant visit exceeded
its budget across 2,592 control and 2,640 folded-arm observations.
At maximum observed prices plus full setup the two calendars cost
254,788.78 and 253,400.75 years. Independent interval replay from
the two archived logs and reported join counts reproduced both
nominal and both peak totals within .000005 year. Local repricing
used 4.89 CPU seconds, 5.14 wall seconds, peak RSS 66,535,424 bytes.
See the [mixed search comparison](prime_norm_window_wheel_quarticexchange.md)
for equal scores and the all-Mersenne control.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 ~/.local/share/uv/tools/google-colab-cli/bin/python -B -u prime_norm_window_wheel_quartict4.py --fold-chain --verify 8c567783168c4477b5aad0c558a787f7
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticturncost.py --fold --physical c482413c252a411fa1fab7553fb4a1a4 8c567783168c4477b5aad0c558a787f7
~~~
