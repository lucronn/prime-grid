# Changing the opening depths at the measured square price

## Protocol · December 20, 2026

Use the [fixed 26-bin panel](prime_norm_window_wheel_quarticdual.md)
and its eight bin ends. At the first release a one-bit increase
from 52 almost doubles a 68-year startup cost while saving
about 1,900 tests or 250 GPU years at fixed nominal hazard.
Try first depths 50 through 56 and second depths from 54
through 59, strictly increasing. Preserve the four 60 and
two 61 releases. Use the same 92% prefix quotas, filling
the first two to quota. Keep the original subsequent slot
counts except for the last. Permit the least nonnegative
multiple of 32 extra slots there meeting **all three**
original score floors. Reject any quota overflow. Retain
the 52,56 control with its original service times and scores.

Rebuild the exact TF17 and TF18 census once from the
existing source. Store the eight cumulative pairs in the
note for cheap replays. All data have been seen before.
This is a cost calculation conditional on the same rate,
thinning, carry, execution and dispersion assumptions.
The base case is 1.6 ns per phase and the slower verified
limb rate across all three trials rounded as in the
[exact scheduler](prime_norm_window_wheel_quarticflow.md).
Price every build, handoff, correction, reserve, fallback
and independent proof. Optimize physical intervals at each
depth pair and compare both with the old 64-class schedule
and the optimal fixed-depth control. Break ties by estimated
CPU time and then increasing depths. Compare the best pair
at .8, 1.8 and 2 ns and 1%, 5% and 10% shorter full squares.
Do not assume the winner remains fastest under those changes.

Require a constructive schedule, exact replay by physical
call counts and all three probability comparisons. Recheck
the optimum with a second method when a bound is sharp.
Reject device or prime-rate conclusions from these models.
One low-priority M4 thread, no new target labels, GPU or cloud.

## Physical check after selection

All 36 depth pairs passed within the available padding. Freeze
54 and 55, 97,100 and 95,313 slots plus 32 extra at release
eight. The prime-researcher agent found a simpler schedule
also attaining the startup bound. Enable boundaries 2 through
5. Join all primes of pass 2 with pass 3, and for the common
depth-60 padded count \(n\), take the last \(\lfloor22n/92\rfloor\)
ordinals across 3+4, the first \(\lfloor9n/92\rfloor\) across
4+5 and the last \(\lfloor10n/92\rfloor\) across 5+6. Test
all cut costs and the true-prefix rule. Check the selected
depths against the previous 64-class 52 and 56 control on
the same five physical partitions, with generation, full
setup, dispatch, corrections and replay charged as before.

Use fresh seeds 20261221410 and 20261222410 on the control,
20261223410 and 20261224410 on the selected depths. Draw
16 new primes per distinct depth with the existing alternating
three-pass test and two positive controls. Compare every
scalar, vector and split strike list. For all visits at
each physical call's starting bit length, count times above
10 µs plus 1.6 ns per exponent. One miss rejects universal
timing coverage. Also price the observed maximum on each
window plus the entire setup. Require the sign of the elapsed
saving to persist for this sensitivity to support the model.
Report both results even when they disagree. Recheck the
36 pairs by propagating independent affine upper bounds on
cumulative setup savings.

## Results

The 54 and 55 opening reaches **290,198.09 projected years**
on one T4 and a concurrent M4 thread, at a conditional score of
**.500087572**. The old 52 and 56 opening took 290,324.77
years with the 64-class dispatch. Changing both choices saves
126.68 years, .04364% or 1.000437×. Against the optimized
52 and 56 opening the difference is 71.38 years, .02459% or
1.000246×. The runner-up 53 and 56 configuration is only
1.32 years behind the winner at the nominal prices.

### Supply and conditional probability

The [replay](prime_norm_window_wheel_quarticopening.py)
regenerated the census with the previous 633-row algebra,
width, TF17, TF18 and witness gates. The counts below are
prefix totals within equal-depth streams. Cumulative quotas
within these streams are floors of \(92\cdot153 C_{17}/(1000k)\).
The last stream uses 631,535 slots from 642,532 quota places.
The 713 missing witnesses on the wider 53-bin TF17 list
remain unclassified.

| Bin end | Depth | Eligible TF17 | Eligible TF18 | Used this release | Quota |
|---:|---:|---:|---:|---:|---:|
| 1 | 54 | 372,509 | 351,844 | 97,100 | 97,100 |
| 2 | 55 | 372,423 | 351,620 | 95,313 | 95,313 |
| 4 | 60 | 736,539 | 695,781 | 172,792 | 172,792 |
| 7 | 60 | 1,834,693 | 1,733,132 | 257,626 | 430,418 |
| 11 | 60 | 3,282,747 | 3,101,157 | 339,714 | 770,132 |
| 18 | 60 | 5,777,212 | 5,457,038 | 585,201 | 1,355,333 |
| 23 | 61 | 1,749,630 | 1,652,745 | 403,734 | 403,734 |
| 26 | 61 | 2,784,491 | 2,630,177 | 227,801 | 642,532 |

The four disjoint totals give 9,306,635 TF17 and 8,790,679
TF18. The scan first removes factors through the relevant
depth. Candidate order within a surviving prefix uses the
[original queue](prime_norm_window_wheel_quarticdual.md).
All 36 plans fit their quotas, 11 with no extra slots, 24
with 32 and one with 64. The selected queue saves 2,001
slots and 664,709,590,419 scheduled squares. The three
score comparisons use the same physical observations.

| Lower estimate | 52 and 56 | 54 and 55 |
|---|---:|---:|
| TF17 exponential | .500083250743 | .500087571661 |
| TF17 rational | .500073273760 | .500077664091 |
| TF18 rational | .500073959791 | .500078353981 |

The model requires the conditional prime probability at each
depth, mean survival at least .90 of nominal and dispersion
at most 100, with the original error debits. The exponential
estimate falls to .496604126 at 99% of the assumed prime
rate, .499934106 at .88 survival or .499641963 at dispersion
200. The old observations cannot establish these assumptions
at 54 or 55 bits. No new primality labels enter the comparison.

### Independent bound and clock

Each depth pair was optimized over the 128 possible dispatch
masks using the [exact shortest-run scheduler](prime_norm_window_wheel_quarticflow.md).
For an independent forward lower bound let \(D\) be a target
delay before adding primary and serial costs, and let
\(P_i=D+s C_i\) with \(C_i\) cumulative joins up to boundary
\(i\). Start with \(P_0=D\). Cut \(i\) requires \(P_{i-1}\ge B_i\).
For enabled boundaries propagate both upper bounds
\[
 P_i\le P_{i-1}+s n_i,\qquad
 P_i\le (1+s/w_{i+1})P_{i-1}-s B_i/w_{i+1}.
\]
For disabled boundaries copy the previous lines. Across the
first two boundaries use one more inequality
\[
 P_2\le D+s n_2+\frac{s(D-B_1)}{w_2+w_3}.
\]
Indeed every join beyond \(n_2\) in the combined count
requires a triple beginning on pass one. Such triples
advance both widths at the first cut. The program keeps
the resulting affine bounds as integer triples and rounds
the necessary delay upwards in ticks at each cut. This
proof needs no binary search or assumption that an optimum
uses only adjacent pairs.

The three smallest affine lower bounds are 290,198.08919551,
290,199.40869726 and 290,247.00663409 years for 54 and 55,
53 and 56, and 54 and 56. The first two are attained to the
displayed precision. The prime-researcher agent checked the
ordering by independent integer arithmetic and all score
floors by logarithms and ordered shortage losses. Only the
first plan survives at the winning price plus 1.3195017
years, with the second admitted at plus 1.3195018.

| First depth | Best second | Extra slots | Optimized years |
|---:|---:|---:|---:|
| 50 | 57 | 0 | 290,536.67 |
| 51 | 56 | 0 | 290,498.84 |
| 52 | 56 | 0 | 290,269.47 |
| 53 | 56 | 32 | 290,199.41 |
| 54 | 55 | 32 | 290,198.09 |
| 55 | 56 | 32 | 290,422.62 |
| 56 | 57 | 32 | 291,037.95 |

The simple assignment above joins 973,143,846,734,274,
6,809,251,217,945,424, 2,785,602,770,977,673 and
3,095,114,189,975,193 ordinals at the four active boundaries.
The adjusted cuts in years are 262.956084, −11,722.817882,
257.599095, 232.320618, 223.984660, 247.592203, −1,371.624777
and −2,113.887242. Thus startup binds. All 16 clipped
prefix checks passed. This implementation costs 257,490.72
M4 years concurrently. The backward solver picked a different
assignment with the same elapsed time and 257,506.08 CPU
years. The simple one is used for physical checks.

At 12.629118549 ms per primary square, 724,470,035,609,747
squares cost 289,927.56 T4 years. The 2,179,281 slots each
pay the previously measured maximum build and setup plus
handoff and one minute for corrections. The 7.573 remaining
years after primary and startup include those charges, the
fixed preparation, 75-day reserve, independent wider proof
and all 40 potential longer fallback charges. The calculation
uses the [three T4 receipts](prime_norm_window_wheel_quarticchain.md),
covering at most 96 consecutive measured squares on one input.
The signed quartic Euler proof and its replay are still required
for any actual discovery.

### Fresh CPU validation

Both schedules passed all 970 strike-list comparisons apiece.
The two small controls had 475 and 496 hits on each. On
the 1,488 matching-depth window measurements per schedule
there were no times beyond the envelope. The largest ratios
were .908808 and .724918. Peak durations in ns across the
windows, in the order 1, 2+3, 3, 3+4, 4, 4+5, 5, 5+6,
6, 7, 8, were as follows.

~~~text
52,56     6000 12000 21000 19000 12000 42000 16000 45000 40000 37000 20000
54,55    12000 21000  9000 21000 19000 26000 24000 41000 39000 31000 21000
~~~

Charge the larger of 2+3 and 3 to the joint call, covering
a clipped replacement. With every sampled maximum plus full
setup the projected times are 292,256.85 and 290,283.67
years, down .6752%. This sensitivity uses distinct short
samples. These trials omit sustained generation, selection
and bitmap publication. An earlier [independent sample](prime_norm_window_wheel_quarticfrontier.md)
had one control overrun. No universal CPU rate is inferred.

At .8, 1.8 and 2 ns the new opening saves .03772%, .04473%
and .04718% against the reoptimized original opening. At 1%,
5% and 10% full-square cuts with 1.6 ns, the corresponding
savings are .04154%, .04270% and .04407%. The shallower
alternative still leads at the two slower screening rates.
The 5% case costs 280,446.63 years, just above the one-bit
plan's 280,425. Next test whether selective depth changes
within the fine-sieved tail can remove that crossover, with
the same probability checks and costs.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticopening.py
~~~

Append `--census` to repeat the full physical census or
`--physical` to repeat the two short CPU measurements.
The archived timings are read locally. The full census,
selection, fresh timing, sensitivity and regression replay
of the shared scheduler took 16.08 M4 CPU and 17.31 wall
seconds together with peak 89,718,784 bytes. The independent
agent's in-memory arithmetic was unmetered. No GPU, cloud
allocation or qualifying prime in this study.
