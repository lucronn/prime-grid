# One comparison per modular addition

## Protocol before the row replay · December 20, 2026

In the [bridge square](prime_norm_window_wheel_quarticshears.md), the
same modular addition corrects every [short field product](prime_norm_window_wheel_quarticlimb.cuh)
and every ordinary sum. An exploratory offline Clang 22 probe on
the first field emitted six arithmetic, comparison and select PTX
instructions for one isolated addition and four for the new form.
Check if this survives inlining into an actual radix-eight butterfly
and a limb product on all four fields. Keep the old code and all
timing receipts available as controls.

Let \(R=2^{64}\), \(0<P<R\), \(0\le a<P\), \(0\le b<R\),
\(a+b<2P\). In unsigned arithmetic put \(s=a+b,\ t=s-P\).
Use \(t\) if \(t<b\) and \(s\) otherwise. Indeed
\(t=b-(P-a)\bmod R\), with \(0<P-a<R\). Subtraction without
a borrow gives \(t<b\) and exactly \(a+b-P\). With a borrow,
\(t>b\) and \(a+b<P\), so s was already canonical.

The first operand must be canonical. In the product let \(B=2^{32}\)
and \(P=KB-1\). The existing [bounds](prime_norm_window_wheel_quarticlimb.md)
give \(h\le K^2-1<P,\ l<R,\ h+l<2P\). Preserve the call
\(\operatorname{add}(h,l)\). A reviewer suggested the two operands
\((B-K+1)B+1,\ B-1\) producing \(h=B-K,\ l=P\).
Require the reversed comparison to fail there.

Check every admissible sum for widths one through eight. Check all
four fixture fields against 128-bit arithmetic, including the exact
boundary, random products and controlled operand swaps. Reuse the
independent radix-two oracle and basis-vector checks, with and
without undefined-behavior instrumentation on the random checks.
Require a strict reduction in the static PTX body of the sum, product
and both butterfly directions with identical multiply-add counts
on each field. Compiler output is a screening criterion only.
No discovery-time credit until matched full-square T4 timings,
recovery tests and schedule repricing.

## Offline result

The [driver](prime_norm_window_wheel_quarticsingle.py) takes the
existing row primitives, changes exactly the scalar correction
in a temporary header, and builds the [probes](prime_norm_window_wheel_quarticsingle.cpp)
and the existing radix-two cross-check. All 7,956,425 admissible
small sums passed. Reversing the comparison gave 1,608,710
errors. The four large fields passed 1,201,032 sums including
800,404 product corrections. Every product also agreed with
a direct 128-bit congruence. Each field hit the planted case
\(l=P\) and detected the wrong operand order. Both builds
agreed, including the instrumented random checks. The optimized
build also checked 524,288 unit-vector outputs on the second
field, plus the four-field independent row replay.

Clang 22.1.8 targeting sm_75 and PTX 7.5 gave these identical
counts for every field. Totals include memory instructions,
address conversions and return in the isolated entry points.

| Entry | Original instructions | One comparison | Original predicates (setp) | New predicates | mad.wide.u32 in each |
|---|---:|---:|---:|---:|---:|
| Addition | 12 | 10 | 2 | 1 | 0 |
| Product | 34 | 32 | 2 | 1 | 6 |
| Forward radix eight | 389 | 329 | 89 | 59 | 24 |
| Inverse radix eight | 389 | 329 | 89 | 59 | 24 |

The isolated butterfly uses **15.42% fewer PTX instructions**.
The complete square calls the butterfly 49,184 × 192 = 9,443,328
times including duplicates. Inlining, register allocation, machine
instruction selection and the longer dependency on the reduced sum
can change performance. Measure the complete dependent square on a
T4 with the current three-shear bridge active in both arms. Keep
the same clocks, full state, recovery and proof checks. The current
projection stays at 263,653.84 T4 years at .500090532.

Two single-threaded offline runs took 5.95 and 5.93 CPU seconds,
7.12 and 6.90 wall seconds, peak RSS 152,027,136 bytes. The second
run explicitly asserted both planted intermediates. No GPU allocation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticsingle.py
~~~

## Protocol before requesting a T4

Use [the paired driver](prime_norm_window_wheel_quartict4.py)
with --single and, on a directional pass, --single-chain.
The two paths share the fields, tables, three-shear outer bridge,
quarter turns, two-row middle, digit thresholds and carry logic.
The candidate passes an unsigned 64-bit enum as the field template
argument. The type selects the new [sum](prime_norm_window_wheel_quarticdevice.cu)
at compile time, including the final product correction.

Both complete CUDA paths passed offline host syntax and sm_75 PTX
generation with the same four fixture fields. In the order project,
forward, middle, inverse, interpolate the isolated kernel body
counts went from 1165, 3359, 6463, 3431, 1351 to 1037, 3031, 5743,
3031, 1199. The short multiply counts stayed at 204, 468, 888,
468, 252. Clang's CUDA runtime declarations only support an offline
check. Use the T4's nvcc and CUDA events for the actual experiment.

Use the 16-step input at a = 83,052,291 and the 96-step mixed
confirmation at a = 83,048,220. Take all 16 ABBA lead-order
pairs per input, warmups and diagnostics separately. Require
six GMP checkpoint hashes per input, full-array and top-trit
agreement, forced recovery, identical natural recovery counts
and eight recovery controls. Require the pooled time, both halves,
both lead orders and the median paired ratio to favor the new
arithmetic on each input. Report clock sensitivity, spills and
resources. Retain every sample even if a gate fails. Use the
existing supervised 150-second work window and verify release.

On two passes, compare each arm's slower time, including maximum
setup and build, screening, exceptions, proof and independent
replay. Use the same three probability floors, 28 integer and
3,003 quarter-depth choices with common supply. Recheck the
winning physical intervals with fresh seeds 20261227771 and
20261228771 and the original per-window timing allowance.
Reprice at observed maxima plus setup and separately transfer
the smaller absolute device gain onto the earlier bridge rate.

### Before the retry

Attempt 83bd8bde2a334345b3d377e26b3c0de0 stopped at compilation.
NVCC 13.0.88 generated an invalid host stub for the enum-valued
template parameter. No timings were obtained. Release completed
after 28.91 s, .010599 estimated CU, zero metered. Use explicit
integer and Boolean parameters on all global kernels and form
the enum inside each one. Both inputs retained the above offline
counts. Reset the starting digit-buffer permutation for each
visit to give both arms exactly the same addresses, resolving a
possible allocation-order imbalance identified by review. Timing
gates, samples, clocks and recovery protocol stay as specified.

## Short result

Receipt f0c5dc39a3764fc7a5763736437a83c7 passed every warm,
diagnostic and timed digit-array and trit comparison and all six
GMP hashes. The forced two-step recovery passed with one replay
on the new arm. Both arms had zero natural replays in timing.
The eight additional controls recovered exactly as requested
and added a mean 40.238960 ms for a forced replay on the control.

All 16 pairs favored the new correction. Time per dependent
square fell from 11.390751064 to 10.796578169 ms, **5.216275%**.
Median paired saving was 5.223706%, halves 5.380599% and
5.052001%, lead orders 5.075761% and 5.356543%. Dropping any
one pair gives 5.157932% to 5.280163%. Sampled SM clocks averaged
1260.94 and 1225.78 MHz. The 15 pairs with a lower candidate
clock saved 5.219324% pooled. Weighting by starting, ending or
mean endpoint clocks gives 5.353004%, 10.723570%, 7.860577%.
Only two pairs were within 15 MHz, saving 4.678843%.
These clock samples do not measure integrated cycles.

| First field resources and combined stage diagnostics | Registers before | Registers after | Before ms | After ms |
|---|---:|---:|---:|---:|
| Project | 80 | 80 | 1.383936 | 1.383568 |
| Forward | 96 | 96 | 1.940358 | 1.840628 |
| Two-row middle | 112 | 106 | 3.355774 | 3.159024 |
| Inverse | 76 | 84 | 2.067852 | 1.738348 |
| Interpolate | 80 | 80 | 1.392346 | 1.391326 |

No warnings or spills. The kernel resource queries cover the
first field and diagnostic times aggregate the two fields.
Separate diagnostics always run control first. The complete
timed pairs alternate lead order. Build 20.590 s, setup 1.085209 s,
trial 10.449 s, through release 41.016 s, ten meter checks,
.015039 estimated CU, zero metered. The initial long request
4c92edbb8fbd435299ae0cade8993da3 ended before allocation because
the meter reported one assignment. Subsequent checks showed
zero listed runtimes. Both earlier endpoints had been released.

## CPU stress protocol before confirmation

On the short input alone, holding the old screening depths while
reoptimizing call boundaries gives 262,142.68 and 256,851.89
years. Reoptimizing the depths too gives 248,778.39 on the new
arm. The 1.6 ns schedule reaches 256,047.19 if the phase cost
moves to 1.7 ns, whereas reoptimizing at 1.7 ns gives 249,021.08.
These preliminary calculations motivate a stronger stress test.

Give the bridge free screening and proof and the lowest
exponent on every primary. Use the *faster* of its two pooled
timings and the [conditional TF61 ceiling](prime_norm_window_wheel_quarticoddsceiling.md)
of 2,119,358 trials at .50. For the single-comparison code use
its slower timing and the full cost including independent proof.
Among the same 3,003 schedules, with one CPU call per release
per prime and no sharing, maximize the common multiple of
the previous peak vector that fits under that optimistic bridge
budget. Charge 10 microseconds setup separately on every call.
Try both old byte and wide word screens. The preexisting peaks
in microseconds are (15,15,31,38,44,69,65,32) and
(12,10,18,16,17,49,25,20). Check the new assignments on fresh
CPU samples using seeds 20261229771 and 20261230771, excluding
all the previous panels and the new nominal GPU comparison's
draws. Charge the maximum including the new observations to
each of the frozen schedules. Record any reversal. This is a
separate stress test and does not select the headline estimate.

## Next arithmetic hypothesis before offline testing

Three multiplications by i in each radix-eight butterfly each
form an explicit additive inverse. Compute the imaginary part of
the difference in reverse order in the two internal radix-four
calls. At the remaining quarter-turn, add the two components with
opposite signs, exchanging the real add and subtract. Check both
directions with the one-comparison sum, the same four fields and
existing row oracle. Keep for possible separately matched GPU
timing only if the isolated PTX counts in both directions fall
with unchanged multiply counts. Do not combine the change with
the ongoing arithmetic confirmation.

The [folded-sign replay](prime_norm_window_wheel_quarticsingle.py)
with --fold passed on all four fields including the dense basis
and sanitizer checks. In the radix-four block replace
\(i(b-d)\) by \((d_y-b_y,b_x-d_x)\). For the outer pair
\(E\pm iO\), use \((E_x\mp O_y,E_y\pm O_x)\).
Both directions fell from 329 to 320 PTX instructions with 59
to 56 predicate comparisons and exactly 24 short multiply-adds.
The isolated sum and product traces matched the controls. One
M4 thread used 5.94 CPU and 6.72 wall seconds with peak RSS
152,420,352 bytes. No whole-square or timing claim.

## Long confirmation

The account counter and runtime list both reached zero before
allocation. Trial 87de2adce93b42b1855dd48fd6a15d9a used the
same source and validators as the successful short run except
for the generated parameters. The second 100,000,022-digit input
passed all six GMP checkpoints at steps 1, 2 and 96. Every timed,
warm and diagnostic state matched down to the top trit. No
natural replays occurred. The forced recovery on the candidate
and all eight controls passed. The mean recovery increment on
the control was 39.412879 ms, maximum 40.785215 ms. Across both
trials each arm computed 1,792 timed squares counting repeated
visits. These two fixtures cover only 110 distinct transitions.
No complete target power has run.

Mean time fell from 12.005211910 to 11.268812736 ms per square,
**6.133996%**, with all 16 pairs favoring the change. Median
paired saving 6.069560%, halves 5.731808% and 6.530857%, lead
orders 6.083934% and 6.184005%. Leaving out any one pair gave
6.033901% to 6.184827%. Both fields retained the short trial's
kernel register counts and zero spills. The three central
diagnostics in ms went from 2.131287, 3.844468, 2.122974 to
1.810470, 3.596991, 1.865555. Project and interpolation together
rose from 2.788989 to 2.850220 ms.

Average sampled SM clocks 1028.44 and 1014.84 MHz were below
the short trial. Weighting time by endpoint means gave 7.348032%
saving. The four pairs within 15 MHz saved 6.290602%. Weighting by
start alone gave 2.289613% overall and reversed on the second half
and candidate-leading subsets, costing .948815% and 1.054310%.
Ending clocks alone gave 13.255960%. These sensitivities limit
precision outside the measured workloads.

An independent reviewer recomputed both timings, traced the
dispatched code, and checked archived validator and source hashes,
published GMP endpoints, recoveries, compiler logs and releases.
The long run used 22.095 s build, 1.087910 s setup and 46.126 s
trial, with eight active meter checks and 108.637 s through release.
Total including the first failed build and both successful T4
assignments was .065471 estimated CU, zero metered. Fresh account
reads confirmed zero listed assignments, zero count and zero rate.

## Equal-odds projection

The [calendar](prime_norm_window_wheel_quarticturncost.py) used
both slower means from the long trial. Retain the largest earlier
build (36.85648243 s) and setup (1.484300 s) per slot, 40 possible
general-field exceptions, CPU generation and screening on one M4
thread, initial waiting, handoff, reserve, proof and independent
replay. The common supply starts at 9,306,635 eligible TF17
positions in the same 26 bins. Test all 28 whole and 3,003
quarter-depth choices. Recheck each winner with one fewer slot.

| Price basis | ms per square | Previous depths, years | Best whole, years | Best quarters, years |
|---|---:|---:|---:|---:|
| Historical bridge | 11.456483662 | 263,653.84 | 263,709.41 | 263,653.84 |
| Matched bridge | 12.005211910 | 276,268.78 | 276,251.33 | 275,953.05 |
| Single comparison | 11.268812736 | 260,693.49 | 259,845.15 | **259,378.68** |
| Smaller gain transferred to historical bridge | 10.862310767 | 257,386.62 | 250,481.65 | 250,234.07 |

The matched saving is **16,574.37 years or 6.006229% (1.063900×)**.
The improvement over the previous published schedule is
**4,275.15 years or 1.621503% (1.016482×)**. The different
control speeds account for the difference between comparisons.

The matched bridge uses 2,179,898 slots at depths
54,55,59.25,59.5,60.25,60.25,61,61. The new depths are
54,55,59,59.75,60,60.25,60.75,61, with 97,100, 95,313,
175,720, 258,704, 339,713, 582,773, 405,395 and 228,007 slots.
Total **2,182,725** tests and 725,614,420,590,447 squares.
The main work is 259,107.57 T4 years, 262.96 initial waiting and
8.16 other years, with 232,289.25 concurrent CPU years. Exponential
and TF17/TF18 rational scores .500099617650, .500077820835 and
.500078404436. Reducing the assumed prime rate by 1% lowers the
first to .496616452833. At the largest control recovery increment
an additional serial recovery every 56.58 squares would absorb
the matched saving. The estimates depend on sustained device
throughput, survivor supply and the assumed probability law.

The CPU panel used 160 fresh high primes, two positive controls
and eight layouts. All 3,856 exclusion lists passed and the
controls had 475 and 496 hits. Zero of 2,688 and 2,544 relevant
visits exceeded 10 microseconds plus 1.6 ns per phase.
Charging the largest observed suffix cost plus full setup
gave 276,022.92 and 259,448.55 years. Independent reconstruction
from the join counts, interval intersections and prefix/suffix
cuts reproduced all four nominal and peak totals to .000005
year. Both fresh T4 reports passed offline validation.

## Limits and stress result

The [CPU stress test](prime_norm_window_wheel_quarticsinglemargin.py)
failed to beat the optimistic bridge. At its faster 11.390751064 ms,
the idealized preceding code needs only 254,122.40 years under
the specified cap. The fewest squares among the 3,003 schedules
at the slower new timing already cost 256,031.25 years, exceeding
this by 1,908.86 years with **all CPU and ancillary costs free**.
Thus every nonnegative scan cost fails the stronger test.
The two signed maximizers both used six final depths of 61.
In the fresh check all 128 timed pairs favored the word screen
at a pooled .504719 time ratio and neither screen exceeded its
earlier peaks. That does not close the primary-work gap.

With normal charges, reoptimizing the two schedules at 1.5 ns
per phase gave 275,642.31 and 259,079.82 years. At 1.7 ns these
were 276,275.22 and 259,668.41. Leaving the new 1.6 ns schedule
fixed at 1.7 ns instead costs 270,500.72. The comparison remains
sensitive to the assumed CPU price and the delivery plan.

At the new rate the [TF61 ceiling](prime_norm_window_wheel_quarticoddsceiling.mjs)
gives a conditional floor of 251,402.01 years. At most 3.0753%
remains for ordering and scheduling under that hypothesis.
Half the projected work buys 1,093,301 ideal tests. Reaching
.50 would require a fixed-list mean above 1.39832 times the
nominal ceiling or an adaptive conditional ceiling above
1.93849 times nominal. The threshold checks use integer
comparisons. A different rate law or a cheaper primary can
move these bounds.

The pricing, separate peak experiment and three-price replay
used 4.87, 1.97 and 2.29 CPU seconds, peak RSS 67,321,856 bytes.
Reproduce with the archived receipts. The --measure and
--physical options collect fresh timings on the current Mac.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticturncost.py --single --physical f0c5dc39a3764fc7a5763736437a83c7 87de2adce93b42b1855dd48fd6a15d9a
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticsinglemargin.py --measure f0c5dc39a3764fc7a5763736437a83c7 87de2adce93b42b1855dd48fd6a15d9a
rtk proxy nice -n 19 node prime_norm_window_wheel_quarticoddsceiling.mjs
~~~
