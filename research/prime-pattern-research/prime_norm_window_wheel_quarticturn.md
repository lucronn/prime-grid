# Three-product rotations in fused GPU squares

## Protocol before GPU measurements · December 20, 2026

The [host comparison](prime_norm_window_wheel_quarticrotation.md) found that
a 512-point row can replace 896 four-product rotations by
three-product rotations. With 49,184 row transforms per
square across both fields including the duplicated rows,
this saves 44,068,864 field products and adds 336.21875 MiB
of logical loads if no word is reused. The small table
fits in 8,096 bytes per field. Even a 1% whole-square gain
could remove thousands of projected GPU years if the CPU
schedule keeps up. Extra loads or registers could cancel
the gain.

Change only the two row rotation stages of the outer and
two-row kernels. Both arms use the [fused carry](prime_norm_window_wheel_quarticemit.md),
the same pair of fields and thresholds, the same four-product
bridge and the same diagonal correction. Compare both in
one module and one allocation with their own resident row
tables. The [implementation](prime_norm_window_wheel_quarticdevice.cu)
uses the real part of each phase e through 441 along with
the difference of imaginary and real parts at e and e+128.
The quarter turn provides the sum. The conjugate direction
uses the same addresses. Check the actual table and products
at all phases against ordinary 128-bit host arithmetic with
sign fault injection before a GPU claim.

Run the 16-step second fixture (a = 83,052,291, t = 1,
v = −72) first. Use the existing 16 ABBA lead-order pairs,
warm each arm, retain every visit and check the entire
digit array and top trit. Require all six GMP hashes at
1, 2 and 16, exact recovery parity between arms, and the
forced two-step replay. Require faster pooled, paired
median, both halves and both lead groups before repeating
on the 96-step mixed-scale fixture (a = 83,048,220, t = −1,
v = 1). Apply the same gates. Report register, stage,
clock and individual pair evidence including any regression.
Use one supervised T4 at a time, a 150-second work window
per attempt and the existing release watchdog.

After the primary comparison use the current fused control
on eight two-step visits with the first transition's sticky
replay word initialized to 0,1,1,0 twice. Require the exact
expected number of replays and a complete state match to
the checked two-step checkpoint. Keep reset and verification
outside the timer. Take four paired differences, the larger
per-fixture mean if confirmed and the largest observed
difference for sensitivity. Compare the [earlier margin](prime_norm_window_wheel_quarticemitcost.py)
with these direct observations. Report natural distinct
states separately from repeated timed transitions.

If both inputs pass, compare the slower per-arm pooled rates
on the 54 and 55 opening and the one-bit schedule, keeping
the larger build and setup across all trials plus the
previous general-field exceptions, reserve, proof and replay.
Reoptimize all dispatch masks per price and check for new
physical intervals outside the earlier sample. Transfer the
smaller absolute saving to the earlier fused rate as a
sensitivity. Give an unsuccessful change zero forecast credit.

## Updating the cost comparison before the second trial returns

A concurrent [schedule study](prime_norm_window_wheel_quarticsteps.md) reduced the
earlier fused estimate to 278,386.15 years at depths 54, 55,
59.25, 60, 60, 60.25, 61, 61. In addition to the original
comparisons, optimize its 28 whole-bit and 3,003 quarter-bit
tail choices at each matched price. Retain the same three
opening score floors, prefix data, 1.6 ns screening rate,
charges and integer quotas. Check each selected offer with
one fewer slot as well. Keep the nominal and matched baselines
distinct. Compare the gain from reoptimizing against the
fixed earlier depths at the new device rate.

For both matched quarter-grid winners, check the union of
all windows and possible clipped suffixes including positive
controls with fresh seeds 20261221771 and 20261222771. Take
16 primes in the upper half of each cutoff and use the
existing three-visit alternating strike-list oracle. Keep all
visits and report any timing above 10 µs plus 1.6 ns per
position. One overrun rejects complete sample coverage.
Reprice each arm at the peak per window or suffix plus full
setup and require the direction of the matched saving to
persist for that sensitivity.

## Short input

All six GMP checkpoints, every full timed and diagnostic output,
the forced replay on the new arm and all eight individual
recovery checks on the control passed. The 16 pairs were
balanced by lead order. Each arm ran 256 timed squares on
the same 100,004,924-digit input. The [validator](prime_norm_window_wheel_quarticemit.py)
and an independent replay agreed on the timings and hashes.

| Arm | Mean ms/square | Median ms/square | Mean sampled MHz | Forward ms | Center ms | Inverse ms |
|---|---:|---:|---:|---:|---:|---:|
| Fused control | 12.184047 | 12.193869 | 1226.25 | 2.259008 | 3.511438 | 2.394218 |
| Quarter turn | 11.674600 | 11.671259 | 1217.81 | 2.001758 | 3.421080 | 2.227316 |

The three component times are from separate diagnostics.
The full comparison saved .509446 ms or **4.181255%**,
winning 16/16. Paired median saving was 4.22839%, halves
4.12444% and 4.23782%, lead groups 4.12955% and 4.23288%.
Weighting each visit by the mean of the two SM clock
samples gave 4.84068%. In the seven pairs where the new
arm had a lower clock it saved 4.07730%. Memory clock
was 5000 MHz. Register counts for forward, inverse and
two-row center changed from 88, 88, 102 to 88, 76, 112.
The compiler reported zero register spills and warnings.

The [host oracle](prime_norm_window_wheel_quarticturncheck.cpp) formed
the 512th root independently as the 2048th power of the
supplied generator in ordinary residues. All 339,456
pair products agreed in both directions on all four
fields. Reversing the quarter turn changed 3,528 of
3,536 outputs, leaving exactly phase 192 on each field
in each direction where the sum vanishes. Undefined-behavior
sanitizer builds and tests took 1.75 M4 CPU and 2.24 wall
seconds with peak 157,368,320 bytes. The CUDA syntax checks
passed on both configurations, and offline PTX emitted both
outer directions and the center for both arms and fields.
All 14 modes packaged successfully. The validator rejected
34 deliberate errors in synthetic logs.

### Recovery charge

| Pair | Ordinary two steps ms | Forced two steps ms | Difference ms |
|---:|---:|---:|---:|
| 1 | 24.439457 | 64.737885 | 40.298428 |
| 2 | 23.459841 | 64.623840 | 41.164000 |
| 3 | 23.437599 | 64.280579 | 40.842979 |
| 4 | 23.486977 | 63.487103 | 40.000126 |

The mean 40.576383 ms is 1/76.36 of the previous full-check
stress charge. At this observed cost, the earlier fused
carry's .226106 ms/square matched margin on the 54 and 55
opening would be consumed at one recovery per 179.46 squares,
or 182.06 at the observed maximum. The 480 timed handoffs
across both arms repeated the same 15 distinct transitions
as in the shorter fused trial. None needed recovery. These
visits add zero new natural transitions to the previous
110. A forced flag tests the cost of repeating the ordinary
lift, join, fold and recoding. A real spill can also introduce
extra propagation.

### One-input sensitivity

The [calculator](prime_norm_window_wheel_quarticturncost.py) optimized all
28 integer and 3,003 quarter-grid tail choices for each
price, charging 36.85648243 s build, 1.484300 s setup
and the other previous costs. The first two columns below
preserve the [original opening](prime_norm_window_wheel_quarticopening.md)
and the one-bit separate schedule. The third uses the
previous fractional depths but reoptimizes dispatch.
All entries are conditional projected years with a T4 and
a concurrent M4 thread. These figures use the short trial
alone for the new comparison.

| Price | 54 and 55 | One bit lower | Prior depths | Integer optimum | Quarter optimum |
|---|---:|---:|---:|---:|---:|
| Prior two inputs | 282,128.66 | 283,173.79 | 278,386.15 | 278,781.41 | 278,386.15 |
| Short control | 283,112.24 | 284,780.98 | 279,964.88 | 280,362.38 | 279,964.88 |
| Short quarter turn | 275,826.29 | 272,875.57 | 273,000.97 | 268,651.25 | 268,496.93 |

At this price the best grid choice uses 54, 55, 59,
59.75, 60, 60.25, 61 and 61 bits. The releases have
97,100, 95,313, 175,720, 258,704, 339,713, 582,773,
403,734 and 227,945 tests. The 2,181,002 slots use
725,041,400,061,918 squares or 268,225.99 primary
T4 years. There are 262.96 startup and 7.98 other years
with 240,440.11 CPU years concurrently. This would save
11,467.95 years or 4.09621% (1.04271×) against the matched
control, 9,889.22 years or 3.55234% against the earlier
278,386.15. The short control itself ran slightly slower
than the previous fused reference.

The three conditional scores .500091001198, .500077807386
and .500078459624 meet the same 54 and 55 opening floors.
One fewer slot fails. The first falls to .496607840 at
99% of the assumed prime rate. The model still assumes
survival, prime frequencies and sustained timing at scale.
For the short comparison, nine layouts at eight distinct
cutoffs gave 3,474 exact strike-list matches, including
controls with 475 and 496 hits. All 2,736 control and
2,976 quarter-turn matching-depth timings passed, peak
fraction .805366. Charging per-window maxima including
suffixes plus full setup gave 280,034.74 and 268,566.80
years. Both archive and schedule runs including the fresh
panel took 5.71 CPU and 5.90 wall seconds, peak 66,600,960
bytes. The fresh CPU panel tests the short-trial schedules.

### Archive

Short trial `1dd3f087a618455a9da4c401e82b3f6a` used
40.151 seconds including release, build 19.308 s, setup
1.255518 s and trial 11.200 s. The controller recorded
13 meter checks, .014722 estimated CU and zero metered
change. Report SHA-256
`407406a6771dccabd3790eb6737340947a64c5a59a896a9826840b6e79e9244e`.

The first three long assignment requests returned Service
Unavailable. The controller reconciled each request and
the independent status reads each showed zero assignments
and zero rate. No device or report was recorded for any
of them. Elapsed times of 64.159, 64.395 and 64.363 seconds
reserved .070736 CU in the estimate, zero metered change.

If a two-input comparison becomes available, repeat the
physical panel with fresh seeds 20261223771 and 20261224771
and the selected schedules for the two slower per-arm rates.
Exclude all primes used in the pilot. Use the same gates.

A later fourth request also returned Service Unavailable
and closed after 64.268 s without a device. All four failed
requests together reserved .094301 estimated CU in the elapsed
accounting including reconciliation waits. The meter recorded
zero CU. A subsequent independent status read confirmed
zero assignments and zero rate. The failed attempt IDs are
listed in order.

~~~text
ce9b612861af4160ac65feb88f964b47
49950d1d19a54a6d8e9854c1071f2caa
114b8fa2a68d4dcb8f5ba4bf7ce20eed
7d689163c3ce41e98be2f3c459843f04
~~~

Before confirmation the estimate was **278,386.15 conditional
years**. The short trial measured 16 dependent squares per
visit. A separate [paired FFT construction](prime_norm_window_wheel_quarticshuffle.md)
matched 6,144 dense finite-field outputs, including both
zero-offset cases. It could remove four shared-memory
traversals in the center for eight neighbor exchanges
per thread. It has no timing credit.

### Reproduction

These commands recheck both archived T4 reports and the
two-input estimate with the local project dependencies.
Omit the long ID on the last line for the original pilot.
The CPU timing test is optional.

~~~sh
python -B prime_norm_window_wheel_quartict4.py --turn --verify 1dd3f087a618455a9da4c401e82b3f6a
python -B prime_norm_window_wheel_quartict4.py --turn-chain --verify 7b6682f0524f497f964e46829118222f
python -B prime_norm_window_wheel_quarticturncost.py 1dd3f087a618455a9da4c401e82b3f6a 7b6682f0524f497f964e46829118222f --physical
~~~

For the host oracle write the generated text from
`prime_norm_window_wheel_quarticemit.params(chain=chain)` into
`prime_norm_window_wheel_quarticdeviceparams.hpp` in a temporary
include directory. Compile the verifier with C++17, `-O1`,
`-Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all`,
`-DQUARTIC_HOST_TEST -DQUARTIC_INNER -DQUARTIC_OUTER -DQUARTIC_LIMB=2 -DQUARTIC_TURN`.
Use `chain=False` for the short trial and add
`-DQUARTIC_CONFIRM -DQUARTIC_CHAIN` for `chain=True`.
The previous fused and ordinary inner modes passed a separate
offline CUDA syntax regression check.

## Longer confirmation and revised projection

A fifth request returned Service Unavailable and closed
after 64.228 seconds without a device. The next supervised
request succeeded. The 100,000,022-digit fixture used
a=83,048,220, t=−1, v=1 with 96 mixed-scale squares per
visit. The two arms shared all carry kernels, thresholds,
residue fields and scales. Both endpoint hashes at each
of 1, 2 and 96 matched GMP, and all timed and diagnostic
arrays with their trits matched the full reference.
All 16 pairs favored the quarter-turn kernel. This gives
32 wins across 32 pairs on the two fixtures.

| Arm | Mean ms/square | Median ms/square | Mean SM MHz | Forward ms | Center ms | Inverse ms |
|---|---:|---:|---:|---:|---:|---:|
| Fused control | 12.199405 | 12.191627 | 1244.06 | 2.299635 | 3.570103 | 2.425030 |
| Quarter turn | 11.697848 | 11.699715 | 1240.31 | 2.035737 | 3.488621 | 2.267938 |

The GPU saved .501557 ms per square, **4.111321%**.
The median paired reduction was 4.10129%, both halves
4.10924% and 4.11338%, both lead groups 4.04928% and
4.17331%. Weighting by the two sampled SM clocks left
4.39573%. The seven pairs with a lower sampled SM clock
on the new arm saved 4.08399%. Memory clock was 5000 MHz.
Register counts matched the short trial and the compiler
listed zero spills or warnings. There were 1,536 timed
squares per arm. The additional replay costs in ms were
37.788578, 37.957504, 37.995134, 37.085695, averaging
37.706728. All eight replay checks passed. Zero timed
recoveries on the same inputs still cover just 110
distinct transitions across both trials.

### Calendar at both measured rates

The slower timing for each arm came from the long run.
Use 1.6 ns per screening phase on one concurrent M4 thread.
The [replay](prime_norm_window_wheel_quarticturncost.py) retained the larger
36.85648243 s build and 1.484300 s setup, 61.08 s per
slot for handoff and corrections, the 40 general-field
exceptions, preparation, 75-day reserve and independent
wider proof. The adjusted rate transfers the smaller
absolute gain to the prior fused rate.

| Time source | ms/square | Shared 54,55 | One bit lower | Prior depths | Whole-bit best | Quarter-bit best |
|---|---:|---:|---:|---:|---:|---:|
| Earlier fused | 12.115273 | 282,128.66 | 283,173.79 | 278,386.15 | 278,781.41 | 278,386.15 |
| Matched fused | 12.199405 | 283,331.89 | 285,139.90 | 280,317.44 | 280,715.44 | 280,301.43 |
| Quarter turn | 11.697848 | 276,158.78 | 273,418.85 | 273,189.99 | 269,185.67 | **269,031.04** |
| Adjusted | 11.613716 | 274,961.72 | 271,452.74 | 272,505.92 | 267,251.64 | 267,161.15 |

With both arms reoptimized, the projection saves 11,270.39
years, **4.020809% or 1.041893×**. At the previous
depths the saving is 2.54263%. With whole bits only,
the reduction is 4.10728%. Against the earlier 278,386.15
projection the new estimated reduction is 9,355.11 years,
3.360479% or 1.034773×. The change in the measured control
rate matters when comparing separate allocations.

The control's best depths are 54, 55, 59.25, 59.75, 60.25,
60.25, 61, 61. Use 97,100, 95,313, 174,979, 258,704,
338,303, 582,774, 403,734 and 227,906 tests. Its 2,178,813
slots require 724,313,911,019,671 squares. The three scores
are .500092380557, .500077779751 and .500078511326.
The new kernel selects exactly the short pilot's depths,
slots and scores. Its 2,181,002 slots consume 268,760.12
primary T4 years, 262.96 years of startup and 7.97 other
years, with 240,918.38 M4 years concurrent. The 26-bin
census, 9,306,635 TF17 and 8,790,679 TF18 eligible inputs
and all three [score floors](prime_norm_window_wheel_quarticsteps.md)
are retained. Each selected final release fails at one
fewer slot. The .500091001 exponential score becomes
.496607840 when the prime rate is 1% lower.

The independently checked schedules use these masks and
counts of shared calls across successive boundaries.

~~~text
127 43191475447016 973143846734274 11483780857064116 18178921087757712 10371467725659926 1739265184049936 1344287263041529
124 0 0 12281014823300106 16329255649376889 13227467957897544 5055466850417530 3614753805765136
~~~

Direct inclusion-exclusion and forward clocks reproduced
280,301.429921 and 269,031.044254 years. A cost unique to
the new arm of one extra recovery per 82.72 squares at the
larger measured mean or 83.91 at the observed maximum
would consume the saving if charged serially. The arms
share the same carry. Actual long-run frequencies, sustained
device throughput, candidate survival and the prime rates
are unresolved.

### Fresh CPU timing and receipt

The 10 partitions on 128 primes plus the two controls passed
all 3,860 strike-list checks. **Complete timing coverage failed**.
Both arms had a single overrun among 2,832 and 3,168
matching-depth visits, respectively. The shared seventh
single pass reached 62,000 ns against a 42,768 ns budget.
The actual performance of a sustained screen remains unknown.
Charging every call its observed maximum or any slower suffix
plus full setup increased both estimates to **327,677.93**
and **303,700.37 years**. The saving persisted in this stress
case at 7.31742%. This sensitivity charges a sampled extreme
on every invocation. The previously specified 1.6 ns model
remains conditional.

~~~text
Control peaks µs  11=15 13=15 23=14 33=20 34=18 35=50 44=27 45=47 55=25 56=50 66=52 67=58 77=62 78=27 88=22
Turn peaks µs     11=15 22=15 33=15 34=18 35=53 44=27 45=47 46=46 55=27 56=51 66=52 67=58 77=62 78=27 88=22
~~~

The price and CPU check took 4.05 CPU seconds, 4.45 wall
seconds, peak 66,486,272 bytes. Long receipt
`7b6682f0524f497f964e46829118222f`, report SHA-256
`b4215ff7881f29cf1b995d198a2e22c8414d176c96a631ade5236a24e7c5eca0`.
Build 19.401 s, setup 1.156541 s, trial 47.390 s and
76.209 seconds through release with 21 meter checks.
Both successful assignments together used 116.360 s,
.042665 estimated CU and zero metered. The five unavailable
requests including reconciliation reserved another .117851
CU in elapsed estimates. The independent meter read showed
zero assignments and zero rate. No complete target test or
qualifying prime resulted.
