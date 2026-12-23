# Shared seed powers in a complete T4 screen

## Protocol before compilation and timing · December 21, 2026

The [complete CPU experiment](gfn_complete_screen.md) found a
repeatable lead for 391 simultaneous starting powers. The old
[device screen](gfn_progression.md) computes 640 in two waves.
Test the complete 391 implementation with its inverse Euler gate
and diagonal squares on exactly the original shift-four products.
At 83.322 bits the 73–84-bit positions cost about 1,895 of
113,262 projected T4-years. Even a free high screen at fixed
depth saves only 1.67% rounded down. Permuting the same positions
before the full tests saves no full verdicts.

* Preserve the unmodified ordinary join as the control. Both
  arms must process all mask survivors, confirmations and output.
  Require equal sorted pass fingerprints on fresh timed windows,
  exact agreement on all natural hits, confirmation counts and
  planted audits. Recheck the original masked and accepted sets
  and every key at one seeded q per band by independent powers.
  Each audit includes two planted matches and one false tag.
  Include the real 45 and 46-bit windows in full, with canonical
  initial inverses and the original Euler gate at these smaller
  sizes. Compare sorted triples to the separate CPU census.
* Generate a window of \(2^{22}\) positions inside each width
  from 73 through 84, plus another at each of 81 through 84.
  Use Python Random(202612212810 + run) for runs 0 and 1.
  Draw aligned starts in ascending order of the first twelve
  widths then ascending order of the extra four. Restrict width
  84 to the first quarter of the band. Shuffle the 16 windows.
  Warm once per arm at width 83. For each window run ABBA or
  BAAB alternating by index, reversing the initial order on run 1.
  Charge host and device work through result validation, with
  independent pass fingerprints outside the timing. Record setup,
  warmup, raw positions, actual joins and exact confirmations.
* Use the [supervised launcher](gfn_inverse_t4.py) on idle
  zero-balance T4 only, with a 150-second watchdog per allocation.
  Check status and verify release and metering. Compile locally
  with Clang first. Require a positive saving in both halves and
  all widths and at least 10% pooled saving on run 0 before a
  second allocation. Require the same on run 1. Use the largest
  grouped/control ratio of summed times over every run and width,
  plus both within-pair orders per run, for conditional repricing.
  Include a second stress comparison at the maximum absolute
  grouped time per position over both runs against the historical
  66.4190712 ns. Each annualization retains the same 25% margin
  as the reference. Require both comparisons to save at least
  .1% of the total at nominal and .99 density, including an extra
  day and the larger grouped setup cost once per 64 full windows.
  Keep all proof, retries, replay, audit, expected supply and
  density assumptions. Cost credit is conditional on physical
  transfer of timings. No extrapolation of shallow prime labels.
  Stop at a failed gate and record incremental evidence.

## Replication audit specified after run 0

Run 0 passed every width and all 32 pairs. Scored times
were 4.936162248 and 3.704895281 seconds. The original audit
printed the small-prime survivor count, the ordered pass
and key fingerprints, and exact confirmation counts in
high windows. Shallow output had only hit counts and
ordered triple fingerprints. Strengthen run 1 with full
in-memory comparisons over the same inputs, exact audit masks
and independent host checks on the 4,800 residues at each
seeded q. Keep additional validation outside scored time,
preserve the window generation, gate decisions, arithmetic,
checks and timing criteria. Report if this changes resource
usage or the two runs disagree.

## Supply check specified after measuring the 46-bit list

The two new [bands](gfn_wave_transfer.md) turn some of the
old 44–79 model into observed outcomes. Check the 79-bit
prefix guarantees after conditioning on the new census. Use
the [Gram bound](gfn_progression_holdout.md#one-fixed-worst-subset)
with a minimum subset of 430,000 instead of 450,000. Draw
\(2^{20}\) proposals with Python 3.12 Random(202612212824)
from the same 255255 wheel on the 33 dyadic bands with
exponents 22 through 54, recomputing the largest common
integer rejection factor. Use PCG64(202612212825) for
65,536 u32 ranks from the original 3,600,000 distinct
40-bit survivors. Retain all multiplicities, both directions,
disjoint adjacent pairs and stake .05. Charge seven sample
risks of \(10^{-9}\) for the two masses, two row means, pair
moment and two directional column products in place of the
seven earlier 44–79 risks. Recheck all eight mean floors,
variance and seven suffix caps. Require the same width
discount at both replicated campaign caps. The cooperative
phase uses the [upper valuation count](gfn_inverse_price.py)
from all 40-bit products because its plain steps cost more.
Preserve the exact full-test quotas, all later exposure
calculations and other reserves. Use the old 44-bit forecast
as the reference if the stronger conditioning fails.

## Measured screen times and checks

The [CUDA implementation](gfn_wave.cuh) uses the
[shared power construction](gfn_group_seeds.md#one-set-of-powers-for-both-axes).
For \(L=2^{23}\), the left and right keys are \(x^L\) and
\(-(16y)^{-L}\) modulo \(q=1+2^{24}k\). The small-prime mask
makes every seed a unit. For each triple \(a,b,c\), a single
power \(U=(abc)^{-L}\) and the three forward powers recover
all inverse powers. For example \(Uc^Lb^L=a^{-L}\).
The 255 forward primes, 84 triples, one pair, 50 private
primes and inverse of two use 391 lanes of a 416-thread block.
The device can reuse the forward storage after inserting all
left keys. Both joins used 30,080 bytes of shared memory and
two active blocks per SM. Register counts fell from 60 to 56
per thread. The high-band measurement includes the inverse Euler
gate and diagonal squares together with the shared powers.
The comparison identifies the effect of this combination.

| T4 trial | Control seconds | Shared seconds | Time saved | Paired wins |
| --- | ---: | ---: | ---: | ---: |
| First | 4.936162248 | 3.704895281 | 24.943811% | 32/32 |
| Replication | 5.272004558 | 3.938705675 | 25.290169% | 32/32 |
| Combined | 10.208166806 | 7.643600956 | **25.122688%** | **64/64** |

The measured speedup was **1.335518×**. Each trial covered
16 distinct windows of \(2^{22}\) positions, twice per arm.
There were 134,217,728 distinct raw positions across the two
trials. The 64 comparisons share windows and two devices'
timing conditions. They are paired repetitions. The slowest
relative result by width, half or order was width 81 on
the first run at .754174064685 times its control.

| Per distinct window set | First | Replication |
| --- | ---: | ---: |
| Passing the small-prime mask | 8,355,960 | 8,355,358 |
| Sent to join | 2,456,367 | 2,454,347 |
| Full checks on tag matches | 6,650 | 6,438 |
| Natural hits at 73–84 bits | 0 | 0 |

Both paths found the two planted hits and rejected the false
tag at every width. Independent powers checked the planted
keys. Both arms in both allocations also reproduced the
[CPU counts and ordered folds](gfn_wave_transfer.md#measured-removals)
of 128,392 and 126,496 actual triples through 45 and 46 bits.
Run 0 used pass and triple fingerprints for these transfers.
The [second trial](gfn_wave_confirm.py) added exact in-memory
comparisons of the pass lists, hit sets and confirmation
counts for 12 planted pairs, two transfers, one warmup and
32 scored pairs. All 47 passed. It checked the planted mask
and Euler sets on the host and all 4,800 keys per planted
position in both arms. These extra audits ran outside the
scored intervals. The high windows measure throughput in
the absence of natural hits. Shallow hits test real output
and planted hits exercise the high-width confirmation path.

## Conditioning on the 46-bit census

Of the original 3,271,642 survivors at 44 bits, the two
new bands eliminated 72,067 and 69,772 distinct composites.
The observed total reduction was **4.335407%**. Those bands
were already in the campaign budget. The associated
[CPU timing](gfn_wave_transfer.md#timed-result) saved 66.02%
on matched windows and 51.53% including preparation, compilation
and warmup. The device prices below use only T4 evidence.

The [supply replay](gfn_wave_supply.py) uses the eight observed
prefixes. The first draft transcribed 1,304,264 for the third
prefix. The correct count is \(1,363,239-29,932-28,939=1,304,368\).
All eight inputs were checked against the census and the corrected
replay agreed with a separate calculation. There are **3,129,803
unresolved candidates** through 46 bits.

The rejection factor was 246,723. Of 1,048,576 proposals, 92,218
were accepted. Negative and positive totals were 8,018,984 and
7,899,450 and the paired square sum was 2,996,027,060.
The harmonic mass lies between 1.062268191059 and 1.106165594728
at the specified sample risk. The paired upper bound is
.000687653009, and the two directional losses are bounded by
.015386471596 and .015275575510. Applying the
[sign bounds](gfn_progression_holdout.md#translating-signs-into-removals)
with \(K=2^{22}\) yields **mean** survival and removal floors
of .565536617754 and .399381819958 through 79 bits for the
specified large sublists. This projection assumes the independent
higher lifts conditional on the quadratic signs. It gives a
lower bound of 1,770,018 on the expected count for the full list.

| Original prefix | Observed through 46 | Mean margin at 79 | Upper cap on remaining suffix |
| ---: | ---: | ---: | ---: |
| 500,000 | 434,726 | 12,853.47 | 1,626,634 |
| 1,000,000 | 869,509 | 25,739.18 | 1,364,828 |
| 1,500,000 | 1,304,368 | 38,667.87 | 1,102,908 |
| 2,000,000 | 1,738,796 | 51,352.81 | 841,154 |
| 2,500,000 | 2,173,927 | 64,435.32 | 578,833 |
| 3,000,000 | 2,608,268 | 77,071.06 | 316,727 |
| 3,500,000 | 3,042,741 | 89,781.45 | 87,062 |
| 3,600,000 | 3,129,803 | 92,418.20 | 0 |

For each of the first six suffixes with t members,
the [variance bound](gfn_progression_holdout.md#joint-count-width-and-recovery-budget)
is at most \(t(1+34912/(K-1))/2<.505t\), with positive step
bounded by \(t/K\). Apply the same Freedman cap at risk
\(10^{-10}\) per suffix and keep the entire last small suffix.
The resulting width credits of 630,099,678,015 and 640,202,043,067
bits exceed the respective old requirements by 3,410,229,393 bits.
The prices retain the earlier discounts. With the plain phase
more expensive, the upper valuation count still uses the whole
40-bit list. The 15 sample allowances and ten suffix and paid
count tails total \(1.6\cdot10^{-8}\), within the existing
\(2\cdot10^{-8}\) debit. These allowances cover sampling and
count uncertainty within the assumptions of the model.

## Projected cost at matched odds

Use the [replicated cooperative rates](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
and the [joint exposure schedule](gfn_joint_exposure.md).
There are \(5\cdot2^{57}-2^{48}=720,294,465,402,568,704\)
high-screen positions. The former 1,894.998724 T4-years
include the 25% timing margin. Multiply this term by the
largest grouped/control ratio above. Charge .349272920 seconds
of full measured setup for each of 2,683,305,984 batches of
64 windows and one additional day, totaling 29.701008 years.
The new high-screen term is **1,458.859898 T4-years**.
The model also charges all other screening, full tests,
retries, proof, audit and independent verification.

| Density | Initial test cap | Modeled discovery and proof probability | Before T4-years | After T4-years | Saving | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Nominal | 1,570,382 | .500088250031 | 113,261.546648 | **112,825.407822** | .385072% | 1.003866× |
| .99 | 1,586,320 | .500088407582 | 114,389.054316 | **113,952.915490** | .381277% | 1.003827× |

The matched saving is **436.138826 T4-years** in each case.
Using the slowest grouped repeat against the fastest control
in each window and then the worst ratio saves 408.647340 years.
Using the maximum grouped seconds per position directly against
the older tariff saves 944.898275 years, including device and
timing differences. Comparing the peaks measured here on both
sides gives 269.464618 years saved against a nominal 112,586.112991.
The two preregistered cost comparisons cleared the .1% gate at
both densities. These sensitivities depend on timing transfer
from short runs to sustained work. Actual deeper supply,
prime density, incident rates and the cost of a complete
target-size test are still uncertain.

The earlier historical paired estimate of 112,353.622917
T4-years is lower than the new matched estimate by 471.784905
years. At the cooperative engine's modeled nominal arithmetic
charge of 108,141.753185 years, a further uniform 1% reduction
in arithmetic time would save 1,081.42 years at fixed overhead.
A direct sustained comparison on both phases is the next
higher-value experiment. Reordering alone has a separate
[conditional limit](gfn_order_limit.md#scope-and-decision--december-21-2026).

## Resources and replay

Both zero-balance Tesla T4 allocations closed with 11 meter
checks each. Build, trial and elapsed time through release
were 8.205, 16.740 and 34.292 seconds for the first, then
7.598, 21.558 and 44.809 for the second. The combined elapsed
equivalent was .029004 CU. **Zero CU were billed.** The
follow-up status check showed zero balance, zero assignments
and zero CU per hour. The corrected supply replay used 6.02
M4 CPU seconds and 308,445,184 bytes peak RSS. An offline
recheck of the two reports and prices used 4.53 CPU seconds
and 91,357,184 bytes peak RSS.

| Attempt | Report SHA-256 |
| --- | --- |
| 96d9424704724f59864e8f79326a6e71 | bf9912d20fa2a40c050407d1c04501dc5fcbe35a3af239483ba1dd192d6f3ad2 |
| 8ed07441f21e4a7a8a1224e7cb87a05b | c1c726899c748d197ad9d8de4a023980c0bf14b22e135a5488578be1c67a7797 |

The [preflight](gfn_wave_preflight.py) checks Clang CUDA syntax
and distinct windows. The [offline replay](gfn_wave_replay.py)
uses the two local archives plus the preceding arithmetic
receipts, regenerates deployed sources and verifies their
digests, gates, confirmations, elapsed times and prices. Run
from the project root with assertions enabled. The
[CPU census](gfn_wave_transfer.md#reproduction) reproduces
the input counts separately.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_preflight.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_replay.py 96d9424704724f59864e8f79326a6e71 --second 8ed07441f21e4a7a8a1224e7cb87a05b
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_supply.py
~~~
