# Timing a chain of cooperative squares

## Protocol before allocation · December 21, 2026

The [probe](gfn_ring_probe.md) fit in registers and matched
one boundary for both multipliers. Test whether the same
layout saves device time in consecutive **complete** squares
at the same shift-four point. The [cache sensitivity](gfn_warp_ring.md#work-and-timing-sensitivity)
would have to cover about 0.183 ms of empty synchronization
per internal boundary plus imbalance. Less traffic may still
lose if the column blocks wait on the carry blocks.

Use a fresh supervised idle zero-balance T4 with a 180 s
work window. Pin the sorted source hash map before launch.
Retain both native probe checks and empty sync timing.
Require matching source, report, release and meter records.
Require clean stacks and spill counts, the same 64-register
ceiling, 32 KiB of shared memory, two resident blocks per
SM for both cooperative kernels and all image checks.

Start at signed witness 3. Regenerate the 3,197-bit head of
the exponent using the existing integer interval method
and compare to independent directed rounding. Leading one
consumed, process the next 28 bits of 0x1384FA3E. Compare
the two prefix endpoints, exercise four deliberate mismatch
controls and fork the exact carried image. Apply signed
refresh before the prefix and independently to the two forks
using three successive fixed tables from the probe's xorshift
stream. Each table has 2^21 16-bit draws, common to all
arms in that phase. This gives a repeatable arithmetic
workload. Production randomness, independent GMP and
six-field validation remain necessary for any price claim.

C and D execute identical ordinary alternating floor kernels.
R replaces the inverse, carry and following forward at each
internal boundary by one cooperative launch. Each slice starts
from a common image. Time with CUDA events from the initial
forward through the final ordinary inverse and carry. Include
all middle passes and multiplier handling. Exclude setting up
the common input, comparing outputs, sampling sensors and
drawing tables. Compare all 23,068,672 words of R and D
against C after every slice. Advance each phase once.

Execute six rounds numbered 0 through 5. Even rounds start
with mixed (M), odd rounds with plain (P). Each phase runs
six slices with order list CRD, CDR, RCD, RDC, DCR, DRC
rotated left by the round index. Each M slice consumes 33
successive new bits from the original MSB-first 48-bit words.
Each P slice uses 32 multipliers of 1. Require 1,188 mixed
steps including 595 triples, 1,152 plain steps and 144 full
comparisons after the prefix. Read the SM clock and GPU
temperature before every phase. Keep every scheduled result.

## Decision rule

Warm up in rounds 0–1. Score 2–3 and 4–5 as two halves,
48 slices and 1,560 steps per arm. Use total milliseconds
per slice, so the rate is the sum of times divided by the
sum of steps. Set F to the faster ordinary time in each
slice. Express savings as 100 × (1 − total R / total F).
Require at least 1% pooled saving, a win in both phases
and each half of each phase against F, plus a win against
each ordinary arm in each phase both when R runs before
and when it runs after that arm. Require absolute drift
between half rates of at most 2% of the first half per
arm per phase. Require the two ordinary rates to be within
2% of the faster in each half of each phase. Neither C vs
D nor D vs C may achieve the same pooled 1% and subgroup
wins. Report both null orientations. A pass warrants a
longer, independently checked replication. A clear loss
retires this layout. No single pilot changes the campaign
estimate.

## Preflight

The [driver](gfn_ring_chain_t4.py) and [harness](gfn_ring_chain.cuh)
package 15 sources, SHA256 of the sorted JSON hash map
`b709d30e0db2662bea3f775650a8ee9b83646035d2f0e9640e869bc5be8b653c`.
The two signed refresh files and all 66 schedule words match
the previous floor receipt byte for byte. Directed MPFR and
integer intervals agree on the 3,197 bits. An independent
check reproduced all eleven seed words, the 595 threes
and the six orders per phase. R has 27 internal cooperative
launches in the prefix, 2,268 in all slices and 1,512 in
the scored slices. Restarting at each carried endpoint
leaves 48 ordinary final carries in the scored comparison.

Clang 22 host and sm_75 device syntax passed. Both ring
bodies still have 4,325 virtual instructions. Local stubs
are used only for syntax and virtual instruction counts.
An initial stub repeated the existing atomicOr declaration
and was removed for the passing check. Local M4 cost
0.96 CPU / 1.20 wall s and 2.19 / 2.26 for the rerun,
peak 193,708,032 bytes. Independent seed and schedule
check 0.56 / 0.59, peak 69,730,304 bytes.

## Launch recovery

Assignment `57ae688196074c98a186dc4f206daf04` timed
out during setup. Its follow-up poll found no worker log
and there is no report. The supervisor released it at
43.429 s. Three meter checks, peak 1.32 CU/hour,
0.015924 CU elapsed equivalent, zero metered. Verified
the archived pin, launch timeout, release and idle meter.
Retry the identical package under a fresh assignment
with the same cutoff and decision rule. First availability
and controller checks took 1.09 and 2.56 CPU seconds,
the closed-attempt audit and availability recheck 0.65
and 0.77 CPU. Peak 119,488,512 bytes.

## Connected result

All 144 comparisons agreed on all 23,068,672 words. The
prefix endpoints, four prefix mutations, probe boundaries
and both resource checks passed. The ten native functions
had zero stack and spill bytes. The ring kernels still
used 64 registers, two resident blocks per SM and 32 KiB
shared per block. Synchronization including launch averaged
1.498264 microseconds on this device.

| Phase | C ms/step | R ms/step | D ms/step | F ms/step | R saving vs F |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed | 4.408089 | 4.007495 | 4.387083 | 4.371320 | 8.322992% |
| Plain | 4.402363 | 3.996146 | 4.388030 | 4.369807 | 8.550972% |
| Pooled | 4.405270 | 4.001908 | 4.387549 | 4.370575 | **8.435209%** |

R beat F on 48/48 scored slices and won in each phase
and order against both C and D. First and second half
savings against F were 9.090952% and 7.568356% mixed,
9.462304% and 7.655442% plain. C vs D saved −0.403885%
and the reverse saved 0.402260%. Both nulls failed and
the largest half discrepancy was 0.698802%.

| Phase | C drift | R drift | D drift |
| --- | ---: | ---: | ---: |
| Mixed | 2.234509% | 3.470057% | 1.783833% |
| Plain | 2.049983% | 3.795364% | 2.047491% |

**The stability test failed.** The first scored half had
SM readings 765–915 MHz and temperatures 54–57 °C. The
second had 705–870 MHz and 58–61 °C. These readings are
snapshots. They cannot establish the cause of the slowdown.
An independent replay of all 93 lines agrees with the
timings, resource checks and decision.

## Retrospective sensitivity protocol

After seeing the above summary, test three narrower
questions on the original data. Keep the 2% rejection
and all scheduled samples. First, within each phase, compare
the single slowest R slice with the single fastest ordinary
slice over *all* scored rounds and both copies. Also compare
the slowest round mean of R with the fastest round mean of
F. The mixed work differs across slices, so the extrema are
a stress calculation on this sample. Second, isolate the
16 slices where C and D surround R. Compare with their
minimum and compute the deficit relative to a 1% win as
in the [earlier drift analysis](gfn_warp_cross.md#retrospective-drift-question-after-both-timing-summaries).
Third, calculate the observed gain required to reach the
earlier paired rate starting at the [conditional floor
price](gfn_warp_thermal.md#conditional-cost-at-matched-odds)
in each phase. This is a hurdle calculation only. The
direct timing baseline is the alternating floor code and
its campaign cost has never been validated. No composition
of the two experiments or change to the priced baseline.

### Stress results

The 1,560 scored steps saved 575.120712 ms in the pilot,
a 1.092123× rate ratio. Even comparing the slowest R
slice to the fastest ordinary slice across all scored
rounds left a positive margin on both phases. No inference
of independent trials follows from these extrema.

| Phase | Slowest R ms | Fastest C or D ms | Saving, extreme slices | Saving, extreme rounds |
| --- | ---: | ---: | ---: | ---: |
| Mixed | 138.893631 | 141.131775 | 1.585854% | 4.104151% |
| Plain | 132.896927 | 137.318649 | 3.220045% | 5.221322% |

R won all 16 slices with controls immediately before
and after it. Here the deficit is the amount the sum
of the faster controls would have to fall to leave a
1% gain. G is the sum of the absolute differences between
the controls. It measures observed variation and supplies
no bound on the counterfactual timing inside the interval.

| Bracketed slices | Saving | Deficit ms | Deficit / total F | Deficit / G |
| --- | ---: | ---: | ---: | ---: |
| Mixed | 7.146405% | 71.147010 | 6.208490% | 5.472018 |
| Plain | 7.402543% | 71.987830 | 6.467215% | 6.020628 |
| Pooled | 7.272612% | 143.134840 | 6.335972% | 5.734837 |

Using the earlier paired and conditional floor reference
rates, a reduction of 7.043805% mixed and 8.916720% plain
would reach parity in each phase. The observed mixed
saving exceeds this hurdle by 1.279187 percentage points.
Plain falls short by 0.365747 points. Direct head-to-head
timing against the paired engine is needed. The bracketed
and extreme comparisons only describe this short trace.

The result leaves a specific test open. Determine whether
the advantage persists under sustained load by comparing
against the paired engine on the same allocation, with
two controls, a fixed warmup, identical verified inputs,
six-field and GMP checks, both base shifts and a new timing
window declared before allocation. Collect successive
temperature and clock readings. Apply the original absolute
stability test and keep the earlier floor comparison separate.
Preserve 112,353.623 / 125,907.976 T4-years under the
[joint exposure assumptions](gfn_joint_exposure.md).
No complete candidate test, discovery or proof.

## Reproduction and resource use

In the [probe environment](gfn_ring_probe.md#resources-and-reproduction)
run `gfn_ring_chain_replay.py 2cafe9fa4181495589e1c69984a680ad`
for the [offline timing and receipt checks](gfn_ring_chain_replay.py).
The [supervisor driver](gfn_ring_chain_t4.py) also accepts
`--verify 2cafe9fa4181495589e1c69984a680ad`.
Report SHA256
`f76a909954c2749c9817afb8d2b1d6fd94c7635b36aa3b69c070401c642de9ea`.
NVCC 13.0.88 and g++-13 built in 11.720 s. The trial
ran in 32.602 s. Report received at 51.041 s, idle at
51.595 s. Fourteen checks, peak 1.32 CU/hour, 0.018918 CU
elapsed equivalent, zero metered. The final account check
confirmed idle, zero balance and zero hourly rate.

The M4 controller took 7.32 CPU / 53.58 wall seconds,
peak 119,078,912 bytes. The initial replay and receipt
check took 0.75 and 0.14 CPU seconds. A local synthetic
schedule check accepted a stable gain and rejected three
adverse timing cases and eight malformed records in 0.62
CPU seconds. The final replay and account check took
0.89 and 1.06 CPU seconds. The independent receipt replay
took 0.04 / 0.07, peak 23,134,208 bytes. The independent
integer-tick and rational stress check took 0.03 / 0.04,
peak 19,791,872 bytes.
