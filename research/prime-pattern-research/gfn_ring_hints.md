# Streaming hints on the original three-slot schedule

## Protocol before allocation · December 21, 2026

In the [retimed test](gfn_ring_stream_t4.md#measured-t4-result)
streaming hints saved 2.034046% within the slower layout. Test
the hints on the faster original. The [cache replay](gfn_ring_stream_cache.py)
for the three-slot control with ordinary replacement predicted
360.140625 MiB at 4 MiB under phase order and 445.390625 MiB
under striped order. Full bypass gave 359.625 MiB in both.
At 320 GB/s the differences correspond to 1.690 and 281.037 µs
if fully exposed. Root accesses, cache priority and overlap limit
that comparison. The [earlier crossover](gfn_ring_sustained.md#next-measurable-target)
requires about 43.36 µs per internal boundary.

Use the [sixteen-round harness](gfn_ring_rows.md#decision-before-allocation)
on the 100,251,899-digit shift-four shape. Both controls C and D
run the original three-slot kernel. In R, stream the wide image,
the held tile including bootstrap reads, and the draws. Leave
roots and ring scratch at ordinary priority. Keep the original
root layout, 76 blocks of 512 threads, 129 grid barriers, column
and carry schedules, and scoring inputs. Check the ordinary and
hinted kernels separately at both multipliers with distinct
scratch initialization, nine wrap probes and four damage checks
each. Require all twelve native functions to have zero stack
and spills and all four pipelines to use at most 64 registers,
32 KiB shared and zero local storage with two resident blocks
per SM. The [driver](gfn_ring_hints_t4.py) replaces the experimental
kernel in the row harness using the original kernel as its source.

Keep the ordinary replay of the 28-step prefix, four prefix
mutations and one extra ordinary replay per phase and round.
Compare all 23,068,672 words of all three arms on every slice.
Renew both draw tables at round eight from the current fork
images. Use the 66 mixed words in sequence, six 33-step mixed
and six 32-step plain slices per round. Use each permutation
of CRD once per phase per round. Time the initial forward,
all middle kernels and internal boundaries and the final
ordinary inverse and carry, excluding input restoration and
validation. Use one idle zero-balance free T4, a 210-second
supervised work window, checked release and a fresh meter read.

## Decision rule

Warm up through round 11 because prior short runs exhibited
clock drift. Score 12–13 and 14–15 as halves. Keep all results.
Use the [chain decision](gfn_ring_chain.md#decision-rule),
with F equal to the smaller of the two control timings on
each slice. Require at least 1% pooled time saved against
each of F, C and D, positive savings in both phases and
each phase half, and wins both earlier and later in each
phase against each separate control. Additionally require
more than 0.841% saved versus F in both phases. Require
half drift and duplicate gaps at most 2% and require both
duplicate false-win tests to fail. Show equal-position and
bracketed results, average and slower control comparisons
as diagnostics. Advance only a passing pilot to longer
replication with independent arithmetic checks and complete
cost modeling. Retain the existing campaign estimates here.

## Local verification

The final 18-file hash map has sorted JSON SHA256
`362d560a30ffb56320a900d2744b6b7f6a14dae155dfd51048ebf7b06f6dbb16`.
Two independent generations matched. Reversing the access
substitutions reproduced the original columns, carry lift
and kernel exactly. The original row test's chain, plans,
refresh and controls matched byte for byte. Directed rounding
agreed on 3,168 mixed bits including 1,585 triples, 408
in the scored part and 14 of those at slice ends. Each
arm has 1,560 scored steps and 1,512 internal launches.

Clang sm_75 with runtime declarations and a grid barrier stub
passed host and device syntax. Both original and hinted bodies
had seven block barrier sites and one warp barrier. The original
had 4,325 virtual instructions and the hinted version 4,447,
including 54 streaming word loads, 32 word stores and two
halfword loads across all paths. The [verifier](gfn_ring_hints_replay.py)
uses the full 237-line row check with a four-round scoring window.
An archived negative and eight synthetic trials exercised ties,
the phase threshold, excess drift and duplicate false wins.

Final compilation check 3.06 M4 CPU / 3.51 wall seconds, peak
203,407,360 bytes. The receipt and fixture test used .98 CPU
seconds. Two generation checks used 1.69 CPU seconds. Separate
source and schedule audits took 2.19 CPU seconds. An initial
availability check found a busy account. The preliminary checker
used .64 CPU seconds before adopting the row harness for redraws
and ordinary replays.

## Measured T4 result

The original and hinted versions agreed at all 192 three-way
endpoints, with 384 full comparisons of 23,068,672 words and
32 additional ordinary replays. The prefix, both multipliers,
wrap cases and damage controls passed. The twelve kernels had
zero stack and spills. Each cooperative kernel used 64 registers
and 32 KiB shared, zero local storage and two resident blocks
per SM. This experiment covered short sections of the arithmetic
for one shape. A complete primality test remains outstanding.

| Arm | 1,560 scored steps in ms | Mixed ms/step | Plain ms/step |
| --- | ---: | ---: | ---: |
| C original | 7,080.412125 | 4.527753 | 4.550041 |
| R with hints | 7,000.969818 | 4.488809 | 4.486762 |
| D duplicate | 7,055.838593 | 4.519037 | 4.527032 |
| F faster control per slice | 7,025.150436 | 4.495463 | 4.511385 |

R won 41 of 48 scored slices against F and saved **0.344201%**
(1.003454×). The 24.181 ms difference across 1,512 boundaries
averages 15.992472 µs each. The earlier crossover was about
43.36 µs at the earlier rates. Against F the mixed saving was
0.148020% and the plain saving 0.545798%. Plain lost 0.068405%
in the second half. R saved 1.122001% against C and 0.777636%
against D. Both duplicate false-win tests failed.

The sampled clock fell from 510 to 450 MHz while temperature rose
from 71 to 75 °C during scoring. All six phase and arm combinations
exceeded the 2% drift limit, ranging from 2.417899% to 4.810720%.
The pilot failed the predefined speed and stability criteria.
Retain the [campaign estimates](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
at 112,353.623 historical and 113,261.547 replicated T4-years
for .500088250031 modeled discovery and proof probability.

## Execution order and uncertainty

The control mean gives 0.950118% saved and the slower control
per slice gives 1.548712%. Grouping by R's launch position gives
a sign change against F. Each group contains 16 slices balanced
across phases and rounds.

| R position | Time saved against F |
| --- | ---: |
| First | −0.400728% |
| Middle | 0.658399% |
| Last | 0.773909% |

At equal positions within a round and phase, R won 18/24
comparisons against C and 20/24 against D. These groups use
different inputs. A retrospective [linear fit](gfn_ring_order_bounds.py)
through the two controls estimates 0.759416% saved overall,
0.973574% mixed and 0.537492% plain. Restricting to the middle
position gives 1.273879% against the interpolated control.
The estimates depend on the control and execution order.
An independent review of all 192 raw timing records found that
each consecutive four-round block saved less than 1% against F.

A follow-up should first measure order effects by replaying
identical inputs at each position with identical preceding work
and duplicate ordinary controls. This would distinguish a change
in timing caused by the preceding kernel from an advantage that
persists across repeated calls. The current data cannot assign
the effect to loads, stores or cache state.

## Receipt and reproduction

Attempt `418d9c85a0474676b04f2b38b577347e`, report SHA256
`c1e7d1fc1255f3f279f5ba177c8383fa2cb8127e36ddeb3962d9bc6e11cb8ed3`.
Build 12.956 s, trial 87.585 s, receipt 110.342 s, release
110.849 s. All 33 meter checks passed. Peak rate 1.32 CU/hour,
elapsed equivalent 0.040645 CU, zero metered. A fresh account
read showed zero live assignments and zero hourly rate.
The controller used 13.24 M4 CPU / 112.86 wall seconds, peak
119,275,520 bytes. The initial replay used .82 CPU seconds,
independent integer timings .07 and rational diagnostics .81.
The final replay with order diagnostics used .71 CPU seconds.

Use the [probe environment](gfn_ring_probe.md#resources-and-reproduction)
and the local receipt archive to run the [offline verifier](gfn_ring_hints_replay.py).

~~~sh
python -B gfn_ring_hints_replay.py 418d9c85a0474676b04f2b38b577347e 362d560a30ffb56320a900d2744b6b7f6a14dae155dfd51048ebf7b06f6dbb16
~~~
