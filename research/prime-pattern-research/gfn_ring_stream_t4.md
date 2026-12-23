# Do streaming hints help the retimed GFN carry on a T4?

## Test defined before allocation · December 21, 2026

The [local replay](gfn_ring_stream.md#local-kernel-result) matched every
word, but the simulated advantage depended on cache behavior. On the
shift-four base compare the original three-slot schedule (C) to the
same 88 half-slot arithmetic with streaming cache hints (R) and
ordinary accesses (D). R and D both use 40 blocks of 1,024 threads
and compact roots. C keeps the original table and 76 blocks of 512.
The R versus D timing measures the combined consequences of changing
the cache instructions, including compiler effects.

Use the [short connected trial](gfn_ring_chain.md#protocol-before-allocation).
Keep the original resource, barrier and dense boundary probes. Check
all 14 functions for zero stack and spill bytes, both original kernels
for two resident blocks and the four retimed kernels for 64 registers
or fewer, zero local storage and one resident block with 65,536 bytes
of dynamic shared memory. Compare each retimed endpoint against C
on all 23,068,672 words after the 28-step prefix and every one of
72 slices. Exercise all four prefix damage controls. Use the six
permutations of CRD each round in each phase, alternating phase order,
and the original mixed and plain inputs. Time the complete slices
using CUDA events. Exclude input restoration and comparison.

Score rounds 2 through 5 after two warmups. For each retimed version
require at least 1% pooled savings against C over 1,560 steps,
more than 0.841% in each phase and positive savings in each phase
half and in each relative execution order within both phases. Any
absolute half-to-half drift above 2% in any arm and phase makes
advancement inconclusive. Compare R to D as a diagnostic. A pass
warrants longer independent replication. This short test supplies
no campaign price update. Use the free-only supervisor and 180-second
work window with meter and release verification.

## Preflight

The [driver](gfn_ring_stream_t4.py) and [dispatch](gfn_stream_dispatch.cuh)
build on the pinned connected trial. The 3,197-bit schedule matched
the independent exponent calculation, including 595 triples in the
1,188 mixed steps. The 19-file sorted JSON source digest is
`1d2f774962d202abdabbb4ae99f9c2d56475655a05cefed5783b655a8ba678a0`.
The [Clang check](gfn_ring_stream_preflight.py) passed host and device
syntax with runtime declarations and a grid barrier stub. Static virtual
instruction counts per multiplier were 4,325 C, 4,499 R and 4,028 D.
Both retimed versions had three sites per named barrier. Only R emitted
the streaming operations, with 54 word loads, 32 word stores and two
halfword loads across all paths. Local checks used 4.93 M4 CPU seconds
including the stub pilot, peak RSS 229,457,920 bytes. Source inspections
and pinning used another 1.6 CPU seconds.

## Measured T4 result

All 144 endpoint comparisons matched across all 23,068,672 words.
The original boundary checks and four prefix damage controls passed.
All 14 native functions had zero stack and spill bytes. All six
pipeline kernels used 64 registers. C fit two blocks per SM at
32 KiB each. R and D each fit one block at 64 KiB. The original
empty grid probe took 1.488620 µs per synchronization including launch.

| Schedule | 1,560 steps in ms | Mixed ms/step | Plain ms/step | Time relative to C |
| --- | ---: | ---: | ---: | ---: |
| C original | 7,239.764496 | 4.631861 | 4.650170 | 1.000000× |
| R retimed with hints | 7,484.730820 | 4.798276 | 4.797521 | 1.033836× |
| D retimed ordinary | 7,640.134689 | 4.880926 | 4.914637 | 1.055302× |

C was fastest on all 48 scored slices. R saved 2.034046% versus D
and won 44 of 48, with 1.693341% saved on mixed and 2.382988% on
plain. Dividing the elapsed differences by 1,512 internal boundaries
gives 102.780 µs saved for R versus D and **162.015 µs extra** for
R versus C. The modeled saving of 164–239 µs for R versus C failed
to appear. These timings provide no direct measure of cache hits.

Clock readings ranged from 735 to 780 MHz in the first scored half
and 690 to 765 MHz in the second. Temperatures rose from 68–70 °C to
71–73 °C. Half-to-half drift ranged from 2.761635% to 4.712837%,
exceeding the 2% limit. Neither version qualifies for advancement.
The magnitude of the loss remains uncertain. A retrospective check
summed the two appearances of each arm at each execution position
in each scored round and phase. C won all 24 groups and R beat D in
23. The groups share a single run and use different inputs within
each position. The per-slice comparisons use identical inputs.

Retain the [matched estimates](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds).
The remaining question is whether the hints alone can improve C
while preserving its original layout and occupancy. The observed
R versus D difference cannot be transferred to C without measurement.

## Receipt and reproduction

Attempt `1d296958bb0943b69847157b6b7dbc9e`, report SHA256
`a507bfbcfad6d24755656b3ff396123a19a5aae9ee9170fd7454defe31597703`.
Build 16.076 s, trial 36.772 s, receipt 63.128 s, release 63.646 s.
All 17 meter checks passed. Peak 1.32 CU/hour, elapsed equivalent
0.023337 CU, zero metered. A fresh check found zero assignments and
zero CU/hour. The controller used 7.77 M4 CPU seconds, peak RSS
119,668,736 bytes. The initial replay took 0.90 CPU seconds,
the independent integer timing and position checks 0.13 CPU seconds
and the two availability checks 1.92 CPU seconds.

Use the [probe environment](gfn_ring_probe.md#resources-and-reproduction)
to run `gfn_ring_stream_preflight.py` locally. Replay the archived result
with [the offline verifier](gfn_ring_stream_replay.py).

~~~sh
python -B gfn_ring_stream_replay.py 1d296958bb0943b69847157b6b7dbc9e 1d2f774962d202abdabbb4ae99f9c2d56475655a05cefed5783b655a8ba678a0
~~~
