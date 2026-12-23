# Direct T4 comparison of cooperative and paired squares

## Hypothesis and decision before measurements · December 21, 2026

The [short pilot](gfn_ring_chain.md) saved 8.435209% against
ordinary alternating floor squares, including initial and
final transforms. Its half drift exceeded 2%. The earlier
[ordinary experiment](gfn_warp_thermal.md) also failed this
check. A slow clock, load imbalance or sustained memory
pressure could remove the advantage. Test the combined
arithmetic directly against the actual paired comparator
on a new block with a longer fixed warmup. A 5% reduction
in the arithmetic alone could save roughly 6,000 T4-years
at the slower prices. The earlier price is about 10.8%
below that slower total. Both comparisons matter.

Use one supervised idle zero-balance free T4 per point,
first shift four. Use a separate shift-one assignment only
if the first device and matched cost requirements below
pass. Pin both sources before allocation. Require release,
meter, timing, source and report verification. A startup
failure without a worker result may be retried only after
verifying release. Retain failed timing tests. Use every
scheduled slice and keep the original reference prices.

### Arithmetic and correctness

* O is the ordinary alternating floor implementation, V
  the same transforms and carries with the cooperative
  schedule between consecutive steps, P and Q identical
  paired controls. The V timer starts with a forward and
  includes every middle, cooperative boundary and final
  ordinary inverse and carry. O and V have the same roots
  and arithmetic. P and Q use the original paired roots.
  Use one set of random draws per trajectory for all arms
  as in the original experiment, with fresh signed refresh
  after the seed and on both forks.
* Check witness 3 at the seed and steps 27 and 28 using
  the independent six-field engine and GMP. Keep all 18
  corruption checks. Generate four connected blocks of
  396 mixed and 384 plain steps each, checking all three
  signed trajectories against the six-field reference at
  each boundary. Stop plain one step before the 1,537-step
  checkpoint to obtain twelve equal slices. Keep the full
  step count in the cost model. Save only the fourth block
  for timed replay, starting after 1,188 mixed or 1,152
  plain steps from the checked fork. Check restored inputs
  and endpoints bitwise, including O against V and Q
  against P on every replay.
* Require all twelve measured kernels to use zero stack,
  local bytes and spill traffic. Require native sm_75,
  cooperative launch, 40 SMs and two resident 512-thread
  blocks per SM for both ring multipliers, with at most
  64 registers and 32 KiB shared. Require the floor middle
  to sustain at least three blocks and both floor columns
  at least two. Check device figures against native compiler
  resources.

### Timing and prices

Use the [four-way design](gfn_warp_cross.md#controls-and-slot-assignment)
and record SM clock and temperature before each phase.
Warm up on rounds 0–13. Score rounds 14–16 and 17–19,
4,680 steps across 144 slices per arm. Each phase has
72 slices. Keep launch costs in the timers. No restarts
or moving windows based on clocks or results.

* Require drift between half means at most 2% of the first
  half rate per arm per phase and P/Q within 2% of the
  faster half mean per phase. Each direct comparison must
  save at least 1% overall, and win each phase, both halves
  per phase and both execution orders per phase. Require
  V to pass against P, Q and O. Require P vs Q and Q vs P
  to fail. Further require V to save at least 1% against
  F, the faster of P and Q per slice, both overall and
  on the bracketed subset. Require strict wins against
  F in both phases and halves and outside the bracket.
  Treat the samples as repeated workloads.
* Use the [joint exposure](gfn_joint_exposure.md) quotas,
  inventory assumptions, recovery, screening, proof, audit
  and verification. Follow the earlier conservative pricing
  procedure. Start with the slower paired rates. For each
  phase raise these to the highest F round mean if needed.
  For each alternative use at least its worst absolute
  round mean and the updated paired rate times the largest
  alternative/F ratio across half means and within-half
  peaks. Take the maximum draw and export fees including
  the prior floors. Require the V total to beat both the
  matched paired and O totals at both densities. Apply
  this first to shift four alone, then to the combined
  device envelopes. Also report comparisons to the two
  historical totals. Never multiply improvements from
  separate experiments.
* Independently audit the results and totals. Distinguish
  a measured device gain from a projection of total costs.
  No full candidate test or new prize claim in this trial.

## Before allocation

The [driver](gfn_ring_sustained_t4.py) builds the existing
paired comparison with a [connected timer](gfn_ring_segment.cuh)
and [three-slot kernel](gfn_ring_kernel.cuh). Initial and
prefix steps use the shared floor code for O and V. All
four subsequent reference blocks already use the ring
on V, in six 66/64-step slices per phase. Replay uses
twelve 33/32-step slices per phase. Swapping O and V in
the second image comparison checks them against one
another at both ends in addition to the two paired copies.
Verify 689 lines, 480 replay slices, 40 sensor readings
and 40 matched restores. Per device V has 3,072 internal
cooperative launches in the reference and 15,120 in replay.

Pin the 56 source files per point using SHA256 of their
sorted JSON digest map.

* Shift four `748b422f01c2d3b5dd1b9a6493314f1d930d3f7a5753eaf458c33771fe850085`.
  Prefix 0x1384FA3E. Mixed triples 197, 202, 196, 201.
* Shift one `0898a138c62897e070037896a4304576589ab8f06076242592727f7f7f1a254c`.
  Prefix 0x1113F088. Mixed triples 183, 208, 196, 197.

Integer interval and independent directed MPFR calculations
agree on all 3,197 bits at both points. The integrated
translation units passed Clang 22 host and sm_75 device
syntax with local CUDA declarations and a grid barrier
placeholder. A missing device min declaration in the
first temporary stub was added before the successful
rerun. Independent host launch recording passed 20
schedules, including both multipliers, two alternating
orders and lengths 1, 32, 33, 64 and 66. The recorder
also rejected an invalid multiplier and insufficient
occupancy. Use real cooperative groups on each T4.

The work window is 720 seconds per point including setup.
The supervisor renews a short watchdog lease and enforces
the free account checks throughout. Six earlier launches
suggest 463–587 s to receipt with this workload. Record
release and meter separately. No target testing.

Local M4 source and schedule checks used 1.22 CPU / 2.86
wall seconds. Stub checks used 1.26 / 1.55 and 5.12 /
11.68, peak 117,276,672 bytes. Independent Clang and
host recorder used 1.48 / 1.63 and 0.25 / 0.59, peak
98,566,144 bytes.

## Offline checks and interpretation before results

The [receipt checker](gfn_ring_sustained_replay.py) uses
the earlier signed proof and price routines. The 20
physical round indices determine the actual launch order.
Only after that check does the verifier label the last
six cycles 4 through 9 for the shared pricing code. The
two simulated 689-line runs passed. Per point 18 malformed
records, all twelve spill mutations, four half drifts
and four near-tie or null failures were rejected. These
fixture tests took 4.35 M4 CPU / 9.18 wall s, peak
79,134,720 bytes. A separate checker rejected 30 damaged
records, 96 resource faults and ten occupancy faults,
and reproduced the historical totals under both
densities. It used 3.44 CPU / 14.18 wall s, peak
27,541,504 bytes.

As a sensitivity only, report the additional uniform
phase-time margin needed to equal the faster historical
total and the time headroom against the slower historical
total. For fixed draw, export and other fees the cost is
affine under scaling both rates by the same positive factor.
The valuation choice and the slower retry phase remain in
the same order. If H is a historical price, C the new
price and A its primary and retry arithmetic component,
the rate multiplier reaching H is 1 + (H − C)/A. Negative
headroom means the arithmetic must become faster. Also
report the worst V and best F repetition for each fixed
phase and part, using the maximum and minimum over all
six rounds, and within each half. Preserve the original
decision rules.

## Shift four timing

Receipt `cfb64521e0dc4b78b0b6d2611cf66051`, report SHA256
`0c1ff9e70fca1b21fbf6b52cc628da7baa403d3b1cef3a238a72a39cb9fdb793`.
NVCC 13.0.88 and g++-13. The twelve monitored kernels
had zero stack frames, local memory or spills. Both ring
variants used 64 registers and two resident blocks per
SM. The common floor columns used 63 registers and two
blocks. Its middle used 80 registers and three blocks.
All prefix, reference, fault, restore and endpoint tests
passed. Each arm contributed 4,680 scored squares.

| Arm | Total ms | Mixed ms/step | Plain ms/step | Mixed drift | Plain drift |
| --- | ---: | ---: | ---: | ---: | ---: |
| O ordinary floor | 30,635.433168 | 6.550931 | 6.540982 | −0.078886% | −0.293115% |
| P paired | 32,944.838817 | 6.999705 | 7.080530 | −0.079340% | −0.142969% |
| V cooperative | 27,386.436268 | 5.865718 | 5.837452 | −0.144384% | 0.015298% |
| Q duplicate | 32,913.515537 | 7.070869 | 6.993546 | −0.375986% | −0.146929% |
| F slice minimum | 32,387.772080 | 6.885228 | 6.956801 | | |

V saved 5.001336 s or **15.442050%** against F on these
steps (1.182621×). The per-step pooled times were
5.851803 and 6.920464 ms. V won 144/144 slices, with
14.565716% saved inside the bracket and 16.302623% outside.
Mixed and plain savings were 14.807203% and 16.090000%.
All 24 fixed workloads remained wins when comparing each
worst V with its best observed paired run. This adverse
combination saved 12.170099%, or 12.621503% and 12.639075%
considering each half separately.

V saved 10.605356%, 16.871846% and 16.792734% against
O, P and Q respectively. The lowest saving across all
phase, half and order checks was 9.179172%. Neither
orientation of P vs Q passed, with −0.095168% and
0.095078% pooled savings. The largest half-mean gap was
1.245775%. The 28 warmup sensor readings spanned 345–615
MHz and 73–80 °C. Both scored halves recorded 77 °C at
all six phase starts, with SM clocks of 360–630 and
360–615 MHz. These are sampled values. The 2% stability
test compares rate means and the largest drift was
0.375986%.

### First cost check and release

The first matched [offline replay](gfn_ring_sustained_replay.py)
passed the timing and price criteria and qualified shift
one for a separate allocation. The conservative phase
rates in ms are O 6.904860120 / 6.769873160, P and Q
7.252794350 / 7.198244317, V 6.187878935 / 6.051375179.
The price for the paired engine uses F, with the prior
rates dominating. Draw and export charges are 23.203218
and 7.853344 ms. Independent arithmetic reproduced the
rates and both full costs.

| Density | V projected T4-years | Saved vs paired | Saved vs earlier | Saved vs O |
| --- | ---: | ---: | ---: | ---: |
| 1 | 107,984.573152 | 17,923.402763 | 4,369.049765 | 11,955.079375 |
| .99 | 109,057.574137 | 18,105.870152 | 4,413.355993 | 12,076.338773 |

Nominally the arithmetic is 102,864.779689 T4-years within
the first projected total. The savings are 14.235320%
vs paired (1.165981×) and 3.888659% vs earlier (1.040460×).
The arithmetic could cost an additional 4.247372% before
reaching the earlier total at the fixed fees. This is a
single-input sensitivity before combining both envelopes.

Compilation took 23.658 s and the device trial 578.517 s.
Report received at 630.214 s after setup and transfer.
All 104 account checks were within allowance, peak 1.32
CU/hour. The controller stopped the assignment. The
account continued to show usage after the endpoint was
gone. Reconciliation under the original lock verified the
pinned archive, receipt hash, session identity, meter
history and endpoint absence. It confirmed idle at
872.481 s, 0.319910 CU elapsed equivalent inclusive of
meter lag, zero metered CU. A fresh check confirmed idle
before the second assignment.

Controller 96.98 CPU / 712.46 wall seconds on the M4,
peak 105,938,944 bytes. Release reconciliation 2.74 /
160.40, peak 121,487,360 bytes. Initial read 1.48 / 1.95,
closed replay 3.28 / 3.80, headroom check 3.35 / 4.03,
independent timing and price replay 0.25 / 0.59, each
below 83 MB peak.

## Additional price stress chosen before seeing shift one

The shift-four trial passed even under the slowest V and
fastest paired repetitions for each fixed workload. As a
sensitivity on the combined results, price that adverse
choice. For a fixed phase, input and part, choose the
slowest V time out of all six scored visits and the fastest
F time out of those visits. Sum these times separately
across all twelve parts and use their ratio to rescale
the matched paired phase rate. Use the largest rescaled
rate across inputs, the absolute mean of the slowest V
visits per input or the original combined V rate, whichever
is higher. Keep all original fees, caps and incident
assumptions. Report the stressed totals even if a device
fails. This measures sensitivity to the variation in the
observed visits. Keep the predeclared primary
decision and both historical baselines.

## What the inputs establish

Both moduli have \(N=B^{2^{23}}+1\). The exact length and
[order certificate](gfn_order_remainders.md#a-deterministic-order-bound)
parameters are as follows.

| Shift | B | Decimal digits | Bits | Omitted product | Retained primes | W bits | V bits in order proof |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 893,218,207,024 | 100,251,899 | 333,029,598 | 11 | 5 | 198 | 165 |
| 1 | 851,333,918,498 | 100,076,932 | 332,448,372 | 1 | 6 | 242 | 209 |

For an independent length check start with equal bounds B
and exponent offset zero. Square both bounds and double the
offset 23 times. After each square keep the top 48 decimal
digits of the upper bound, rounding lower down and upper
up by the same power of ten and adding its exponent to the
offset. Repeat using 160 leading binary digits. At the end
the lower and the upper plus one have the same respective
length, covering the final addition. These checks and the
two prefix divisors took 1.33 CPU / 1.78 wall s, peak
70,369,280 bytes.

Write \(M=N-1\) and take the original selected prime
powers \(w_r\), product \(W\), and \(V=\prod(w_r/r)\)
in the order proof. The odd omitted product \(d_0\)
satisfies \(d_0^{256}V<2^{512s}\) at each shift \(s\).
Thus \(d_0^{2^{23}}V<2^{2s\cdot 2^{23}}\), and
\(2^{4s}<B\) gives the second size constraint. Both
moduli are 5 modulo 12. A complete calculation needs
\(H=3^{M/(2W)}\bmod N\), \(H^W=-1\), and every
\(H^{W/w_r}\ne -1\) modulo N. The deterministic
argument can then exclude both possible composite cases.
The cooperative boundary implements the same map on
the signed input, so the order test is identical.

The mixed phase checks the beginning of that exponent.
The separate plain trajectory exercises repeated squares
with unit multipliers from the verified fork, emulating
the long zero suffix. Each timed round replays one
checked block. Neither full exponent nor its side
conditions was evaluated on a target modulus.

The [EFF award listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
both returned HTTP 200 on December 21. The listing
includes $150,000 for first discovery of a prime with
at least 100 million decimal digits. A claim requires
a specific integer, the UTC time of its first deterministic
proof, reproducible public methods, source code and
hardware details, and a citation and abstract from an
already published paper in an eligible refereed journal.
The benchmark establishes performance only.

## Shift one replication

Receipt `0c386b95c9004fcab689690c705d7445`, report SHA256
`b1e53182f4cd126ae1f2549b0d75461ddbff349a5b8f01eeccdd10b3643dd107`.
This allocation began after the first closed. Distinct
assignment and notebook IDs, the shift-one source pin,
reversed schedule, GMP, six-field, mutation and endpoint
checks all passed. NVCC 13.0.88 and g++-13 produced the
same twelve resource rows as shift four, with no local
storage, stack frames or spills in those kernels.

| Arm | Total ms | Mixed ms/step | Plain ms/step | Mixed drift | Plain drift |
| --- | ---: | ---: | ---: | ---: | ---: |
| O ordinary floor | 24,865.074594 | 5.311895 | 5.314241 | −1.384876% | −1.568015% |
| P paired | 26,565.248759 | 5.718990 | 5.632347 | −1.357886% | −1.355611% |
| V cooperative | 23,397.951783 | 5.002836 | 4.996187 | −1.017584% | −0.815158% |
| Q duplicate | 26,521.896528 | 5.640803 | 5.694162 | −1.526135% | −1.389103% |
| F slice minimum | 26,108.083922 | 5.622939 | 5.532977 | | |

V won 144/144 slices against F. It used 4.999562 ms/step
against 5.578650 ms/step, **10.380433% saved** (1.115828×).
The bracketed and outside savings were 9.713158% and
11.036840%. Mixed and plain saved 11.028106% and 9.701660%.
V beat O by 5.900335%, P by 11.922708% and Q by 11.778738%.
The weakest V relative subgroup saved 4.285187%. Comparing
the slowest of six V visits against the fastest paired
visit gave 24/24 wins with 6.315648% saved, or 7.384497%
and 7.431038% by half.

The two null orientations saved −0.163458% and 0.163192%.
The largest control gap was 1.473304% and the largest
half drift 1.568015%. Warmup readings spanned 465–825 MHz
and 54–71 °C. The two scored halves recorded 450–735 and
465–735 MHz and 71–72 and 72 °C respectively.

Build 22.859 s, trial 471.007 s, received at 507.068 s.
107 checks, peak 1.32 CU/hour. Release reconciliation under
the same lock verified the digest and idle state at
580.861 s. Elapsed equivalent 0.212982 CU, zero metered.
A fresh account reading showed zero assignments, zero
balance and zero hourly rate.

## Combined cost at matched discovery odds

**Both device tests and both cost gates passed.** Across
the two allocations, 9,360 scored steps per implementation
took 50.784388 s on V and 58.495856 s on F. This pooled
13.182930% timing saving is descriptive. Pricing uses the
worst phase transfers, so it depends on the weaker of the
two measurements. The shift-one comparison sets both V
phase rates. Draw and export fees are 23.203218 and
7.853344 ms respectively.

| Engine or historical reference | Mixed ms | Plain ms | Nominal T4-years | .99 density T4-years |
| --- | ---: | ---: | ---: | ---: |
| Earlier paired | 6.450033048 | 6.313053088 | 112,353.622917 | 113,470.930130 |
| Slower paired and matched F | 7.252794350 | 7.198244317 | 125,907.975915 | 127,163.444289 |
| O ordinary floor | 6.904860120 | 6.918815385 | 120,264.268937 | 121,462.902701 |
| V cooperative | 6.480088699 | 6.519932732 | **113,261.546648** | **114,389.054316** |
| V adverse repetition sensitivity | 6.779310825 | 6.759529346 | 118,087.884346 | 119,264.335663 |

The matched reduction is **12,646.429267 T4-years** or
10.044184% (1.111657×) nominally, 12,774.389973 or
10.045646% (1.111675×) at .99 density. The corresponding
savings vs O are 7,002.722289 and 7,073.848385 T4-years
(5.822779% and 5.823876%). The adverse scenario still
saves 6.210958% and 6.211776% against the matched control.
The earlier historical estimate is lower than V by
907.923731 T4-years nominally (V costs 0.808095% more)
and by 918.124186 (0.809127% more) at .99 density.

| V cost component or assumption | Nominal | .99 density |
| --- | ---: | ---: |
| Intended deep positions | 1,654,046 | 1,670,831 |
| Initial jobs | 1,570,382 | 1,586,320 |
| Retry starts | 3,128,327 | 3,160,000 |
| Discovery and proof probability | .500088250031 | .500088407582 |
| Initial T4-years | 110,010.400555 | 111,125.978038 |
| Retry T4-years | 1,178.338532 | 1,190.268716 |
| Fixed T4-years | 119.125625 | 119.125625 |
| Screening and three extra days | 1,953.681937 | 1,953.681937 |

Use the [joint schedule](gfn_joint_exposure.md), including
screening, width and valuation choices, the retry premium,
proof, audit and independent verification. Since V is
slower on plain at these rates, the valuation bound and
retry price take the plain-expensive branch. There are
3,271,642 measured 44-bit survivors. Deeper supply, prime
density, incident behavior and extrapolation to full runs
remain modeled. No measured candidate enrichment. This
supports a lower matched price while retaining the lower
historical benchmark for future comparisons.

### Next measurable target

The combined arithmetic could cost 11.694308% more before
reaching the slower historical total at nominal density.
It needs a further uniform **0.839568%** reduction to
equal the earlier nominal total and **0.840478%** for
the earlier .99 total. Solve with the arithmetic share
of the total, since the other charges remain fixed.
Repricing at both scale factors reproduced the respective
reference totals to within 10⁻⁴⁰ T4-year.

At shift one's observed phase means, 0.840478% would
require about 43.36 µs per replaced mixed boundary or
43.35 µs per plain boundary after allowing one ordinary
final carry per slice. The [row-local bank mapping](gfn_ring_banks.md)
removes 1,642,496 modeled wavefronts. At 450–735 MHz
with one wavefront per SM cycle and 40 SMs, the required
change corresponds to 47.5–77.6% of its service-time
equivalent. This comparison makes an occupancy and
correctness probe of the row layout worthwhile. The
machine can overlap these operations with other work.
Native timing must decide whether it clears the gap.

## Reproduction and checks

Use the [probe environment](gfn_ring_probe.md#resources-and-reproduction)
and the two local receipt archives. From the project root
run the [offline replay](gfn_ring_sustained_replay.py).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_sustained_replay.py cfb64521e0dc4b78b0b6d2611cf66051 --replication 0c386b95c9004fcab689690c705d7445
~~~

The verifier regenerates every source, independently
encloses the exponent prefixes, checks the 689 records
per device, and requires each assignment to close at
zero balance. Both reports agree with the independent
timing, pricing and release audit. A separate exact
calculation reproduced the two threshold crossings with
arithmetic charges of 108,141.753185 and 109,238.348073
T4-years. All 211 meter checks passed. Combined elapsed
equivalent including release lag 0.532892 CU. Total
metered zero.

The shift-one M4 controller used 73.90 CPU / 579.38 wall
seconds, peak 121,389,056 bytes. Reconciliation used 1.60 /
3.04, peak 121,815,040 bytes. Preliminary read 0.88 / 1.03.
The final two-run replay used 5.81 / 9.45, peak 82,100,224
bytes. A repeat-input stress control cost 3.90 / 5.93.
Additional independent checks used 0.16, 0.40, 0.19
and 0.60 CPU seconds, peak 28,819,456 bytes. Initial
availability checks saw a busy account and the first
launch waited for idle. The final account check took
1.65 CPU / 3.23 wall seconds.
