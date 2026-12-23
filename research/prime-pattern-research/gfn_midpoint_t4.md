# Compact carry with paired midpoint draws on a T4

## Decision before allocation · December 21, 2026

Measure one combined change to the [cooperative square](gfn_ring_sustained.md).
The [signed slope](gfn_ring_arithmetic.md) fits one register and passes to the
next lane without an extra block barrier. The [midpoint proof](gfn_midpoint_guard.md)
permits this arithmetic through the last carry and halves the seed input.
Extra decode instructions, register pressure or unchanged transform cost
could absorb the savings. At the [protected cadence](gfn_ring_materialization.md)
a uniform 0.840119% nominal / 0.841030% reduced-density arithmetic gain
would close the old gap at fixed fees. This is a sensitivity calculation.
Use the full price comparison for any claim of an improved estimate.

### Four arms

* O is the original cooperative square. P and Q are duplicate paired controls.
  V uses the 32-bit warp exchange for the interior, the compact carry for
  the final step and a packed lookup for both. Apply the same 13-bit
  midpoint thresholds in all four arms.
* Draw fresh uniform 16-bit words for the first half of the indices
  after freezing the seed and again for each of the two step-28 forks.
  Expand by reversing bytes for the second half and centering each word
  in its bin of eight. Upload 2 MiB of seeds for V and 4 MiB of thresholds
  for the controls and all refreshes. Charge generation, CPU expansion
  and both transfers to all arms. The START field reports the expanded
  size. Check all 2,097,152 packed lookups on device against the expanded
  table after each upload outside the arithmetic timers.
* Keep the ordinary seed and prefix implementation, witness 3, GMP checks,
  six-field reference and 18 damage controls. Require valid exports from
  O, P and V on four connected blocks per phase of 396 mixed or 384 plain
  squares. At block four, split each pair of cooperative setup slices
  at exactly the replay boundaries. Check each engine against its own
  bitwise snapshot, with Q against P. Different signed representations
  of a common residue are permitted between O and V.
* Check all 16 monitored kernels on a 40-SM cooperative sm_75 device.
  Require zero stack, local storage and spills, compiler and device
  resource agreement, two resident 512-thread blocks for both ring
  implementations, at least two blocks for the floor columns and
  compact carry and at least three for the floor middle. Compact carry
  uses 12 KiB of shared memory.

### Decision and pricing

Use the [fixed schedule and price gates](gfn_ring_sustained.md#timing-and-prices)
and [joint exposure assumptions](gfn_joint_exposure.md). Run rounds
0–13 to warm up. Score 14–16 and 17–19 as separate halves. Retain
144 slices and 4,680 steps per arm. Check 693 lines including 40 sensors
and all 480 four-way replay slices. Require at most 2% half drift and
paired gaps, at least 1% pooled savings vs P, Q and O with positive
phase, half and order comparisons, and false null wins in neither
direction. Require a gain of at least 1% against the per-slice faster
paired control both overall and when bracketed, with strict wins
outside the bracket, in each phase and in each phase half. Additionally
require a saving greater than 0.841% against O in each phase.

Carry the conservative rate envelope, maximum draw and export fees,
quota, screening, retries, recovery, proof and independent verification
through both densities. Require V to beat both paired and O totals.
Report historical prices separately. Use one supervised idle zero-balance
free T4 for shift four. Only a device and cost pass qualifies for one
separate shift-one replication. Require the second device gates and
combined cost gates before taking credit. Keep failed trials and fixed
windows. Verify release and meter on every allocation. Each supervised
work window is 720 seconds including preparation.

### Source pins and reproduction

The [driver](gfn_midpoint_t4.py) generated 61 files per point.
SHA-256 of sorted JSON source digests before the first allocation follows.

* Four `bd95ebf9137074d5b978f9fbc0d6d8aba2e403ea3ae82139d53054a292cb5c6b`
* One `432273d2c806f71028865cc9bd4d94fd18514c689229359eae3a9495cc4963d8`

Clang 22 host and sm_75 device syntax passed with temporary CUDA
declarations and a grid barrier stub. Independent directed rounding
agreed on all 3,197 schedule bits at both points. The checks used
4.67 M4 CPU / 5.55 wall seconds and 117,899,264 bytes peak RSS.
Use the [same Python environment](gfn_ring_materialization.md#offline-reproduction)
with the driver and `--point four --status` for a meter check and
`--point four --run` for a single supervised trial. The
[offline verifier](gfn_midpoint_replay.py) takes the first receipt ID
and an optional `--replication` ID.

## Offline verification and position diagnostic before receipt

The [compiled replay](gfn_midpoint_shuffle.md) exercised both generated
headers. Across 304 paired tests, all 4,752 steps, 1,488 redraws and
2,976 exports passed integer comparisons. Eight unequal exit images
represented the same residues. Two communication models agreed on
all 2,758,272 modified field words. The full-width host decoder
matched all 2,097,152 draws. This used 25.67 M4 CPU / 30.69 wall seconds,
peak RSS 144,130,048 bytes.

Both synthetic 693-line replays passed. At each point the verifier
rejected 64 corrupted kernel records, nine occupancy failures and four
malformed schedules, and checked seven threshold cases including equality
at 0.841% and 1%. This took 3.82 M4 CPU / 4.15 wall seconds, peak RSS
84,836,352 bytes. An independent audit checked the pins and fork wiring,
tested 14 synthetic controls and reproduced both historical receipts'
regular and stressed prices to six decimals in 1.05 CPU / 1.16 wall seconds.

For a diagnostic on O vs V, use both four-round windows 14–17 and
16–19. For each phase and window every part appears exactly once with
O in each of the four execution positions, and likewise for V.
For each position compare the total time of those 12 V slices to
the corresponding 12 O slices. Also compare each part across its
four visits, allowing the round to vary while balancing the position.
Report the full range and sign counts. The two windows overlap.
This checks position sensitivity without changing the timing decision
or adding independent samples.

## Shift four on a free T4

Attempt `b1be58b0d5fc4362846882428d6724fb`, report SHA-256
`65b57059d42e5c4550be1e3509a4e5756ff0a608aa73ebe9207a6b68d09ac4e0`.
The input `893218207024^(2^23)+1` has
[100,251,899 decimal digits](gfn_ring_sustained.md#what-the-inputs-establish).
The witness prefix and four connected reference blocks passed,
including 18 damage controls, full decode comparisons and all replay
checks. Only a prefix and modeled suffix work were exercised. Neither
trajectory establishes a primality label.

Both compact ring multipliers used 64 registers and 32 KiB shared
per block with two resident blocks per SM. Both compact final carries
used 95 registers and 12 KiB, with two resident blocks vs four for
the original final carry. The arithmetic and timing comparison covers
the combined intervention. Attributing the change to one component
would require a different experiment.

### Execution position

For each phase, positive percentages favor V. The final columns
compare the 12 fixed parts within each four-round window.

| Phase | Rounds | First slot | Second | Third | Fourth | Part wins | Part range % |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Mixed | 14–17 | +0.458521% | −0.337921% | −0.390581% | −0.176726% | 3/12 | −0.917098 to +1.741085 |
| Mixed | 16–19 | +0.290779% | −0.327564% | +0.025334% | −0.345438% | 5/12 | −0.569270 to +1.353616 |
| Plain | 14–17 | −0.383103% | −0.267778% | −0.041418% | −0.751169% | 2/12 | −1.251510 to +0.293229 |
| Plain | 16–19 | −0.231664% | −0.446592% | +0.237091% | −0.605486% | 2/12 | −0.923602 to +0.103222 |

Four of 16 position comparisons favored V. The best was +0.458521%.
An additional retrospective check grouped each part with its next
visit in rounds 14/15, 16/17 and 18/19. Each pair reverses the
relative order. V won 21/72 with median saving −0.262395%.
Time-weighted savings for the three round pairs were −0.321647%,
−0.147435% and −0.213653%. Pooling all six rounds by execution
position gave −0.033898%, −0.338564%, −0.101030% and −0.425393%.
The first diagnostic pooling step used equal phase weights. The
reported pooled values use 33 mixed and 32 plain steps as specified
in the independent comparison. Per-phase results agree under either
weighting.

### Measured times and decision

All 693 records, 61 source hashes and 16 native resource checks
passed after release. All 18 corruption controls detected damage.
Clocks at the scored phase starts ranged from 450 to 720 MHz and
temperatures from 76 to 77 °C. The largest half drift was 0.689782%
and the largest paired half gap 0.256576%. Neither P against Q nor
Q against P met the win criteria.

| Arm | 4,680 steps in ms | Mixed ms/step | Plain ms/step |
| --- | ---: | ---: | ---: |
| O original ring | 23,352.268390 | 4.998558 | 4.980770 |
| P paired | 26,640.655229 | 5.701745 | 5.682859 |
| V compact ring | 23,405.420455 | 5.008144 | 4.993954 |
| Q duplicate | 26,668.599518 | 5.706044 | 5.690555 |
| F per-slice paired minimum | 26,164.927594 | 5.606050 | 5.575067 |

V saved 10.546588% vs F with 144/144 wins. Against O, V took
**0.227610% longer**, winning 60/144. Mixed and plain savings
were −0.191769% and −0.264702%. For V before O they were −4.203211%
and −4.153717%. For V after O they were +3.662403% and +3.478861%.
The order effect and the position checks make the pooled difference
a poor estimate of a universal slowdown. It failed the speedup test.
Retire this combination from the timing queue. Skip shift one.

### Conditional cost at the same discovery odds

Observed generation plus refresh and export maxima were 8.637880
and 4.404685 ms. The earlier floors of 23.203218 and 7.853344 ms
apply. Conservative mixed and plain ms per step were 6.478649821 /
6.452154354 for O, 7.252794350 / 7.198244317 for paired and
6.496418332 / 6.484341998 for V. The independent audit reproduced
the following T4-year totals.

| Density | Earlier | Paired | O | V | V stressed by adverse repetitions |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 112,353.622917 | 125,907.975915 | 113,061.885878 | 113,388.259892 | 117,252.039824 |
| .99 | 113,470.930130 | 127,163.444289 | 114,187.307673 | 114,517.113290 | 118,419.810115 |

Nominal V saves 9.943545% (1.110415×) vs paired and costs
326.374014 T4-years more than O. It costs 1,034.636975 more
than the earlier estimate and 126.713244 more than the prior
two-point cooperative projection. The .99 excesses are 329.805617,
1,046.183160 and 128.058974 T4-years respectively. The forecast
retains the earlier historical and replicated cooperative prices.

Nominal V covers 1,570,382 initial jobs, 3,128,327 retry starts
and .500088250031 modeled probability of discovery and proof.
Initial jobs cost 110,139.680239 years, retries 1,175.772091,
fixed charges 119.125625 and screening plus three days 1,953.681937.
The [joint model](gfn_joint_exposure.md) includes the proof and
independent replay. The 44-bit survivor inventory is measured.
The deeper inventory, density, incidents and extrapolation to
complete candidates remain assumptions.

### Release and reproduction

Build 25.756 s, trial 481.879 s, report received after 518.748 s.
All 131 account checks passed at zero balance, peak rate 1.32 CU/h.
The assignment disappeared before the usage display cleared. The
standard controller timed out waiting for idle. Release reconciliation
under the same lock verified the attempt, source, meter history,
endpoint and receipt digest. Closure came at 720.448 s from the start,
including meter lag. Elapsed equivalent 0.264164 CU, metered zero.
A fresh check returned zero assignments and 0 CU/h.

Run the [verifier](gfn_midpoint_replay.py) with the [offline environment](gfn_ring_materialization.md#offline-reproduction)
and the shift-four receipt above. The arithmetic result is PASS MIDPOINT.
The device, cost and replication verdicts are false.

The low-priority M4 controller used 64.19 CPU / 590.17 wall seconds,
peak RSS 122,273,792 bytes. Release reconciliation used 1.97 / 131.19,
peak 121,864,192 bytes. Receipt replay used 2.91 / 3.11, peak
82,706,432 bytes. The final meter check used 1.04 / 1.65. Position
and receipt inspections used under one CPU second. The independent
timing and order checks used .18 CPU / .33 wall seconds.
