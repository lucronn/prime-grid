# Two scratch slots versus three on a T4

## Protocol before allocation · December 21, 2026

The [full-width host test](gfn_ring_duplex.md#lifetime-and-correctness)
found that the inverse could overwrite the just-read forward input
without another grid barrier. Test whether pairing two half blocks
reduces elapsed time at the existing cadence. The modeled traffic
difference is sensitive to issue order. At 4 MiB, 1.375 to 86.625 MiB
of avoided traffic per internal boundary could be hidden by useful
computation, synchronization waits or increased resource pressure.

Use the [sustained timing procedure](gfn_ring_sustained.md#timing-and-prices)
and the [two-ring setup schedule](gfn_midpoint_t4.md#four-arms).
O uses the original 76×512 three-slot ring. V uses the 38×1,024 two-slot
ring. P and Q are duplicate paired controls. O and V use the same
draws, signed arithmetic, root tables, middle and ordinary exits.
O uses the full shared allocation. V addresses the first two slots.
The benchmark measures time with identical starting addresses.
The smaller scratch requirement applies to a standalone V run.

Require the GMP and six-field checks, 18 damage controls, four
connected setup blocks per phase and exact O=V and P=Q snapshot
comparisons at the start and end of every replay. Use the original
six 66/64-step setup slices per block, splitting the fourth block into
twelve 33/32-step slices at the replay boundaries. Record all 40
sensors, 480 replay slices and 40 matches in 691 lines. Check all
14 kernels for zero spills, stack and local storage. Use the original
occupancy checks and require both V kernels to pass the 65,536-byte
dynamic shared memory opt-in with zero static shared, at most 64
registers, and one resident block per SM on a cooperative 40-SM T4.
Check native compiler data against the device resource rows.

Warm up with rounds 0–13 and score 14–16 and 17–19, 144 slices and
4,680 steps per arm. Retain the 2% drift and paired-gap limits.
Require at least 1% pooled savings against O, P and Q, positive
savings in both phases, halves per phase and execution orders per
phase, and neither paired control to pass against the other.
Require more than 0.841% saved against O in each phase. Against F,
the faster paired control per slice, require at least 1% overall and
when bracketed, and positive savings outside the bracket, for each
phase and each phase half. Report [position-balanced diagnostics](gfn_midpoint_t4.md#offline-verification-and-position-diagnostic-before-receipt)
using overlapping four-round windows 14–17 and 16–19. The windows
are diagnostic only. Retain the original gates and failed timings.

Price maximum phase transfers and fees at both densities using the
[joint quota](gfn_joint_exposure.md), including screening, retry,
recovery, proof and independent replay. Require V to beat the matched O
and paired totals. Report the faster historical projection separately.
Test shift four on one supervised free T4 at zero balance. Require
device and cost passes before testing shift one on a separate assignment
with reversed order. Require device passes and combined cost passes
before crediting a gain. Verify the source, report, meter and release
for each assignment. Use 720 seconds of supervised work per point
including setup. Only retry startup or compilation failures after
verified release and a documented correction.

## Source pins

The [driver](gfn_ring_duplex_t4.py) generated 59 files per point.
The two baseline manifests matched the original [sustained receipts](gfn_ring_sustained.md#before-allocation).
The new sorted JSON maps of SHA-256 source hashes have these digests.

* Four `9826ed390df878530b3ed48e32c0434ba394ba275d3dff7bd3c369bfb4aee269`
* One `509366cfd92743e18b7dee84626ffc7810a62bcf53298a92849c852d0fed6b3c`

Both packages fit the supervisor and the two exponent headers resolved.
Package checks used 1.08 M4 CPU / 1.27 wall seconds, peak RSS 77,676,544
bytes. The initial account meter read zero balance, zero assignments
and 0 CU/h.

The [host dispatch recorder](gfn_ring_duplex_dispatch.py) passed both
points with the actual attribute and occupancy code against a simulated
device, both combined kernels under Clang CUDA declarations, 48 direct
schedules, four invalid multipliers, the eight setup blocks and 40
replays per point. Six damaged launches or schedules were detected per
point in the first run, 5.43 CPU / 8.70 wall seconds, peak 98,762,752
bytes. A separate reassembly checked all 3,197 schedule bits against
directed rounding at each point in 1.08 CPU / 1.16 wall seconds.
The [offline verifier](gfn_ring_duplex_replay.py) passed synthetic
691-line fixtures for both points and 64 controls, including the
0.841% ties, kernel resource damage and assignment reuse. This used
4.20 CPU / 4.82 wall seconds, peak 82,739,200 bytes.

A final host dispatch pass added missing opt-in and incorrect
occupancy-byte controls, bringing the number of rejected mutations
to eight per point. It passed in 6.99 CPU / 9.08 wall seconds.
Including the initial pass and two baseline inspections the recorder
used 14.89 CPU / 20.69 wall seconds. The signed comparison diagnostics
reproduced all 16 position results from the earlier midpoint report
and checked reversed assignment on the archived shift-one run (.85
CPU / 1.02 wall seconds). Both source pins were independently checked.

## Native result

The shift-four run on input `893218207024^(2^23)+1` used the
[100,251,899-digit shape](gfn_ring_sustained.md#what-the-inputs-establish).
It exercised an exponent prefix and repeated workloads. NVCC 13.0.88
and g++-13 compiled both pipelines. Device and compiler agreed on
64 registers for all four cooperative kernels and zero stack, local
or spill bytes for all 14 monitored kernels. The three-slot pipeline
used 32 KiB static shared memory and two blocks per SM. The two-slot
pipeline used 64 KiB dynamic shared and one block per SM. The
occupancy limit allowed all 38 blocks to reside concurrently.

All 691 records passed the arithmetic, corruption, sensor, reference
and replay checks. The 40 restored starts and finishes matched
bitwise. During scored phase starts, temperatures were 77 °C and
SM clocks ranged from 405 to 780 MHz. The largest half drift was
.369504% and the largest duplicate-control gap was .319073%.
Both duplicate win tests failed, as required.

| Arm | 4,680 steps in ms | Mixed ms/step | Plain ms/step |
| --- | ---: | ---: | ---: |
| O original | 24,474.669138 | 5.247542 | 5.211159 |
| P paired | 28,538.025829 | 6.094418 | 6.101427 |
| V two slots | 24,570.622906 | 5.242158 | 5.258357 |
| Q duplicate | 28,554.900528 | 6.113579 | 6.088992 |
| F faster paired per slice | 27,959.460647 | 5.977697 | 5.970683 |

**Reject the two-slot change.** V took .392053% longer than O.
It won 70/144 slices. The difference amounts to 21.154 µs of extra
time per internal boundary if attributed entirely to that change.
Mixed saved .102589% and plain lost .905715%, missing both phase
hurdles. V won 144/144 against F and saved 12.120540% there. The
original schedule also substantially outperformed F. The direct
comparison with O decides whether to replace it.

### Position check

With V before O, mixed and plain savings were −4.096870% and
−4.895603%. With V after O they were +4.109986% and +2.912634%.
The slot-balanced checks compared the same 12 parts at each
position. The plain deficit persisted for every part in both
overlapping windows.

| Phase | Rounds | First % | Second % | Third % | Fourth % | Part wins |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Mixed | 14–17 | +1.050405 | +.530499 | −1.436598 | +.686281 | 7/12 |
| Mixed | 16–19 | +1.184327 | +.664834 | −1.365872 | +.446579 | 9/12 |
| Plain | 14–17 | −.486884 | −.293196 | −2.861438 | −.479633 | 0/12 |
| Plain | 16–19 | −.467424 | −.329267 | −2.844351 | −.075651 | 0/12 |

Elapsed time includes all synchronization, occupancy and cache
effects. Their individual contributions were unobserved. The test
gives no direct estimate of cache hit rates or traffic avoided.

## Cost at matched odds

The draw plus refresh maximum was 14.046395 ms and the export
maximum 4.291285 ms. The earlier 23.203218 and 7.853344 ms fee
floors apply. The conservative mixed/plain envelope in ms per step
is 6.376442221 / 6.326548162 for O, 6.374478866 / 6.367006179 for V
and 7.252794350 / 7.198244317 for paired. Mixed is the more
expensive phase on both cooperative arms under this one-point
envelope. Charge the mixed retry rate and corresponding valuation
bound. Independent raw-slice and expanded cost calculations agreed.

| Modeled T4-years | Nominal | .99 density |
| --- | ---: | ---: |
| Earlier historical | 112,353.622917 | 113,470.930130 |
| Matched paired | 125,907.975915 | 127,163.444289 |
| Original ring on this assignment | 111,309.139719 | 112,416.588155 |
| Two slots on this assignment | 111,365.192910 | 112,473.567481 |
| Two slots, adverse repetitions | 115,603.623473 | 116,755.002580 |

**Both matched cost tests failed.** V added 56.053192 and 56.979326
T4-years relative to O, respectively .050358% and .050686% more
(.999497× and .999493×). The nominal 11.550327% saving versus
paired (1.130586×) includes the original ring's benefit. Both
cooperative arms on this assignment price below the historical
reference. The matched control achieved the larger reduction.
Retain the [historical and two-device cooperative estimates](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
and retire this two-slot configuration without a shift-one run.

The nominal V cost includes 108,129.922143 initial, 1,162.463206
retry, 119.125625 fixed and 1,953.681937 screening and extra-day
T4-years. The plans allow 1,570,382 / 1,586,320 initial jobs and
3,128,327 / 3,160,000 retry starts. Modeled discovery and proof
probability is .500088250031 / .500088407582, including proof
and independent replay. There are 3,271,642 measured 44-bit
survivors. Density, deeper supply, incidents and extrapolation
to full runs remain assumptions.

The [adverse repetition calculation](gfn_ring_sustained.md#additional-price-stress-chosen-before-seeing-shift-one)
uses the ratio of the two time sums over the twelve parts. It
gave 6.628454345 / 6.623236970 ms in the two phases. A separate
audit initially used the maximum individual ratio across parts.
Recomputing from raw sums of 2,139.4073382 / 2,340.9200166 ms
mixed and 2,083.2563200 / 2,264.1176864 ms plain reproduced
the table. The primary result was the same in both audits.

## Receipt and release

Attempt `ccd7e81a389646ad89fee3a066a2241f`, report SHA-256
`1f893534c8ef0650e6bd5c7cd4c34eb687454f0e214005b723a5f93244f89487`.
Build 25.406 s, trial 519.241 s, receipt 556.295 s after start.
The controller requested release and timed out waiting for the
usage display. The assignment had disappeared from the live list.
The recovery check verified the original attempt, source, report hash,
141 meter checks and endpoint under the same lock before resuming release.
Closure was confirmed at 690.526 s after start. A fresh meter read
zero balance, zero assignments and 0 CU/h. Peak reported rate
1.32 CU/h, elapsed equivalent .253193 CU, **zero metered CU**.

Controller 57.04 M4 CPU / 627.57 wall seconds, peak RSS
121,716,736 bytes. Release reconciliation took 1.53 CPU /
60.92 wall seconds. Preliminary and closed replays used .77
and 2.37 CPU seconds. The independent timing and cost audit
used 4.84 CPU seconds including the stress recheck.

Replay from the saved receipt offline with the cached environment.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_duplex_replay.py ccd7e81a389646ad89fee3a066a2241f
~~~

The [other local schedule](gfn_ring_stream.md#local-kernel-result)
changes the placement of carry work and binds a column to every
multiprocessor. Its timing remains an open experiment.
