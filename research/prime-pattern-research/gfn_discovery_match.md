# Sustained parity and incumbent comparison

## Protocol before the first allocation · December 21, 2026

The [parity design](gfn_discovery_parity_chain.md) has a larger
primary quota than the [incumbent](gfn_discovery_survival.md#joint-support-and-revised-50-price).
Measure whether its arithmetic saves enough time to cover the extra
jobs, screening, checking and recovery. Keep a single supervised free
T4 allocation within 720 seconds including setup. Require a zero
balance and an idle account before starting, the worker watchdog,
meter checks, release and a reconciled receipt. The first run uses
shift four. A pass qualifies the design for independent replication.

The [driver](gfn_discovery_match_t4.py) checks both earlier source
manifests before generating 77 files. The [receipt reader](gfn_discovery_match_receipt.py)
pins each combined manifest. The two CUDA units have separate
transforms, root types, pipelines and oriented prime tables. V is
the cooperative incumbent. P and Q duplicate its paired control.
R is the cooperative parity design. During setup the original
octet also runs and its endpoints are checked against V.

### Correctness and comparable work

* Keep V's six-field and GMP checks, 18 damage probes and fourth
  block snapshots. Each replay checks V against both saved octet
  and V images and P and Q against the paired image at each end.
* Check R's standalone and cooperative dense oracles, the two
  distinct wrap outcomes at draws 1212 and 1220, seven damage
  probes and the 28-step prefix. For each draw table the
  [host check](gfn_discovery_match_warm.h) recovers signed digits
  from six fields, verifies all eleven fields and parity, then
  canonicalizes the negacyclic carry. It checks both 20 MiB halves
  of the serialized digits against the [direct integer power](gfn_discovery_plane_capacity.md#a-required-input-after-28-warmup-steps)
  \(3^{\mathtt{0x15E064A8}}/484\bmod(C^{2097152}+1)\).
* R uses its first 396 mixed and 384 plain steps from the warmed
  state. The mixed steps have 200 triples. V, P and Q use their
  fourth block with 201 triples at shift four and 197 at shift one.
  The two candidate families have different bases and trajectories.
  The plain block measures the cost of a sequence of squares.
  The same saved blocks repeat throughout the timing. A standalone
  R run generates each reference endpoint using the same arithmetic
  and a separate launch path. Check every restored start and finish
  over 23,068,672 signed words and 2,097,152 parity bytes. Across
  the twelve slices, the active parity owner advances on every step.
* Check the eight R kernels against compiler resources. In particular
  require 40 blocks of 1,024 threads with 65,536 dynamic bytes and
  one resident block per SM. V uses 76 blocks of 512 threads with
  32 KiB static shared memory and two resident blocks per SM.

### Timing and campaign gates

Use the archived deterministic rotation of RPVQ slots. Each phase
cycles through RPQV, PVRQ, VQPR and QRVP three times, balancing
positions and adjacent ordered pairs. Discard rounds 0–13. The
last six rounds supply 144 slices and 4,680 steps per arm in
two halves of three rounds. Record clocks and temperatures at
every phase. Require at most 2% half drift and duplicate discrepancy.
Require at least 1% pooled R savings against each of V, P and Q
and positive savings by phase, half within phase and execution
order within phase. Neither duplicate may win its null comparison.
Against the faster duplicate in each slice require at least 1%
overall and when bracketed by the controls, with positive savings
outside the brackets and in each phase and half within phase.

The [price calculation](gfn_discovery_match_rates.py) evaluates
mean times, slowest round rates by phase and calibrated rates.
For each half use both its mean and componentwise peak across
its three rounds. Transfer V and R relative to the faster duplicate,
using the larger of the historical control and its peak as anchor.
Also transfer R relative to V anchored at the larger of the
historical V rate and its peak. The initial proposal took the
higher R charge across the transfers. The [calibration audit](#calibration-audit)
below corrects that comparison before any R device observation.

Reprice V's serial envelopes, omitted-step credit at the cheaper
phase and missing-grant refunds at the mixed rate. Preserve the
original recovery controller, with 359,567 and 362,697 certified
missing grants after permanent stop. Bound any decrease in the
credit on the remaining eligible retries. Use the larger of the
active and stopped costs. Require both [parity charges](gfn_discovery_parity_rates.md#receipt-and-device-decision)
under the smaller of the historical and contemporaneous V budgets
at both densities for every timing summary. They cover the
repeated maximum with pilot stress and the distinct primaries
with integration stress. Keep the proof and independent replay
charges in both comparisons.

### Local checks

With the [low-priority Python environment](gfn_discovery_survival.md#reproduction-and-resources)
run the following arguments separately.

~~~text
gfn_discovery_match_warm.py
gfn_discovery_match_preflight.py
gfn_discovery_match_rates.py
gfn_discovery_match_receipt.py --self-test
gfn_discovery_match_boundary.py
gfn_discovery_match_t4.py --point four
gfn_discovery_match_t4.py --point one
~~~

The host warmup tests passed 30 controls including corrupted
digits, parity, signed aliases and both carry seam directions.
They passed under CommonCrypto and a separate OpenSSL 3 load on
macOS. The Clang check imported the shipped worker without the
project directory, compiled host and device syntax, and found 51
distinct virtual device entry points for each case. Both exponent
headers per case agreed with the independent calculations.

Synthetic R data over the two archived control records exposed
40 damaged receipts. The tests also rejected drift, a false
duplicate win and a 2% timing win that exceeded the price limit.
At a hypothetical uniform 5% reduction from archived V rates
with stable controls, the integration bill falls to 111,156.49 /
112,244.11 T4-years, a 1.216% / 1.230% saving. The smaller gain
reflects the additional parity quota and charges. In the separate
weak-half test V runs 1.5% faster in the first half. The raw
mean passes by 548.07 / 569.13 years but the direct R/V transfer
exceeds the tighter gate by 240.78 / 227.68 years.

## Calibration audit

The [archived timing replay](gfn_discovery_match_boundary.py)
verifies both original receipts and retains all P, Q and V
measurements. It assigns slot zero the hypothetical time \(tV\)
in every slice. At any fixed summary and density the arithmetic
charge is homogeneous in \(t>0\). With fixed charges \(B\),
arithmetic at \(t=1\) equal to \(A\), and limit \(L\), require
\(t<(L-B)/A\). The smallest such bound controls the result.
At each overall boundary the full scorer passed \(10^{-9}\)
below and failed \(10^{-9}\) above. An independent parser of
the hashed timing lines and a direct fee calculation reproduced
both thresholds to nine decimal places in percent.

On shift four, calibration to the paired controls gives V
6.187879 / 6.051375 ms per step, while the pooled V anchor gives
6.480089 / 6.519933. Pricing R with the latter against V at the
former raised the required cut to 8.448847%. The corrected scorer
applies each calibration to both engines and requires both comparisons
to pass. The historical cap applies to every comparison. The crossed
calculation remains a negative control.

| Conditional comparison | Uniform phase time cut to tie | Controlling charge |
| --- | ---: | --- |
| Historical rates | 3.772024415% | Pilot |
| Archived shift four | 4.098509001% | Paired calibration, pilot |
| Archived shift one | 4.200540442% | Raw mean, integration |

The nominal density binds in each row. The shift-four and
shift-one limiting V prices are 107,376.204040 and 88,007.303479
T4-years under those specific summaries. The two archived cases
illustrate sensitivity to clock and cost conditions. Live R times
can differ across phases, slices and plans.

With only the mixed phase improved, bisection bounds its cost tie
to 4.2029263–4.2029266% and 4.4181145–4.4181148%. The relative
timing screen separately requires positive plain savings. Conversely,
granting free plain steps and retaining mixed rates, the pilot
still exceeds a required budget by 3,685.07 and 3,466.89 T4-years,
respectively. Here the primary cost uses the longest mixed prefix
and each retry uses the mixed price. Optimizing only the plain
suffix cannot qualify this design under these replay assumptions.

## First request and resources

The shift-four request (local file `budget.json`)
returned Service Unavailable during assignment. The recorded window
was 66.572 seconds, with no endpoint, zero metered compute units
and 0.024410 CU as a wall-time equivalent. The independent meter
read showed zero assignments and zero hourly rate. All 77 archived
sources matched the pinned manifest. The combined native build,
full GPU image comparison and timing remain unmeasured.

The final two-point Clang preflight used 21.97 CPU / 22.71 elapsed
seconds on a low-priority M4 core with peak RSS 233,013,248 bytes.
The final combined price, receipt and boundary checks used 7.03 CPU /
7.05 elapsed seconds with peak RSS 178,176,000 bytes. The independent
fee check used 3.59 CPU / 3.61 elapsed seconds, peak 173,637,632
bytes. These times cover those runs only. The next device observation
is a supervised shift-four run of the pinned comparison.

## Second shift-four request

The second free shift-four request (local file `budget.json`)
returned Service Unavailable at assignment on December 21, 2026.
The 64.436-second
window ended with zero endpoints, zero assignments and an
hourly rate of zero. Metered usage was 0 CU. The wall-time
equivalent of 0.02362639149 CU describes the request interval.
All 77 archived sources reproduced the shift-four digest
`b993205f4b24a60e5a8ac58d308cca03801a1a593ea8ee56145d828c1b13c6ff`.
The combined device timing is pending.

## Diagnostics during the third shift-four request

The T4 was assigned after the free meter read idle. The
original device and cost gates apply. Before inspecting the
device result, also fix the following sensitivity analysis on
the 144 scored slices. Keep timing stability and the P/Q
nulls as separate checks. For each order, half and phase
comparison compute the largest common multiplier of the
measured R rates that would satisfy the relative timing
test. For the campaign price, apply the [homogeneous margin](gfn_discovery_match_boundary.py)
to the four measured summaries. Check both sides of each
limiting scale with the production verifier. A common
multiplier preserves existing drift. If stability fails,
report the relative and price sensitivities conditionally.
Keep the last six rounds and every adverse comparison.
Cross-check the chronology and raw timing totals separately.

## Interrupted trial and polling recovery

The third request (local file `budget.json`)
reached the device trial. A status poll failed with HTTP 503.
The supervisor requested release, and the endpoint was absent
from the assignment list while the usage count still showed one.
A later check under the same run lock confirmed zero endpoints,
zero assignments and zero hourly rate. The recorded interval
including lag was 691.857 s, equivalent to 0.253681 CU at the
ceiling, with zero metered CU. The source directory matched all
77 hashes. The interruption left no report or persistent live
meter checks. Exclude this attempt from every timing comparison.

The [local supervisor](prime_norm_window_wheel_quartict4.py)
can now repeat a failed result poll for the same worker on this
specific CLI HTTP 503 error, up to three times in the trial.
Each retry checks the free meter, endpoint, original deadline
and time reserve again. It records the failure count and
persists live checks on failure before release. The release
runs even if saving the receipt fails. The original assignment,
setup and worker each run once.

Seven simulated controls checked recovery after one and three
503s, a fourth failure, a launch error, another worker error,
a balance change and an endpoint change. Two further controls
forced delayed release with successful and failed receipt
writes. Each checked the meter history and a single release
call. Together these used 0.08 CPU / 0.09 elapsed seconds,
peak 45,121,536 bytes. An independent review checked the
transport error format and release path. The device manifest
reproduced the original shift-four digest.

To measure margins on any complete receipt run
`gfn_discovery_match_boundary.py four ATTEMPT`. It first uses
the same validated receipt as the decision script. For a group
with reference total T, measured R total U and required fraction
s, the common multiplier at equality is (1−s)T/U. Upper limits
on R multiply each of its phase rates by the same factor. The
program checks both sides of each binding comparison and the
binding campaign price at ±0.000000001. A negative reduction
represents headroom. Stability and duplicate comparisons do
not change under this rescaling.

Both archived synthetic records passed the boundary checks
and the original damage controls. Three shift-four negative
controls used 1.06 times V for R, then separately changed the
last three R rounds to 1.14 times V or set Q to 1.014 times P.
Only the base perturbation kept the scale-independent checks.
The original timing gate rejected all three. The two fixture
runs used 6.32 and 6.18 CPU seconds on the M4 with peak RSS
180,355,072 bytes. Replaying the original V-based boundaries
used 6.89 CPU / 6.94 elapsed seconds and reproduced both
archived hypothetical thresholds.

## Shift-four outcome and replication protocol

The [fourth shift-four receipt](<../experiments/short-transform-332268407/race/cuda-gfn-discovery-match-four/debfa9f4fddd4893b8a94d3d94bba0f7/report.json>)
passed the original device, timing and price tests. The arithmetic
per step saved 17.451018% against the incumbent. The largest R
charge over the four calibrations and both stress calculations at
nominal density was 98,709.250758 T4-years. This qualifies a
replication. The account (local file `budget.json`)
returned to idle with zero metered CU.

Before seeing shift one use one separate free T4 assignment,
the pinned shift-one sources, the same 720-second work limit
and the same full receipt, timing and price rules. It reverses
the phase order and changes the incumbent input and draws.
R uses the same base and timed blocks as on shift four. This
tests reproducibility on another allocation and sensitivity to
the comparator. It cannot establish generalization across R bases
or sustained operation for a complete candidate. Retain failures.

Require all original gates independently on each run. Report
both matched savings and the larger R cost over all four
calibrations, both assignments and both charges within each
density. As an additional conservative check, form a single
schedule at the componentwise highest R mixed and plain times
over those eight pairs. Price that schedule with both charges
at both densities against the historical cap. Keep this check
separate from each matched comparison. Report both timing
orders and six-round ranges, since ordering changes the size
of the observed advantage. Retain conditional language for
the entire search price.

### Order sensitivity before reading shift one

The shift-four phase-by-rotation savings ranged from 8.54%
to 25.85%. As an additional adverse sensitivity, compute
the ratio of total R to total V time separately for each
rotation within each phase. Use the largest of those four
ratios and multiply every measured V slice of that phase
by this common ratio to create a synthetic R time. Reprice
the resulting four summaries, keeping all controls and
charges. Check stability separately on the original data.
This diagnostic is retrospective for shift four. A real
sustained single-engine rate can lie outside these scenarios.

## Shift-four measurements

SHA256 of the report was
`f6a4f7514d168941e7636d831ba45e92561915d1a6d4abc536f4e3309b70b9d3`.
The receipt checks passed all 77 sources, the compiler and
device limits, warm inputs, dense oracles, damage probes, 40
replays and 480 slices. The device ran two 64-register R kernels
with 65,536 shared bytes each and one resident block per SM.
The scored clocks were 495–780 MHz at 76–77 °C. An independent
reader checked the exact integer timing fields, rotations and
multiplicities before summing. The six scored rounds used
4,680 steps per arm. These repeated the same 780 steps six times.

| ms per step | R | P | V | Q | Faster of P and Q |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed | 3.856712150 | 5.228843612 | 4.679077515 | 5.229105111 | 5.162164618 |
| Plain | 3.854488258 | 5.237604190 | 4.662065644 | 5.233087308 | 5.169226940 |
| Weighted | 3.855617311 | 5.233156512 | 4.670702440 | 5.231065577 | 5.165641454 |

R won all 144 scored slices against V, P and Q. It saved
17.451018%, 26.323295% and 26.293845%, respectively.
The six R/V round savings spanned 17.015370–18.133716%.
Against the faster duplicate, R saved 25.360338% pooled,
27.093807% bracketed and 23.630286% outside. The P/Q null
results were −0.039971% and +0.039956%. Maximum half drift
was 1.210242% and the largest duplicate gap was 0.227903%.

| R savings vs V | All | First half | Last half | Before V | After V |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed | 17.575374% | 17.670097% | 17.481222% | 13.794027% | 21.217371% |
| Plain | 17.322308% | 17.492127% | 17.153833% | 13.475261% | 21.026782% |

The relative boundary is the plain-before-V group, with
15.573883% common R time headroom. Rotation QRVP was the
least favorable in both phases, saving 10.009323% mixed
and 8.544491% plain. Substituting those ratios everywhere
still passed all price checks with 5.276109% headroom.

### Shift-four conditional campaign prices

All times below are T4-years for the modeled 50% search.
Savings use the integration price against the contemporaneous
control. Margin subtracts the larger of the two R charges
from the smaller of the historical and matched V prices.

| Rates | Density | Matched V | R pilot | R integration | Saved vs V | Margin |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Mean | 1 | 82,641.481 | 72,100.987 | 72,125.756 | 12.7245% | 10,515.726 |
| Mean | .99 | 83,456.615 | 72,794.386 | 72,819.198 | 12.7460% | 10,637.417 |
| Peak | 1 | 83,162.761 | 72,664.398 | 72,689.820 | 12.5933% | 10,472.941 |
| Peak | .99 | 83,983.170 | 73,363.489 | 73,388.958 | 12.6147% | 10,594.212 |
| Paired | 1 | 113,997.706 | 98,709.251 | 98,704.235 | 13.4156% | 13,815.441 |
| Paired | .99 | 115,130.169 | 99,671.455 | 99,666.097 | 13.4318% | 13,970.546 |
| V | 1 | 112,524.691 | 97,524.665 | 97,516.056 | 13.3381% | 15,000.027 |
| V | .99 | 113,642.001 | 98,474.902 | 98,465.913 | 13.3543% | 15,167.099 |

The binding cost scale used the paired nominal pilot price.
Its 92,117.273173 arithmetic years and 6,591.977585 fixed years
left 14.997666% common R time headroom. In this calibration R
was 5.423428456 / 5.387086853 ms. The V transfer gave
5.351883893 / 5.406137477 ms. The repeated-maximum base
multiplier was 538 for the first three prices and 544 for
the V transfer. All 16 comparisons passed. Against the historical
nominal cap the highest single charge saved 12.277697%, 1.139961×.

A separate calculation read the raw times and the archived
32-bit survivor masks, built a 27-bit logarithm histogram with
zero ambiguous floors, sorted the top distinct jobs and
recomputed affine envelopes and recovery maxima. It shared the
static fees and vertices with the production calculation. All
16 decisions and the binding scale agreed. The independent
calculation used the published nine-decimal historical R prices
in its control after full precision changed that control by
0.000005 T4-years.

### Shift-four resources

The build took 32.614 s, the trial 468.651 s, and receipt
arrived 512.445 s after the request. One status poll timed out.
The 131 recorded free-meter checks passed. Release reconciled
under the original lock at 600.425 s, including reporting lag.
The elapsed equivalent was 0.220156 CU at 1.32 CU/hour, with
zero metered CU and an independently confirmed idle account.

The M4 controller used 53.39 CPU / 583.69 elapsed seconds,
peak 133,414,912 bytes. The interrupted controller used
50.79 CPU / 509.45 elapsed seconds, peak 133,398,528 bytes.
Offline receipt verification and the margin calculation used
6.46 and 6.27 CPU seconds respectively, peak 178,978,816 bytes.
The raw audit used 0.03 CPU / 0.06 elapsed seconds. Independent
pricing used 5.65 CPU / 6.07 elapsed seconds, peak 179,781,632
bytes plus a preliminary 5.11 CPU second check. Two synthetic
replication controls substituted 0.90 and 0.98 times the archived
shift-one V time in each slice. Only the 0.90 case passed both
original decisions. These checks used 6.34 CPU / 6.47 elapsed
seconds, peak 179,552,256 bytes.

## Shift-one replication

The [shift-one receipt](<../experiments/short-transform-332268407/race/cuda-gfn-discovery-match-one/6587c57e97c74d9baa946f6a452a47c4/report.json>)
has SHA256
`1b9cb278f82d6a1b70269b446f783648cd57bca0b7bd8ed5f3f7fb33f1ffb159`.
All 77 files matched the pinned shift-one manifest. All kernel,
correctness and replay checks passed again. The comparator
used 197 triples in the mixed workload, R used 200, and the
plain phase ran first. The scored readings spanned 510–780 MHz
at 76–77 °C. The independent integer reader checked all 40
replays and 480 timing rows and reproduced the following results.

| ms per step | R | P | V | Q | Faster of P and Q |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed | 3.822638253 | 5.180145585 | 4.646907915 | 5.169861774 | 5.113271756 |
| Plain | 3.839310710 | 5.182644982 | 4.644514326 | 5.175957726 | 5.113088114 |
| Weighted | 3.830846232 | 5.181376057 | 4.645729533 | 5.172862858 | 5.113181347 |

R beat V, P and Q on 144 of 144 scored slices, saving 17.540481%,
26.065080% and 25.943402% respectively. The pooled round savings
against V ranged from 16.928167% to 17.965594%. R saved 25.079007%
against the faster duplicate, 26.826422% within brackets and
23.334147% outside. P and Q gave −0.164574% and +0.164304%
in the null comparisons. The largest half drift was 0.630291%
and the maximum duplicate discrepancy was 0.387298%.

| R savings vs V | All | First half | Last half | Before V | After V |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed | 17.738024% | 17.698677% | 17.777468% | 14.138395% | 21.202041% |
| Plain | 17.336659% | 17.144497% | 17.528593% | 13.035547% | 21.441678% |

The relative timing headroom was 14.989512%, again limited by
the plain-before-V subgroup. Savings across individual rotations
and phases ranged from 8.465178% to 26.182612%. The least favorable
rotation QRVP saved 9.732511% mixed and 8.465178% plain. Applying
these two ratios throughout the measurement passed the price
checks with 4.395891% headroom.

### Shift-one conditional campaign prices

The units, denominators and margins follow the shift-four table.

| Rates | Density | Matched V | R pilot | R integration | Saved vs V | Margin |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Mean | 1 | 82,133.635 | 71,527.440 | 71,553.561 | 12.8815% | 10,580.074 |
| Mean | .99 | 82,943.629 | 72,215.045 | 72,241.224 | 12.9032% | 10,702.406 |
| Peak | 1 | 82,786.440 | 72,176.275 | 72,200.710 | 12.7868% | 10,585.730 |
| Peak | .99 | 83,603.041 | 72,870.435 | 72,894.910 | 12.8083% | 10,708.131 |
| Paired | 1 | 114,592.871 | 99,185.038 | 99,180.311 | 13.4498% | 13,339.653 |
| Paired | .99 | 115,731.359 | 100,152.049 | 100,146.981 | 13.4660% | 13,489.952 |
| V | 1 | 112,524.691 | 97,297.048 | 97,285.744 | 13.5428% | 15,227.644 |
| V | .99 | 113,642.001 | 98,244.985 | 98,233.273 | 13.5590% | 15,397.016 |

All 16 cost checks passed. The paired nominal pilot price
bound the common timing multiplier at 1.144067528. The costliest
base multipliers were 536, 538, 538 and 544 respectively.
The V transfer gave R rates of 5.338087536 / 5.402769999 ms.
The account receipt (local file `budget.json`)
recorded 135 successful checks and a peak rate of 1.32 CU/hour.
Build and trial times were 31.303 and 456.406 seconds. The
report arrived after 500.531 seconds and release completed after
556.862 seconds, equivalent to 0.204183 CU including lag. Metered
usage was zero. The independent final check showed zero balance,
assignments and hourly rate.

The M4 controller used 62.65 CPU / 564.94 elapsed seconds, peak
207,568,896 bytes. Offline verification and the boundary check
used 6.60 and 6.50 CPU seconds, peak 179,355,648 bytes. The raw
audit used 0.03 CPU / 0.06 elapsed seconds and the independent
price audit used 5.15 CPU / 5.36 elapsed seconds, peak 174,325,760
bytes. The joint replay used 6.54 CPU / 6.65 elapsed seconds,
peak 179,306,496 bytes.

## Combined result at modeled 50% discovery odds

**The parity design passed both T4 comparisons.** The largest
calibrated R times across all eight pairs came from shift one's
paired transfer for both phases. At 5.451383687507 ms mixed
and 5.423939039534 ms plain, the maximum bill used d = 538.
The higher charge per density also equals the highest single
price over both allocations. Independent repricing reproduced
both charges and the conservative savings below.

| Conditional schedule | Nominal | .99 prime density |
| --- | ---: | ---: |
| V primaries | 1,562,267 | 1,578,064 |
| R primaries | 1,600,004 | 1,616,168 |
| R retry grants | 3,187,193 | 3,219,315 |
| Historical V, T4-years | 112,524.691365 | 113,642.000729 |
| R pilot, T4-years | 99,185.038034 | 100,152.048768 |
| R integration, T4-years | 99,180.310625 | 100,146.981169 |
| Savings using higher charge, T4-years | 13,339.653331 | 13,489.951961 |
| Reduction | 11.854868% | 11.870569% |
| Speedup | 1.134493× | 1.134695× |

The nominal pilot arithmetic costs 92,593.060448 T4-years
with 6,591.977585 fixed charges. The .99 case costs
93,528.464946 plus 6,623.583822 T4-years. The calculation
includes the [two stress budgets](gfn_discovery_parity_rates.md#matched-prices)
and charges screening, transfers, retries, recovery, proof,
independent verification and audit. The .99 scenario tests
sensitivity to a 1% lower prime density.

The [parity census](gfn_discovery_parity_grid.md#census-and-candidate-supply)
contains 5,801,814 distinct bases producing 100,000,000 to
100,190,385 digits and 4,701,323 measured survivors through
32 bits. The pricing model uses a conditional mean of
1,655,780.05 survivors after the proposed deeper screening.
Deep supply, prime probabilities, fault assumptions and sustained
throughput for hundreds of millions of steps require validation.
The benchmark selected no primes and produced no primality proof.

The timing evidence covers two separate assignments with 9,360
scored steps per arm across 288 slices. The R data repeats a
single 780-step workload. The alternate R launch path shares
the underlying arithmetic. The next test should use a second R
base, check the complete block against independent arithmetic
and compare longer single-engine runs with the interleaved
design to measure clock and execution-order effects.

### Offline reproduction

Run from the project directory with the
[low-priority Python environment](gfn_discovery_survival.md#reproduction-and-resources).
These commands use the saved archives and work offline.

~~~text
gfn_discovery_match_t4.py --point four --verify debfa9f4fddd4893b8a94d3d94bba0f7
gfn_discovery_match_t4.py --point one --verify 6587c57e97c74d9baa946f6a452a47c4
gfn_discovery_match_boundary.py four debfa9f4fddd4893b8a94d3d94bba0f7
gfn_discovery_match_boundary.py one 6587c57e97c74d9baa946f6a452a47c4
gfn_discovery_match_boundary.py --replication debfa9f4fddd4893b8a94d3d94bba0f7 6587c57e97c74d9baa946f6a452a47c4
~~~
