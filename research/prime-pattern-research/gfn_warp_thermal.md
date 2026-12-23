# Later GFN prefix and clock readings on a T4

## Before device work · December 21, 2026

Compare the [alternating floor products](gfn_warp_floor.md)
against the [rounded vector octet](gfn_warp_cross.md) and two
copies of the paired baseline. The new arithmetic saves 6.96%
of the former virtual instruction count and needs 144 extra
low products per set of three 16-word lanes. A 2% arithmetic
saving would be worth roughly 2,450 T4-years at slower reference
prices. A device loss is plausible.

Use at most one idle zero-balance supervised free T4 per point,
first shift four, then a separate shift-one allocation only
if all first checks pass. Allow 555 seconds of work on each.
Pin complete manifests in advance. Only these short comparisons.
Use the prior two physical bases and a later held-out block
for the new comparison. These are known prefix inputs. Require
source, device, clock, meter, receipt and release checks.
Keep the power bits, original fields, proof and retry assumptions.

* O is now the rounded vector octet. V uses the same layout
  with alternating floor arithmetic. P and Q are the existing
  identical paired implementations. Use one immutable octet
  table for O and V. Require all 13 kernels clean including
  stacks, spills and local bytes, both octet middle kernels
  at three or more active blocks, new columns at two or more.
* Verify the first three connected blocks per phase with the
  independent six-field reference at every boundary. Keep the
  GMP prefix and all 18 damage controls. The third block starts
  at step 792 in the mixed phase after the prefix and 768 in
  plain. Snapshot only this new block. Each arm must match its
  own verified input and endpoint bitwise, with Q checked against
  P. Equivalent representatives across O and V may differ.
* Use the [four-way schedule](gfn_warp_cross.md) for 14 rounds.
  Fix 0–7 for warmup and 8–10, 11–13 for scoring. Each scored
  engine executes 4,680 steps across 144 slices. Record NVML
  SM clock and GPU temperature before each phase, validate
  finite physical values and report ranges for both halves.
  Use all scheduled times regardless of telemetry. No moving
  windows, timing restarts or compensating the billed rate for
  temperature. The 2% drift limit applies to all four arms,
  with P/Q discrepancy at most 2% in each half of each phase.
* V must pass the previous primary tests against P, Q and the
  slice minimum F with both P/Q null orientations failing. Also
  require V to save at least 1% against O overall and win in
  each phase, half of each phase and relative order per phase.
  Apply the same device tests at both points. O is a control.
* Use the prior paired floor including the two previous vector
  receipts, updated with the maximum F round and boundary fees.
  Use just the new paired comparisons to estimate transfer
  ratios for O and V, pricing both from their absolute peaks
  and the worst half means or within-half peak ratios as before.
  V must cost less than both alternatives under both densities
  for shift four and the combined runs. Include all earlier
  discovery costs. Verify the decisions and arithmetic independently,
  and test damaged logs. No time credit before full replication.

### Before allocation

Both local packages built, each with 53 files. The
[device driver](gfn_warp_floor_t4.py) reads the SM clock
and GPU temperature using the PCI identifier of the live
CUDA device through [NVML](gfn_warp_sensor.cuh). Require
integer readings in 1–3,000 MHz and 0–120 °C. The independent
checker validated two synthetic 494-line logs and rejected
30 malformed records, 104 local, stack or spill mutations
and eight occupancy failures. Pin the sorted source hashes.

* Four `22fd9a7ae02db901f9318350894f6dd1e40412098755de526fb4003562cbf7c3`
* One `2a09daad0339dd4f2cc93b59ee5714331ff664e493d9e86eafaa83e3f5b245ec`

## Shift four results

One T4 completed the three connected reference blocks per
phase, GMP prefix, 18 damage controls and all endpoint checks
using g++ 13 and CUDA 13.0.88. All 13 kernels passed with
zero stack, spills or local bytes. Both new columns used
63 registers and two active blocks. The new middle used
80 registers and three active blocks.

Each implementation ran 4,680 scored steps in 144 slices.
F takes the faster of P and Q separately in each slice.
Drift compares the last scored half with the first.

| Implementation | Total ms | Mixed ms/step | Plain ms/step | Mixed drift | Plain drift |
| --- | ---: | ---: | ---: | ---: | ---: |
| O rounded vector | 21,503.612927 | 4.603181 | 4.586135 | 1.741736% | 1.599182% |
| P paired | 22,396.606636 | 4.789111 | 4.781979 | **2.128231%** | 1.907682% |
| V alternating floor | 21,369.527512 | 4.565635 | 4.566657 | 1.805718% | 1.625099% |
| Q paired | 22,327.379038 | 4.790648 | 4.750347 | 1.928147% | 1.827942% |
| F slice minimum | 22,298.663567 | 4.781157 | 4.747672 | 1.974730% | 1.837110% |

V saved **4.166779%** against F and won 144/144 slices.
Bracketed and outside savings were 4.219569% and 4.114043%.
Savings against P and Q were 4.585869% and 4.290031%.
O also won 144/144 against F, saving 3.565463%. The two
control comparisons yielded −0.310057% and 0.309099%,
both below the win threshold. The maximum absolute P/Q
discrepancy by phase and half was 0.704933%.

V beat O in 108/144 slices, saving 0.815647% mixed and
0.424710% plain. Both halves and both relative orders
in each phase favored V, with a low of 0.093692% for V
before O in plain. **Two requirements failed**. The combined
**0.623548%** saving against O missed 1%, and the P mixed
drift exceeded 2%. The price test passed. Shift four failed
to qualify for a second allocation. The [22-fold schedule](gfn_warp_floor.md#compiled-optimum-and-stopping-decision)
was a separate local test.

| Fixed rounds | SM clock MHz | Temperature °C |
| --- | ---: | ---: |
| 0–7 warmup | 585–855 | 56–73 |
| 8–10 scored | 675–705 | 74–76 |
| 11–13 scored | 615–675 | 76–77 |

The 28 readings were taken before phases. All four arms
slowed as sampled clocks fell in the second half. The
samples cannot identify the cause or measure clock speed
throughout a slice. All scheduled observations count.

## Conditional cost at matched odds

The [existing search model](gfn_joint_exposure.md) includes
screening, initial testing, retries, proof, verification and
audits. The [prior paired rates](gfn_warp_cross.md#combined-price-sensitivity)
and new relative measurements yield the following conservative
prices. Draw and export cost 23.203218 and 7.853344 ms.
The nominal plan uses 1,570,382 initial jobs and 3,128,327
retry starts. With density reduced by 1%, these become
1,586,320 and 3,160,000. Modeled discovery and proof odds
are 0.500088250031 and 0.500088407582 respectively. Deeper
supply, density and incidents remain modeled. The measured
supply is 3,271,642 survivors through 44 bits.

| Price assumption | Mixed ms | Plain ms | Nominal T4-years | Reduced density T4-years |
| --- | ---: | ---: | ---: | ---: |
| Earlier paired | 6.450033048 | 6.313053088 | 112,353.622917 | 113,470.930130 |
| Slower paired | 7.252794350 | 7.198244317 | 125,907.975915 | 127,163.444289 |
| O rounded | 6.998780885 | 6.961535286 | 121,709.847876 | 122,922.885362 |
| V alternating | 6.938787741 | 6.931077891 | 120,771.590598 | 121,975.361434 |

Against O, V would save 938.257278 nominal T4-years
(0.770897%, 1.007769×) and 947.523928 at reduced density
(0.770828%, 1.007768×). Against slower paired, V would
save 5,136.385317 (4.079476%, 1.042530×) and 5,188.082855
(4.079854%, 1.042534×). It would cost 8,417.967681 and
8,504.431304 more than earlier paired. These conditional
calculations use short repeated trajectories on one input.
Retain both prior paired estimates. The run supplied zero
complete candidate tests.

## Verification and release

The main checker passed both 494-line synthetic schedules
and rejected 13 kernel changes, four occupancy failures and
29 malformed logs per schedule. It exercised the timing
thresholds and equal-price rejection. An independent checker
reproduced the actual timings, both failed criteria and the
two cost projections. This verifies the analysis of one
receipt. Sustained performance across devices remains open.

Receipt `2a103da93d84405197d7e203795b8461` has report SHA256
`d334d735bb8bc1bb9fa7812e554eb892dafbcd26e5d009482c0f2cde346e0f86`.
Build and trial took 20.287 and 330.476 seconds. Worker
operations totaled 354.031 seconds within the 363.021 seconds
to receipt. There were 110 meter checks, peak 1.32 CU/h,
zero poll timeouts. The controller timed out during release
after endpoint removal. Reconciliation under the same lock
confirmed ownership, report digest, absent endpoint and
initial balance, and followed the meter to idle at 490.345
seconds. Elapsed equivalent was 0.179793 CU including lag.
**Zero metered CU**. Balance, rate and allocation count all
read zero after release.

| M4 process | CPU seconds | Wall seconds | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Controller | 48.87 | 434.04 | 121,372,672 |
| Reconciliation | 0.73 | 56.28 | 85,229,568 |
| Main replay | 1.91 | 2.06 | 81,575,936 |
| Independent replay | 0.14 | 0.19 | 26,787,840 |

Run the [offline replay](gfn_warp_floor_replay.py) with the
archived receipts and source packages. A successful replay
prints `Shift four qualifies for replication False`.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_warp_floor_replay.py 2a103da93d84405197d7e203795b8461
~~~
