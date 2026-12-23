# Matched T4 test of deferred carries and column layouts

## Protocol · December 21, 2026

Use the [metered trial](gfn_dither_columns_t4.py) at the two archived
points from the [protected transitions](gfn_dither_export.md). Pilot
at high D. Allow 240 seconds for setup, compilation, validation and
receipt, with the existing watchdog, 1.32 CU/hour ceiling and separate
release reserve. Independently replay the pinned source manifest,
meter checks, idle release and [report fields](gfn_dither_columns_receipt.py).
The two dry runs packaged 31 files each including all generated headers.
Clang 22 compiled both CUDA translation units to sm_75 PTX. Each new
carry plan matched the [range-checked generator](gfn_dither_lazy_range.md).

Use four [eleven-field implementations](gfn_dither_columns_trial.cu).

| Arm | Column organization | Carry |
| ---: | --- | --- |
| 0 | Original | Original paired |
| 1 | Original | Deferred narrow inverse and lazy paired |
| 2 | 32 words per lane | Same as 1 |
| 3 | 16 words per lane with shuffles | Same as 1 |

Check the common GMP prefix at steps 27 and 28, all six damage
alarms and the branch comparison alarm. Fork a mixed and a plain
transition from the same mathematical input. Give each transition
its own fresh 4 MiB draw and refresh. Verify it against the independent
six-field result, then copy the refreshed image to all three branches.
Run 1,584 real exponent steps in four blocks of 396 and 1,537 plain
steps in blocks of 384,384,384,385. The independent six-field engine
runs first after every host stall. Time the four arms in orders
0132, 1203, 2310, 3021, reversed for plain. Alternate which phase
runs first and reverse both choices at low D. Each arm occupies every
position once per phase. Each directed adjacency occurs once.

At every block verify all lazy outputs and parity byte for byte,
then compare the original and lazy mathematical results and exports
independently with six. Require all 32 protected conversions to pass.
Record register count, local storage, static shared memory and active
blocks on the T4 for all 17 kernels. Include the common peak draw
and each arm's final export in each timed transition. Other checks
are diagnostics. In a projected campaign instead charge the largest
observed draw and export across prior and new trials at every scheduled
boundary, preserving all existing proof, audit and retry allowances.

### Decision rule before timing

Require improvement in both charged phases, at least 1% across the two
charged phases, positive combined raw time savings in each half (blocks
0–1 and 2–3 across both phases), and positive pooled raw savings after
discarding comparisons in which either member ran first. Report every
arm and use the same tests on the reversed replication. For a phase
take the largest of the absolute peak, the earlier protected paired
price times the ratio of peaks, and that price times the ratio of
aggregate step times. Prices can only rise when adding a second input.
Require both calibrated prices below the earlier paired prices and a
lower modeled total at both nominal and 99% density on the current
1,000-seed cut. Choose the passing arm with the smallest worst charged
phase time ratio at high D, breaking ties by arm number. Replicate only
if one passes. Require this same arm to pass at low D and on the joint
invoice before giving discovery-time credit. Report sensitivity to
extra per-step costs outside the benchmark points. These gates are
comparison rules for the pilot. They do not establish a long-run
hardware failure rate or a prime-density estimate.

## Pilot result

The [independent receipt parser](gfn_dither_columns_receipt.py) rejected
1,326 synthetic corruptions across two fixtures. The [pricing replay](gfn_dither_columns_replay.py)
reproduced the previous budgets and exercised a positive and a negative
synthetic comparison. Production run 732c55c4cb0e4203ba0c8e16aab8c7d6 at
high D passed the prefix, all seven corruption alarms and the 32 checked
block endpoints. An independent reviewer matched the pinned 31-file
manifest, the four mixed bit counts (198, 196, 186, 191), all 17
resource constraints, costs and decisions. Report digest
c57ddf2db0049f66628c4f55eaa8dde76b10899eb228d918776406c4f8ccb08e.

| Arm | Charged ms | Mixed savings | Plain savings | Combined savings | Block wins |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 15,752.51276 | — | — | — | — |
| Deferred carry | 15,656.07595 | .242248% | .993984% | .612200% | 5/8 |
| 32 words | 29,545.96195 | −87.195031% | −87.943724% | −87.563485% | 0/8 |
| Shuffle | 29,020.08465 | −86.566118% | −81.809237% | −84.225114% | 0/8 |

Deferred savings were .271950% and .904556% in the two halves and
.470590% excluding first-position pairs. The final plain block accounted
for 62.55% of the raw savings. The mixed peak reached 5.4355831 ms,
above the prior 5.3903610 ms calibration. The pilot stopped before
low D. The new [joint screen](gfn_joint_seeds.md) uses the old prices.

Both paired carries had four active blocks and zero local bytes.
Original columns had 63–64 registers and zero local bytes. On the
32-word schedule, wide forward, narrow forward, wide inverse and narrow
inverse used 127,128,127,127 registers, with 256,128,128,256 local
bytes per thread and 16 active warps per SM. The shuffle used 79,80,64,64
registers, 64 local bytes each and 24,24,32,32 warps. These sizes match
one or two lane arrays. Distinguishing stack storage from backend
spills requires native assembler evidence. Clang's virtual instruction
count omitted the launch bounds and physical allocation.

Build 16.339 s, trial 174.417 s, report at 202.871 s. There were
53 live meter checks at a peak 1.32 CU/hour. Dedicated lookup showed
the runtime gone while a separate assignment was present. The first
controller exhausted its release checks. The same archived receipt
closed through the original release routine after the account returned
idle at 414.3 s. The .151910 CU elapsed equivalent includes reconciliation.
Metered usage was zero. The final receipt replay took .56 CPU / .60 wall s.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_dither_columns_t4.py --point high
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_dither_columns_replay.py 732c55c4cb0e4203ba0c8e16aab8c7d6
~~~

## Follow-up on local storage

Replace both addressable lane arrays with named registers in the
[32-word](gfn_columns_scalar.cuh) and [shuffle](gfn_shuffle_scalar.cuh)
passes. Check every raw word and independent round trip on the host.
Use a separate [T4 probe](gfn_scalar_probe_t4.py) with a 100 s window
and verbose PTXAS. Compare the original geometry with deferred inverse,
the previous 32-word and shuffle passes, then their new implementations.
Use the same fixed full-width dense input with edge words, shared middle
arithmetic and raw inverse outputs. Verify every field against the
natural square, all four alternatives against the original, a damaged
last word and every timed endpoint. Run ten rotations, five direct
and five reversed, of 16 full transforms per arm. Each arm occupies
each position twice and each directed adjacency occurs twice. Require
a scalar variant to beat the original in both halves, at least seven
blocks and by 1% pooled before retesting full transitions. This probe
omits carry and boundary work and receives zero discovery-time credit.

### Native result

[Diagnostic 0c22146c77d74ee2988e0f18571f648d](gfn_scalar_probe_replay.py)
verified all 23,068,672 reference words against the independent natural
square and rejected the last-word corruption. All 50 timed endpoints
matched. PTXAS reported **stack frames** of 128–256 bytes for the
32-word array schedule and 64 bytes for the shuffle arrays. Both
named-register versions had zero-byte frames. All 23 kernels had
zero spill loads and stores. The scalar 32-word kernel used
120/128/123/127 registers and two blocks per SM. The scalar shuffle
used 79/80/80/80 and three blocks per SM.

| Schedule | Mean ms | First and second half savings | Pooled savings | Wins |
| --- | ---: | ---: | ---: | ---: |
| Original geometry, deferred | 3.5749600 | — | — | — |
| 32-word array | 8.4024568 | −129.487%, −140.978% | −135.036% | 0 |
| Shuffle array | 8.1902228 | −121.193%, −137.565% | −129.100% | 0 |
| 32-word scalar | 3.4969010 | 5.127%, −.968% | 2.183% | 5 |
| Shuffle scalar | 3.3078504 | 11.419%, 3.246% | 7.472% | 8 |

A separate reviewer reproduced the timings, native resources, manifest,
order and report digest
23aa559920f22f3ee4ce734ca8c12d4f507a23b51318dbbc54fc8c1ed4ea73d9.
Removing the first block gave −.981% and 4.643% savings respectively
for the two scalar schedules. Keeping only comparisons in which neither
ran first gave −.357% and 4.143%. This admits only the scalar shuffle.
Build 14.927 s, trial 9.421 s, idle at 37.940 s. Seven meter checks,
peak 1.32 CU/hour, .013911 CU elapsed equivalent, zero metered.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_scalar_probe_replay.py 0c22146c77d74ee2988e0f18571f648d
~~~

## Scalar transition protocol before timing

Use the [selected layout](gfn_scalar_transition.cu) with deferred
carry against the original protected paired engine. Use the same
GMP prefix, input forks, fresh draws, complete step counts and bit
selection as the first pilot. For each block time the six-field
oracle before the two implementations. Use original-first, scalar-first,
scalar-first, original-first at high D in mixed. Invert at plain and
invert both again at low D. Balance publication order the same way.
Verify both mathematical images and both exports independently after
each block. Use a 210 s supervised window at each point.

Require positive charged savings in each phase, 1% pooled, positive
raw aggregate savings in each half across phases and in each order.
Calibrate both step prices against the original protected rates using
the previous absolute peak, ratio of peaks and ratio of totals rule.
Keep the higher price across points in each phase. Retain the larger
draw and publication fees across all prior and current measurements.
Require both calibrated rates to improve, and both the nominal and 99%
invoices on the new joint cut to fall before replication at low D.
Repeat these tests with low D and the joint calibration. Evaluate
sensitivity to additional step cost including all retries. Keep
screen, supply, prime density, incident and sustained-rate assumptions.

### Complete scalar transition result

Archive 9088c2d987574f7f8d657ca80e4eeea1 passed the
[33-file receipt replay](gfn_scalar_transition_replay.py). The
original paired engine generated the GMP-checked step-28 input.
The scalar branch received a verified copy after the refresh.
Both implementations completed every block and passed the separate
six-field checks of mathematical inputs and outputs. All six damage
alarms fired. All six profiled kernels used zero local bytes.
A second audit matched the order, arithmetic, source manifest,
compiler command and report digest
89abf3165525315611706d0cacf0a802ad9e997c71c8a5eadc71f6a6f002c355.
There were 352 rejected synthetic report mutations in the local tests.

| Measurement over 3,121 steps per implementation | Original paired ms | Scalar shuffle ms | Increase |
| --- | ---: | ---: | ---: |
| Arithmetic | 17,637.4867613 | 17,833.1493448 | 1.10936% |
| Actual draw for each phase and final exports | 17,687.1201003 | 17,882.6061578 | 1.10525% |
| Shared peak draw and final exports | 17,689.8404103 | 17,885.3264678 | 1.10508% |

Mixed and plain increases with peak fees were 1.43345% and .76791%.
The new method won 2/8 blocks. Raw first-half and second-half
increases were 1.60078% and .67258%. When the original ran first
the increase was 2.22319%, and with scalar first it was .00071%.
Omitting any one block gave a raw increase between .904% and 1.501%.
The six-field reference rose 17.68% between the first and last
blocks. Dividing each duration by its block's reference time and
weighting by steps gave a 1.1168% increase. This trial supports
retiring both new layouts from search pricing. It cannot isolate a
cause for the discrepancy with the fixed-input transform probe.

The T4 build took 16.347 s and the trial 126.528 s. The report
arrived at 153.768 s, with idle release at 154.252 s. Fifty live
meter checks recorded a 1.32 CU/hour peak. Elapsed equivalent
.056559 CU, metered zero. The replication gate failed at high D.

## Sensitivity of the incumbent price

The [joint invoice](gfn_scalar_joint.py) reproduces the 714 by 424
cut and its sampling bounds. The [stress replay](gfn_scalar_sensitivity.py)
includes the separate [twelve-bit proof replay](gfn_window_replay.md)
credit of 15.129301 T4-years once per invoice, conditional on
implementing the independent replay at the assumed rates. Use
the latest draw peak of 23.203218 ms and the previous export peak of
4.154600 ms. At historical step rates that fee increase alone costs
48.0871 nominal T4-years. The new high-D trials also show slower
paired arithmetic than the original calibration.

| Conditional 50% cost in T4-years | Nominal | 99% density |
| --- | ---: | ---: |
| Historical paired rates and historical fees | 101,044.62 | 102,046.50 |
| Historical rates and updated fees | 101,092.71 | 102,095.08 |
| Paired to six-field ratios on the archived hardware price scale | 103,611.70 | 104,644.60 |
| Latest paired peaks charged on the full initial allowance | 114,812.30 | 115,953.54 |
| Same stress with the increase also charged on all retry slots | 114,908.07 | 116,050.28 |

For the ratio sensitivity take the larger of the ratio of total
times and the ratio of peaks in each new comparison, multiplied
by the archived six-field rate. Retain any higher prior paired price.
This gives 5.494249568 and 5.810674850 ms and requires 1,653,887 and
1,670,630 jobs at the two densities after rechecking price overflow.
Six ran first in every block. Use this transfer as a sensitivity to
relative throughput. It excludes the new absolute peak criterion.

For the absolute stress use the original 1,653,886 and 1,670,628 jobs
and increase the protected step prices of 5.390360982 and 5.554901164
ms to the observed paired peaks of 6.224893100 and 6.146867300 ms.
Let the increments in seconds be \(d_m\ge d_p\ge0\). Replacing
\(aL\) mixed steps with plain ones reduces the added cost by
\(aL(d_m-d_p)\). Hence an upper allowance per initial job is
\(266083974d_m+67108863d_p\). The final sensitivity adds
\(1.05\cdot 2^{20}d_m\) for every reserved retry. This bounds
the charge under the specified rates. Actual long-duration rates,
deep candidate supply, prime density and incident rates still need
validation. The table describes alternative assumptions about the
same workload. It gives no elapsed-time confidence interval.

The combined final offline replay took 3.02 CPU / 3.06 wall seconds,
peak RSS 474,365,952 bytes. Two separate checks independently matched
the timings and the primary and relative sensitivities.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_scalar_transition_replay.py 9088c2d987574f7f8d657ca80e4eeea1
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_scalar_joint.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_scalar_sensitivity.py
~~~

## Comparing both engines on the same slower T4 runs

The last command above also recomputes the two full budgets using the
same primary step counts and retry policy. Keep the original joint
cut, ranked prefix, incident limits and conditional probability model.
Both engines pay for the 79-bit screen, checks, recovery and compact
independent proof replay. This comparison replaces the arithmetic
portion of the old bill. The earlier 114,908.07 sensitivity instead
adds a primary price increment to an existing retry reserve that
already uses higher rates than the old primary rates.

Use the maximum observed milliseconds per step across the two recent
high-D runs for each phase. The six-field prices are 6.6708040 mixed
and 6.4186125 plain. The eleven-field prices are 6.2248931 and
6.1468673. For the adverse sensitivity, multiply each six-field
maximum by the largest paired/six ratio from **any single matched
block** of that phase. This raises the mixed price to 6.315582324.
For all three schedules moving a mixed step into the plain phase
only lowers the price. Dropping the order divisor and using the top
of the strip thus bounds the work with the same step counts.

At n jobs with J retries and phase times m, p in milliseconds the
arithmetic charge in seconds is
\[
 [ (266083974n + 1.05\cdot2^{20}J)m + 67108863n p ] / 1000 .
\]
Remove the old retry step charges at 6.161534 and 6.309055 ms using
the original mixed and slow caps before adding this term. Both paired
prices also pay \((318n+1.05J)(683\cdot23.203218+684\cdot4.154600)/1000\)
seconds. Preserve every other setup, checking, terminal and proof
charge. An independent direct reconstruction from the fixed costs
agreed to six decimal places.

| Prime density | Jobs | Six-field years | Paired years | Reduction | Paired at worst ratios | Reduction |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Nominal | 1,653,886 | 121,741.32 | 114,829.67 | 5.6773% | 116,104.75 | 4.6300% |
| 99% | 1,670,628 | 122,947.94 | 115,966.32 | 5.6785% | 117,254.31 | 4.6309% |

On the nominal bills a uniform increase in paired milliseconds per
step of 6.33% at observed peaks or 5.10% under adverse ratios would
erase the difference with six at fixed speed. These sensitivities
are conditional on short runs representing sustained throughput.

Six ran first in all 16 recent block pairs. Replaying the older
[alternating-order trials](gfn_dither_export.md) with each block's
own refresh and conversion gave four wins out of four in each order.
The paired saving was 8.81769% with six first and 10.73292% with
paired first. The earlier runs used longer blocks and different
device conditions. These data establish the direction in both older
orders and leave order effects on the recent rates unresolved.
The offline replay took 2.82 CPU / 2.97 wall seconds, peak RSS
473,120,768 bytes. The comparison adds no discovery-time credit.
