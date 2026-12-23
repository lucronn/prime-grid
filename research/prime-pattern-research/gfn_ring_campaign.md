# Sustained split-column test at matched discovery odds

## Protocol before T4 timing · December 21, 2026

The [position trial](gfn_ring_position.md#measured-result-on-the-shift-four-t4)
saved 3.593381% on short arithmetic slices. At the current
[phase costs](gfn_wave_valuation.md#results-at-the-two-matched-budgets)
a uniform 1% reduction with fees fixed saves about 1,081 nominal
T4-years. The hypothesis is that splitting work across half
blocks can reduce the cost of the checked computation on both
shapes. The empirical risk is launch position or clock effects
when interleaving different arithmetic engines.

Use the [sustained design](gfn_ring_sustained.md#arithmetic-and-correctness)
with its two separate paired copies P and Q. O now uses the
original cooperative schedule and V the split. They use separate
scratch arrays. Time initial forward, all middles and internal
boundaries, final inverse and final carry. Check witness 3,
GMP, the six-field reference, all 18 damage controls, four
connected blocks on each fork and exact restored and final
images for each 12-slice replay. Require the original 12 native
resource checks plus split multipliers 1 and 3 at one resident
1,024-thread block per SM using 65,536 dynamic shared bytes,
at most 64 registers and no stack, local memory or spills.
The two provisional device shapes repeat the earlier exponents
with fresh draws. Each measurement covers a prefix and a
short sustained replay of full-width arithmetic.

Retain [the timing and cost gates](gfn_ring_sustained.md#timing-and-prices),
including the fixed 14 warmup and six scored rounds, 2% drift
and duplicate limits, 1% total savings and all phase, half,
order and faster-paired-control tests. Additionally require
positive V savings against O at every launch position per
phase, plus first position on rounds 18–19 per phase.
Within adjacent even/odd rounds O and V exchange positions
on the same input. Check the correspondence before summing.
Report the adverse fixed-input costs as sensitivity.

For both densities use the [46-bit inventory calculations](gfn_ring_campaign_cost.md),
current screen, both valuation endpoints, setup, recovery,
proof, audit, retries and independent checks. Compute rates
directly against F, the faster paired copy per slice, using
the earlier paired ceiling as the floor. Require V cheaper
than both contemporary alternatives and report its difference
from the frozen 112,812.853202 / 113,940.192066 T4-years.
For sensitivity also compare to the earlier paired absolute
benchmarks. Only reduce the current estimate if both shapes
and the combined prices qualify and V beats the frozen estimate
at both densities. Independent numerical replay required.

Use one supervised free zero-balance Colab T4 per shape,
720-second work limit per allocation. Check release and meter.
Start with shift four. Proceed to shift one only if the
first device and matched prices pass. Retain all observations.
A setup failure before timing may be recovered after release.

## Source checks

The [driver](gfn_ring_campaign_t4.py) generates 58 files
per point. The independent local Clang 22 host and sm_75
syntax checks and all three C++ validators passed both builds.
Together they used 3.49 CPU seconds with peak RSS 116,604,928
bytes on M4. All 3,197 exponent bits matched for each shape.
SHA-256 of the sorted source digest maps and mixed triples
by block follow.

* Four `740d281f45a26d0b378754b74c0e6fbaffdd9da9f433a7babaf086ad97e0a491`,
  prefix 0x1384FA3E, counts 197, 202, 196, 201.
* One `05da51032c13172f03e7f24b05251a43291a78e4e5687724a61908fecf28f6d4`,
  prefix 0x1113F088, counts 183, 208, 196, 197.

## Timing diagnostics chosen before receiving the first report

[Independent checks](gfn_ring_campaign_replay.py) on both
synthetic 691-line trials combined the earlier sustained traces
and the split pilot's two resource lines. Both accepted the
intended case and rejected nine damaged transcripts per point.
Both historical cooperative prices were reproduced to six decimals.
The main check took 4.43 CPU / 4.46 wall seconds with peak RSS
94,650,368 bytes. A separate implementation checked the generated
wiring and both manifests, rejected 16 damaged transcripts and
eight timing failures, and priced the historical timings to
nine places. The independent exponent check enclosed each
prefix at 3,520-bit precision.

The [midpoint trial](gfn_midpoint_t4.md#execution-position)
shows an execution-order gap of several percentage points.
Compare the raw results with a log-time contrast that cancels
quadratic drift in each four-launch visit, fixed differences of
P and Q and any common slot profile shared by the two visits
in a reversed pair. Use each fixed input within each phase as
a separate cell. Average the outer-slot contrasts with total
weight .1 and the inner ones with total weight .9 per cell.
Use the corresponding original-time weights across cells.
Report fixed-input wins, both phases, the pooled estimate and
the smallest within-pair change in third differences consistent
with erasing it under that model. Verify the contrast exactly
and run it on the old sustained trials and the failed midpoint
test as controls. These diagnostics have no effect on acceptance
or on the price calculation.

For the last diagnostic intersect the two constraints when a
cell has two pairs of the same type. This gives a minimum
feasible drift allowance for the data themselves. Report
whether the upper endpoint at that minimum already allows
the pooled saving to vanish. Allow a different intrinsic log
ratio per cell and a different common cubic change per pair.

## A sharp log-time bound for the four launches

In a fixed phase and part, let \(D=\log(t_V/t_O)\) and
\(K=\log(t_Q/t_P)\) denote the intrinsic ratios. Model each
observed log time as the log of that arm's time plus a common
function h of launch slot in that visit. Permit h to vary
between visits. For slot indices o,p,v,q in zero-based order,
compute from the observed times
\[
  W=\log(V/O)-\frac{v-o}{q-p}\log(Q/P).
\]
In OPQV, PVOQ, VQPO and QOVP order, the multipliers on
\(\Delta^3 h=h(3)-3h(2)+3h(1)-h(0)\) are respectively
\(1,1/3,-1,-1/3\). Equivalently, W is \(D-3K\) on
an outside visit or \(D+K/3\) on an inside one, plus that
multiple of the third difference. This follows by substituting
the four slot indices. The nuisance cancels for any quadratic.

Consecutive paired rounds reverse the order at each part.
If the within-pair change of the third difference has magnitude
at most \(\delta\), an outer pair mean A is within
\(\delta/2\) of \(D-3K\), and an inner one B is within
\(\delta/6\) of \(D+K/3\). The only convex weights that remove
arbitrary K are .1 and .9. This gives worst error \(\delta/5\).
It is sharp even for nonlinear estimators. The same all-zero
observations can come from either sign of
\((D,K)=(\delta/5,-\delta/10)\) by using the negative arm
effects in slot order as h. Both reach the allowed difference.
Independent rational checks passed all 48 phase, reversal
and part combinations, 384 drift extrema and 96 such pairs
of indistinguishable inputs.

Each part has three pair means of which two have the same type.
Intersect the group intervals. Write \(H=.1\min A+.9\min B\)
and \(L=.1\max A+.9\max B\). The admissible range is
\[
 [L-\delta/5,H+\delta/5],\qquad
 \delta\ge\max(\operatorname{range} A,3\operatorname{range} B).
\]
Every value is attainable since the two intrinsic linear
forms determine D and K and the third differences can be
chosen separately for each pair. The [diagnostic](gfn_ring_campaign_drift.py)
uses the midpoint per part and weights the exponentiated ratios
by observed O time fractions w. Take the largest minimum over
parts as the fit threshold. The first feasible allowance erasing
the aggregate improvement is the larger of that threshold and
\(-5\log\sum_i w_i\exp H_i\).

| Historical control | Faster parts | Pooled contrast saving | Fit threshold | Erasure threshold | Saving range at fit |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cooperative vs ordinary, four | 24/24 | 7.941454% | .052930 | .426046 | 7.191 to 8.686% |
| Cooperative vs ordinary, one | 24/24 | 2.989342% | .049814 | .161665 | 2.212 to 3.760% |
| Midpoint vs cooperative | 9/24 | −.118831% | .069629 | .069629 | −1.298 to 1.046% |

The control replay used .75 CPU / .86 wall seconds with
peak RSS 75,825,152 bytes. The data give a lower bound on the
drift required by the model. They supply no upper bound.
Arm-specific thermal responses or effects of earlier arms can
invalidate the model. The contrast is a sensitivity diagnostic.

## First workload on the T4

On \((893218207024)^{2^{23}}+1\), [100,251,899 digits](gfn_ring_sustained.md#what-the-inputs-establish),
all reference and damage checks, the 40 restored and final
images, and all 14 resource checks passed. Both split kernels
used 64 registers and the expected 65,536 bytes dynamic
shared memory. All monitored stack, local and spill counts
were zero.

| Arm | Total milliseconds | Mixed ms/step | Plain ms/step |
| --- | ---: | ---: | ---: |
| O original ring | 20,021.872366 | 4.280668 | 4.275610 |
| P paired | 22,448.890543 | 4.818917 | 4.773934 |
| V split | 19,051.613094 | 4.073172 | 4.068470 |
| Q duplicate | 22,414.641804 | 4.804668 | 4.773763 |
| F faster paired per slice | 22,179.362194 | 4.761313 | 4.716356 |

V saved **4.845997%** against O and **14.102070%** against F
on 4,680 scored steps. V won 105 of 144 direct O comparisons
and all 144 F comparisons. The largest half drift was .374778%
and largest paired half gap .345062%. Neither null comparison
passed. Phase-start clock readings spanned 630–870 MHz at
76–77 °C during scoring.

| V vs O, % saved | First slot | Second | Third | Fourth | Last pair first |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed | 4.844180 | 4.398827 | 5.856663 | 4.348169 | 5.148354 |
| Plain | 4.247226 | 4.618499 | 6.052012 | 4.528063 | 4.103803 |

Execution order mattered. PVOQ lost all 36 direct comparisons.
Pooling both V-first relative orders still saved 2.019733% mixed
and 2.068431% plain. V later saved 7.599738% and 7.553864%.
A separate integer replay found 144 wins when matching each
V visit to O in the same slot on the adjacent reversed visit.
The minimum gain was 2.828571%. An additional stress chosen
after the first results takes the slowest V and fastest O on
each input, once with any slot, once with identical slots.
Repeat both on the second workload.

The report SHA-256 was
`1ad2eaf3e894724db67b1cfb9ee2661f75a3853897854836e66c3cbf1284f386`
on attempt `e8313ca449ed4be991733d2b57fdeb79`. Build 25.372 s,
trial 427.994 s, receipt at 490.194 s. Six polling timeouts
were followed by checks of the same worker. The supervisor
used 16.16 CPU / 561.45 wall seconds, peak RSS 121,634,816
bytes. The assignment disappeared before the usage counter
cleared.

The original controller timed out during that delay. Under the
same lock, the saved attempt, source and report hashes were
checked again. Release was verified at 799.182 s and a separate
meter read showed no assignments and zero rate. All 40 usage
checks passed at zero balance, peak 1.32 CU/hour. The inclusive
elapsed equivalent was .293033 CU and the metered charge was zero.

The additional worst-visit comparisons gave 0/24 wins across
arbitrary slots (−2.619209%) and 96/96 within identical slots
(+4.553989%, minimum +2.181140%). The log-time diagnostic gave
24/24 gains, 5.338618% pooled, minimum fit allowance .036324
and erasure threshold .281151. This supports the importance
of matching launch positions when interpreting the saving.

| First point only | Mixed ms | Plain ms | Nominal T4-years | .99 density |
| --- | ---: | ---: | ---: | ---: |
| Original ring | 6.529896 | 6.533374 | 113,543.967481 | 114,678.916330 |
| Paired | 7.252794 | 7.198244 | 125,472.146180 | 126,727.845661 |
| Split | 6.221958 | 6.228952 | 108,420.345007 | 109,503.311521 |
| Adverse split vs paired | 6.409200 | 6.450046 | 111,633.898779 | 112,749.275383 |

The first matched nominal reduction is 4.512457% vs O.
The separate calculation reproduced phase prices and costs
to nine decimals. Both device and price checks qualify the
second input. The closed replay took 4.32 CPU / 4.38 wall
seconds and 94,584,832 bytes peak RSS. When computing savings
use the reconstructed frozen rates at full precision, since
subtracting six-place published totals can change the last
reported decimal of the difference.

## Additional transfer stress before the second result

The earlier published O price and the new measured O price
can differ, even when V beats O directly. Quantify the
sensitivity to using O as a second time reference. For each
phase use the larger of its frozen O rate and its concurrent
O rate under the paired transfer. For every input and slot
take the ratio of the sum of V times to the sum of O times
at that same slot on the same input parts. Include the
hot first-slot ratio in the last pair. Multiply the reference
by the largest ratio for the phase. Charge the larger of this
and the original V rate, then report both campaign totals
with common boundary fees at least equal to the frozen fees.
This is a stress comparison. It keeps the timing and
acceptance criteria fixed.

## Second workload

The [100,076,932-digit input](gfn_ring_sustained.md#what-the-inputs-establish)
was \((851333918498)^{2^{23}}+1\). The two measured launches
use separate assignments. Both check only short trajectories.
All device correctness, resource and source checks passed for
the second point. The 14 kernel resource records matched the
first run. Scored clock samples ranged from 360 to 630 MHz at
77 °C. The largest absolute half drift was .550453%, maximum
paired half gap .458687%, with zero duplicate wins under the
decision rule.

| Arm | Total milliseconds | Mixed ms/step | Plain ms/step |
| --- | ---: | ---: | ---: |
| O original ring | 26,392.910970 | 5.648545 | 5.630194 |
| P paired | 31,629.286058 | 6.758494 | 6.758292 |
| V split | 25,638.475480 | 5.461300 | 5.495845 |
| Q duplicate | 31,601.967904 | 6.763916 | 6.740844 |
| F faster paired per slice | 31,013.767301 | 6.634989 | 6.618504 |

V saved **2.858478%** pooled vs O (105/144 wins) and **17.331954%**
vs F (144/144). The mixed and plain gains over O were
3.314926% and 2.386231%. All position groups passed.

| V vs O, % saved | First slot | Second | Third | Fourth | Last pair first |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed | 3.085295 | 2.835901 | 4.309274 | 3.100228 | 2.988465 |
| Plain | 1.662210 | 2.113918 | 3.650406 | 2.213055 | 1.963460 |

**The V-before-O timing requirement failed.** Both phase
comparisons lost. When V ran later, V saved 6.760294% mixed
and 6.514556% plain. Again PVOQ lost every direct comparison.
Pairing each V timing with the corresponding O visit at
the same input and slot gave 143 wins in 144 comparisons.
The loss was 6.172664% at plain part zero, V in round 16
and O in round 17. The stress with the slowest V and fastest
O gave 0/24 wins (−6.640549%) for unrestricted slots and 95/96
(+2.473680%) with slots fixed. The log-time diagnostic gave
24/24 gains and 3.241162% pooled saving. Minimum fit allowance
.048050, erasure threshold .178450.

### Decomposing the order failure

After seeing both results, factor the measured V-before-O
ratio as
\[
  \frac{\sum V_{\rm early}}{\sum O_{\rm late}} =
  \frac{\sum V_{\rm early}}{\sum O_{\rm early}}
  \frac{\sum O_{\rm early}}{\sum O_{\rm late}}.
\]
For every early V use the same part and slot in the reversed
visit to find the early O. The late O is the original direct
comparator. Every sum includes 36 visits per phase. This
identity requires no drift model.

| Input | Phase | Split saving in matching early slots | Early O extra time vs late O | Direct V saving |
| --- | --- | ---: | ---: | ---: |
| Four | Mixed | 4.620990% | 2.727285% | 2.019733% |
| Four | Plain | 4.434328% | 2.475676% | 2.068431% |
| One | Mixed | 2.960053% | 3.302003% | −.244209% |
| One | Plain | 1.888719% | 3.863268% | −1.901582% |

At shift one the early-to-late difference for O is large
enough to account for both reversals. The launch sequence
and the clock response can interact. A sustained run using
only one engine would have a different sequence. Keep the
failed direct comparison in the verdict.

Attempt `d4cc843469b14b8b9218dce26e9bc360`,
report SHA-256 `2ff9e8e9f059234ced7f0628f71c560d680adbee25dc65971db8060a12afcb8d`.
Build 25.574 s and trial 528.093 s. Report at 565.410 s
after 170 checks at zero balance and peak 1.32 CU/hour.
M4 controller 62.35 CPU / 636.29 wall seconds, peak
121,700,352 bytes. Release again outlasted the original
controller's meter wait.

The second meter returned to idle and the release was verified
under the original lock at 885.605 s. A separate read confirmed
zero assignments and zero CU/hour. The elapsed equivalent
including lag was .324722 CU. Both receipts show **zero
metered compute units**. The independent closed replay checked
distinct assignment and notebook identities, order of release,
both trial digests and every meter record.

## Combined decision

Across 9,360 scored steps per arm O took 46.414783 s, V
44.690089 s, and F 53.193129 s. The descriptive saving was
**3.715831%** vs O or 15.985224% vs F. There were 287 wins out
of 288 adjacent reversed-visit comparisons at matching positions.
Each input replayed 24 parts six times. The result does not
supply 288 independent samples of candidate behavior.

The first workload sets both conservative phase rates in
the original price test, so the combined rates and totals
equal its single-point prices. The worst same-slot ratios
come from the second workload, second slot mixed and first
slot plain. They give 6.344715 / 6.424775 ms using the
second fee reference. Common draw and export charges are
23.203218 / 7.853344 ms.

| Frozen plan | Nominal T4-years | .99 density T4-years |
| --- | ---: | ---: |
| Previously credited | 112,812.853202 | 113,940.192066 |
| Split sensitivity | 108,420.345007 | 109,503.311521 |
| Additional launch position stress | 110,665.870186 | 111,771.218754 |
| Adverse paired repetitions | 111,633.898779 | 112,749.275383 |

The nominal split price would save 4,392.508195 T4-years
(3.893624%, 1.040514×) against the previous projection.
The independently calculated prices agree to nine places.
**Credit zero time from this test** because the second
workload missed the direct order criterion. The independent
calculation reproduced the failure. It also reproduced
the launch-position and adverse costs separately.

### Applying the later shared budget

The [shared width budget](gfn_wave_shared.md#prices-at-the-two-crossings)
became available during this benchmark. Reconstruct the two
selected plans with the separate survival floors in
[gfn_wave_shared.py](gfn_wave_shared.py), using the first member
of the selected tuple returned by crossing. Re-evaluate each
plan's price with each pair of measured rates and the common
draw and export charges, adding three days as in search.
All four rate pairs have the plain phase more expensive,
so they use the upper moved-block counts. The plans cap
initial jobs at 1,569,989 / 1,585,854 and retain modeled
discovery and proof probabilities .5000883204100456 /
.5000884087764355 including proof and independent replay.

| Shared budget | Nominal T4-years | .99 density T4-years |
| --- | ---: | ---: |
| Credited cooperative rate | **112,759.192304** | **113,882.749193** |
| Concurrent O sensitivity | 113,490.673916 | 114,621.956129 |
| Split sensitivity | 108,369.451425 | 109,448.903152 |
| Additional launch position stress | 110,612.448197 | 111,713.930417 |
| Adverse paired repetitions | 111,580.786308 | 112,692.415143 |

This reprice retains the original 46-bit census, assumed
deeper supply, prime density, retry model, audit and verification
reserves. The 4,389.740880 nominal T4-year gap is an uncredited
sensitivity. There are no new prime labels.

## Reproduction and next measurement

Replay the archived allocations locally with the two commands
below. The main replay took 4.69 CPU / 4.83 elapsed seconds,
peak RSS 95,043,584 bytes. The diagnostic took .94 CPU /
.98 elapsed with 76,972,032 bytes. The separate shared reprice
used 1.22 CPU / 1.32 elapsed and 81,199,104 bytes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_campaign_replay.py e8313ca449ed4be991733d2b57fdeb79 --replication d4cc843469b14b8b9218dce26e9bc360
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_campaign_drift.py --four e8313ca449ed4be991733d2b57fdeb79 --one d4cc843469b14b8b9218dce26e9bc360
~~~

The next test should measure the intended workload with
one engine running continuously across a checked interval.
Compare the original and split schedules in balanced blocks
with identical restores and no paired engine between them.
Use independent data and keep the two orders visible. Test
the order-sensitive second input first. The current repeated
four-engine sequence cannot determine sustained solo rates.
