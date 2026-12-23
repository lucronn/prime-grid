# One call per interval with the skipped transform

## Protocol · December 21, 2026

The [long-call trial](gfn_discovery_cadence.md#matched-t4-result--december-21-2026)
and [skipped arithmetic trial](gfn_discovery_skipped.md#t4-outcome--december-21-2026)
each saved less than 1% pooled. A joint saving of 1.5% in both
phase rates at otherwise fixed costs would save about 1,314
T4-years over the guaranteed full intervals. Both changes touch
the same calculations. Directly time the combination before
pricing it.

### Before device results

Use the [combined driver](gfn_discovery_joint_t4.py) with one
guarded zero-balance T4 assignment at d = 538, followed by an
independent assignment at d = 484 if the first comparison passes.
Apply the existing watchdog, 840-second work ceiling per
assignment, release reconciliation and receipt validation.
Use one low-priority host thread, no new prime search and the
same two previously checked benchmark inputs. Keep the 42-bit
outcomes sealed. Preserve attempts. The d = 538 manifest is
1618a1ca262a3cd4b6843f115405c7dd8b5137bb14d9a06845b39bc4b161cbcb.
The original staged benchmark retains its source hash.
Use d = 484 with the other five variable fields and the other
boundary plan, opposite first multiplier, a four-times-even base
and a fresh set of midpoint draws.

* S runs the original 48 calls of 33 or 32/33 steps. K runs
  the skipped transform and its own root bank in a single call
  ending at the same point. Check the two sets of cooperative
  resources. Use the [previous eight rounds](gfn_discovery_skipped.md#arithmetic-and-timing)
  with each group sharing the exact input, draws, addresses
  and multipliers. Record 49,936 steps per assignment on GPU
  events and host clocks. Charge all extra K root setup.
* Use the 28-step warmup on opposite sides of the first wrap,
  the 1,584-step mixed prefix and the 1,537-step plain branch
  from that same warm start. Check the seven damage controls.
  Validate the unscaled reference from literal 3 including
  799 mixed triples at d = 538 and 800 at d = 484. Require
  exact raw agreement between S and K on the 16 live and
  16 cold image pairs in all 23,068,672 words and 2,097,152
  parity bytes. Only after exact equality use one independent
  twelve-field plus GMP comparison per common image, plus four
  separate warm comparisons. This saves 32 redundant comparisons
  per assignment and detects a mismatch before timing acceptance.
* Use the same 1% pooled arithmetic criterion on both clocks.
  Require all 48 readings at least 74 °C. In each phase check
  at most 2% absolute drift by half for each arm. Require
  positive savings for the phase as a whole and for every
  half, starting order, wrap and single-round omission. Use
  the [receipt checker](gfn_discovery_joint_receipt.py) for
  all predeclared tests.
* Additionally require at least 1% elapsed savings on the
  eligible intervals in each of those 15 groups per clock.
  Weight phase interval means by 196,978 and 682, respectively
  312,013,152 mixed and 1,048,234 plain steps. The order and
  wrap groups select the same condition within each phase.
  Report estimated savings over each full primary, keeping
  S for all other work. Also report the all-K sensitivity.
  Ratios of sums of positive durations are monotone in the
  mixed/plain count ratio. Use the two extreme phase pairs
  (313318141,18874367) and (330727760,2097151) from the
  61-multiplier price envelope to check the all-K mixture.
* In each phase use the largest observed K/S ratio over
  both clocks, all 15 groups and both trials. Retain peak
  observed step rates per arm and phase and all historical S
  rate floors. Take componentwise maxima for boundary charges
  including the previous long-call redraw peak. Charge K setup
  per primary and per premium-adjusted retry. Use S for partial
  intervals and retries. Require the higher of pilot and
  integration costs to beat both matched and historical S at
  all three densities in each assignment and in the joint
  calculation. Report each hardware outcome and the less
  favorable joint result. Hardware gains extrapolate to the
  unmeasured candidates and longer trajectories only by assumption.

### Arithmetic for the replication input

For the [d = 484 adaptation](gfn_discovery_joint_reference.py)
use \(C^{2^{21}}/(2(C/484)^2 11^{11})\) with 328,310,587
mixed and 4,194,303 plain steps. Check the first 4,781 bits
with outward integer rounding and both MPFR directions.
The first square of the shifted witness uses multiplier one.
Draws 1212 and 1220 straddle the 9/484 wrap threshold.
At d = 538 the first step triples, with draws 3284 and 3292.

The earlier high-limb constants were specific to the larger
d = 538 radix. Let M be the sum of half-moduli plus six for
the twelve-field reference. For d = 484, M = 4,953,473,030.
The largest quotient of a cofactor by \(C^2\) is 489, and
that of the full product is 291,522,545,346. The joined high
limb is bounded by
\(490M+6\cdot291522545346+1=4176337056777<2^{42}\)
including the rounded middle contribution. Checking the actual
integer bound in the generator keeps both generated d = 538
headers identical to the archived ones.

The d = 484 short-ring replay used 8.20 CPU seconds, 50.59 s
elapsed and 144,310,272 peak resident bytes. It checked 3,149
transitions, 1,209,216 residues, 97 direct GMP powers and 8,192
extreme carry probes at n = 32.

### Offline preflight and pinned replication

Both packaged workers imported in isolation and each SM75
preflight found 25 distinct device entries. S and K have
2,608 and 2,551 PTX instructions per cooperative kernel at
538 and 2,606 and 2,549 at 484. The latter 35-file manifest is
b916936195195b76109f3bdd576fdbcd0d40e4178374143f70a7bed053b737f0.
The synthetic controls checked both schedules, joint pricing,
a mixed-phase loss hidden by pooling, a weak wrap and 14 damaged
reports. The earlier checker also accepted its synthetic fixture
and rejected all 25 previous mutations.

| Check | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Pilot preflight | 12.64 | 28.90 | 222,707,712 |
| Replication preflight | 13.25 | 19.22 | 222,969,856 |
| Synthetic controls | 7.07 | 8.39 | 130,416,640 |

### Secondary coverage test before pilot receipt

Can we safely accelerate more whole intervals? The original
pricing takes the separate minima for mixed and plain steps.
Write S for the span length \(2^{20}\) here and \(s=v_2(d)\).
Every plain suffix has length \(2sS-1\). The total exceeds
\(316S+1537\) and is below \(318S\). Test the simultaneous
guarantee of \(316-2s\) complete pure mixed spans and the
equivalent of \(2s-1\) complete pure plain spans after the
short-tail rule. Exclude the first interval in each span.
This implies a common count of 315 whole spans versus 299
in the original charge. Check all 61 d values, their extrema,
all repartitioned tails, exact multiples, the equal-phase
and reversed-phase cost cases and an independent direct
interval enumeration. Require at least 4% more eligible steps
at every d. Apply the smallest additional reduction over all s
to each primary as a secondary price. Leave the decision on
both assignments with the original 299-span rule. Use the
same reference supply and fee assumptions.

### Simultaneous span bound

Write total length \(bS+r\), \(0\le r<S\). Then \(b\)
is 316 or 317. The mixed part has length
\((b-2s)S+r+1\), so at least \(316-2s\) whole spans
are exclusively mixed. Exclude the following span, even if
its final point is the last mixed step. This leaves
\(2s-1\) full plain spans and the tail. When \(1\le r\le1537\)
the [partition](gfn_checks.py) replaces the last whole
span and tail by two almost equal spans. Both are inside
the plain suffix since \(S+r\le2S-1\). Each has at least
341 full plain intervals after omitting the leading interval.
Together they cover the same 682 intervals guaranteed by a
single full plain span. At r = 0 all spans are complete.

The [coverage replay](gfn_discovery_joint_coverage.py)
checked all 1,537 short tails, 122 endpoints for the 61
multipliers and 30 additional boundary cases. The realized
shift counts s are 1, 2, 3, 4, 5 and 9. Let M = 1,047,024
and P = 1,048,234 be the step counts in 661 mixed or 682
plain intervals. The certified coverage ranges from
328,765,536 mixed plus 1,048,234 plain at s = 1 to
312,013,152 mixed plus 17,819,978 plain at s = 9.
This increases eligible steps by 5.351150% to 5.357334%.

For savings x and y in ms per mixed and plain step,
the extra time saved at s is
\((18-2s)Mx+(2s-2)Py\) ms per primary. Its minimum over
all inputs is \(16\min(Mx,Py)\) by linearity and the two
observed extremes. This discount uses the same root setup,
draws, checks, recovery and exit charges. It extends the
covered portion of each primary and depends on the measured
rates transferring to those portions. The increase in
coverage describes step counts only. The replay used 8.25
CPU seconds and 130,547,712 peak resident bytes.

### Transfer sensitivity, specified before the second receipt

The historical rates used for pricing are slower than those in
the first matched trial. Transferring a percentage at a slower
rate can credit more milliseconds per interval than the device
actually saved. For a separate check, take the smallest mean
S minus K **milliseconds per interval** over the same 15 groups,
both clocks and both inputs, separately for mixed and plain.
Also try the minimum individual pair difference in each phase,
preserving losses. Use the same 196,978 and 682 interval counts,
the same peak charges and the same additional root setup.
Compare with zero transfer and report the extra cost per changed
interval that would consume the projected saving. These checks
are descriptive. The original decision rule still applies.

The receipt labels warm 0 and warm 1 denote the two starting
images. Their physical witness wrap bits are 1 and 0 respectively.
Earlier output labeled them by the image index as wrap 0 and 1.
The same observations are grouped together in both versions.

## Size and odds check

Both inputs have the form \(C^{2^{21}}+1\). Computing
\(2^{21}\log_{10}(C)\) from the [first base](gfn_discovery_ordinary.py)
and [second base](gfn_discovery_parity_kernel.py) gives
100157848.301543 and 100094047.574592. Thus the inputs have
100,157,849 and 100,094,048 decimal digits. The full exponents
require 332,716,829 and 332,504,890 steps respectively. The
mixed path reaches step 1,612, **0.000485% of one exponent**
to six decimal places. The plain path branches at step 28.
Eight repeats improve timing precision and exercise fresh draws.
The [earlier 4,780-step prefix](gfn_discovery_continuous.md#connected-t4-result)
is longer.

The [published odds](gfn_discovery_skipped.md#sanity-check-of-the-reference-odds)
give an assumed probability of about 1 in 2,316,050 after an
80.773-bit screen. The observed pool contains 3,692,511
unresolved inputs at [41 bits](gfn_discovery_parity_siblings.md#direct-check).
At 1,619,814 funded primary tests and 3,226,561 retry grants,
the independent gross probability is 50.311005%, or 50.008871%
after the modeled supply, recovery and delivery allowances.
A 5% density decline at fixed quota lowers these to 48.542675%
and 48.240565%. The timing comparison supplies no information
about that probability. The model also excludes competition
for discovery priority and the time to publish.

## Pilot · d = 538

The first run passed the timing and price checks. On the GPU,
the mixed times were 48,570.786132 ms for S and 47,820.416503
for K. The plain times were 47,177.703613 and 46,336.387695 ms.
All 16 pairs favored K. Pooled savings were 1.662361% on the
device and 1.662407% on the host. Adding fresh draw generation,
refresh, publication and cold restore to the host measurements
gave 96,305.958798 and 94,715.423906 ms, a 1.651544% saving.
This comparison covers the repeated intervals. The root bank
cost another 160.119797 ms. The separate reference took
1,196.389985, 67,065.453366 and 65,075.696636 ms for the
warm, mixed and plain paths.

The slowest group ratios across both clocks were .988040997
mixed and .983007032 plain. With the historical S rate floors
and updated boundary maxima, the standalone pilot model gives
98,768.979133 T4-years for S and 97,719.960515 for the hybrid.
Using the smallest absolute group savings of 72.355835 ms
mixed and 100.17407225 ms plain gives 98,033.933590 T4-years.
The smallest individual differences were 48.836426 ms and
78.241721 ms. Using these everywhere gives 98,272.497778
T4-years. All three calculations require extrapolation.

## Replication · d = 484

**The second trial failed the prespecified temperature and
drift checks.** K was faster in each of the 16 comparisons
on both clocks. The first four sensor values were 71, 72,
73 and 73 °C, below 74 °C. The other 44 ranged from 74 to
78 °C. Average GPU time per mixed interval rose from
6,284.90930 to 6,426.04065 ms for S and from 6,158.28760
to 6,312.14954 ms for K. Both increases exceed the 2% limit.
The corresponding host increases were 2.245388% and 2.498311%.
The comparison includes the first round and both halves.

| GPU timing | 538 | 484 |
| --- | ---: | ---: |
| S, total ms | 95,748.489745 | 100,376.191406 |
| K, total ms | 94,156.804198 | 98,611.664062 |
| Mixed saving | 1.544899% | 1.892170% |
| Plain saving | 1.783291% | 1.620104% |
| Pooled saving | 1.662361% | 1.757914% |
| Saving weighted by eligible interval counts | 1.545698% | 1.891256% |
| Weakest weighted group | 1.197740% early | 1.307862% S first |
| Worst omission, weighted | 1.454006% | 1.765578% |
| Peak mixed drift | 0.695009% | 2.498453% |
| Peak plain drift | 0.547650% | 1.696410% |
| Temperature range | 76–78 °C | 71–78 °C |
| Clock range | 675–1,245 MHz | 600–1,170 MHz |

For 484, S and K mixed times were 50,843.799804 and
49,881.748535 ms. Plain times were 49,532.391602 and
48,729.915527 ms. The host saving was 1.758386% pooled.
Adding generation, refresh, publication and cold restore
gave 100,958.464045 and 99,185.982690 ms, or 1.755654%.
K setup took 149.940528 ms. The ordinary paths took
1,200.332335, 67,298.129964 and 65,006.204670 ms.
The [midpoint drift adjustment](gfn_discovery_skipped.md#secondary-diagnostics-specified-while-awaiting-the-receipt)
gives 1.743887% GPU and 1.744350% host savings on this run.
This exploratory adjustment cannot establish steady-state rates.

All 32 live pairs and 32 cold-restored pairs across the two
assignments were bit-identical. All 72 reference comparisons
passed, including both warm states for both arms on both
inputs. The 15 groups overlap, and both clocks time the same
work. The two changes were tested together. The paired savings
include reducing the number of calls from 48 to one.

## Cost and decision

**Keep the previous 98,766.185452 T4-year estimate.** Both
individual price checks and the joint price check passed.
The failed replication timing check prevents adoption. All
new prices below are conditional estimates. The model includes
screening, checkpoints, retries, proof, 164 independent
verification runs and the [existing audit allowances](gfn_discovery_parity_rates.md#matched-prices).

The second input in isolation gives 97,622.599904 nominal
T4-years. For the joint model use the larger K/S ratios
.988040996561 mixed (538 early) and .986454421873 plain
(484 early). Using the historical S tariffs gives 5.386190571241
and 5.350468649520 ms/step for K. The new redraw peak increases
the historical S price by 2.793682 years at nominal density.
Both schedules use 8.930090, 11.726976 and 27.140806 ms for
export, import and redraw before the earlier allowances.
The K root charge adds .025409 years at nominal density.

| Relative density | Matched S | K pilot | K integration | K on all work, sensitivity |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 98,768.979133 | 97,720.966577 | 97,681.994805 | 97,647.047714 |
| .99 | 99,748.236586 | 98,689.637240 | 98,649.975504 | 98,614.971841 |
| .95 | 103,917.815461 | 102,814.138635 | 102,771.504048 | 102,736.294560 |

The pilot price exceeds the integration price in each row.
In the nominal case this would save 1,048.012556 T4-years
(1.061075%, 1.010725×) against matched S or 1,045.218875
(1.058276%, 1.010696×) against the previous estimate.
The corresponding conditional price per primary falls from
22.270674 to 22.034989 days, including shared costs. The
[older V comparison](gfn_discovery_parity_depth.md#matched-cost-results)
of 112,524.691365 years would imply cumulative savings of
13.155979%, or 1.151490×. Extending coverage to 315 spans
would save a further 56.058251 years. Pricing all 164 replays
at the slower measured ordinary rate of 42.486193 ms/step
would add 65.726746 years.

### What if only the measured milliseconds transfer?

For mean savings in ms per interval \(x,y\), subtract
\(1619814(196978x+682y)/31557600000\) T4-years from
98,769.004542. This starting value includes the latest peak
charges and the new root setup. The ratio row converts the
protective rates to differences using the historical tariffs.
The remaining rows directly use paired times or zero.

| Assumed transfer | Mixed ms | Plain ms | Nominal T4-years | Saving vs previous |
| --- | ---: | ---: | ---: | ---: |
| Phase ratios | 103.265896 | 112.923989 | 97,720.966577 | 1.058276% |
| Weakest group per phase | 72.355835 | 83.16271975 | 98,034.529094 | .740796% |
| Weakest pair per phase | 30.288574 | 27.184570 | 98,461.815863 | .308172% |
| Zero | 0 | 0 | 98,769.004542 | −.002854% |

Additional unpriced work of 103.021358, 72.115261 or
30.000002 ms per changed interval, respectively, would erase
the first three advantages against the previous estimate.
An independent reader reconstructed the timing checks and all
three positive projections. These scenarios describe different
transfer assumptions. None bounds future execution times.

The next decisive comparison would use a fixed unscored
warmup under the same mixed load, then a fresh balanced run
at 484. Require the thermal floor at the first scored boundary,
retain all eight rounds, both clocks and the original drift
limit, and record a failed start if the device stays cold.
An independent sustained run at later positions would still be
needed to test extrapolation.

## Receipts and reproduction

Both jobs used separate zero-balance T4 assignments with
CUDA 13.0.88. Locked reconciliation resolved the first release
timeout. The second controller retried one status query on
the same worker. A fresh account query after both releases
reported zero balance, zero assignments and zero CU/hour.
The combined metered charge was zero. The elapsed equivalents
were .227647 and .205255 CU at the 1.32 CU/hour ceiling.

| Assignment | Build s | Trial s | Receipt s | Release confirmed s | Meter checks |
| --- | ---: | ---: | ---: | ---: | ---: |
| 538 | 17.084 | 460.536 | 497.083 | 620.856 | 134 |
| 484 | 16.145 | 470.252 | 497.072 | 559.787 | 124 |

Controller CPU use was 100.65 and 50.31 seconds with peak
resident sizes 133,578,752 and 161,038,336 bytes. Separate
release reconciliation used .90 CPU seconds. The joint receipt
check took 2.42 CPU seconds and 131,858,432 peak resident bytes.
The 42-bit sample stayed sealed. No candidate was proved prime.

* [538 receipt](<../experiments/short-transform-332268407/race/cuda-gfn-discovery-joint-538/a48dec32b49b4a28af9730f3938977cb/report.json>) SHA-256
  `f845b07ec431d01a0afe33541b78ac94737dba85d1a8bd8e7006bbcc1279b9e9`.
* [484 receipt](<../experiments/short-transform-332268407/race/cuda-gfn-discovery-joint-484/1d961654afbc453f9eb3b9c95bbeb4d7/report.json>) SHA-256
  `1f95a1adcf07b8a56310631836ecac1a47907065e3965a66ed67f258002b87c8`.

Run in the project with Python 3.12, gmpy2 2.3.2, python-flint
0.9.0, NumPy 2.5.5 and google-colab-cli 0.8.1. These commands
read the local archives and run the offline controls.

```sh
python -B gfn_discovery_joint_receipt.py
python -B gfn_discovery_joint_coverage.py
python -B gfn_discovery_joint_t4.py 538 --verify a48dec32b49b4a28af9730f3938977cb
python -B gfn_discovery_joint_t4.py 484 --verify 1d961654afbc453f9eb3b9c95bbeb4d7
python -B gfn_discovery_joint_receipt.py --replication a48dec32b49b4a28af9730f3938977cb 1d961654afbc453f9eb3b9c95bbeb4d7
```

The final line of the joint check records
`Independent passes 538, 484 and combined True False False`.
The checker's exit status indicates successful execution of
the audit. Use the printed decisions to assess the experiment.
