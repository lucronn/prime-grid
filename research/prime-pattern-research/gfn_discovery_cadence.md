# Equal timers at the full protected interval

## Protocol frozen before a second allocation · December 21, 2026

The [first connected comparison](gfn_discovery_continuous.md#timing)
observed 1.051211% less mixed GPU time from one long cooperative
call. The control recorded three extra markers within each
1,584-step interval. At the current nominal budget a 1% cut on
the first 298 spans' full mixed intervals alone would be worth
about 862 T4-years. Replicate with the same two timing markers
on each arm, reverse the opening order, include the other phase
and compare against the earlier shift-four engine V.

### Physical workloads

* Reuse the 100,157,849-digit d = 538 base. Start both mixed
  and plain from the checked step-28 witness 3 prefix. The
  next 1,584 mixed steps consume 799 triples and reach step
  1,612. A separate 1,537-square branch measures the plain
  suffix workload. Preserve signed parity across every call,
  including the final odd plain step.
* Use one unscaled twelve-field reference trajectory per phase
  from literal 3. Preserve the seven damage tests and the two
  opposite warm wraps. For each pair use fresh independent
  midpoints, one common redraw, and restore the exact same
  compact image and draw table before each arm. Check every
  publication by the reverse lift, test a cold restoration and
  compare both arms bit for bit. Verify all paired endpoints
  independently by the unscaled reference and GMP. Require the
  full device and source checks. Any mismatch rejects the run.
* S uses 48 consecutive calls of 33 mixed steps or 47 calls of
  32 plain steps and one of 33. The extra plain step completes
  the interval with 48 exits. F uses one call per interval.
  V also uses one full call. The [earlier V calibration](gfn_discovery_match.md)
  used shorter calls. This gives V the same opportunity to
  save exits. Use V's own shift-four radix, exponent, four
  independently verified blocks, GMP prefix, six-field reference,
  18 damage probes and pre/post whole-image checks.
* Each arm uses one CUDA start and stop event per interval,
  with synchronized host wall time and elapsed midpoint also
  recorded. Arithmetic timing excludes input restore, checks
  and sampling. Account for conversions and random generation
  separately. Before scoring, prepare the older V references
  and the ordinary mixed and plain trajectories. Require at
  least 74 °C at every scored boundary for a hot comparison.
* Run six rounds, mixed then plain. Mixed uses FSV, SVF, VFS,
  VSF, FVS, SFV. Plain swaps F and S. Use all twelve groups
  and every slot. In each phase every arm occupies every slot
  once per half. For slot number t from 0 to 35, the sums of t
  and t² are identical across arms within each phase. The two
  phases together also equate the sums of t³ for F and S.
  These are balances in slot order. Actual durations can differ.

### Decisions and model

Require pooled event savings ≥1% for F over S. Require F to beat
S and V on event and wall totals in each phase for each half
and for each F/S order. For each arm and phase require absolute
relative drift from first half to second half ≤2% in both clocks.
Report the worst pooled result after omitting one round. Also
estimate the paired log time ratio after removing any common
quadratic drift in elapsed midpoint. Within each phase-half
write δ_j for the F minus S midpoint and m_j for their mean.
Weight the three log ratios proportionally to
(m₂−m₁)/|δ₀|, (m₂−m₀)/|δ₁| and (m₁−m₀)/|δ₂|. The alternating
signs give zero weighted sums of δ and mδ. This is a sensitivity
diagnostic since the measured times enter these weights.

For each phase form six event rate triples in ms per step,
the two half means, two componentwise half maxima and two
order means. Within each triple keep contemporaneous ratios.
With max over these samples, set

~~~text
V* = max(archived V rate, observed peak V)
S* = max(archived S rate, observed peak S, V* max(S/V))
F* = max(observed peak F, V* max(F/V), S* max(F/S)).
~~~

Price the current S schedule and a hybrid using F only for
312,013,152 mixed and 1,048,234 plain full-interval steps per
primary. Use S on all retries, partial intervals and remaining
work. Keep both stress schedules, all historical allowances
and the 164-replay sensitivity. For S take componentwise peaks
across historical S and new S boundary costs. For the hybrid
also include the historical F redraw peak 27.069290 ms and
new F maxima. Count timing credit only after the arithmetic
and timing requirements pass, the raw receipt is independently
checked and every proposed budget beats matched S, historical
S, matched V and the fixed nominal V cap. Price all three R
density scenarios. No new primary search or 42-bit labels.

Use one free T4 when idle with the existing zero-balance checks,
watchdog and release procedure. The 56,178 timed steps should
take about 225–330 s based on the prior measurements and
calibrated rates. The unscaled reference at 42.4 ms per step
adds about 134 s. Allow 780 s including the V references,
compilation and full-image checks. Use a single low-priority
thread locally. Preserve all attempts.

### Receipt contract before allocation

Pin 84 staged files to SHA-256
`4f590b3c533bd8768041fd6abf4ea6a1a0bb381867c1bd73bb663046f8ada59c`.
The [worker](gfn_discovery_cadence_t4.py) builds separate V and
R units. The final local preflight produced 63 distinct device
kernels. Include event creation and destruction on each host
clock. Charge the odd-step parity copy to the plain publication.

The [receipt reader](gfn_discovery_cadence_receipt.py) expects
258 lines. Consume the 88 original V records with one extra
step in the last plain slice, eight R resource and warm records,
then three ordinary timings at 28, 1,612 and 1,565. For round r,
phase p use warm index (0,1,1,0,0,1)[r] XOR p. For each of the
twelve groups read BEGIN with entry, generation and redraw costs,
then SENSOR before each TIMED record and after the group.
TIMED includes step count, triples, event and wall totals and
wall midpoint, with BOUNDARY for S and F export and cold costs
immediately following their timings. Require positive finite
times, event and host disagreement ≤2% of event, chronological
nonoverlap to within .000002 ms rounding, and sufficient trial
duration for all separately charged work. Validate two CHECK WARM
records and twelve CHECK PAIR records each followed by CHECK COLD
for S then F, and the final success line. Shared generation and
redraw enter both price schedules. The synthetic test passed
and rejected 25 damaged records and a cold measurement boundary.

### Independent short-ring arithmetic control

During the T4 trial, before receipt, repeat the [ordinary host
harness](gfn_discovery_ordinary_host.cpp) in a temporary directory
at n = 32 with the archived d = 538 headers. Replace the short
branches by the two full schedules from the same checked warmup.
At all 48 exits per branch compare to a direct GMP power using the
prefix of length 29 + i for mixed and 0x1999FB1F shifted by i for
plain. Require every coefficient, residue, wrap and exponent
comparison to pass with the existing undefined-behavior checks.
This tests the workload and reference, independently of CUDA timing.

All 3,149 transitions at n = 32 agreed in 1,209,216 residues.
The 97 direct powers and 8,192 carry controls passed. The
low-priority host check took 1.94 CPU seconds and 2.49 elapsed
seconds with 146,227,200 bytes peak resident memory.

### Scale check against the preceding budget

For the [actual d = 538 exponent](gfn_discovery_ordinary.md#unscaled-reference-and-exactness),
330,619,678 mixed and 2,097,151 plain steps at the earlier
5.451383687508 and 5.423939039535 ms rates would take
20.992 T4-days. Dividing the preceding 99,215.691838 T4-years
by 1,600,004 funded positions gives 22.649 T4-days each,
including prorated screening, recovery and verification.
The first 4,780 steps are .001436657% of this one exponent.
All mixed replays in the cadence test stop at step 1,612,
and all pure-square replays fork from the warmup for timing.

Using the [assumed prime rate](gfn_prime_dependence.md) at
81.773 bits, p = 1.781072417990198 × 81.773 / 333192839,
gives about one prime per 2,287,727 deeply screened inputs.
Independent labels at that rate would give 50.3110% gross
for 1,600,004 positions, or 48.5426% with a 5% lower rate.
The [nominal delivery calculation](gfn_discovery_parity_grid.md#dependence-on-repeated-five-sets)
includes further debits, yielding 50.008852%. The
[measured pool](gfn_discovery_parity_siblings.md#direct-check)
contains 3,692,511 unresolved inputs at only 41 bits. Both
the deeper supply and the assumed prime rate are extrapolations.
Discovery priority against other researchers is outside this model.

## Matched T4 result · December 21, 2026

**The standard parity design saved 18.411536% of arithmetic
time against the older V control.** Using one long call (F)
instead of 48 short calls (S) saved another 0.904358% against S.
F beat both controls in all twelve groups on both clocks. The
additional gain fell .095642 percentage points short of the
preregistered 1% cutoff. Keep S for campaign estimates.

| Workload | V ms/step | S ms/step | F ms/step | F saving vs S | S saving vs V |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed | 4.365114 | 3.553717 | 3.520171 | 0.943967% | 18.588223% |
| Plain | 4.344566 | 3.552613 | 3.521935 | 0.863526% | 18.228585% |
| Total ms, 18,726 steps each | 81,551.627355 | 66,536.720215 | 65,934.989747 | 0.904358% | 18.411536% |

The mixed comparison moved from 1.051211% in the earlier trial
to .943967% here. The new run also changed interleaving, hardware
assignment, exponent positions and redraws. This comparison
cannot isolate the effect of the earlier three event markers.
V and S use their own bases and correct exponents, with 796 and
799 triples respectively in each mixed interval. S and F share
the exact same input and fresh midpoint table in each pair.
All 56,178 scored steps repeat two workloads on one device.

### Stability and independent arithmetic checks

* GPU time saved by F against S ranged from .714670% to
  1.081532%. The minimum pooled gain after dropping one round
  was .877628%. In the mixed phase F saved 1.015180% going
  first and .872730% going second. Plain savings were .889734%
  and .837371% respectively.
* The host clock gave .904306% pooled and .877577% at the
  worst omission. Correcting for quadratic drift in elapsed
  midpoint gave .905821% on device and .905771% on the host
  using equal log weight for the four phase halves. Maximum
  absolute drift was .275512%. The 48 sensor readings ranged
  from 735 to 1,185 MHz and 76 to 78 °C.
* The ordinary warm, mixed and plain paths took 1,192.421717,
  66,986.936946 and 64,997.165108 ms. All 38 full-width GMP
  checks passed across 2,097,152 positions, covering both
  warmups, twelve common endpoints and 24 cold restores.
  Every paired endpoint also matched in all 23,068,672 words
  and all parity bytes. V passed all 12 restorations and
  endpoint checks against the precomputed images, including
  the 385-step last plain reference block. Both sets of damage
  controls passed. The longest checked prefix is still
  [4,780 steps](gfn_discovery_continuous.md#connected-t4-result).
  The benchmark base remains unresolved.

## Conditional costs

The [timing calculation](gfn_discovery_cadence_rates.py)
transfers the six prespecified summaries per phase to conservative
ms/step. Historical rates bind for V (6.480088699308 mixed,
6.519932731608 plain) and S (5.451383687508, 5.423939039535).
The corresponding exploratory F rates are 5.403807814730 and
5.381202094991. New export, cold import and redraw peaks were
6.995847 / 9.132520 / 26.809973 ms for S and
7.115959 / 11.469817 / 26.809973 for F. The combined peaks
used by the [cost calculation](gfn_discovery_cadence_cost.py)
were 8.930090 / 11.726976 / 26.891851 for S, with only the
redraw changing to 27.069290 for the hybrid.

| Assumed density | Adopted S T4-years | Exploratory hybrid pilot | Hybrid integration | Potential saving |
| --- | ---: | ---: | ---: | ---: |
| 1 | 99,215.691838 | 98,462.765567 | 98,425.417550 | 752.926271 |
| .99 | 100,183.012247 | 99,422.479557 | 99,384.461806 | 760.532690 |
| .95 with stronger supply | 104,302.202337 | 103,509.278839 | 103,468.374566 | 792.923498 |

The hybrid passed the cost test in all three scenarios and
missed the timing test. The independent calculation first
included six additional individual-round ratios, giving a
smaller nominal saving of 697.709133 T4-years. Replaying
the six preregistered summaries alone reproduced 752.926271,
or .758878%. These figures are exploratory. The adopted
nominal budget saves **11.827626%** against 112,524.691365
T4-years for V at the modeled delivery target near 50%.

The independent ordinary paths took 42.289733 and 42.288331
ms/step. The earlier 42.373081 ms/step is still slower.
Using that ordinary verifier throughout adds 65.511539 T4-years
for 164 replays, bringing nominal S to 99,281.203377.
Carrying the verifier increment to twelve decimal places
before adding it reproduced the earlier .99 total to the
last printed digit.

## Receipt and reproduction

The [report](<../experiments/short-transform-332268407/race/cuda-gfn-discovery-cadence-four/da27526b9c6e43198f6df4a8f4df0b01/report.json>)
has SHA-256 `fbb1871da47c886c0062cff1177a1500718243f466068579b40611956f798663`.
The independent reader checked all 84 source hashes, the
3,197- and 4,781-bit schedules, the 63 CUDA entry points,
all 258 records and the release. Four status queries timed
out. The controller continued polling the same assignment.
Build took 35.384 s, the trial 634.523 s and receipt arrived
680.577 s after the request. The initial release check timed
out while aggregate usage lagged the empty assignment list.
Reconciliation under the same lock completed at 898.208 s.
All 123 meter samples (local file `budget.json`)
passed with zero balance. Peak rate was 1.32 CU/hour and
elapsed equivalent including accounting lag was .329343 CU.
Metered charge was zero. The final live status confirmed
zero assignments and zero CU/hour.

| Low-priority M4 work | CPU seconds | Elapsed seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| Final worker and PTX preflight | 12.34 | 13.14 | 233,848,832 |
| Synthetic receipt checks | 1.00 | 1.22 | 79,593,472 |
| Controller through initial release check | 46.93 | 751.97 | 134,053,888 |
| Release reconciliation | .87 | 147.20 | 86,245,376 |
| Final independent replay | .07 | .10 | 20,414,464 |
| Final offline verification and pricing | 9.85 | 9.87 | 180,240,384 |

Use the [low-priority prefix](gfn_discovery_survival.md#reproduction-and-resources)
for these offline checks.

~~~text
gfn_discovery_cadence_t4.py
gfn_discovery_cadence_receipt.py
gfn_discovery_cadence_rates.py
gfn_discovery_cadence_cost.py
gfn_discovery_cadence_t4.py --verify da27526b9c6e43198f6df4a8f4df0b01
~~~

Retire additional timing-only repeats of this exit change.
The projected gain depends much more on sustaining parity
throughput across different bases. The next low-cost test is
to generate the extreme plans across the 61 multipliers and
check for changes in the compiled arithmetic path before
choosing another hardware test.
