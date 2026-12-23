# Repeating verified full-width GFN blocks under continuous T4 load

## Protocol fixed before the new device runs · December 21, 2026

Both [named-register receipts](gfn_warp_exchange.md#projection-at-equal-discovery-odds)
show a late slowdown. Test whether the time advantage persists when much
less time is spent checking reference outputs on the CPU between GPU
blocks. This benchmark measures the same arithmetic on fixed inputs.
It contributes zero additional candidates or independent prime trials.

### Diagnostic on the existing receipts

Within each interval compare its last two blocks with the first two.
Use total measured time for each arm divided by total steps. Keep all
six slice orders twice in each half. For a relative-order check, also
isolate the slices where the new kernel follows the control.

| Input | Last 792 mixed steps, ms per step | Time saved vs original | Saved vs rounded | Saved when following original / rounded |
| --- | ---: | ---: | ---: | ---: |
| Four | 6.101689 | 2.890089% | 2.433162% | 2.602077% / 2.082771% |
| One | 6.036948 | 3.019694% | 2.267064% | 2.576435% / 1.870611% |

These last two blocks contain about 4.8 seconds of GPU work per arm.
The final mixed block changed by −.638283% and +1.702796% from its
predecessor. The plain stream ended earlier, with +3.278513% and
+6.182216% changes. A sustained absolute rate remains uncertain.
An independent calculation matched both late comparisons.

### Controlled repeat

* Use [one free supervised T4](gfn_warp_soak_t4.py) at shift four,
  with a 390 s deadline and the existing watchdog and idle checks.
  Repeat once with the shift-one order reversal if the first trial
  passes the correctness and relative-time checks. A failure of
  absolute stability still makes an independent drift check useful.
* Start at the same verified power of three. Keep the GMP prefix,
  damage controls, independent six-field engine and all three timed
  implementations. Validate the first two mixed and first two plain
  blocks independently. Save live inputs at the start and end of
  each second block. The mixed sequence consumes actual exponent
  bits. The all-square sequence is a separate timing control.
* [Replay](gfn_warp_soak.cuh) that second pair 12 times from saved
  device images with the same random tables. Require bitwise equality
  of all three images and the original parity array with the audited
  endpoints after every block. Keep the copies and comparisons outside
  arithmetic timing. Require a complete schedule, zero kernel stack,
  local and spill bytes, positive timings consistent with elapsed time,
  a pinned source manifest, and a released, zero-metered assignment.
* Use 396 mixed and 384 plain steps per round. Each phase uses all
  six engine orders in equal slices. Reverse slice order every other
  round and between phases. Keep phase order fixed per device and
  reverse it across bases. Rounds 0–3 warm the device. Score rounds
  4–11, 6,240 steps per arm. Compare the first four scored rounds with
  the last four. Report the largest absolute percentage change across
  both phases and all three engines. Require at most 2% for stability.
  Device clocks, power and temperature are uncontrolled. Changes in
  rate alone cannot identify their cause.
* Require positive time savings against each control separately in
  each phase, in both scored halves and when the new engine runs
  earlier or later than that control. Require at least 1% aggregate
  arithmetic time saved against each. A round is a repeated timing
  observation on the same data. Evaluate the two devices separately.
* Recompute [full costs](gfn_inverse_price.py) at both modeled
  densities, retaining the candidate, proof and recovery assumptions.
  Start with all six intervals from the two prior scalar trials.
  Add each new scored four-round half as a separate interval per
  phase. Use the [same maximum policy](gfn_warp_replay.py) for block
  means, ratios of interval means and ratios of interval peaks, and
  the maximum draw and export charges including setup. Give both
  controls the same opportunity to reprice. Report absolute changes
  from the previous projections and differences on matched hardware
  separately. The historical price comparison requires a lower full
  cost than the published 111,472.349 and 112,582.321 T4-years.
  A validated sustained gain requires both assigned runs to pass the
  stability and relative tests and to beat both repriced controls.
  Also report adverse sensitivity on failure. No rate improvement
  can be inferred from dropping a slow portion after observation.

### Order and bundle checks before allocation

The unrotated order list would always end a block with the new
implementation. Cycle the six permutations forward by two rows per
round after selecting direction. This gives each engine exposure
to the first and last position within the measured period. Also
check each restored input on device before the first timed step.
The independently generated SHA-256 digests of the sorted JSON
source manifests for the 44 files are

* Four `d13021da05558cb96bcdb24892023532244a2d0c8511058eabe2cc06f5deb30a`
* One `6cc407b53b8ef4844c38cee09940ea60bb533a24378856f1dd1b49faa55607d3`

## Checks on the implementation

The start and end snapshots take 266 MiB each, 1,064 MiB for
four. Each contains three arrays of 23,068,672 32-bit words and
2,097,152 original-engine parity bytes. Both repeat lengths are
even. The parity pointers swap each step and return to their
initial positions. Each step overwrites the temporary work arrays
and the next parity buffer. All comparisons and device-to-device
copies run on the same stream outside the timed slices.

Host emulation with reduced engines exercised both orders of the
generated block and timing code under UBSan. Both schedules matched
all 224 block and replay rows and 48 restore or endpoint comparisons.
Each image type rejected a change to its final word or byte on both
inputs. The full-size comparison kernel compiled to virtual SM75
instructions with the expected six word loads, two byte loads and
one atomic OR. The same arithmetic kernels and exponent schedule
run with a fresh set of draws per assignment.

The [offline verifier](gfn_warp_soak_replay.py) accepted synthetic
logs for both order schedules, distinguished clean, drifting and
losing timings, and rejected 18 altered reports per input including
missing matches, incorrect device, timing, order, prefix, elapsed
time and completion checks. Replaying the old receipts reproduced
the scalar prices and continued to reject the array variant.

An additional order sensitivity uses each of the three contiguous
six-round windows within the eight measured rounds. Each window has
exactly two appearances per arm at both outermost positions per
phase. All three windows overlap and are diagnostic only. They do
not enter the timing or cost gates.

The first shift-four assignment `168aac132cc748a9abcb6897f0be06f6`
timed out during watchdog startup before any workload was sent.
Its release record confirmed idle after 47.589 seconds, .017449
CU elapsed equivalent and zero metered. The same bundle was retried
after a separate idle check.

## Shift four

The successful receipt `0b6df74812c54bcdb1b02af0e4c5b486`
had report SHA-256
`b80556dcc952575d91051e4f9529da90c6f3b07c9161b9ca7114f675f3eb3e42`.
Build and execution took 18.466 and 259.932 seconds. All 24 restored
blocks passed their input and endpoint checks. The eight timed kernel
resource reports matched the scalar trial, with zero local bytes,
stack frames and spills. The three implementations together spent
49.192 seconds in warmup and 99.841 seconds in scored arithmetic.

| Phase or total | Original | Rounded | New | Time saved vs original | Saved vs rounded |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed ms/step | 5.435298 | 5.359988 | 5.239911 | 3.594764% | 2.240249% |
| Plain ms/step | 5.422364 | 5.327649 | 5.214119 | 3.840493% | 2.130954% |
| Scored ms | 33,876.526 | 33,346.980 | 32,617.813 | **3.715592%** | **2.186607%** |

The new engine won 96/96 slices against original and 93/96 against
rounded. Both half comparisons and relative orders passed in each
phase. The smallest order-specific advantage was 1.591770% on
plain steps following rounded. The three balanced windows saved
3.720291–3.759307% against original and 2.164562–2.181159% against
rounded. Between halves, new-engine time rose .782025% for mixed
and 1.531824% for plain. The largest absolute change was 1.797453%
on original plain. The trial passed the replication criteria.

The report arrived after 289.893 seconds. After a meter lag the
release-only reconciliation confirmed idle at 381.071 seconds.
The 90 meter checks peaked at 1.32 CU/h, .139726 elapsed equivalent,
zero metered. A second evaluation using rational arithmetic
reproduced the timing checks, both modeled costs and release.

## Shift one

The independent assignment `bc53675c4e9c4effa10a740c6c95a801`
had report SHA-256
`e6d28b3383926723788d3cb771f0408620ea59688b0583f1f303240bd8d1b1e3`.
Build and execution took 17.949 and 277.087 seconds.
All 24 replays matched, including the original parity buffer.
The three engines spent 52.364 seconds in warmup and 113.128 in
scored arithmetic.

| Phase or total | Original | Rounded | New | Time saved vs original | Saved vs rounded |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed ms/step | 6.132818 | 6.041714 | 5.907145 | 3.679758% | 2.227315% |
| Plain ms/step | 6.156309 | 6.087485 | 5.934970 | 3.595320% | 2.505380% |
| Scored ms | 38,340.951 | 37,840.902 | 36,946.066 | **3.638108%** | **2.364733%** |

Wins were 96/96 vs original and 92/96 vs rounded. The smallest
order-specific saving was 1.925527% after rounded on mixed steps.
Balanced windows saved 3.655256–3.756100% and 2.366417–2.495474%
against original and rounded respectively. Both phases and both
halves passed. The new engine changed by −.203015% for mixed and
−1.129176% for plain. The largest absolute change was 1.550183%
for rounded plain. The report arrived in 305.686 s.

All 75 meter checks were within the 1.32 CU/h limit. The account
count stayed at one for several minutes after the endpoint had
disappeared and the assignment lookup returned empty. Release-only
reconciliation confirmed idle at 591.535 seconds including this lag,
.216896 CU elapsed equivalent, zero metered. Together the three
assignments used .374072 CU elapsed equivalent and zero metered.
A subsequent live read confirmed zero assignments and hourly rate.
The two successful supervisors used 79.39 CPU seconds combined
on the Mac at low priority, peak RSS 120,438,784 bytes, excluding
release-only recovery and offline validation.

The independent rational calculation reproduced both 245-line
reports, manifests, timing gates and projected costs. Dropping
any one scored round left 3.678171–3.773619% savings against
original on four and 3.592237–3.708488% on one. Including all
warmup rounds instead gave 3.626029% and 3.623661%.

## Repricing the campaign

The second assignment had higher absolute times for all three
engines. Its slowest scored block in each phase raises both
control prices. As in the short trials, the most expensive
transfers for the new engine come from the rounded control
ratios of .985502552 mixed and .985171018 plain in the initial
shift-four trial. Applying these ratios to the higher control
prices gives the following conservative comparison.

| Implementation | Mixed ms | Plain ms | Nominal T4-years | At .99 density |
| --- | ---: | ---: | ---: | ---: |
| Original | 6.602027017 | 6.454825017 | 115,067.161 | 116,214.450 |
| Rounded | 6.544917650 | 6.408078367 | 114,132.101 | 115,270.005 |
| Named words | **6.450033048** | **6.313053088** | **112,541.954** | **113,663.747** |

At .500087958319 modeled success, the new kernel saves **2,525.207
T4-years, 2.194551%, 1.022438×** against the matched original and
**1,590.148 T4-years, 1.393252%** against rounded. Both comparisons
pass at both densities. The historical comparison fails. The new
estimate is **2,539.003 T4-years higher** than the short-run scalar
projection, 2.308122%, and 1,069.605 higher than the historical
original. Using 110,002.951 as the current forecast would give
the benefit of the relative speedup without the higher absolute
rates observed under load.

The [supply and recovery budget](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
includes 3,271,642 measured 44-bit survivors, a conditional deeper
supply, 1,578,477 nominal initial tests and 3,144,414 retry starts.
Each retry pays a full span at the higher phase price plus 5%.
Draw and export prices stay at 23.203218 and 7.853344 ms.
A one-percent density haircut gives .500088064753 modeled success
with 1,594,479 initial tests and 3,176,214 retry starts.

The nominal total comprises 109,671.572 T4-years on initial jobs,
1,176.730 on retries, 119.126 fixed and 1,574.526 screening,
including the proof, independent verification and audit allowances.
An additional slowdown of 2.342805% applied solely to the new
phase times would absorb the advantage over original. Against
rounded the corresponding margin is 1.475287%.

The [weighted verification sensitivity](gfn_warp_checks.md#conditional-comparison-at-equal-odds)
has a fixed price difference when the same primary rate applies to
both schedules. Subtracting the same 78.955679 and 141.393133 years
from the updated nominal projection gives 112,462.998 for retuned
geometric checks and 112,400.560 for weighted checks. These prices
still require a joint device measurement with verification resident.
A differential overhead of 3.742 microseconds per affected step
would erase the latter advantage.

The runs establish a relative improvement at the tested durations.
They cover two inputs and repeat the same fixed blocks on each.
Long-run rates, incident rates and the prime-density model still
limit the projection. These benchmarks completed zero full prime
tests. The most direct next test is an interleaved comparison
with verification memory and work present.

## Reproduction

The joint offline replay used 1.60 CPU and 1.76 elapsed seconds
with peak RSS 78,233,600 bytes. Run from this directory with the
two receipt archives available. Omit both receipt arguments to
reproduce the earlier projection and late-block diagnostic.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_warp_soak_replay.py 0b6df74812c54bcdb1b02af0e4c5b486 --replication bc53675c4e9c4effa10a740c6c95a801
~~~

The [EFF listing](https://www.eff.org/awards/coop) still shows
the $150,000 award for at least 100 million decimal digits.
The [rules](https://www.eff.org/awards/coop/rules) require
a verifiable proof and peer-reviewed publication before a claim.
