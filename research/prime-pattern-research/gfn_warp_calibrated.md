# Independent timing controls for the four and eight term squares

## Protocol before allocation · December 21, 2026

The [previous four-term square](gfn_warp_variants.md) saved 2.46%
and 2.35% on two short assignments. The second failed the absolute
drift check. The eight-term square reduced the virtual operation
count another 1.30% but added wide products. Test whether either
saves at least 1% of arithmetic time consistently. A sustained 2%
of the initial arithmetic at the recent rates is worth about 2,450
T4-years under the [current supply model](gfn_joint_exposure.md).
The competing dense carry lost on both previous devices. Drop it.

Use exactly the two signed direct squares with the earlier paired
control. Order the reported columns as octet, paired and quartet.
Run first on shift four. Proceed to an independent allocation on
shift one only if at least one challenger passes the relative,
resource and stability gates. Require a common challenger to pass on
both. Use only the existing supervised zero-balance T4 path, at most
one 390-second window per base. No target search. Keep all existing
six-field comparisons, GMP prefix checks, 18 damage alarms, bitwise
restores and endpoints, clock accounting and idle release. Require
zero local, stack and spill bytes for all kernels used by a comparison.
Check both generated source bundles locally and pin their digests
before submitting either. Preserve the old manifests.

* Use the previous two reference blocks per phase and 12 replay
  rounds with all six rotated orders and the same states. Discard
  rounds 0–3 for warmup and score rounds 4–7 and 8–11 as two fixed
  halves. No shortening, timing-based restarts or selected windows.
  Each challenger must save at least 1% across all scored steps and
  win strictly in each phase, each phase by half, and each phase by
  relative slot order against paired. Keep the original 2% absolute
  limit on the ratio of second to first half times minus one for
  both paired and the challenger in both phases.
* Restore and verify the same paired inputs for five additional
  paired-only blocks in each phase, with the same six slice lengths.
  The first two precede warmup and are diagnostic. The third precedes
  round 4, the fourth precedes round 8 and the fifth follows round 11.
  For each scored phase and half, compute the geometric mean of the
  adjacent independent control times. Require the interleaved paired
  mean divided by that reference to be within 2% of one. Require a
  strict win against the faster of the two controls in each such
  cell and at least 1% saved overall against these faster controls.
  Use equal weight per step. These checks are noise diagnostics on
  repeated states, with no assumption of independent slices.
* Reprice both joint exposure schedules at identical modeled odds,
  capacities, proof, replay, screening, recovery and audit provisions.
  Use as paired floor the slower control and boundary maxima from
  [both prior runs](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check).
  Include the new scored block maxima and preparation and export
  maxima. For each phase transfer the largest challenger/control
  ratio across new half means, ratios of half peaks and ratios of
  half means to the bracketing reference. Use at least the largest
  absolute scored challenger block mean. No upward adjustment of
  the control price from calibration-only blocks. Require lower total
  work for both densities than the matched control. Report separately
  the change against the previous 112,353.623 and 125,907.976 nominal
  estimates. No averaging over failed devices and no claim that the
  two short prefix traces establish sustained full-power performance.
* Check replay rejection on damaged records, including substituted
  control times and corrupted endpoints. Independently reproduce
  measured timings and prices. No changes to the candidate pool,
  label model or mathematical certificate follow from these tests.

## Local checks before allocation

An independent Clang 22.1.8 syntax check passed for both generated
51-file payloads, CUDA device and host passes targeting sm_75 and
the three C++ helpers. This used temporary CUDA and Linux shims and
took 4.46 wall seconds locally. The independently rebuilt manifests
for the [new driver](gfn_warp_calibrated_t4.py) were

* Four `94ee0b610dd2049b43f001687dbc8e59753727424383a2aea27ea9091a404d75`
* One `0274a74959245d8ee39aff2d0a1a880351abe65a1cf88a151d70e4fdbb52d449`

A separate Clang UBSan check on the generated terminal reduced
19,536 lanes by direct degree-16 convolution, at 12 indices in
each of 11 fields. All 312,576 outputs agreed including 9,768
reversed lanes. All 132 negated inverse roots were detected. The
four grid/multiplier carry plans passed 44 direct weights and 528
recovery probes. The old two scales failed all 44 weight checks.
This additional local check used 1.29 CPU / 1.65 wall seconds and
129,581,056 bytes peak RSS. The [earlier full host check](gfn_warp_variants.md#eight-term-result-on-the-host)
covers the connected path.

## Additional diagnostic before seeing the first device report

The paired-only blocks preserve each individual slice time. Use
them for a sensitivity to clock changes **within** each scored
half. Leave all acceptance and price rules above fixed.

For a given phase and slice index, each repetition starts from
the same bits and covers exactly the same steps. Within a half
there are six paired observations of that workload, including
the adjacent two anchors. For challenger a let \(p_i\) be the
smaller of the nearest preceding and following paired times on
the same workload. If a runs before paired, use the previous
round (or the opening anchor) and that round. Otherwise use that
round and the next (or the closing anchor). Use whole slice times,
including the step count. Let \(C=\sum_i c_i\) be measured challenger
time and \(P=\sum_i p_i\). For the unavailable paired counterfactual
\(u_i\) at those instants, suppose
\[
         \sum_i (p_i-u_i)_+ \le \delta P,\quad 0\le\delta<1 .
\]
Then the saving is at least \(1-C/[(1-\delta)P]\), sharp under
this sole condition by taking \(u_i=(1-\delta)p_i\). Report
the maximum admissible deficit \(1-C/(.99P)\) for a 1% saving.
A negative value fails to guarantee that saving even at zero
deficit. This test allows any locally monotone drift, including
reversals at the paired observations.

To gauge the scale of unresolved changes, hide each of the
interleaved paired observations in turn and compute its positive
deficit against the smaller adjacent paired observations. Report
the sum of deficits divided by the sum of those smaller times
and the saving at that illustrative value. Their gaps are longer
and the exposure to preceding kernels differs. This measured
quantity supplies no guarantee for unobserved times. Check the
construction with constant, monotone and transient synthetic
times before interpreting real data. Use the result to decide
whether closer repeated controls warrant a future experiment.

## Shift four on a free T4

The 51-file bundle ran on a Tesla T4, compute capability 7.5.
Receipt `f0abdea2bedf43718f6efc47db4ae51e` has report SHA-256
`effb8a555905023403706c39bb8acf160b222d2f09a33b1a8bd71293d20acf2c`.
Compilation took 20.426 s and execution took 297.530 s. All
six-field comparisons, GMP checks, damage tests, 24 restored
blocks and 10 additional paired blocks passed. The five control
pairs took 22.418 s of arithmetic, and the four warmup rounds
55.644 s. Each scored arm took 3,168 mixed and 3,072 plain steps
on repeats of the same 396 and 384 transitions.

| Timing | Paired | Quartet | Octet |
| --- | ---: | ---: | ---: |
| Mixed ms/step | 5.9320163 | 5.8052892 | 5.6251243 |
| Plain ms/step | 5.9394078 | 5.8084219 | 5.6318508 |
| Total scored ms | 37,038.488367 | 36,234.628337 | 35,121.439473 |
| Saving | — | 2.170337% | 5.175829% |
| Slices won | — | 96/96 | 96/96 |
| Mixed drift | 2.452057% | 2.540254% | 2.174656% |
| Plain drift | 1.561329% | 1.606408% | 1.519061% |

| Independent paired timings in ms/step | Mixed | Plain |
| --- | ---: | ---: |
| First before warmup | 5.269143 | 5.368262 |
| Second before warmup | 5.469261 | 5.479002 |
| Before round 4 | 5.922411 | 5.918891 |
| Before round 8 | 6.097187 | 6.091913 |
| After round 11 | 5.925891 | 5.942741 |
| Interleaved vs adjacent geometric mean, first half | −2.479460% | −1.854833% |
| Interleaved vs adjacent geometric mean, second half | −0.117538% | −0.522685% |

The interleaved mean was the faster reference in all four cells.
Both direct squares won by phase, by half and by relative order.
Across the eight scored rounds the octet saving ranged from
4.40540% to 6.01995%, the quartet saving from 1.83000% to
2.74529%. These are correlated observations on one allocation.

**Both failed the 2% stability requirement** in mixed arithmetic,
including the independent control check. Also, kernel 12, the octet
middle pass, reported 80 registers, 8 local bytes, 8 frame bytes,
8 spill-store bytes and 8 spill-load bytes per thread. It retained
three resident blocks, as did the two other middle kernels at 80
registers. All other kernels reported zero local, stack and spill
bytes. Neither qualified for shift one. The three methods returned
the correct checked endpoints. The spill matters to performance
and the resource criterion.

### How much could a temporary change of speed explain?

Across 96 hidden paired slices, 25 were faster than both
neighboring paired observations. Their combined deficit was
36.2180708 ms on a reference of 36,700.7997478 ms, or .098685%.

| Nearest control calculation | Quartet | Octet |
| --- | ---: | ---: |
| Reference ms | 36,854.948737 | 36,859.850276 |
| Slices faster than both neighbors | 89/96 | 96/96 |
| Savings at zero deficit | 1.683140% | 4.716272% |
| Deficit tolerated for 1% saving | .690040% | 3.753810% |
| Savings at hidden paired deficit | 1.586021% | 4.622149% |

The octet's observed advantage warrants a new test with its
[vector transpose](gfn_warp_vector.md), subject to native register
checks. For that experiment put repeated controls closer to each
challenger and preserve separate absolute-rate checks. The current
deficit comparison tests sensitivity. It cannot establish stability.

### Matched cost sensitivity

Use the same 3,271,642 measured shallow survivors, 1,654,046
nominal intended ranks, 1,570,382 initial jobs, 3,128,327 retry
starts and .500088250031 modeled success. With the one-percent
density reduction use 1,586,320 jobs and 3,160,000 retries at
.500088407582. The [replay](gfn_warp_calibrated_replay.py) includes
proof, independent verification, screening and audits. Common
draw and export charges remained 23.203218 and 7.853344 ms.

| Arm | Mixed ms | Plain ms | Nominal T4-years | .99 density |
| --- | ---: | ---: | ---: | ---: |
| Paired | 7.252794350 | 7.198244317 | 125,907.976 | 127,163.444 |
| Quartet | 7.100868031 | 7.041046185 | 123,364.367 | 124,593.994 |
| Octet | 6.900044981 | 6.826933341 | 119,988.881 | 121,184.163 |

If the measured relative performance transferred, the nominal
octet saving would be **5,919.094 T4-years, 4.701127%, 1.049330×**.
Under stress it would be 5,979.281 years, 4.702044%, 1.049340×.
The nominal quartet saving would be 2,543.609 years, 2.020212%,
1.020619×. The two nominal challenger prices exceed the earlier
112,353.623 projection by 7,635.259 and 11,010.744 years respectively.
Retain 112,353.623 at earlier rates and 125,907.976 at slower
rates. No campaign discount, new prime labels or full test.

### Checks and reproduction

The synthetic schedules included both phase orders, 262 lines
each. Per schedule the main verifier rejected 13 malformed
records, isolated 15 kernel failures and matched the expected
decision on seven anchor tests. A second chronological scan
agreed on flat, monotone and transient timings. The independent
implementation used separate arithmetic for both full schedules,
exact rational nearest controls and the earlier cost reconstruction.
It agreed on the device gates and all four projected challenger
prices to six decimals.

The report arrived at 330.035 seconds, with 104 live meter
checks at a peak of 1.32 CU/h. Colab removed the endpoint
before the account meter cleared. The initial controller ended
on the idle timeout. A separate lookup confirmed the endpoint
absent. After the meter cleared, release-only reconciliation
closed the receipt at 648.127 seconds (.237647 CU elapsed
equivalent including meter lag, **zero metered CU**).
A fresh status read confirmed zero assignments and zero CU/h.
Only one workload ran. The M4 controller used 40.40 CPU seconds
and 121,044,992 bytes peak RSS. The successful reconciliation
used .79 CPU seconds. Final offline replay used 1.91 CPU /
2.11 wall seconds, peak 81,117,184 bytes. The independent
replay took .08 CPU seconds, and the separate exact nearest
calculation .05 CPU seconds. These exclude status polls,
implementation pilots and the separate host experiments.

Run locally with the archived receipt and the previous pricing
archives available. The old two-receipt replay retained both
manifest digests, prices and gate decisions.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_warp_calibrated_replay.py f0abdea2bedf43718f6efc47db4ae51e
~~~

The [EFF prize listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules) still list
$150,000 for the first qualifying discovery of at least 100
million decimal digits. The deterministic proof, UTC discovery
record, reproducibility and publication requirements in the
[previous review](gfn_cyclic_cap.md#reproduction) still apply.
