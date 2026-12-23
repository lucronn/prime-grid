# Absorbing the top inverse root in the signed carry

## Protocol · December 21, 2026

The [rounded transform](gfn_rounded.md) finishes by reducing
a sum and multiplying a difference by a fourth root of unity.
Test writing both raw signed outputs instead. Fold the missing
root into the first product of the [carry](gfn_pair_envelope.md).
The two halves of the digit array use two different sets of
eleven weights. Preliminary arithmetic gave normalized absolute
masses 6.866 and 6.658 for the two halves separately. Combining
the larger weight in each field gave 7.173, above the prior
simple cutoff of seven.

* Require a proof of signed ranges for all fields, both halves,
  the wrap and the two multipliers, with the existing lift,
  quotient and error budgets. Compare every coefficient of an
  actual length \(2^{21}\) square to the independent natural-order
  transform after correcting the scale. Check that an omitted
  correction, opposite sign and damaged deep root are detected.
* Run the original undefined-behavior and connected arithmetic
  controls on shift four at cut seven and shift one at cut one.
  Require the independent square and fourth-power series, protected
  export, both multipliers and all damage controls to pass.
* Price the complete generated signed transform and carry in the
  same virtual instruction counter as the incumbent. Require
  lower totals on all four cases, with no extra barriers, spills
  into virtual local storage or extra global data pass. Include
  the size and access pattern of the new coefficient table.
  A physical claim requires separate matched device timings.
  No credit from the operation count alone. No candidate ranking
  or change to the search list, proof or risk model.

## Signed ranges and modular identity

Let \(\omega\) be the order-\(n\) root chosen by the
[natural transform](gfn_dither_ntt.h) in a field of order q,
\(n=2^{21}\), \(R=2^{32}\), and \(\psi=\omega^{n/4}\).
The choice of least base with \(\psi^2=-1\) gives the
same fourth root since this test is exactly the test for
\(\omega^{n/2}=-1\). The top inverse uses its own mirror.
Its mathematical outputs are
\(a+b,\ \psi(b-a)=(a-b)/\psi\).
The proposed outputs are \(a+b,\ a-b\). Thus multiply the
upper-half weight by \(-\psi\) and recenter it modulo q.
Regenerate the low folded word from the new weight. This
keeps the unnormalized inverse scale, including the factor
\(n/2\) from the two-term fold.

The [orientation masks](gfn_pair_connected.md) put one
reduced sum of magnitude at most q and one product below
\(3q/4\) at each final butterfly. Both raw results have
magnitude below \(7q/4<2^{31}\). For a centered recovery
weight w the low halves of the two signed products agree,
so their high difference represents the exact Montgomery
quotient. The signed correction has magnitude at most \(R/2\).
The recovered word therefore has magnitude at most
\[
  T(q,w)=\left\lfloor\frac{2qR+7q|w|}{4R}\right\rfloor .
\]
All eleven words in a dot use the side selected by the
same wrapped position i, including the two halo words in
every block. The [range replay](gfn_inverse_scale.py)
uses this floor with the actual weights.

| Output half | \(7+\sum T\) | \(\sum T/q\) rounded up | Largest T |
| --- | ---: | ---: | ---: |
| Lower | 7,937,597,553 | 6.865974 | 876,826,675 |
| Upper | 7,729,054,466 | 6.657383 | 890,672,707 |

Both rows lie inside the old aggregate bounds 8,093,105,671
and seven. These suffice for the biased high slope, the
.495Q lift with approximation error below .004266, the dot
accumulators and the \(2^{-19}\) fractional error in the
[carry proof](gfn_pair_envelope.md#signed-implementation).
The larger individual bounds also pass the paired operand
and common sum checks. The preceding slope may use either
row. The old maximum quotient magnitude 1,766,268,217
works for both current and preceding words. For each field
the final absolute numerator is bounded by
\(T\lfloor q/2\rfloor+1766268217(1+\lfloor q/2\rfloor)<Rq/2\).
This covers the halfway crossing and the negative wrap.
A different representative can change the redundant digits
at a rounding tie. The guard applies to the entire allowed
rounding interval under the original fresh draw assumptions.

## Host and virtual device checks

The full replay matched 23,068,672 outputs of the independent
square after the scale correction. Of these, 2,923,667 had
magnitude larger than q. Omitting the correction or reversing
its sign changed all 11,534,336 upper words in this fixture.
The altered deep root changed 1,048,576 words in its field.
The two physical bases passed both square and fourth-power
series, all nine checked boundaries, wrap and damage controls
under undefined-behavior instrumentation. A separate check
used 90,310 edge and random residue comparisons. Its tighter
bound floors the input magnitude before multiplying, giving
a lower-half mass one smaller than the conservative formula.

The two recovery rows take 176 bytes of constant storage.
For each of 8,257 blocks, lanes use
\(i=(254b+\mathrm{lane}-2)\bmod 2^{21}\).
Three of 66,056 warps span two weight rows. Each carry
thread issues eleven vector constant loads. The compiler
counts rose from 770 to 785 per carry thread and fell by
73 per inverse thread. For each multiplier on each grid
the full transform and carry fell from 9,393,111,552 to
9,319,567,616 virtual instructions, **.782956%**. The
difference is \(73\cdot11\cdot2^{17}-15\cdot8257\cdot256\).
Virtual code retained all barrier counts and passed the
checks for local storage and calls. Physical issue rate,
register allocation and constant cache cost remain open.

## Break-even at the pooled 83-bit quota

Use the nominal [pooled row](gfn_sign_pool.py) with
\(J=1578477\) jobs, \(K=3144414\) retry starts, width
credit \(W=631820496752\) and block credit \(A=6351429\).
Expanding the [tariff](gfn_cell_budget.py) gives the
exposures in mixed and plain steps, with the retry premium,
\[
 U=324804230J-W-2^{23}A+1.05\cdot2^{20}K,\qquad
 V=8388607J+2^{23}A.
\]
The phase bill in years at rates m,p in milliseconds is
\((Um+Vp)/31557600000\). At the [matched peaks](gfn_grid_trial.md#updated-50-cost-projection)
the original engine (6.4009265, 6.1468673) costs 106,716.011
years in this term. The signed starting point (6.4169822,
6.07475039) costs 106,799.173. With the same overheads, a
common reduction above **.077869%** on the signed phases
would beat the current 111,472.349-year projection. A 1%
campaign saving would require 1.121625% on these phases.

The next test is a stabilized T4 comparison against both
original and signed engines with the same refresh, export
and protection charges. The existing price is retained.
This experiment used the M4 only. One low-priority worker
took 23.22 CPU and 24.93 wall seconds at peak RSS 369,311,744
bytes. Two preliminary range checks took 1.11 CPU seconds
combined and the pooled pricing replay took 1.30 CPU seconds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_inverse_scale.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_sign_pool.py
~~~

## T4 protocol before device measurements

Use the [previous grid](gfn_grid_trial.md), starting at shift
four. Request a supervised free T4 with a 330-second work
window, one assignment at a time. Replicate on shift one with
order reversed if the shift-four comparison clears the gates.
The old paired, rounded signed and modified signed branches
use the same draws and bit schedules within each phase, with
the original six-field engine as an independent reference.

* Check the seed, steps 27 and 28, the GMP prefix, 16 damage
  controls, every redraw, fork and all twelve independent
  block endpoints. Verify the generated source, compiler
  command, active blocks, memory and spill reports, full
  timing schedule, meter and release. Reject any wrong result,
  missed damage, local storage or spills in the signed kernels.
* Divide each 396-step mixed block into six equal slices of
  66, each plain block into six of 64 with one extra step on
  the last slice of the last plain block. Use all six orders
  per block. Reverse the order schedule across adjacent blocks
  and on the second mixed interval. Account for 1,584 mixed,
  1,537 plain and 1,584 continuation steps. Charge one actual
  preparation and the last protected export per interval. Also
  check common maximum preparation and export charges.
* Evaluate the modified branch against each control over all
  intervals, by phase, by start order relative to that control
  and on the full second mixed interval after sustained load.
  Require positive arithmetic gains in every such comparison
  and positive charged gains by both rules before replicating.
  Flag sustained-rate uncertainty if the two halves of the
  last interval differ by over 2% on any branch. A failed
  first trial rules out repricing from this comparison.
* For any successful replication use the higher of paid
  absolute block peaks and transferred phase costs at the
  worst interval mean and peak ratios to each reference.
  Include previous maxima of draw, refresh and export prices.
  Reprice the full 83-bit quota and reserves at both densities
  with [the matched replay](gfn_inverse_price.py). A savings
  claim requires lower total cost on both. The absolute and
  relative timing checks are separate from prime yield.

### Predeclared CPU follow-up on weight placement

The dynamic table lookup puts eleven loads per lane in the
carry, where different fields use different weights. A
transform lane handles 16 values in a single field and
knows the half of each output at compile time. Try moving
the same signed Montgomery recovery to the two outputs of
the final inverse, caching two weight pairs per transform
lane. This exchanges arithmetic between kernels. Expect
identical recovered words and fewer table requests.
Before considering further device time, require identical
signed words across the independent full-width square,
both connected bases, the original corruption controls
and a reduction in combined virtual work versus the first
signed shortcut. Include the increase in per-thread
inverse arithmetic and extra load addresses. Treat any
instruction-count change only as a screening result.

## Measured shift-four result

The [three-arm T4 trial](gfn_inverse_trial.cuh) used
\(B=16\cdot55826137939\), starting with 3. All three timed
arms passed the six-field checks, the GMP prefix and the
16 damage tests. The [replay](gfn_inverse_replay.py) checked
the two schedule headers against directed MPFR bounds and
the source manifest, and reconstructed every count and order.
Independent outward integer squaring at 4,192-bit precision
also matched all 3,197 bits. The actual comparison includes
one preparation and final protected export per interval.
The common comparison charges 19.699159 ms and 4.169404 ms
at each of the three boundaries. Intermediate tests and
extra reference work enter the device wall time only.

| 4,705 steps, milliseconds | Original | Rounded | Scaled | Scaled saving vs rounded |
| --- | ---: | ---: | ---: | ---: |
| Arithmetic | 24,958.934 | 24,580.155 | 24,608.096 | −.113670% |
| Actual charges | 25,008.966 | 24,625.436 | 24,657.473 | **−.130097%** |
| Common peaks | 25,030.539 | 24,651.761 | 24,679.701 | −.113340% |

Scaled beat original by 1.405467% with actual charges. The
rounded method was already faster on this comparison. Scaled
beat rounded on 31 of 72 slices and original on 65. The two
mixed intervals together cost .221232% more than rounded.
The second mixed interval alone cost .119304% more. Plain
steps saved .116477%. Running scaled before rounded saved
.224467%, while running it later cost .452935%. Each order
comparison uses 36 paired slices from a single assignment.
The second half of the last interval slowed by 3.280800%,
3.211507% and 3.153947% respectively, above the specified
2% drift threshold. A separate reconstruction of the raw
report reproduced the weighted totals, signs and decision.

All eight signed kernels reported zero local bytes, zero
stack frames and zero spill loads or stores. Rounded signed
forward, inverse, middle and two carries used 63, 64, 80, 59
and 59 registers. The modified inverse and carries used 64,
59 and 59. Both inverses occupied two blocks per SM and the
carries four. The comparison does not isolate the latency
of weight loads from time variation. The new branch missed
the gates for a shift-one replication. Retain 111,472.349
projected T4-years at nominal density and 112,582.321 at
99% density. The [independent pricing check](gfn_inverse_price.py)
reproduced both. An additional calculation in exact rational
arithmetic checked 160 price combinations and rejected
12 invalid parameter cases.

### Moving the weight products into the inverse

The [placement probe](gfn_inverse_placement.py) used slots 6
and 7 in the first inverse table's padding. Both products now
run within each of the eight last butterflies per thread. This
removes eleven vector constant loads per carry lane and adds
two 64-bit global loads per inverse lane. At shift four the
carry count drops from 785 to 726 but the inverse rises from
1,142 to 1,244 virtual instructions per thread. The complete
count increases from 9,319,567,616 to 9,341,916,672 for both
multipliers. This misses the cost gate. Retire this placement
at the compiler stage. No full-width correctness or timing
claim for this variant.

### Receipt and reproduction

The [supervised driver](gfn_inverse_t4.py) used attempt
`051a59806e184b34b7a2366ed0ef195e`. SHA-256 of the report
was `cc1a64c226a11b2ff97036ca10ca9db426af81d92b82d63afeac222f93e6afb8`.
The sorted 42-file manifest digest was
`b85ca02f9190fd1b0ac8a26641c3e43509e1c99ff49a9d11134e6a4f3210bd83`.
After the trial the local option parser was tightened to
reject abbreviated flags. The driver was the sole changed
file in a regenerated bundle. The replayer recognizes both
pinned shift-four manifests and uses the archived copy to
verify the actual report.

T4 build 17.286 s, trial 218.604 s, report received 259.391 s
after allocation started. There were 78 meter checks at a
peak rate of 1.32 CU per hour. The endpoint disappeared
before the usage meter cleared. Two additional reconciliation
passes on the same receipt confirmed idle at 422.407 s. The
elapsed ceiling including that delay was .154882 CU, with
**zero metered CU**. A separate live check found no active
assignments and zero hourly rate. No second GPU requested.

The M4 controller and subprocesses used 36.60 CPU seconds
in the first supervision pass. The two release-only passes
used 1.65 CPU seconds. Local syntax checking on both
payloads used 4.12 CPU seconds after supplying missing
temporary CUDA declarations. The placement probe used
5.28 CPU seconds with peak RSS 160,153,600 bytes on its
final run. All CPU probes used low-priority single-thread
settings. Offline replay took .66 CPU seconds. Synthetic
controls exercised both orders. On the actual report,
586 in-scope mutations of timing rows, identities, controls,
resource counts and signed spill records were rejected or
failed the resource gate. The parser checks spills in the
eight named kernels. An initial test that also altered
unrelated compiler records confirmed those lie outside
that check. The receipt digest covers the whole report.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_inverse_replay.py four 051a59806e184b34b7a2366ed0ef195e
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_inverse_price.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_inverse_placement.py
~~~
