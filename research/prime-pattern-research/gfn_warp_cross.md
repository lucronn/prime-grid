# Repeated controls for the eight-term prime-test square

## Protocol before device work · December 21, 2026

[The earlier octet](gfn_warp_calibrated.md) saved 5.175829% of
arithmetic time on one short T4 trial, failed stability and used
eight bytes of spills. Its matched sensitivity was 5,919 T4-years
saved nominally. Test whether the [new shared layout](gfn_warp_vector.md)
can achieve a reproducible saving with clean resources. The
independent host runs and 2.30% lower virtual count qualify
this proposal for native testing. A matched increase is possible
because the new full sectors span more cache lines.

Use at most one supervised idle, zero-balance free T4 assignment
per grid, 390 seconds of work allowance each. First use shift
four. Only run shift one on a distinct allocation if the vector
arm passes device and price checks at shift four. Require the
identical gates in replication. Pin both complete source manifests
before allocation. Keep the six-field reference, GMP prefix,
18 damage alarms, two original reference blocks per phase, exact
receipt, clock, power schedule, meter and idle checks. No complete
prime test or paid allocation. Reuse the existing two test inputs.

### Controls and slot assignment

The four measured engines are O (0, scalar octet), P (1, current
paired reference), V (2, vector octet), Q (3, second copy of P).
O and V share roots, columns and carry. Only the middle launch
differs. P and Q use identical code. Each engine has independent
mutable buffers. From the same verified images use the same
immutable tables and multiplier bits. Require bitwise agreement
of O with V and P with Q on both ends of every repetition, plus
agreement with the checked endpoints.

Repeat 10 rounds, warming up on 0–3 and scoring 4–6 and 7–9 as
two fixed halves. Measure 396 mixed and 384 plain steps per round,
12 slices each of 33 and 32 steps, respectively. Score 4,680
steps and 144 slices per engine. The 40 phase pairs of replay
work compare with 41 including the previous anchor runs.

Use Williams rows OPQV, PVOQ, VQPO, QOVP in order from zero.
With round r, phase p (zero for mixed), grid reversal g (zero
at shift four), and physical slice i starting at zero, use index
\[
 ((-1)^{p\oplus g}i+\lfloor r/2\rfloor+2(r\bmod 2)+p+g)\bmod 4.
\]
Each four-slice group uses each slot once per arm and each
ordered pair of distinct arms once as consecutive visits within
a slice. Half of slices bracket both octets with P and Q, the
maximum under slot balance. Each fixed workload sees both
relative orders three times per pair in the scored rounds.
Compare controls in both directions as a check for a false win.

### Decision and pricing

V vs paired is the single primary comparison. O quantifies the
increment from changing just the transpose. Report O independently
even with spills. Do not transfer an O saving into a V price.

* Require zero stack, local and spill bytes in every kernel of
  P, Q and V, including both shared columns and both carries.
  Require at least three active blocks for the vector middle pass.
  Check both control inputs and all old/new endpoint agreements.
* For each phase require absolute second/first half drift of P,
  Q and V at most 2%, and absolute P/Q discrepancy at most 2%
  per half. Send neither orientation of P vs Q through the
  relative win gate successfully. This gate requires 1% savings
  across all steps and strict wins within each phase, each half
  of each phase and both relative orders within each phase.
* Require V to pass that relative gate against both P and Q.
  Additionally form F by taking the faster of P and Q for every
  slice. V must save at least 1% against F across all steps and
  separately on the bracketed subset, and beat F in each phase,
  each half of each phase and the nonbracketed subset. Report
  comparisons with O separately, without requiring that V
  beat a resource-ineligible arm to replace the paired reference.
  Use totals weighted by actual steps throughout. No post hoc
  window changes. These repeated slices are correlated.
* Use [both existing joint exposure schedules](gfn_joint_exposure.md)
  and the [latest slower paired floor](gfn_warp_calibrated.md#matched-cost-sensitivity).
  Per phase raise that floor if needed by the largest scored
  round mean of F. For each octet take at least its largest
  absolute scored round mean, also at least the updated control
  times the largest ratio to F of half means or of within-half
  peaks across every new allocation. Use the maximum common
  preparation and export charges including the existing floors.
  Require a lower total for V than the matched control under
  both densities. Report changes against the previous absolute
  estimates. Preserve all screening, proof, independent replay,
  retry, audit and supply assumptions. Independently replay both
  timing and pricing and test corrupted records. No timing credit
  until both devices pass.

### Source hashes

Two local rebuilds of the [driver](gfn_warp_vector_t4.py)
matched the following JSON manifest digests, with 51 files each.

* Four `e4e089af7e0e0335215c90aa0f0cd5f8d04e36aa4c48bfee30fa5e5a5821d87a`
* One `26ed7142f7b965779576cc2f1573e91c607eb480e1159cdb9d81e98b0f522ecb`

Both generated sm_75 translation units passed CUDA device and
host syntax checks and all three C++ helpers passed separately
with Clang 22.1.8 and temporary system shims, 3.83 wall seconds.
The [timing loop](gfn_warp_cross.cuh) verifies the three original
images and then tests the swapped octets with the duplicate
paired image, at both start and end. The 11 reported kernels
include just one copy of each shared octet column and carry.
The independent integration check reproduced 2,762 scalar and
2,621 vector virtual middle instructions with no virtual spills.
The [original octet](gfn_warp_calibrated.md) demonstrates why
the native resource checks are required.

## Additional diagnostic before receipt

The same 24 workloads occur in all six scored rounds. Measure how
much of a V advantage survives using the slowest V and fastest
paired timing observed for each workload, even across different
cycles. Repeat within the fixed halves to distinguish short
fluctuations from larger drift. For each phase and physical
slice, take the maximum V time and the minimum over both P and Q
across the rounds under consideration. Sum both with actual
step weights. Report the percentage saved and count of strict
wins across 24 workloads per window. This gives an adverse
combination of observed timings. It supplies neither independent
replicates nor a guarantee about unobserved speeds. Use it only
to diagnose sensitivity. Keep the acceptance and price rules above.

## Shift four · first T4

The [replay](gfn_warp_vector_replay.py) and an independent checker
using rational time comparisons gave the same results for
`93d27d24615445acac430a87c07712ba`. The report SHA256 is
`54fd1b3e3c4ece67a845444a8aaea4f492a3856b9fe8374b489c8282fe803c44`.
CUDA 13.0.88 and g++-13 compiled the checked source. All four
engines agreed at the checked boundaries in all 20 phase runs.
The vector middle used 80 registers, 16 KiB shared, three active
blocks and zero local, stack or spill bytes. The scalar middle
used the same registers, shared and active blocks but eight bytes
for each of local storage, frame, spill stores and spill loads.
The other nine kernels passed the zero checks.

| Scored timing | O | P | V | Q | Faster P or Q |
| --- | ---: | ---: | ---: | ---: | ---: |
| Total ms | 27,569.744 | 29,128.087 | 27,438.894 | 29,109.858 | 28,910.892 |
| Mixed drift % | 2.115308 | 1.139640 | .972736 | 1.125558 | .710176 |
| Plain drift % | 1.464874 | 1.414309 | 1.221226 | 1.830475 | 1.374828 |

V saved **5.091497%** against F, winning 144/144 slices. Savings
on bracketed and outside slices were 5.292611% and 4.889046%.
By phase and half they ranged from 4.938141% to 5.293630%.
Against P and Q individually V saved 5.799189% and 5.740200%,
with positive savings in every required group. Maximum absolute
half P/Q discrepancy was .337432%. Neither null comparison won.
O saved 4.638902% against F. The 0.474613% V saving against O
includes a small loss on the first mixed half. Most of the gain
against paired comes from the eight-term arithmetic.

Even combining the slowest V and fastest paired repeat separately
for each workload, V won 24/24 with a 2.375722% saving. Within
halves it won 24/24 each, saving 3.146817% and 2.864925%.

### Conditional price after one run

Use the [joint schedules](gfn_joint_exposure.md) with the earlier
draw and export ceilings of 23.203218 and 7.853344 ms. The conservative
control floor exceeds all scored F round means. The V price is set
by the second mixed half mean ratio and first plain half peak ratio.

| Engine | Mixed ms | Plain ms | Nominal T4-years | .99 density |
| --- | ---: | ---: | ---: | ---: |
| Paired | 7.252794350 | 7.198244317 | 125,907.976 | 127,163.444 |
| O, diagnostic | 6.959703106 | 6.892138262 | 120,994.977 | 122,200.509 |
| V | 6.886765957 | 6.872552744 | 119,890.789 | 121,085.572 |

On this receipt alone the nominal V sensitivity saves 6,017.187
T4-years, 4.779035%, 1.050189×. The stressed saving is 6,077.872
years, 4.779575%, 1.050195×. Against the earlier faster timings
the V prices are 7,537.166 and 7,614.642 years higher. These are
projections at fixed modeled odds, subject to replication.

### First release and cross-checks

Build and trial took 20.003 and 293.402 seconds. The sum of all
timed worker operations including package setup was 317.121 seconds
within the 370.016-second receipt interval. Five status polls timed
out. The supervisor checked the same worker throughout, with 34
meter checks at a peak 1.32 CU/h. Colab removed the endpoint while
the account still showed one assignment. After the idle timeout,
a release-only check under the same lock verified the report
digest, trial, zero balance and absent endpoint. The receipt
closed at 685.402 seconds including the meter delay, .251314 CU
elapsed equivalent, **zero metered CU**. A fresh idle check passed.

The M4 controller used 15.81 CPU seconds, peak RSS 121,225,216
bytes, and the two reconciliation calls used 1.59 CPU seconds
together. Final first-receipt replay used 1.89 CPU / 1.99 wall
seconds, peak RSS 80,904,192 bytes. Independent replay used
.10 CPU seconds plus .02 for the integer workload comparison.
Both device and price checks qualified for replication.

## Shift one · independent allocation

Attempt `b8efff39ce9f482da4d28155730172a6` used a distinct
Colab request and endpoint 8.787 seconds after the first release.
Its report SHA256 is
`f5c465834ec5defcc79d1d48f380f593770a91df4757afd03e151d9323bc7c46`.
The checked arithmetic, CUDA and host toolchains, kernel resource
counts and occupancy agreed with the first trial. All 20 replay
phases matched. Both programs identified the same six failures.

| Scored timing | O | P | V | Q | Faster P or Q |
| --- | ---: | ---: | ---: | ---: | ---: |
| Total ms | 22,774.287 | 24,028.724 | 22,889.108 | 24,000.330 | 23,916.472 |
| Mixed drift % | 3.495617 | 3.755258 | 2.935484 | 3.512164 | 3.520690 |
| Plain drift % | 3.926976 | 3.946774 | 3.185638 | 4.473000 | 3.789404 |

V saved **4.295633%** against F with 144/144 strict wins. Bracketed
and outside savings were 4.078317% and 4.512423%. Every phase
and half against F saved between 3.780297% and 4.780967%. Against
P and Q individually V saved 4.742723% and 4.630029% and won
by phase, half and order. P and Q showed no false win. Their
maximum absolute discrepancy per half was .392473%. O saved
4.775724% against F. V cost .504168% more than O. The new layout
eliminated spills on both trials but its incremental timing
effect against O changed sign.

P, Q and V each took over 2% longer in the second half for
both phases. The slowest V repeat cost 2.507101% more than
the fastest paired repeat across the six rounds, 0/24 wins.
Using only repetitions within each fixed half gave .018058%
and 1.442702% saved, with 11/24 and 24/24 wins respectively.
For example, mixed V rose from 4.761821 ms per step in round 4
to 5.076836 in round 9. Mixed F rose from 4.955596 to 5.346788.
Thus the late V can be slower than the early control while
beating the paired code measured alongside it.

## Retrospective drift question after both timing summaries

Both devices show positive V savings against F. Shift one failed
the predeclared drift check. Test a narrower claim about the
72 bracketed slices per device. Each has one identical reference
on either side of both octets. A counterfactual reference time
at V's slot that stays between its two measured times must be
at least F. Even a monotone drift that changes direction between
slices satisfies this interval assumption. A temporary speed
increase can violate it.

Before calculating the following diagnostic, choose four fixed
phase by half groups per assignment plus each assignment's full
bracketed subset. Weight by step count. In each group report
the deficit in the sum of F needed to bring saving down to 1%,
as a fraction of F and as a multiple of the sum of absolute P
minus Q gaps. Use the identity
\[
   D=\sum F-\frac{\sum V}{.99},\qquad
   G=\sum |P-Q|.
\]
Count strict V wins per group. Check the bounds independently
with exact arithmetic. This tests sensitivity to short changes
of speed. The original drift rejection, prices and workloads
stand. The P/Q gap is an observed scale for this comparison,
with no guarantee bounding unmeasured changes.

### Sensitivity results

All 18 comparisons in each of the eight disjoint groups
favored V. Independent integer-tick and rational calculations
agreed with the decimal replay.

| Input | Phase and rounds | D ms | D / sum F, % | D / G |
| --- | --- | ---: | ---: | ---: |
| Four | Mixed 4–6 | 162.002888 | 4.426066 | 3.643403 |
| Four | Mixed 7–9 | 155.891818 | 4.211255 | 2.801978 |
| Four | Plain 4–6 | 146.122409 | 4.123842 | 4.494585 |
| Four | Plain 7–9 | 164.844352 | 4.581536 | 3.410253 |
| Four | All bracketed | 628.861466 | 4.335970 | 3.475339 |
| One | Mixed 4–6 | 92.691338 | 3.084152 | 5.660526 |
| One | Mixed 7–9 | 111.410301 | 3.581786 | 5.807447 |
| One | Plain 4–6 | 81.428579 | 2.843332 | 4.985267 |
| One | Plain 7–9 | 85.849639 | 2.896395 | 1.561791 |
| One | All bracketed | 371.379857 | 3.109411 | 3.475334 |

Even on shift one, erasing all but 1% of the bracketed
saving would require a control at V's slots costing at least
3.109411% less in aggregate than the faster adjacent references.
Gradual drift within their range cannot do this. Absolute
throughput over a complete prime test remains unmeasured.

## Combined price sensitivity

Each price includes screening, initial tests, proof, independent
verification, recovery, retries and audits on the same modeled
schedules. The V transfer uses shift one's first half for both
phases, with the earlier paired floor and boundary fees. The
price comparison passes at both densities. The stability failure
prevents credit for this projected saving.

| Quantity | Nominal | .99 density |
| --- | ---: | ---: |
| Intended deep positions | 1,654,046 | 1,670,831 |
| Initial jobs | 1,570,382 | 1,586,320 |
| Retry starts | 3,128,327 | 3,160,000 |
| Modeled discovery and proof probability | .500088250031 | .500088407582 |
| Earlier paired T4-years | 112,353.623 | 113,470.930 |
| Slower paired T4-years | 125,907.976 | 127,163.444 |
| O diagnostic T4-years | 120,994.977 | 122,200.509 |
| V projected T4-years | 120,856.202 | 122,060.735 |
| Saving against slower paired T4-years | 5,051.774 | 5,102.710 |
| Saving against slower paired % | 4.012275 | 4.012717 |
| Speedup against slower paired | 1.041800× | 1.041805× |
| Extra cost against earlier paired T4-years | 8,502.579 | 8,589.804 |

V costs 6.945302723 ms mixed and 6.926129325 ms plain in
this sensitivity. Only 3,271,642 shallow survivors through
44 bits are measured. Deep supply, density and the incident
model remain conditional. The benchmark exercises short
trajectories on two inputs, with correlated repeated states.
It adds no full prime test, qualifying discovery or prime label.
Retain both prior absolute cost estimates.

The next experiment should separate sustained clock variation
from the arithmetic gain. Record device clocks and temperatures
alongside balanced traces on held-out inputs, and test steady
operation on longer connected trajectories. Fix the measuring
window and stability requirements before collecting those data.

## Verification, release and reproduction

The second build took 18.886 seconds and the trial 255.424.
The worker operations totaled 278.046 seconds within the 288.277
seconds to receipt. There were 70 meter checks, peak 1.32 CU/h,
zero poll timeouts. The controller again timed out waiting for
the account meter after endpoint removal. The lock, endpoint,
zero balance and receipt checks permitted release-only
reconciliation. The receipt closed after 599.081 seconds
including meter delay, .219663 CU elapsed equivalent, **zero
metered CU**. A fresh read showed zero balance, assignments
and hourly rate. The two assignments ran once each.

The second M4 controller used 39.05 CPU seconds, peak RSS
121,323,520 bytes. Reconciliation used 1.81 CPU seconds.
The combined replay used 5.28 CPU / 8.93 wall seconds, peak
82,116,608 bytes, and the independent combined replay .25
CPU seconds. The workload and drift checks separately used
.09 and .14 CPU seconds. These figures exclude implementation
pilots, read-only status checks and previous host checks.

Both 336-line synthetic schedules passed. Per schedule the
main checker rejected 18 malformed inputs, isolated all 11
kernel failures and tested low occupancy, false wins in both
directions, phase and order effects, changing control speeds,
the exact 1% and 2% thresholds and price floors. A separate
review confirmed the gate decisions on 40 cases. Independent
programs reproduced the raw timings, adverse workload checks,
price transfers and both costs. The prior calibrated receipt
retained its gate failure, 5.175829% octet saving and projected
119,988.881 T4-years after factoring out the shared price code.

Replay from the project with the archived sources, receipts
and previous pricing archives. The command verifies the first
decision before examining the replication. Its printed final
decision is `Replicated device and cost gates False`.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_warp_vector_replay.py 93d27d24615445acac430a87c07712ba --replication b8efff39ce9f482da4d28155730172a6
~~~

The [December 21 EFF rules review](gfn_cyclic_cap.md#reproduction)
covers the deterministic proof, UTC priority, independent
verification and qualifying publication requirements.
