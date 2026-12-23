# Testing a four-term square and a dense carry on the signed GFN engine

## Protocol before implementation · December 21, 2026

The [latest projection](gfn_warp_soak.md#repricing-the-campaign)
is 112,541.954 T4-years. The [weighted verification rows](gfn_warp_checks.md)
could save 62.437 beyond a retuned control if extra overhead falls
below 3.742 microseconds per affected step. A diagnostic on the two
sustained runs used 87.994% mixed exposure and measured the paired
per-round differences between rounded and warp. The sample deviations
were 18.172 and 28.661 microseconds per step. Even treating the eight
rounds as independent gives illustrative one-sided 95% margins of
12.173 and 19.198 microseconds. Those engines have different kernels.
The result guides pilot sizing and cannot estimate the noise between
two verification schedules on identical kernels. Prioritize the much
larger recurring arithmetic cost.

1. Remove the final split of each quartet and its matching inverse.
   Use the terminal root squared for groups zero and one and the
   squared mirror of group two for groups two and three. Apply opposite
   signs within each pair. Restore the missing factor of two in the
   precomputed recovery weights. Require the full 11-field square,
   all connected refresh, emit, wrap and export comparisons under
   undefined-behavior checks and an independent small field check.
   Include bad scales, changed roots, odd-group orientation and range
   checks. Require fewer virtual operations on the complete square
   and fewer terminal loads before any timing.
2. Test a dense carry with signed multiply-accumulation in place of
   paired dots. A preliminary compiler comparison indicated 5–6%
   fewer virtual instructions over the whole step. Require actual
   generated parameters on both grids and multipliers, wide bounds,
   independent GMP checks and lower whole-step virtual counts. The
   higher product count can outweigh any reduction in additions.
3. Compare the two changes separately with the named-register
   [baseline](gfn_warp_scalar.py). Use an idle free T4 at shift
   four with a 390-second work cutoff. Require all startup and
   bitwise checks, independent reference, verified headers, clock
   accounting and idle release. Use the same six orders and
   rotations as the [sustained trial](gfn_warp_soak.md). Reserve
   rounds 0–3 for warmup, score rounds 4–11. Arm zero uses dense
   carry, arm one is the prior engine, arm two uses the quartet.
4. Test each challenger separately against arm one. Require clean
   resources including zero spill, stack and local bytes for the
   selected kernels, positive gains in both phases and in each
   phase's two halves and two relative orders. Require at least
   1% arithmetic time saved overall. Compare halves per phase with
   an absolute drift limit of 2% on control and challenger.
   If at least one challenger passes the relative and correctness
   checks, repeat on an independent shift-one assignment. Require
   both device passes including stability for any time credit.
5. Start with the latest scalar phase prices. Retain the largest
   observed scored control block mean in each phase as another
   floor. For a challenger take the higher of its scored peak
   and the updated control rate scaled by the largest ratio of
   means or of peaks in the two scored halves across runs. Apply
   the largest common preparation and export charges. Require lower
   totals on both [protected quotas](gfn_inverse_price.py) at the
   same modeled discovery odds. Report any absolute deterioration
   separately. Give no joint credit without a joint test.

Both generated 49-file [trial bundles](gfn_warp_variants_t4.py)
passed local CUDA syntax checks. Pin their sorted manifest digests
before allocation.

* Four `e2a49e35ba97bbeaad9fb76dca88690476827c66cee8b0c4baca921cfbac45f4`
* One `3a46150c09a1f35986b1b506ce63355cdd981777117a6a2fced1237a40e729e5`

The [device harness](gfn_warp_variants.cuh) checks each signed
arm against the independent six-field reference. The GMP prefix
uses the final exported arm at steps 27 and 28. The signed
boundary and replay-alarm damage controls total 18. Compare each
arm to its own validated images during repeats because two correct
implementations can use different signed representatives.

## Direct square of a signed quartet

In the [new terminal](gfn_warp_quartet.py) let the inputs be
\(a,b,c,d\), the coefficients in increasing degree order. Let
\(W\) be the weight for the quotient by \(X^4-W\). For an ordinary
group put \(C=Wc,\ D=Wd\) in the field. Squaring and reducing gives

\[
 (a^2+cC+2bD,\quad 2(ab+cD),\quad b^2+2ac+dD,\quad 2(ad+bc)).
\]

For a reversed group, set \(A=a/W,\ B=b/W\) and return

\[
 (aA+c^2+2bd,\quad 2(Ab+cd),\quad bB+2Ac+d^2,\quad 2(Ad+Bc)).
\]

This is exactly the first polynomial divided by W. On adjacent
reversed siblings the weights have opposite signs. The next
[swapped inverse](gfn_oriented.md) multiplies the difference by
the positive sibling's W, recovering the ordinary sum. The other
output is the ordinary difference divided by W. All subsequent
inverse layers therefore see their expected scales except for a
common factor of two from the omitted unnormalized inverse.
The total scale is now \(n/4\) in place of \(n/2\). Double the
centered CRT recovery weights modulo each field and regenerate
the folded words. The centered magnitude bounds and hence the
[signed carry bounds](gfn_pair_envelope.md) continue to hold.

### Root addresses and signed ranges

Write \(H=131072\), with \(0\le i<H\). The old depth-two
positive root for group zero has index \(4H+i\). Group two's
mirror has index \(6H-1-i\). Squaring those roots gives W for
the first pair and the required reciprocal W for the second.
The sign of the mirror disappears in the square. Store their
compressed quotients in rows three and four of the existing
tail table. Negate the operand of the root multiplication on
the second member of either pair. The preceding layer's
forward entries are already permuted to absorb earlier swaps.
An independent attempt to read their values as natural weights
failed 396 of 528 root checks. The squared-root version matched
8,448 quartet and 2,112 whole 16-term scalar comparisons.

Let \(R=2^{32}\), with \(7q<2R\) for every field. Reduce
each of the four inputs once to magnitude at most q. The
[rounded product bound](gfn_rounded.md) gives absolute values
below \(9q/14\) on A, B, C or D. The two 32-bit doublings
of compact terms fit. Every initial product, partial sum
and final numerator has magnitude at most \(4q^2\), at
most 5,999,920,613,362,237,444. The signed Montgomery result
has magnitude below \(q/2+4q^2/R<23q/14\). This fits a
signed 32-bit word. One sign-based correction leaves the
positive sibling in \([-q,q]\). For the negative sibling
subtract q above \(q/2\) and add q below \(-q/2\).
This leaves magnitude below \(9q/14\), sufficient for the
following inverse sum and difference to fit with room to
spare. No stronger centering assertion is needed.

The full host replay checked 23,068,672 outputs against a
separate natural-order square and rejected the old scale
at each nonzero output. Corrupting one of the newly stored
reciprocals changed all 2,097,152 outputs in its field.
The connected square and fourth powers passed all nine
checked boundaries, including wrong wrap controls. The
UBSan run used 23.07 M4 CPU seconds, 26.48 elapsed and
369,377,280 bytes peak RSS. The middle count fell from
2,940 to 2,843 virtual instructions per 16 words. The
coalesced terminal loads fell from eight to two words per
lane, 34,603,008 fewer requested bytes per square. The
duplicate banks in the comparator isolate the two layouts.
Each bank still takes 71,513,728 bytes.

## Dense carry

The [generator](gfn_warp_dense.py) passes each signed
coefficient as a compile-time template parameter for a
32-bit signed multiply with a 64-bit result and addend.
There are 46 operations in the two slope and two fractional
rows, 132 for the eleven quotient rows and 22 for final
emission. One more high slope term is separate. Start each
quotient row with the integer adjustment. Start each emission
with the preceding residue, negated at the wrap, and add
the current quotient and raw terms. This computes the same
linear forms as the paired dots. The [absolute sum bounds](gfn_pair_envelope.py)
also bound each partial sum in this order, including the
adjustment of magnitude at most 4,047,448,860 and quotient
residues of magnitude at most 1,766,268,217.

GMP and UBSan checked 16,384 coefficients at both multipliers
on the two grids, including carry limits, parity independence,
scale and wrap mutations. Separate low and high word arithmetic
matched 10,377,328 signed multiply-adds. The local run used
4.71 CPU seconds, 5.44 elapsed, peak RSS 224,362,496 bytes.
Clang emitted 200 explicit wide multiply-adds per carry
thread. Each carry still uses two block barriers.

| Engine | Middle instructions | Carry instructions | Virtual operations per step | Reduction |
| --- | ---: | ---: | ---: | ---: |
| Named paired | 2,940 | 770 | 9,094,660,608 | — |
| Direct quartet | 2,843 | 770 | 8,954,806,784 | 1.537757% |
| Dense carry | 2,940 | 526 | 8,578,895,360 | 5.671077% |

Count 1,128 and 1,111 instructions in the two column passes,
\(11\cdot2^{17}\) transform lanes, and \(8257\cdot256\) carry
threads. Both multipliers on both grids matched these counts
in the generated payloads. Whole-payload CUDA syntax, virtual
device compilation and reduced timing-loop emulation passed.
The [log replay](gfn_warp_variants_replay.py) checked 249-line
synthetic schedules in both directions and correctly treated
twelve possible kernel failures separately. Twelve damaged log
controls per base and a four-percent drift case were detected.

## Shift four on a free T4

The first receipt `3842d64da95c40868804786802073be0`
has report SHA-256
`27c8eddae941c09ad999cb88dca23667c49f90c5367cfb4e56aaf484754194df`.
Build and execution took 20.075 and 294.605 seconds.
All 24 restored blocks passed input and endpoint checks.
All twelve kernels reported zero local bytes, stack and spills.
Across the three arms, the first four rounds took 54.067
seconds of arithmetic and the next eight took 128.624.
The scored sample has 6,240 steps per engine.

| Measured | Dense | Paired | Quartet |
| --- | ---: | ---: | ---: |
| Mixed ms/step | 6.985458 | 6.876796 | 6.702116 |
| Plain ms/step | 7.017607 | 6.904446 | 6.740657 |
| Scored ms | 43,688.020 | 42,996.147 | 41,939.602 |
| Saved vs paired | −1.609152% | — | **2.457301%** |
| Slices won vs paired | 4/96 | — | 95/96 |

Quartet saved 2.540139% mixed and 2.372216% plain. Both
halves and both relative orders passed in each phase.
The largest absolute half drift in this comparison was
1.605586%. Each scored round favored quartet. Omitting
one round gave savings of 2.392044–2.547232%. The three
balanced six-round windows gave 2.476544–2.556627%.
Including warmup gave 2.360101%. These windows overlap.
Dense lost each scored round. Its lower virtual operation
count failed to predict T4 performance.

The report arrived after 327.719 seconds. The endpoint
disappeared before the account meter cleared. The supervisor
exited on its idle timeout. A fresh account check and lookup
confirmed zero rate, zero assignments and an absent endpoint.
Release-only reconciliation closed the receipt at 697.014
seconds including the delay. The 102 meter checks peaked at
1.32 CU/h, .255572 CU elapsed equivalent, zero metered.
The replay and a separate rational implementation agreed.
Quartet qualified for an independent shift-one run with
all three arms present.

## Local follow-up protocol

Estimate the cost of removing one further split. The
terminal would square two polynomials of length eight
directly and drop another factor of two from the inverse
scale. Each lane needs 72 distinct pair products instead
of 40 and eight weighted coefficients in either version.
The potential gain is at most the cost of the eight
removed forward and eight removed inverse butterflies,
plus five fewer deep root loads per lane. The new
accumulator ranges and compact inverse sums add work.
Require the static range and orientation checks, fewer
middle instructions than 2,843, at least 0.5% lower
full-step virtual cost and no more barriers before a
full host run. Charge no GPU time for this local probe.

### Eight-term result on the host

For the [direct eight-term terminal](gfn_warp_octet.py),
keep only the top butterfly of the last 16 words.
Let W be its natural root. Pre-exchange the two halves
on bit one of the row index and drop the exchange of
quarters on bit zero. With the exchange, the forward
split on inputs A and B gives \(B\pm A/W\). Squaring
removes the sign on the second output and supplies
\(1/W^2\) for the preceding swapped parent. In both
orientations square modulo \(X^8-W\) and \(X^8+W\)
using the natural W. Always take the ordinary inverse
with \(1/W\) and remove the final exchange. Multiply
the original centered recovery coefficients by four
modulo each field for the \(n/8\) normalization.

A single centering step on inputs of magnitude at most
\(7q/4\) leaves at most \(3q/4\). At index zero first
reduce, then center, leaving at most \(q/2\).
Enumerate \(i\le j\) with \(i+j=k\bmod 8\).
For wrapped products \(i+j\ge8\) the larger index
is at least four. Only four weighted inputs per
octet are needed. Their magnitudes are at most
\(17q/28\). Doubling the smaller factor on each
cross term fits a signed word.

In units of \(q^2\) the row-zero absolute sum is at
most \(1/4+7\cdot51/112=55/16\). For \(1\le k\le7\)
the bound is
\[
 3/4+(k-1)9/16+(7-k)51/112\ \le\ 33/8.
\]
This bounds each signed accumulator including partial
sums. The reduced product has magnitude below
\(47q/28\). Apply one reduction for the positive
sibling and one centering for the negative sibling.
The bounds become q and \(19q/28\). Both the sum
and difference fit a signed word. A single centering
of the inverse sum gives magnitude at most \(19q/28\).
Its weighted difference has magnitude below \(3q/4\).
This tighter sum bound allows two sums to meet on
the preceding inverse layer after dropping the exchange.

Direct 16-term reduction matched 352 small cases.
The middle kernel fell from 2,843 to 2,762 virtual
instructions per 16 words and from 25 to 20 scalar
global loads, with equal barriers and no virtual
local storage or calls. This removes 28,835,840
requested bytes per square. The full-step count
fell from 8,954,806,784 to 8,838,021,632, a
**1.304162%** reduction. The full UBSan replay
matched 23,068,672 words and all nine connected
boundaries. A damaged root changed 1,835,008 words.
The main M4 check consumed 20.34 CPU / 21.65 wall
seconds with 369,377,280 bytes peak RSS.

The octet uses more wide products. Its time on real
hardware remains unknown. All device results in this
note concern the three predeclared arms.

## Shift one on a second free T4

The new receipt `dd14705dcf864d969092502ddcd4f497`
has report SHA-256
`f575e52dd88596999f9932303c3d8cc890270393496f6fc0183bb8c2c2d83fb8`.
Build and execution took 18.929 and 249.890 seconds.
The twelve kernels again passed all resource checks,
including zero spills, frames and local bytes. All
24 block restores and endpoints matched. Warmup and
scored arithmetic took 46.628 and 98.626 seconds across
the three implementations.

| Measured | Dense | Paired | Quartet |
| --- | ---: | ---: | ---: |
| Mixed ms/step | 5.372326 | 5.296578 | 5.178614 |
| Plain ms/step | 5.349805 | 5.271597 | 5.140623 |
| Scored ms | 33,454.129 | 32,973.906 | 32,197.842 |
| Saved vs paired | −1.456372% | — | **2.353573%** |
| Slices won vs paired | 24/96 | — | 79/96 |

On this input the sign of the quartet gain held in every
scored round. The six-round balanced windows saved
2.361685–2.470190%. Dropping any one scored round gave
2.269961–2.510847%. Including warmup gave 2.217979%.
Dense again lost all eight scored rounds.

| Quartet comparison | Mixed | Plain |
| --- | ---: | ---: |
| Total saved | 2.227185% | 2.484528% |
| First half saved | 2.186235% | 2.838826% |
| Last half saved | 2.268914% | 2.119378% |
| Quartet earlier saved | 3.237234% | 3.047096% |
| Quartet later saved | 1.206140% | 1.918382% |
| Paired half drift | −1.864721% | **−2.971845%** |
| Quartet half drift | −1.947671% | **−2.253382%** |

Both plain times fell more than the predeclared 2%
limit. The relative test passed. **The stability test
failed, so neither challenger receives a time credit.**
The second device had faster absolute times than the
first. These logs do not establish the cause.

As an additional diagnostic, pair each of the six orders
with the order exchanging paired and quartet while holding
the dense slot fixed. Compute one minus the geometric
mean of the two quartet-to-paired time ratios per phase.
This cancels a fixed multiplicative slot effect. Across
all six pairs per assignment, savings were 2.271355–2.815405%
on shift four and 1.788670–2.673482% on shift one.
The comparison still uses the same repeated states and
cannot correct load changes within an order. There are
two assignments, each with a single input. The 192 scored
slices and 12,480 steps per arm are correlated.

The shift-one report arrived at 288.538 seconds. Its
90 meter checks peaked at 1.32 CU/h. The provider
reported the endpoint gone, but the account count
stayed positive beyond the release timeout. After the
meter cleared, release-only reconciliation closed this
receipt at 591.501 seconds including the lag, .216884 CU
elapsed equivalent. Both runs together used **zero
metered CU** with .472456 CU elapsed equivalent including
reconciliation. A separate final status read saw zero
assignments, zero balance and zero CU/h.

The two low-priority controller processes used 81.17
M4 CPU seconds combined, peak RSS 121,421,824 bytes,
excluding polling, offline checks and release-only work.
The two report times sum to 616.257 seconds. Neither
workload was resubmitted.

## Price sensitivity after the failed stability check

Use the same measurements and formulas as declared before
timing to quantify the downside. The slowest scored
control blocks on shift four set both absolute prices.
The higher quartet-to-paired ratios on shift one raise
the quartet prices above its raw maxima. Charge the
common preparation and export maxima of 23.203218 and
7.853344 ms. Preserve the 5% retry premium.

| Arm | Mixed ms | Plain ms | Original nominal T4-years | Original .99 density |
| --- | ---: | ---: | ---: | ---: |
| Dense | 7.390111411 | 7.329098633 | 128,453.690 | 129,737.316 |
| Paired | 7.252794350 | 7.198244317 | 126,166.479 | 127,426.989 |
| Quartet | 7.119869958 | 7.045686284 | 123,897.861 | 125,135.224 |

The two original lists have 1,578,477 and 1,594,479
paid tests. Their earlier paired projections were
112,541.954 and 113,663.747 T4-years. Using the new
device prices throughout would save 1.798115% and
1.798493% on matched controls. Both quartet totals
exceed those earlier projections.

The [replay](gfn_warp_variants_replay.py) also recomputes
the subsequent [cyclic cap](gfn_cyclic_cap.md),
[quarter extension](gfn_quarter_band.md) and
[joint exposure](gfn_joint_exposure.md) at these rates.
The [quarter study](gfn_quarter_band.py) now returns its
checked schedules and extra fees for reuse. Its printed
output matched the prior version byte for byte.

| Schedule | Density | Prior paired | Paired at new rates | Quartet at new rates | Matched saving |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cyclic | 1 | 112,430.071 | 126,040.762 | 123,774.453 | 1.798076% |
| Cyclic | .99 | 113,551.444 | 127,300.799 | 125,011.351 | 1.798455% |
| Quarter | 1 | 112,390.705 | 125,949.643 | 123,691.970 | 1.792521% |
| Quarter | .99 | 113,507.802 | 127,204.876 | 124,924.152 | 1.792953% |
| Joint exposure | 1 | 112,353.623 | 125,907.976 | 123,651.068 | 1.792506% |
| Joint exposure | .99 | 113,470.930 | 127,163.444 | 124,883.481 | 1.792939% |

At .500088250031 modeled discovery and proof odds the
joint nominal difference is 2,256.908 T4-years, 1.018252×.
An additional 1.904061% on quartet phase time would
erase it. The quartet scenario still costs **11,297.445
more T4-years** than the prior estimate. The nominal
quartet breakdown in years is 120,334.442 initial,
1,243.818 retry, 119.126 fixed and 1,953.682 for screening
and selection. The .99-density score is .500088407582.

Keep 112,353.623 T4-years as the reference **at the
earlier paired rates**, with 125,907.976 as its sensitivity
to the new paired rates. Both rely on 3,271,642 measured
44-bit survivors, conditional deeper supply and the prior
density and incident models. Nominal coverage uses 1,654,046
intended ranks, 1,570,382 paid tests and 3,128,327 retry
starts. The charges include proof, independent replay,
audits and three extra days. These benchmarks completed
zero full target tests.

## Reproduction

The main offline replay used 2.70 CPU / 3.22 wall seconds
and 80,003,072 bytes peak RSS on the M4. A separate
standard-library implementation using rational arithmetic
reproduced the two 249-line reports, the six-order
comparisons, receipt and source checks and both stability
decisions. Its cost calculation used the published caps
and retry starts with separately reconstructed width and
valuation discounts. It agreed on all six later totals to
six decimal places. Rebuilding the six earlier manifests
and the two new ones reproduced all eight digests.

Run locally in this directory with the two archived
receipts, their source folders and the four prior pricing
receipts available. The first three commands reproduce
the host checks. The last command replays the receipts.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_warp_quartet.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_warp_dense.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_warp_octet.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_warp_variants_replay.py 3842d64da95c40868804786802073be0 --replication dd14705dcf864d969092502ddcd4f497
~~~

For a future device experiment, compare paired, quartet
and octet together using the same block starts and all
six orders. Include a repeated paired-only control before
timing to estimate the cost of drift. Set the warmup,
scoring window and stability limit before allocation.
Retire dense from future comparisons. The
[prize and publication requirements](gfn_cyclic_cap.md#reproduction)
still apply.
