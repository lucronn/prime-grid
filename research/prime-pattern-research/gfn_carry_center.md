# Can the actual column roots support two centered products?

## Protocol · December 21, 2026

The [packed butterfly](gfn_skip_butterfly_scout.md)
can form both outputs in one final add after incorporating
the plain input into a rounded product. Its corrected
depths still pay for an odd subtraction by q. A different
[addend treatment](gfn_skip_bias_scout.md) preserves the
signed outputs. Here allow new representatives and test
a rounded fold on the plain operand and a rounded twiddle
at **every corrected column depth**, 1, 3, 5 and 7. Keep
the existing physical roots and all skipped depths.
A pilot using the uniform triangle inequality gives
peaks 2,161,154,906 and 2,154,220,409 over 18 levels for
the two largest fields. Both fail signed width. The other
nine fields pass the width test.

* Use the exact encoded root errors along each path
  through the 510 physical column nodes of each field.
  Start with the established depth-zero bound. Require
  both signed outputs at each depth, and a certified
  handoff to the middle at depth nine. Compare global
  and path-sensitive bounds. If the full choice fails,
  enumerate all 16 common subsets, keeping the choice
  uniform across fields and all branches of a depth.
* For a passing choice check every signed column group
  at both bases against the packed reference modulo q,
  exercising edge representatives, rounding ties, both
  orientations and independent random inputs. Retain
  the signed exit bounds including the existing terminal
  and inverse. Require a failing control. Count the cost
  of correcting the plain product and the reverse order.
  One visit saved on all 32 corrected sites per column
  warp could save 1,441,792 visits per internal step,
  or 1.061% of the packed control. Also test the effect
  of speeding forward alone on the busiest paired roles
  and the independent path.
* Reject on any arithmetic or range failure. The changed
  representatives require a fresh integrated test before
  deployment. Keep the matched 50% lists and proof bills.
  No hardware credit from a source count or host replay.
  Use only low-priority bounded local tests.

## Result

The [range and host replay](gfn_carry_center.py) passes
all four centered depths. The largest column magnitude
bound across depths is 2,108,417,446 at depth six.
The bound at the end of the column is 2,096,911,860.
The [independent audit](gfn_carry_center_audit.md)
also proves signed width if each consecutive root pair
is chosen anew subject to the parent relation. The
[compiler comparison](gfn_carry_center_back.md#virtual-instructions)
is sensitive to the spelling of the rounding operation.

### Rounded products at both inputs

Write \(R=2^{32},K=R/4\). For the centered twiddle w and
\(t=[Rw/q]\) use the [existing rounded product](gfn_skip_layers.md#signed-range-certificate)
\[
 D(y)=yw-q\lfloor(yt+R/2)/R\rfloor.
\]
Take \(v=x-q\lfloor(4x+R/2)/R\rfloor\) on corrected
depths. Use \(v=x\) at skipped depths. Both choices now
output \(v+D(y),v-D(y)\) in ordinary order and
\(v-D(y),-(v+D(y))\) in the reversed order. The exchange
of the inputs and the root at reversed sites are as in
the packed build. Each arm agrees in its field with the
original split. The doubled plain value minus the sum
gives the difference. The [packed signed low-word code](gfn_skip_butterfly_scout.md#integer-identities)
can therefore serve both cases, with the half fold in
front at corrected depths. No odd q subtraction remains
between the two low-word combinations. Exact negative
ties in either high product round upward.

For signed magnitude M set
\[
 P=K/2+2|q-K|,\quad E(w)=|Rw-qt|,\qquad
 D_*(M,w)=\lfloor(qR/2+ME(w))/R\rfloor .
\]
The centered plain multiplier is between −2 and 2
and leaves an error relative to K of at most \(K/2\).
Hence \(|v|\le P\) on corrected depths, and
\(|D(y)|\le D_*(M,w)\) by the signed rounding identity.
Use \(P+D_*(M,w)\) or \(M+D_*(M,w)\) respectively.
The two high product numerators fit signed 64 bits
throughout. The low product, doubles and sums use
unsigned wrap before restoring the signed outputs.

A worst-case error of \(\lfloor q/2\rfloor\) at each
node fails on 1,103,626,241 and 1,102,053,377 even
with just four changed depths. It gives peaks
2,160,994,165 and 2,154,062,517. Instead read each
exact error using the [signed root labels](gfn_skip_compact_sets.md#exact-groups).
The two four-depth groups start at bases 2 and 32.
At each start, slot k has parent slot \(\lfloor k/2\rfloor\)
on both operand registers. Propagate one bound per
node. Reset to the maximum at each group boundary
and use the original depth-zero allowance. The
alternate [pair proof](gfn_carry_center_audit.md)
requires only that the child squares to a signed
parent or its signed reciprocal. Its cap of
2,144,194,247 still fits, with 3,289,401 to spare.

All 16 common depth subsets meet the physical limits.
With every change, depths zero through eight yield

~~~text
1797232161 1370531366 2050942815 1391879301 2066516383
1408767494 2108417446 1402522141 2096911860
~~~

Depths 9 through 17 retain the old asymmetric folds
and use the worst-case twiddle bound. The peak is
2,141,414,029. The terminal input is at most
1,408,637,400, with every per-field cap at most the
corresponding old cap. The original [terminal division](gfn_skip_divide8.md#signed-bounds)
and inverse still apply. The changed inverse has its
own [range argument](gfn_carry_center_back.md).

### Compiled output and price

The [Clang UBSan test](gfn_carry_center.cpp) ran both
timing builds, 11 fields, all 34 distinct starts, 64
vectors and 16 outputs per vector. The first 21 vectors
rotate boundary cases from both sides of each fold
transition. The rest use a fixed pseudorandom seed.
Each build gave 382,976 matching field values, including
194,724 changes of signed representative. Every new
stripe matched the revised ordinary group exactly.
All 88 half ties passed and all 66 nonzero-quotient
tests detected the damaged fold factor. The two shifts
exercise the same column roots. The independent check
also tested 22,528 packed calls per shift against the
compiled banks and 14,960 adjacent primitive choices.
It detected 16,896 damaged square relations per shift.

The source price assumes the two high products each
cost one issue, including the plain rounding by four,
and both low products of the weighted term can include
an addend. Then one three-input add forms the second
output. Even if this saves one visit on each of 32
sites, reducing the [packed](gfn_skip_bank_critical.md)
forward loop alone by 1,441,792 aggregate visits or
1.061034% would shorten the independent path just
.096373%. Of 352 paired supports, 312 improve by up
to 3.600% and 40 are tied. The matched [inverse test](gfn_carry_center_back.md#price-sensitivity)
targets the remaining limiting role.

Run gfn_carry_center.py under the [one-thread prefix](gfn_wave_bisect_price.md#reproduction).
The preliminary range check, source inspection and
final host test used 4.06 M4 CPU seconds, 4.57 elapsed
and peak 143,589,376 bytes. The independent check used
1.72 CPU, 1.91 elapsed and peak 113,508,352 bytes.
No GPU or cloud runs. The two forward-only source
fingerprints, shifts one then four, are

~~~text
da50adcc7f20a1f7f6dd496fa913328d6281e1c05cd96e1734d3319fa4cdee9a
a85e2fda961f2bf35a2207d4ca6e568a6430f5a973c99a12b1bfc9cbb45b6494
~~~
