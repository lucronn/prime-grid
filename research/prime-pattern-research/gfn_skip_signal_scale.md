# Scaled samples in the midpoint recovery check

## Protocol · December 21, 2026

Check whether the [scaled observations](gfn_skip_scale_checkpoint.md)
used by the [local handoffs](gfn_skip_signal.md) preserve the
[three original equations and deferred diagnosis](gfn_wave_bisect.md#trusted-state-and-recovery-decisions).
Use one low-priority M4 thread, small moduli and both physical
chunk widths. Charge the scale operations separately, with the
original conservative caches, no GPU acceleration and no host
overlap. A pilot and an independent price calculation indicate
an additional 1.84 to 1.87 T4-years across the four schedules.

* Compare the exact right sides and decisions of each equation
  to literal powers at every observation, including nonunits and
  zeros, in two exhaustive small rings for mixed and plain work.
  Include fresh repair checks. Require counterexamples to saving
  the midpoint in the weighted prefix, dropping the final left
  correction, omitting the final scale or using the wrong power
  to initialize. Require agreement at the physical widths on
  correct streams and after changes on both sides of the split.
* Verify the planned direct-scan cache costs against those used
  by the arithmetic checker. Recompute the first-check overhead,
  protected power table and per-ticket fees. Match the four
  earlier serial costs to nine decimals before adding fees.
  Print the time margin before all recovery benefit is gone.
  The 100-year cutoff from the earlier price experiment is a
  sensitivity only. Keep the same jobs, retries, risk assumptions,
  proof and independent replay. Preserve all timing reservations
  on the two-half repairs, including any unused headroom.

## Frozen prefix

Use the [ordinary checkpoint notation](gfn_skip_scale_checkpoint.md#state-and-equalities)
with \(Y_i=SX_i\), \(U=S^{-1}\). Let the midpoint be observation
\(m\) in a full span of \(n+1\) transitions. Each half has at least
one interior. Maintain
\[
 A_i=U\prod_{j=1}^i X_j^{2^{i-j}},\qquad
 D_i=\sum_{j=1}^i 2^{i-j}c_j .
\]
Initialize \(A_1=U^2Y_1\), \(D_1=c_1\). Each interior update
\(A_i=A_{i-1}^2Y_i\) leaves exactly one factor U because
\(U^2S=U\). Each chunk updates \(D_i=2D_{i-1}+c_i\).
Freeze **\((A_{m-1},D_m)\)** after the transition to the
midpoint. Keep a protected copy bound to the span, seed, schedule,
scale, modulus, original attempt and midpoint. Then insert
\(Y_m\) into the continuing accumulator. Finish the global
row using \((A_n,D_{n+1})\).

For either pair \((A_i,D_{i+1})\), run the ordinary weighted
scan with \(SA_i\), \(UY_0\), initial width plus i as seed
shift, and \(D_{i+1}\). Multiply the result by S and compare
with \(Y_{i+1}\). This requires no inverse of an observation.
Multiplication by S is bijective and preserves zero. The two
unweighted rows each use the [isolated equation](gfn_skip_scale_checkpoint.py)
on their own half. The corresponding two-row equations apply
to each fresh repair. All these identities hold even for
arbitrary damaged input streams.

The deferred prefix comparison runs only on a granted ticket
when the [controller](gfn_wave_bisect.md#trusted-state-and-recovery-decisions)
requires it. Its mutable state and the global row share a
single fault domain. The two unweighted rows have separate
state. Restore the old midpoint and endpoint only as a protected
pair, and give each repair two fresh checks. Common inputs,
comparisons, sealed constants and saved state still require
protection. The checker evaluates every equation for coverage.

## Arithmetic test and a blind control

The [replay](gfn_skip_signal_scale.py) compared five right sides
and the saved accumulator and correction against literal powers
on 21,802 four-transition streams modulo 5 and 6. Of those,
19,690 included a nonunit and 7,002 a zero midpoint or endpoint.
All five equations held on 474 streams. This count describes
arbitrary transcripts, including ones rejected by the zero rule.

At the actual widths, all nine clean streams and 45 damaged ones
agreed with the independent equations. These used small moduli
1,009, 35 and 1,000,000,007. Changing just the midpoint, its
successor or the endpoint preserved the saved pair. The direct
check of the pair caught both erroneous initial scaling and
premature midpoint insertion in all unit-seed mutation cases.

The first endpoint-only mutation test failed at width 1,537
modulo 1,009. Both erroneous accumulators produced the correct
answer. In this plain case, \(2^{1537}-2\) is divisible by 63
because \(2^6=1\bmod 63\). The initial error is repeatedly
squared and all clean interiors here are powers with exponent
divisible by 16. For the two mutations the accumulator ratio
therefore has order dividing 63 in the group of order
\(1008=16\cdot63\). The final power erases the error. Retain
both aliases as negative controls. The larger prime detected
all ten mutations, including a missing final scale and a
dropped last left chunk. Across both prime moduli the endpoint
caught 18 of 20. These deterministic cases give no fault-rate
estimate.

## Extra costs

The left and right interior counts are (330, 330) at 1,584
and (341, 340) at 1,537. Construct U on the host and verify
reciprocal powers indexed by 1, 2, 330, 340, 341 and two
arbitrary tail counts up to 682. Use positive powers of S
as independent references. The single U and seven positive
images cost eight conversions. Charge one square for the
second power, eight squares and three products each for 330
and 340, one product from 340 to 341, and at most nine squares
and eight products per tail. With seven verification products
and comparisons, 35 squares and 30 products in total, each
start costs an additional 584,570,043 ns of device arithmetic.

| Work | Additional ordinary products |
| --- | ---: |
| Two unweighted halves and global weighted equation | 3 + 3 + 4 |
| Each unsplit tail or fresh two-row half | 7 |
| Deferred scan of saved prefix | 3 |
| Granted ticket including diagnosis and both fresh halves | 17 |
| Three independent terminal conversions | 3 |

Use the [serial prices](gfn_wave_bisect_price.md#matched-costs)
with C jobs, J retries, A the added setup above, and product
price P = 11,020,750 ns. Charge the following additional ns
even if spare retry capacity could cover part of it.
\[
 C(A+3177P)+1.05[J(A+17P)+12000\cdot3P].
\]
Here \(3177=316\cdot10+2\cdot7+3\). The mixed scan uses
cache 51 for its three weighted equations while the price
allows 56. The charge exceeds each actual scan by five squares
and nine products, 0.133612905 seconds. Keep the conservative
charge. The two unweighted and all five plain caches match.

| Schedule | Serial T4-years | Extra | With scale | Saved vs prior unsplit | Break-even extra s/full span |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 112578.506778 | 1.850658 | 112580.357436 | 100.580307 | 6.400104 |
| Original .99 | 113700.730345 | 1.869366 | 113702.599711 | 101.753548 | 6.409955 |
| Wider | 112521.576692 | 1.842394 | 112523.419086 | 100.061225 | 6.395637 |
| Wider .99 | 113638.870348 | 1.861020 | 113640.731368 | 101.230222 | 6.405592 |

The wider nominal reduction versus its [unsplit control](gfn_wave_late_signs.md#results-at-the-same-modeled-odds)
is 0.088846% or 1.000889×. Another 3.913 ms per initial full
span drops the saving below 100 T4-years. Another 6.396 seconds
consumes the entire recovery advantage. Host inversion, integrity,
transfer, protection, loaded timing and incident behavior remain
unmeasured. The price is a conditional compatibility check.
The [T4 receipt reader](gfn_skip_signal_replay.py) still evaluates
the original paired schedule and has its own fees.

## Combined sensitivity with protected recovery records

The [two-copy charge](gfn_wave_receipts.md#cost-of-the-two-copies)
became available after the scale replay. Include both costs at
the same quotas. The two packed values can hold the scaled
midpoint and scaled suffix endpoint. Bind the scale and encoding
to the trusted job identity. Keep the weighted prefix resident
until diagnosis and rebuild the protected power table per start.
These assumptions allow the same record size. Charge 100 MB/s
and 40 ms per attempt with repeated staging, readback and
all control operations. Keep the recovery reserve in full.
The assumed loss ceilings and durable trusted controller are
still necessary. No host preparation overlap is credited.

| Scenario | Added I/O years | Total T4-years | Saved vs unsplit | Extra s/full span to break even |
| --- | ---: | ---: | ---: | ---: |
| Original | 1.467057 | 112581.824493 | 99.113250 | 6.306753 |
| Original .99 | 1.481868 | 113704.081579 | 100.271680 | 6.316605 |
| Wider | 1.460514 | 112524.879600 | 98.600712 | 6.302285 |
| Wider .99 | 1.475260 | 113642.206628 | 99.754962 | 6.312241 |

The combined charge puts three of four cases below the earlier
100-year sensitivity. Against the [matched control](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
the wider nominal calculation saves 180.088630 T4-years or
0.159788%, a factor of 1.001600×. The event and device timings
for this combined scenario remain unmeasured.

## Reproduction

Run the [single-thread offline prefix](gfn_skip_held_seed.md)
with gfn_skip_signal_scale.py on the M4. The scale replay used
1.84 CPU / 2.19 wall seconds, peak RSS 75,857,920 bytes. The
rerun with storage took 2.31 CPU / 2.86 wall seconds, peak
76,185,600 bytes. A separate calculation in seconds matched
the two wider totals within one billionth of a T4-year.
The failed endpoint control and intermediate replay used
another 3.01 CPU seconds. A separate integer and decimal
calculation matched all four totals to nine decimals and
checked the ten cache choices. Independent price and cache
checks used .40 CPU seconds. No device or cloud work for
this arithmetic check.
