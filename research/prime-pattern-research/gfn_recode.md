# Exact mixed-exponent recoding at protected boundaries

## Protocol · December 21, 2026

For the two [smooth rectangles](gfn_shift_four.md), test
whether a third carry multiplier can reduce both the
number of nonunit multipliers and the number of changes
of multiplier inside the [protected transitions](gfn_dither_export.md).
The first pilot replaced 11 with 03 in binary chunks,
where the digit is the exponent of three. This saved
nonunit multipliers but increased switches. An isolated
run rule repaired both counts on an earlier triangle.
Measure actual distinct multiplier changes, including
3 to 27, in every comparison.

* Use digits 0, 1 and 3 at radix two. Hold each chunk's
  first and last digits fixed. Minimize the sum of the
  nonzero count and the adjacent switch count, then the
  number of digit threes, then the nonzero count. The two
  primary counters are proxies. Weighting them equally
  is a design choice. Check optimality by enumeration
  through length nine, including nonunit modular starts.
* An independent pilot on the first five chunks of
  each of the eight prefix endpoints of each rectangle
  predicted minima of 51,368 and 51,559 in shift-four,
  shift-one order for 63,104 steps per family. It found
  ties on the first two criteria. Use these as controls.
  For a fresh test freeze the final **four complete mixed
  chunks** before the partial crossing chunk, or the last
  four if exactly aligned. Include short chunks when a
  span boundary intervenes. Require at least 15% combined,
  8% nonzero and 8% switch reductions in each family
  separately on that fresh test. Reject any change to a
  protected endpoint. Use no primality labels or inference
  from edge bits to the whole exponent.
* Bound the leading bits with outward rounding and the
  low bits by modular powering, checking both methods
  against complete smaller powers. Use the full W from
  the [order proof](gfn_symmetric_carry.md). Check the
  27-specific slope and lift limits, export envelope and
  integer overflow counterexample. Calculate a break-even
  price for an additional 27 charge. Keep the current
  campaign budgets until real sequence and device
  measurements support a revised charge. The number of
  squarings stays fixed.

### Timing check after the edge test

Use the two stored [matched T4 trials](gfn_dither_columns_trial.md)
at the same high input. Each contains four binary blocks
with the same exponent bits. Pair the incumbent mixed
and plain times per step by block index. Fit the vector
of differences to the fraction of nonzero digits and
fraction of internal switches using least squares through
zero on each trial separately. A simple model with an
intercept would estimate additional terms with only four
data points. Compare predictions against zero difference
and the single equal-weight counter. Require both
coefficients nonnegative in both runs and lower squared
error than both controls on the opposite run in each
direction. Inspect the coefficient spread and timing
scatter. These observations contain no multiplier 27.

The fitted switch coefficient was negative in both trials.
The signs of the paired phase gaps alternated by block.
As a post-hoc control use only whether the mixed block
ran after the plain block, coding second as +1 and first
as −1. Test it in both transfer directions, and inspect
the six-field gaps from the same observations. Use the
older two-endpoint experiment with reversed order at
low D as a cross-check on generalization. This control
is descriptive, due to the small number of trials and
confounding with block identity.

## Algebra and reconstruction

In a k-step chunk with incoming X and digits \(d_i\),
the recurrence \(X\gets X^2 3^{d_i}\) ends at
\[
 X_{\mathrm{in}}^{2^k}3^{\sum_{i=1}^k d_i 2^{k-i}} .
\]
It holds over any commutative ring, even for nonunit
inputs. Keep the length and the integer in the exponent
exact. Every checked chunk boundary and the original
binary correction in the [joint rows](gfn_joint_rows.py)
are then preserved. Intermediate states can change.
Keep the original binary representation for independent
verification.

Scan from the least significant bit. After processing j
positions let c be the excess of the new low digits over
the old low bits divided by \(2^j\). Store also the most
recent digit t. For a binary bit b and proposed digit d
take the transition only if \(c+d-b\) is even. Then
\[
 (c,t)\longrightarrow((c+d-b)/2,d).
\]
Starting at zero, c stays in \(\{0,1,2\}\). Returning
to zero is equivalent to equal integers. Add one for a
nonzero d and one for \(t\ne d\) when t exists. Retain
the best lexicographic partial cost per state. Every
possible continuation depends only on this state and
the unprocessed bits, proving optimality by induction.
The first and last digits are fixed to the binary values
so that external switches are the same. The binary path
is feasible. A direct enumeration of every allowed word
through length nine agreed on all 1,022 binary inputs.
The 4,088 modular paths included nonunits and zero.
The [driver](gfn_recode.py) uses linear time and at most
nine states per layer. A second implementation carried
the high-digit deficit \(r'=2r+b-d\) from the opposite
end. It confirmed both panels and both sets of scores.
There were 38 leading chunks tied on the first two
criteria but differing on the third.

For each physical base strip all powers of two to get d.
The exponent after removing the leading one is the bit
string of \(d^{2^{23}}/W\) below its top bit. The
leading interval calculation squares 23 times, dropping
low bits with floor and ceiling while tracking their
common scale. Outward division by W yields identical
first 7,889 bits, including the leading one. At the
other end, W is odd and divides \(d^{2^{23}}\). For h
required low bits multiply the power by the inverse of
W modulo \(2^h\). The independent check used the
remainder modulo \(W2^h\) divided by W instead.
Both ends were also checked against complete powers at
\(L=1024\). The 1,048,576-step protected spans start
with 1,552 bits then 1,584 per chunk. All last four
complete mixed chunks were full length. The skipped
partial lengths were

~~~text
shift 4    729  213  976 1006  392  950  370  716
shift 1    466 1025  909   60 1487  352  859  130
~~~

SHA-256 of concatenated binary ASCII in endpoint order,
leading then trailing per family

~~~text
e51f58f56a27da2cc56613f26f30cd6b8fe5723f0b9ed373ef91a63d40dafce7
fa74071edb87f0848be38aa410d2c28dfe9848dfa4fc26e317d9f1fa8d1383ec
c7f87719bae644057a3555ddaac25e6a24e98d88bf2046d3204c04b0b23ca0b6
37407cd6263b2074dcc479ad1c546714a6bde460e1c655147cbfa51c5ac86c3a
~~~

## Counts at actual exponent edges

The simple pair rule replaces nonoverlapping 11 by 03.
The guarded rule applies that substitution only between
zeroes and also replaces isolated \(10(1^k)01\) by two
zeroes and \(k+2\) threes, scanning left to right.
Indeed \(2^{k+3}+4(2^k-1)+1=3(2^{k+2}-1)\).
The simple pair rule can change the outer digits. Give
it the benefit of excluding all interchunk changes.
The other two replacements preserve those digits.

| Family, region | Method | Nonzero | Switches | Uses of 27 | Combined |
| --- | --- | ---: | ---: | ---: | ---: |
| Shift four, leading | Binary | 31,448 | 31,629 | 0 | 63,077 |
| | Optimal | 28,298 | 23,070 | 15,634 | 51,368 |
| Shift one, leading | Binary | 31,673 | 31,627 | 0 | 63,300 |
| | Optimal | 28,541 | 23,018 | 15,710 | 51,559 |
| Shift four, trailing | Binary | 25,301 | 25,449 | 0 | 50,750 |
| | Pairs | 16,876 | 31,634 | 8,425 | 48,510 |
| | Guarded | 22,234 | 21,907 | 6,709 | 44,141 |
| | Optimal | 22,679 | 18,702 | 12,484 | 41,381 |
| Shift one, trailing | Binary | 25,446 | 25,451 | 0 | 50,897 |
| | Pairs | 16,939 | 31,787 | 8,507 | 48,726 |
| | Guarded | 22,392 | 21,873 | 6,673 | 44,265 |
| | Optimal | 22,911 | 18,523 | 12,905 | 41,434 |

Both held-out regions pass. Across 50,688 steps per
family the shift-four reductions are 10.36% nonzero,
26.51% switches and **18.46% combined**. The shift-one
reductions are 9.96%, 27.22% and **18.59%**. The earlier
guarded-rule pilot on a different triangle at \(L=4096\)
used 632,613 bits and cut 316,922 nonzeros to 279,301
and 316,319 switches to 271,599. Its pair-only control
increased switches to 395,682. That pilot informed the
choice of counters.

## Arithmetic limits for 27

Set \(C=B^4\) in the [eleven-field carry](gfn_dither.md),
with \(7864<Q/C^2<15232\). Multiplying after the lift
leaves the signed convolution under the same guard.
Replace the [high slope bound](gfn_dither_lazy_range.md)
by \(J=411265\cdot2^{30}>27\cdot15232\cdot2^{30}+1\).
Then \(J/q_{\min}+1<2^{30}/2048\),
\(7J<2^{55}\), and the raw top dot shifted by 24 is
bounded by 179,813,523. With total weight mass
\(M=7925059522\) the lift error is at most
\[
 (M+2^{24})/(7864\cdot2^{30}) + 7J/2^{57}
 <.022390 <.05 .
\]
The small integer in the quotient dot fits 3,968,218,219
in magnitude and needs 64 bits. All row partial-sum
and final numerator bounds still pass. The normalization
argument allows a displacement of 411,267 units since
\((27Q+C_{\max})/(C_{\min}-1)<411266 C_{\min}\).
The sharper projection error gives
\(M/2^{54}+411267/C_{\min}<2^{-19}\).
Thus the old concentration and export envelopes cover
the larger displacement for a word chosen before its
draw. This uses the same fresh-table assumptions. It
requires multiplier-specific centering.

For \(B=2\cdot451066500401\) the existing multiplier
three uses input mask 0. At 27 the input and quotient
masks are 1 and 3. An inverse input word of 2,119,397,799
in field zero and all other words zero gives weight
1,214,455,407. Its corresponding coefficient is below
the guard. On an even slot with parity one, the first
paired sum with the uncorrected weight is 2,201,144,532,
above signed 32-bit range. The independent reconstruction
checked 2,048 guarded coefficients and 22,528 congruences
with the new masks. Existing [device dispatch](gfn_dither_carry.cuh)
only handles multipliers one and three. New constants,
a third dispatch path, plan validation, measured generation
and device tests remain necessary.

## The timing model fails

If v is the extra cost of any nonzero digit, s the switch
cost, e the surcharge for 27 and h extra per-step overhead,
the trailing shift-four panel breaks even at
\[
 12484e+50688h=2622v+6747s .
\]
For shift one the coefficients in the same order are
12905, 50688, 2535 and 6928. The two nonzero counts
include 27. No primary squaring disappears. The additional
path must also cover any changed resource occupancy,
input correction and code-generation costs.

Replayed the pinned [column](gfn_dither_columns_receipt.py)
and [scalar](gfn_scalar_transition_replay.py) receipts.
The four mixed blocks of 396 bits gave (nonzero, switches)
equal to (198,196), (196,184), (186,188), (191,182).
The design has condition number 68.44. Paired eleven-field
mixed minus plain microseconds per step were

~~~text
columns   -139.4701   100.0738   -40.1668   106.7443
scalar    -168.1371   104.9981  -100.5873    78.0258
~~~

The fitted (v,s) values were (5866.95,−6019.63) and
(7265.40,−7516.38) microseconds. The opposite signs
and near cancellation reject the proposed nonnegative
price model. Held-out root mean square errors in
microseconds per step are

| Train → test | Two counters | Equal weights | Zero gap | Order only, post hoc |
| --- | ---: | ---: | ---: | ---: |
| Columns → scalar | 61.56 | 118.91 | 117.79 | 37.24 |
| Scalar → columns | 69.53 | 106.68 | 103.05 | 39.38 |

The post-hoc fits put the second phase 96.61 and 112.94
microseconds per step above the first. All eight paired
gaps and all eight six-field gaps have the sign of this
order effect. In the [earlier protected trials](gfn_dither_export.md)
both paired engines' gaps follow the phase order over
both endpoints, with the engine order reversed at low D.
Three of four earlier six-field gaps follow phase order.
The low-D first-block exception is +10.68 microseconds.
Block identity coincides with phase order in these runs,
so they cannot distinguish an order effect from a
bit-sequence effect. Neither 27 timings nor a transferable
monotone relation to the counters are available. The
[50% campaign prices](gfn_shift_four.md) receive zero
credit for recoding.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_recode.py
~~~

The local checks and receipt replays used 5.14 CPU /
8.09 wall seconds on one low-priority M4 thread, peak
RSS 73,007,104 bytes. Independent pilot and audit work
used .92 CPU seconds. No cloud charge or new GPU work.
The next timing experiment would need both phase orders
on identical words, with independent reversal of engine
order, repeated draws and every implementation at the same
radix. A cheaper immediate test is to derive the range
of phase prices that changes which grid wins, allowing
the observed order effects as separate nuisance terms.
