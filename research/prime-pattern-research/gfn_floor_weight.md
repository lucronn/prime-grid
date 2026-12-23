# Moving normalization into the last two inverse products

## Scope · December 21, 2026

A scalar alternative to the [byte panel](gfn_byte_scale.md) uses
two floor products at the last inverse join. The first standalone
compiler and physical checks passed. The [earlier placement](gfn_inverse_scale.md#moving-the-weight-products-into-the-inverse)
had moved centered Montgomery products into a rounded inverse,
increasing total work over the prior deferred design. This test
uses the alternating biased octet and recenters only by changing
the scalar quotient row constants.

## Combined test before generation

Combine the new [two-product inverse](gfn_floor_weight.py)
with the [single-word predecessor](gfn_scale_projection.md).
The original denominator search repeated with the new midpoint
error bound again chose \(B=2^{60}-411\cdot2^{32}\).
Shift the top dot by six whole B and the rounded mean error D.
The pilot found a maximum nonnegative operand of 2,400,206,947
and a maximum absolute signed top of 8,534,475,262,449,728,915.
Use unsigned 32-bit factors for that paired row, signed factors
on the other rows and unsigned 64-bit wrap on the common products
and the dense reference. Store the biased lift and bake the
six-unit correction into the existing row offsets. Use the
two-word weighted plan for ordinary exits.

* Require the full-strip signed bounds at both multipliers and
  the two original directional error ceilings in the fresh-draw
  argument. Check all sign corners on both halves and expose
  unsigned, lift-offset and omitted-shift failures.
* Use the same GMP two-halo checks at the two physical points
  and both multipliers, and repeat the full-size two-square
  fixture with compact first carry and strict second carry.
  Compare mathematical values across methods. Inactive parity,
  source scale and wrap controls must still distinguish damage.
* Compile the combined carry, original ring and split ring
  on both configurations with local sm_75 Clang. Require
  fewer static instructions than either isolated method in
  the ordinary arithmetic proxy, one fewer shared 64-bit
  plane per ring, preserved barriers and no virtual locals
  or calls. Include a full strict exit in each 1,584/1,537
  schedule and reprice only as a conditional sensitivity
  at the current screening, proof and verification budgets.
  No new cloud allocation for this local test.

### Additional boundary test before the short-ring replay

At zero convolution a floor root can give q in place of
zero, enough to change a rounding tie. Compare the old
cooperative arithmetic to the combined variant through
packed output, redundant image verification, independent
serialized exits, redraw and continuation. Use the [earlier
adversarial panel](gfn_projection_chain.md) with the same
seed, two valid representative rules and both physical bases.
Require mathematical equality at every step, detection of
image and carry-witness errors, at least one unequal valid
exit and at least one unequal entry on continuation. Include
a zero-input fixture exhibiting the different signed images.

## Weighted final join

Let \(R=2^{32},\ n=2^{21},\ Q=\prod_{j=0}^{10}q_j,\ M_j=Q/q_j\).
The radix is \(C=(d\,2^{\mathrm{shift}})^4\) and the multiplier
is \(a=1\) or 3. Store digits at the original \(R^{-2}\) scale.
A square introduces \(R^{-4}\), the middle product contributes
\(R^{-1}\), and the inverse contributes \(n/8\). Hence the
[weighted join](gfn_floor_weight.py) uses
\[
 w_j=R^5/((n/8)M_j)\pmod {q_j},\qquad \psi_jw_j\pmod {q_j}
\]
in the two halves, with the original fourth root \(\psi_j\).
Encode them in inverse slots 6 and 7. This gives each convolution
coefficient c directly as \(t_j=c/M_j\bmod q_j\), eliminating
eleven recoveries. Emission and checkpoint decoding use their
original digit scale.

For join inputs \(p,h\in(-q/4,5q/4)\) the arguments \(p+h-q\)
and the oriented difference have magnitude below \(3q/2\).
For a centered weight w, compute
\[
 xw-q\left\lfloor x\operatorname{round}(Rw/q)/R\right\rfloor .
\]
The discarded fraction contributes between 0 and q. The
reciprocal error contributes at most \(3q|\operatorname{center}
(Rw,q)|/(2R)\) in magnitude. Integrality puts the result in
\([-e,q+e]\) with e the floor of that bound. All fields of one
index use the same half. The two bounds below include a lift
allowance of 13 in the absolute mass and paired product.

| Half | Absolute mass | Sum of upper endpoints divided by their fields | Bound on common product sum |
| --- | ---: | ---: | ---: |
| Lower | 13,834,667,661 | 11.946224705 | 8,037,417,165,432,626,399 |
| Upper | 14,354,416,662 | 12.402488631 | 8,756,269,058,781,826,820 |

For the strict two-word carry use the [signed lift](gfn_pair_envelope.md#signed-implementation)
with high slope J, shift 28 and reciprocal
\(\operatorname{round}(2^{60}/J)\). The lift error is below
.001645705 against a .005 guard margin, with \(|h|\le13\).
The projection error is at most \(7.968302\cdot10^{-7}<2^{-19}\).
The small quotient correction has magnitude at most 7,178,872,373.

For each quotient row A with output modulus q, set
\(D_A=\sum_j\lfloor q_j/2\rfloor A_j\). Increase its subtracted
cross constant by \(D_A-\operatorname{center}(D_A,q)\). This
multiple of q centers the dot product without changing its
residue. The resulting absolute mass bound is 7,984,317,462.
The quotient word has magnitude at most 1,750,757,399 and the
emission numerator has magnitude below \(Rq/2\). The code checks
the intermediate signed widths, including the adjusted constants.

## Sharing the predecessor word

The [compact implementation](gfn_floor_compact.py) repeats the
[denominator search](gfn_scale_projection.md) over
\(B=2^{60}+uR,\ -4096\le u\le4096\). For each half r center the
reciprocal error at \(t_j=q_j/2\). Minimize the larger bound
\[
 E(B)=\max_r\frac{1/2+\sum_j(q_j/2+e_{jr})
                 |\operatorname{center}(B,q_j)|/q_j}{B}.
\]
The minimum is at \(u=-411,\ B=1152919739375288320\), giving
\(E\le6.940611912\cdot10^{-10}\). With square brackets denoting
rounding to nearest, use
\[
 s_j=[B/q_j],\quad D=[-\tfrac12\sum_j\operatorname{center}(B,q_j)]
 =-300853021,\quad T=\sum_j t_js_j-6B-D,
\]
\[
 h'=-\lfloor(T+2^{59})/2^{60}\rfloor,\quad h=h'-6,\quad V=T+h'B.
\]
The coefficient is \(\sum t_jM_j+hQ\) inside the guard.
Store \(h'\) and add six times the last coefficient to the
subtracted cross constants of both fractional rows and every
quotient row. The midpoint accounts for the half unit in E.
The lift error is bounded by \(E+|T||B-2^{60}|/(B2^{60})\),
below .000011335. The checks on all 4,096 endpoint vectors give
\[
 -8534475262449728915\le T\le7381555523074440594,\quad
 -6\le h'\le7,\quad -12\le h\le1.
\]

The first ten terms use unsigned paired operands up to
2,400,206,947 and a wrapped 64-bit sum. The adjusted cross
constant is 11,772,617,433,123,377,967, stored as
−6,674,126,640,586,173,649. Add the signed singleton separately.
Among 2,048 representations of zero, omitting the top offset
overflows 67 sums, dropping the six-unit lift adjustment corrupts
all 2,048 lifts, and treating the pairs as signed corrupts 2,032.

Send V through one shared 64-bit plane. Its magnitude is at most
\(2^{59}+7|B-2^{60}|\). For \(K'=[aQ2^{76}/(BC^2)]\) unsigned,
use \(\lfloor VK'/2^{46}\rfloor\) in units of \(2^{-30}\).
Apply the wrap sign to V first. Including the geometric tail,
the full error in units of one 16-bit draw is at most 1.804507
for \(Q/C^2\le11200\) and 3.171270 up to 21,216. This meets
the earlier two- and four-unit directional bounds. The respective
conditional fresh-draw risk bounds are \(1.636351\cdot10^{-11}\)
and \(5.207261\cdot10^{-12}\) per attempt. Every interval ends
with the strict weighted carry to meet the [exit bound](gfn_scale_projection_exit.md).

## Arithmetic checks and negative controls

The ramp matched 23,068,672 inverse words and detected 2,097,152
wrong-scale cases. For each of the strict and compact implementations,
GMP checked 16,384 coefficients across both physical points and
multipliers, including guard edges and alternative representatives.
An independent strict check covered 2,200 endpoint cases, 108 short
steps, 3,744 projections and 41,184 field words. A separate compact
check covered the 4,096 corners, eight adversarial calls and 48
connected short steps with eight strict exits across four radices.
It checked 5,120 lifts and 11,264 emissions. It encountered 15,973
products with at least one operand above the signed limit.

The [full-size two-square check](gfn_floor_weight_chain.py) uses
\(K=45^2=2025,\ C=KL+90t+1,\ D_0=45L+t\), with \(t=-4\)
at shift one and \(t=5\) at shift four. Start with constant digits
\(D_0\) and half draws. Write \(w_i=2i+2-n\). The first square,
multiplied by three, has quotient \(3w_iL\) and emits
\(3(w_i t^2-2L)\). The second square uses multiplier one.
Its coefficient is \(PL^2+FL+H\) with
\(P=36w_i,\ F=-36t^2[2(i+1)(i+2-n)-n]\). Round
\[
 \frac{K(PL+F)-P(90t+1)+36(w_i-2)}{K^2}.
\]
The numerator is divisible by nine, so the distance from a half
is at least \(9/(2K^2)=1.09739369\cdot10^{-6}\). The expansion
error plus strict projection error is below \(7.968302\cdot10^{-7}\).
Independent cubic forward differences from the affine digits give
the exact convolution in every field.

Run both squares with strict carries, then repeat with a compact
first carry and strict exit. Each four-square run verified
92,274,688 inverse words, as many quotient residues and as many
emitted words through the host octet and in-place carry.
92,274,666 quotient residues were nonzero. The wrong scale changed
92,274,666 checks, missing carry changed all 92,274,688, and the
wrong wrap sign changed all 44 boundary checks.

The [unequal-exit replay](gfn_floor_compact_exits.py) used seed
20261221638 at lengths 32 and 256 with direct convolution.
Across 120 paired cases there were 2,112 steps including 784
compact steps, 1,088 verified wide exports and 408 redraws.
The two engines decoded to the same integer modulo \(C^n+1\)
despite 196 different signed results including 83 exits and
nine steps in long sequences.

Four extra zero cases used legal last-join inputs \(p=h=0\)
or \(p=h=q\), producing one extra q in field index 3 at position
one. With draw zero there and half elsewhere, the original
emitted zero and the weighted exit emitted \([0,C,-1,0,\ldots]\).
The fractional errors in integer units at scale \(2^{54}\)
were −572789305, −506214057, −37918909 and −113756726 in order
of shift four then one and multiplier one then three. All four
continuations from different images agreed in value. Including
these cases gives 2,136 steps, 788 compact steps, 91 unequal exits,
1,120 verified exports and 3,360 detected and restored mutations
to packed states, wide words and carry witnesses.

## Static counts and conditional cost

Clang 22 generated virtual sm_75 instructions for both points
and both multipliers. Explicitly unpacking the two root fields
preserved vector loads. The connected probe compiled temporary
headers generated from the interval configuration. It retained
the barrier counts and produced no virtual local storage or calls.

| Kernel | Original | Weighted strict | Weighted with compact interior |
| --- | ---: | ---: | ---: |
| Forward | 1,039 | 1,039 | 1,039 |
| Middle | 2,382 | 2,382 | 2,382 |
| Inverse | 1,022 | 1,015 | 1,015 |
| Interior carry | 770 | 726 | 681 |
| Exit carry | 770 | 726 | 726 |
| Cooperative ring | 4,325 | 4,223 | 4,139 |
| Split ring | 4,028 | 3,926 | 3,842 |

The compact ring halves the 64-bit shared stores from six to
three and loads from four to two. For the weighted strict method,
the ordinary step count falls from 8,033,501,696 to 7,930,402,304
(1.283368%). At n live carry lanes it falls from 8,020,688,896
to 7,918,321,664 (1.276290%). The compact interior gives
7,823,949,824. Per interval count \(11n/16\) lanes for each
transform stage in each step, n lanes for every internal carry
and \(8257\cdot256\) lanes for one strict exit. The resulting
arithmetic proxy falls **2.45215542%** over 1,584 mixed steps
and **2.45213281%** over 1,537 plain steps.

Assume arithmetic times for initial attempts and retries scale in
those proportions. Apply the [interval prices](gfn_ring_interval_cost.py)
at fixed retry counts and fees for screening, redraw, export, proof
and independent replay. An independent calculation from the
[campaign counts and widths](gfn_wave_quantile.md) reproduced
the following T4-years at the same discovery and proof probabilities.

| Density | Current estimate | If proportional | Saved | Reduction | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| Nominal | 112,729.032848 | 110,079.567489 | 2,649.465359 | 2.350295% | 1.02406864× |
| .99 | 113,852.375993 | 111,176.119052 | 2,676.256941 | 2.350638% | 1.02407223× |

These are sensitivities. Native register allocation, spills,
device synchronization and elapsed time require measurement.
The [separate split result](gfn_ring_interval.md) uses a different
comparison. A matched device trial needs separate inverse root
tables, exact restore within each arm and a decoded comparison
across arms against an independent reference. The existing trial
requires identical images and would reject some valid outputs.

## Reproduction and resources

Run from the project directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_floor_weight.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_floor_weight_chain.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_floor_compact.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_floor_compact_exits.py
~~~

| M4 check | CPU seconds | Elapsed seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| Weighted strict | 9.86 | 10.75 | 208,142,336 |
| Strict connected chain | 8.18 | 8.89 | 164,167,680 |
| Compact including chain | 14.03 | 15.21 | 212,484,096 |
| Unequal exits | 4.51 | 5.07 | 143,900,672 |

The chain pilot used 4.37 CPU seconds. The first compact compiler
probe omitted explicit column instantiations and stopped on a
missing count after 2.35 CPU seconds. The final probe instantiates
both directions. Independent strict and compact audits used 1.75
and .78 CPU seconds. These local runs used synthetic inputs.
