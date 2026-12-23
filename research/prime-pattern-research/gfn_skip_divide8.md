# Dividing a terminal square by C−X

## Result · December 21, 2026

The [signed host replay](gfn_skip_divide8.py) passed both ways of
computing this part of the [two-way conversion](gfn_skip_scale_split.md).
Both take the ordinary full [octet square](gfn_skip_middle_cut.py)
with the odd-row shortcut disabled. This is a local proof and cost
estimate. No native compiler or device measurement was made.

## Algebra

Work in a field q among the first six [layer fields](gfn_skip_layers.py).
Let \(t=\pm w\), with w of order \(2^{19}\), and \(X^8=t\).
Both signs have that same order. If \(C^8=t\), the order of C
would have to be \(2^{22}\). None of these six \(q-1\) is divisible
by \(2^{22}\). Thus the denominator below is invertible for every C.

Write the original raw signed square as \(\sum c_i X^i\), including
its existing factor \(1/R\) for \(R=2^{32}\). For \(C\ne0\bmod q\) set

\[
 u_i=C^i c_i,\qquad
 p_i=\sum_{j=0}^i u_j,\qquad
 d_t=\frac{t\,p_7}{C^8-t},\qquad
 z_i=C^{-i-1}(p_i+d_t).
\]

Then \(Cz_i-z_{i-1}=c_i\) for \(1\le i<8\) and
\(Cz_0-tz_7=c_0\). These eight identities prove the division.
If C vanishes in one field, use the original unweighted square and
\(z_i=-c_{i+1}\) for \(i<7\), \(z_7=-c_0/t\) in that field.
All 24 combinations of the six fields with the four
[endpoint and timing radices](gfn_skip_slope.py) use the nonzero case.

Two ways to supply the weights are available.

* Standalone, multiply seven raw outputs on each side by \(C^i\).
* Preweight the original inputs by \(C^{i\bmod 8}\). Every forward
  butterfly has stride divisible by eight. Each terminal input
  at index i inherits exactly that weight. Use \(w/C^8\) in the
  wrapped products of both octets, restoring the missing factor
  on every term with index sum at least eight. Keep the ordinary
  forward split and inverse join roots, including any parent
  orientation. The sibling correction factors use the original
  signed t. Fold the initial weights into the two arms of the
  first split. Its weighted arm already has a root product.

For either plan the joined outputs retain the common scale
\(C^{i+1}\). All remaining inverse strides are divisible by eight,
so include \(C^{-i-1}\) in the two scaled roots at the final join.
Index i is the logical degree modulo eight throughout. In a
reversed split, exchanging the two input halves and using \(1/w\)
produces the two ordinary children scaled by \(1/w,-1/w\).
The square contributes \(1/w^2\) on both children. Division is
linear on the square, so the existing swapped parent correction
still applies.

## Signed bounds

Use the [original alternating layers](gfn_skip_layers.md#signed-range-certificate)
and \(K=R/4\). For each signed 32-bit x use

\[
 h(x)=x-q\left\lfloor(4x+R/2)/R\right\rfloor .
\]

Use the signed wide rounded high product with 4 and unsigned
low-word subtraction. The narrow shift of \(x+K/2\) can overflow.
The host control used \(x=3K/2\), which broke all six fields when
wrapped before shifting. The rounded multiplier is in \([-2,2]\).
Checking both endpoints of all five bins gives
\(|h|\le H=K/2+2(q-K)\) since \(q>K\).

Apply h to the first raw word and after every prefix addition.
Multiply the last prefix by \(t/(C^8-t)\) using the current rounded
product. With \(d_+=d_w,\ d_-=d_{-w}\) form
\(A=h(d_++d_-)\) and \(B=h(d_+-d_-)\) once per pair.
For each i use the original floor fold on \(p_i^++p_i^-+A\)
and the original floor product at \(1/w\) on \(p_i^+-p_i^-+B\).
These operations restore the signed input envelope at inverse
depth 16. A rounded product on magnitude M is bounded by
\(\lfloor(qR/2+M\lfloor q/2\rfloor)/R\rfloor\), with the same
bound for the adjusted wrap root.

| Quantity | Largest certified magnitude |
| --- | ---: |
| Forward input to terminal | 1,408,639,919 |
| After the ordinary input half fold | 566,755,329 |
| Raw square, either sign | 1,203,574,873 |
| Additional product on a standalone raw word | 706,447,221 |
| Folded prefix or folded sibling correction | 596,639,746 |
| Prefix input with the raw square | 1,800,214,619 |
| Single correction | 628,468,800 |
| Correction pair before folding | 1,256,937,600 |
| Joined sum or difference | 1,789,919,238 |

The prefix accepts any signed representatives of the weighted
coefficients of magnitude at most 1,550,843,901. Both the raw
outputs and the ordinary half-folded outputs fit. The wide fold
is essential for the general bound. The initial two words of
the two chains and the two correction sums separately fit the
ordinary shift input limit \(3K/2\).

## Host checks

At 12 physical root indices per field the replay used 38 edge
and random sibling samples for each radix. A dense ordered
convolution and a descending recurrence from
\(z_7=(\sum c_i C^i)/(C^8-t)\) checked 10,944 cases. The two
paths agreed with 350,208 expected joined residues in total.
The rotation formula for zero C passed 5,472 octet checks.

An independent 32-word test started with the weighted first split
and checked multiplication by \(C-X\) against the literal input
square in \(X^{32}=w^4\). Its two child roots were w and w times
a primitive fourth root. Both parent orientations passed on 192
squares, 6,144 words. Omitting the adjusted square root, omitting
the inverse scale or using the positive correction factor on both
signs each failed 192 of 192 cases. These logical checks leave
physical shuffles, final root delivery and the carry to the
integrated implementation.

## Incremental work relative to the original wings terminal

One thread handles 16 coefficients in one field. Count one high
and two low products for a rounded modular multiplication. Price
a wide fold as one rounded high product by 4 plus one low multiply-add.
The original negative output half fold uses an add, a shift and
a low multiply-add. The signed square accumulators are identical.

| Change per thread | High products | Low products | Other adds or shifts |
| --- | ---: | ---: | ---: |
| 16 prefix folds and 14 prefix additions | 16 | 16 | 14 |
| Two correction products | 2 | 4 | 0 |
| Two correction folds and sum/difference | 2 | 2 | 2 |
| Remove eight negative output half folds | 0 | −8 | −16 |
| Preweighted terminal, total change | 20 | 14 | 0 |
| Standalone terminal instead, total change | 34 | 42 | 0 |

The join assumes a three-input add in place of the original two-input
add. This gives +34 arithmetic instructions per 16 words in the
preweighted terminal or +76 standalone. The first forward split
adds seven rounded products per 16 in the preweighted case if the
unit weight is omitted. The combined total is +27 high and +28 low
products per 16, or +10.125 high and +10.5 low across all six S fields
per ring coefficient. The final join already multiplies both arms.
No additional wide accumulator products are needed. These are
source-level prices. Combining the previous prefix with the two
high words of the square finish could remove 14 adds if the compiler
forms the corresponding three-input adds. Both serial chains of
eight folds may cost latency. Check spills, register pressure and
the actual lowering of the rounded high product before pricing time.

The seven-product figure is a lane average. The current column
layout has multiple logical indices modulo eight within every
warp, so it can still issue all eight new products. The
[full carry comparison](gfn_skip_scale_split.md#product-accounting)
charges 58 ordinary products per 16 words before root decodes.

There are 131,072 nodes per field, 24,576 warp visits over six
fields. In the [wings bank](gfn_skip_wings.py) replace only the
wrap entry at tail[deep+i] by the adjusted wrap quotient. Retain
the forward and inverse entries. Additional terminal root options
for the two correction factors per node are

* Two complete roots in a 16-byte aligned pair add one 128-bit
  vector load, 12 MiB across the six fields, six bytes per ring
  coefficient and no reconstruction. With that load the simple
  lane-average price is \(56\cdot24,576=1,376,256\) warp equivalents.
  With eight issued weights this becomes \(59\cdot24,576=1,449,984\).
* Two encoded quotients in an aligned 8-byte pair add one 64-bit
  vector load, 6 MiB across six fields and two rounded high products
  to recover the root values. This adds 0.75 high products per ring
  coefficient and brings the lane-average price to
  \(58\cdot24,576=1,425,408\) warp equivalents. With eight issued
  weights the estimate rises to \(61\cdot24,576=1,499,136\).

These are logical load bytes for a contiguous per-node table.
They exclude address arithmetic, cache effects, the first and final
scaled root loads and one-time generation of 1,572,864 correction
factors per radix. The standalone variant also needs its seven
uniform weights per field. Both plans require the changed final
scale. There is no campaign time credit from this calculation.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_skip_divide8.py
~~~

Single-thread M4 replay used 3.95 CPU / 4.18 elapsed seconds and
74,088,448 bytes peak RSS. No GPU requests.
