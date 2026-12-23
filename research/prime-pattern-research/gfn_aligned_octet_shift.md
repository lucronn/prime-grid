# Shifts for every octet field

## Protocol before the first range and replay checks · December 21, 2026

The earlier [signed floor](gfn_aligned_octet_transform.md#signed-range)
charged up to 207,618,048 extra high products per square.
The [5,300-key slice](gfn_aligned_octet_axes.md) put its
smallest field at 663,224,321. Revisit the fixed 30-bit
shift by permitting a wider biased interval when q is
small. Try the largest power of two \(K\le13q/8\) as
the fold divisor for all 255 fields. This would give
30 bits everywhere on the new slice, 29 or 30 on the
first grid and one shift per ordinary fold in both cases.
A one-step bound on all signed inputs can fail. Propagate
a bound on reachable inputs by stage.

* Require exact endpoint checks at every jump of
  \(U(x)=x-q\lfloor x/K\rfloor\) on the stated domain,
  all signed storage and partial products, and every
  inverse pairing needed for induction, especially the
  last one. Use \(r=5/4\) above \(4\cdot2^{30}/5\)
  and \(r=13/8\) below it. Check biased endpoints
  \(1-r,r\) for U on \(|x|\le(r+1)q\) within the
  signed domain. Include counterexamples to unrestricted
  use of the small-field shifts and to the old narrow
  terminal bound. Propagate the weaker bounds through
  the full eight-term square. Also repeat the denominator
  and reciprocal ranges on the new slice.
* Compile the short-root transform for a literal 30 and
  a field-dependent shift. Compare with the hoisted signed
  high product. Require the same total virtual instruction
  count, three launches, the original high-product count,
  no extra barriers and no virtual local operations.
* Use the actual generated 18-level host path under UBSan
  at \(n=2^{21}\). Compare every output with closed-form
  negacyclic convolution of a geometric vector perturbed
  at positions 0, 17 and \(n-1\). Randomize inverse
  representatives. Check the largest field and smallest
  new field at fixed shift, the weakest original field
  and smallest of all 255 at variable shift. Damage a
  terminal root, and the inverse scale. Require detection.
  Price no time from the compiler or host replay.

## Reachable range proof

Normalize all magnitudes by q. Let \(R=2^{32}\),
\(s=K/q\) and \(\rho=R/q\). Write \(I_r=[1-r,r]\).
The full fold U uses a shift because
\(K=2^{\lfloor\log_2(13q/8)\rfloor}\).
For weak fields \(5q<R\), set \(r=13/8\). For strong
fields \(5q\ge R\), set \(r=5/4\). The condition
\(7q<2R\) gives \(K=2^{30}\) for strong fields.
There \(7/8<s\le5/4\), while for weak fields
\(13/16<s\le13/8\).

**Fold lemma.** For \(|x|\le(r+1)q\), U lies in
\(qI_r\). Put \(y=|x|/q\). If \(s\ge1\) and x is
nonnegative, \(d=\lfloor y/s\rfloor\) gives \(y-d\ge0\).
For zero d use \(y<s\), otherwise use \(y-1\le r\).
For negative x put \(m=\lceil y/s\rceil\), so \(m-y\le1\).
Use \(1-s\) as a lower bound when m is one and
\(2-(r+1)\) otherwise. If \(s<1\), then \(d\le3\)
for weak fields or \(d\le2\) for strong fields.
Thus \(d(s-1)\le y-d<s\) fits. For negative x,
\(m\le4\) or \(m\le3\), respectively. Use
\(0\le m-y<1+(m-1)(1-s)\le r\).
Only signed-word inputs are needed.

The root product V divided by q lies in
\((-1/4,5/4)\), by the original quotient rounding.
The cheap A fold adds q on negative inputs, mapping
a symmetric bound L in units of q into \(I_L\) when
\(L\ge1\). Two initial A stages therefore have output
magnitudes at most \(5/4,3/2\). Each later U split
gives at most \(r+1/4\), each subsequent A split
at most \(r+1/2\). The final U split is valid again.
Both signs and reverse orientations have the same
absolute bounds.

After one centering, the octet inputs have magnitude
at most \(c=\max(1/2,r-3/4)\). A rounded weighted
factor is bounded by \(1/2+c/(2\rho)\). For strong
fields these give \(1/2,4/7\). At least one of the
eight products per coefficient is unwrapped, so every
partial numerator is bounded by
\((1/4+7\cdot2/7)q^2\). The raw sibling has magnitude
below \(8/7\), the centered sibling at most \(1/2\).
For weak fields \(c=7/8\) and the weighted bound is
below .5875. Every partial numerator is bounded by
\(8c^2q^2\), so the raw bound is
\(1/2+8c^2/5=1.725\) and the centered bound is .725.
All such numerators fit signed 64 bits. The two sibling
sums and differences fit signed 32 bits and the U
domain since \(23/14<7/4\) and \(2.45<5/2\) in the
two cases. A weak field may need **more than half a
modulus** of range after centering.

After that join, both biased words lie in \(I_r\).
At the first depth of an inverse pair allow *any*
two such inputs. The shifted sum and difference have
magnitude at most \(2r-1\). After A and V, the next
depth always combines one of each. The new bound is
\(2r-3/4\), equal to \(7/4\) or \(5/2\), both within
the signed limit and below \(r+1\). The U and V
outputs restore \(I_r\). This argument covers the
initial terminal transpose even when two U outputs
meet. Inside a four-level run the swap flag makes the
source type of register i the low bit of
\(\lfloor i/h\rfloor\mathbin{\rm xor}\lfloor i/(2h)\rfloor\)
with \(h=8/2^{\rm depth}\). Partners at distance \(2h\)
have opposite types.

At the last [scalar exchange](gfn_warp_scalar.py),
the two source registers for output k and \(8+k\)
are \(2k+h\) and \(2(k\mathbin{\rm xor}4)+h\),
where h is bit four of the lane. Their bit three
differs, so one is U and one V. This gives a final
bound \(r+1/4<2\), restoring the signed carry interface
by one correction on the shifted sum. The final rounded
product fits by the same signed input bound. Without
the last pairing the weak-field estimate \(2r-1=2.25\)
would be insufficient.

## Results and reproduction

The [driver](gfn_aligned_octet_shift.py) and a separate
rational implementation agreed on 2,544 interval endpoints
for 255 fields. The counts for shifts 23 through 30 are
2, 2, 8, 5, 18, 36, 63 and 121. The unconstrained
positive signed endpoint violates the chosen U bound on
119 fields. Eighteen fields have \(K-1>3q/2\), so even
with the second input zero the old one-center bound fails
on this input interval. These are interval controls.
The largest calculated sibling-sum bound was \(2.425477q\)
rounded upward at q=850,395,137. All 6,704 pairing checks
passed. An independent tracing of physical source types
gave 1,024 U/U and 1,024 V/V pairs at the initial
stride-one exchange and 2,048 of each mixed orientation
at the final exchange.

The 7,000-key grid uses 121 fields at shift 30 and 24
at 29. **All 121 fields of the 5,300-key grid use a
literal 30.** Its carry plan uses 112 offsets in 6,700
bytes with worst normalized error below
\(1.078297\cdot10^{-9}\) at row 2,466, including
every right pair. The two large left columns still fit
the paired slope, and the midpoint error remains below
\(4/65536\).

Both kernels matched the alternating 1,039, 2,382 and
1,022 virtual instructions with three dispatches.
The field-dependent version replaces 32, 80 and 32
signed high products by shifts, **207,618,048 per
square**, relative to the generic high-product repair.
It needs the header word for the shift. The fixed
version uses the old instruction stream with shorter
root tables. This avoids the previously proposed
split launches. No reduction in virtual instruction
count or measured phase time is implied.

For \(g_i=17^i\bmod q\) the exact coefficient of the
negacyclic square is
\[
 (g^2)_i=17^i\left[i+1-(n-1-i)17^n\right]\pmod q.
\]
Add \(2ge+e^2\) with signed wraps for the perturbations
3, 11 and 29 at 0, 17 and \(n-1\). This gives an
independent linear-cost oracle even on fields lacking
full transform roots. The physical signed output
represents the coefficient times \((n/8)R^{-1}\).
At q=1,226,309,633 and 663,224,321 with literal 30,
and 564,658,177 and 5,767,169 with variable shifts,
all 8,388,608 words passed under UBSan. A fourfold
scale error failed on every word. One damaged terminal
root changed 1,835,008 words per field. The test covers
each transform individually. A connected eleven-field
proof trajectory and native timing remain open.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_shift.py
~~~

M4 single-thread final 8.75 CPU / 11.86 wall seconds,
peak RSS 162,447,360 bytes. Including the slice and
source pilots, 10.99 CPU / 14.22 wall. The separate
rational and seam audit used .06 CPU / .08 wall,
peak RSS 18,644,992 bytes. No GPU or cloud.
