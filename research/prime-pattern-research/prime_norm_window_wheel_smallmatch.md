# A half-width congruence and two short real tests for a supplied vertical coordinate

## Protocol · December 20, 2026

Use the full positive clips of the [zero-quotient line](prime_norm_window_wheel_dissect.md).
Keep the original wheel, 16 panels, 325,221 raw positions and all complete
class queries, including recovery. For each supplied \(y>0\) with
\(y=2,-2\bmod18\), seek every horizontal coordinate and raw rank
at once. Compare to the exact [residue join](prime_norm_window_wheel_highrows.md)
and to the [supplied-key inversion](prime_norm_window_wheel_keyhole.md).

* Fold the positive horizontal coordinate to \(x=3|4n+1|\).
  Use the congruence on \(2n^2+n\) at a power of two only about
  half as wide as the original match. Linearize its root across the
  whole panel. Keep only the leading \(2s+2\) bits of the modular
  root and step for two extrema when the rank uses \(s\) bits.
  Predict collinearity on the enlarged strip. Keep exact remainders
  when lifting its endpoints.
* For the second test avoid forming a large quadratic or taking a
  long discriminant root. Interpolate the signed horizontal coordinate
  from the two endpoint values rounded down at 64 fractional bits
  in units of \(T=2^{166096404}\). Round the vertical coordinate,
  intercept and spacing similarly. Prove at most two integral ranks
  in a small tolerance band using the lower bound on \(J/X\) and
  a curvature bound. Require at most two full equality corrections
  per supplied \(y\), across all unweighted or selected ranks.
  Test the effect of losing the endpoint fractions, the correction,
  or the extra precision in the modulus.
* Use \(X=2^{2r}\) with two disjoint small ranges of \(r\),
  \(X<N_0<J,\ 9X/8<J<5X\), \(N_i=17\bmod72\), and 7 to 31
  ranks. Compare the recovered triples with exhaustive positive
  norms and the leading test with direct integer evaluation on the
  whole strip. Cover both vertical classes, both horizontal signs,
  empty strips, boundary ranks, two possible roots and errors from
  coarse rounding. Include independent small affine and quadratic
  cases if needed. Use symbolic production exponents and less than
  one CPU second on a single low-priority local thread. No candidate
  fitting, production labels, GPU or cloud. Count the remaining
  vertical enumeration, the long modular inverse and all corrections
  before attributing any physical speedup to this reduction.

### Shared low classes before the first replay

Split \(y=18z+2\) or \(18z+16\), \(z=z_0+2^h v\) with
\(h=\lceil\log_2(M)/2\rceil\) for the new modulus \(M=4SW\),
where \(S=2^s\) is the rank capacity and \(W\le512T\) the signed
horizontal width. Predict one Newton root for the whole low class,
with a modular slope independent of \(v\). Sum only the top 128 bits
of the shifted slope for each set bit of \(v\), updating on binary
counter carries. Widen the short strip by one on the lower side.
Require all true sites retained through the leading test with
absolute tolerance \(2^{-44}\) after division by \(X\).
Replay the rounded calculation at 96 and 160 coordinate bits on
planted sites and near misses separated by multiples of \(72M\).
Use a deliberately shortened accumulator as a control. Test the
two-root property on an explicit common vertical coordinate.
Price setup, counter lengths and full checks separately.

### Controls and pricing after the first replay

The direct tests passed on 7,875 miniature vertical inputs. The first
invocation had stopped during import because a transitive dependency
needed FLINT. Keep the short Euclidean extrema recurrence in the replay
to run with stock Python. On actual direct hits reduce \(M\) by four
and sixteen, trying the same enlarged strip and interpolation. Check a
version omitting the endpoint fractions as well. Exercise nonunit steps
and strip wrap independently. Bound the average number of corrections
over the long intercept, comparing the registered 64-bit fractions
with 128-bit fractions, 192-bit sums and tolerance \(2^{-108}\).
For this variant raise the scale in the earlier planted checks to
160 and 224 bits.

At \(r=126,194\) and 509 ranks use 48 consecutive lifts in one
vertical class. Plant a rank-zero site at an interior lift. Compare
two timing orders including per-class setup and all corrections
with testing the square on each rank and lift. Check the exact
output, then report CPU and the number of corrections. This is a
supplied-class timing only. A smaller scale or list may be used
if necessary to stay under the total one-second limit.

### Final replay checks

Shrinking by sixteen missed 26 miniature interpolations. Shrinking
by four missed none in that set. Check the fourfold reduction on
arbitrary short strips for a counterexample to collinearity, and
also test the intermediate twofold reduction with its determinant
bound. Exhaust starts and slopes for \(S=8\) at the three widths.
Record the 192-bit correction counts explicitly, including the
rejected near misses. Retain the original two timing orders.

## Result

For a supplied positive \(y\), **one half-width modular root shared
over a whole class of vertical coordinates, two 40-bit extrema and
at most two final equality checks** suffice for all 325,221 ranks.
The second stage uses short real bounds with outward error. Both
final checks can be needed. No probability of a wrong reply is
introduced.

On two planted sets of 48 consecutive lifts with 509 ranks each,
the supplied-class calculation saved **97.52% of CPU, or 40.37×**,
against checking each rank by an integer square root. At prize
size even the initial low classes outnumber \(2^{83048217}\).
The direct discovery projection stays at about 138,000 years.

### One root for a whole vertical class

Use \(r=166096404,\ T=2^r,\ X=T^2,\ S=2^{19},\ W=512T\).
The original progression has \(X<N_0<J,\ 9X/8<J<5X\),
\(N_i=N_0+iJ<2^{22}X\) and \(0\le i<H=325221\).
Write \(e=(N_0-17)/72\), \(L=J/72=APw\) with
\(A=2^{110730963}\) and \(Pw\) odd. Every positive solution
has a unique signed \(n\) with
\[
 x=|12n+3|,\quad y\equiv2,16\bmod18,\qquad
 2n^2+n+(y^2-4)/36=e+iL.
\]
Indeed the horizontal sign folds the two odd multiples of three
modulo twelve. The norm class modulo eight forces \(y\) even,
modulo three forces \(3\mid x\), and modulo nine then forces
\(y=\pm2\bmod9\). The positive clips imply
\(-W/2\le n<W/2\) and \(0<y<2^{11}T\).

Take
\[
 M=4SW=2^{166096434},\quad B=2^{83048217},\quad
 y=y_0+18Bv,\qquad y_0=18z_0+2\ {\rm or}\ 18z_0+16,
 \quad 0\le z_0<B .
\]
One may take \(B=2^{\lceil\log_2(M)/2\rceil}\) in general.
Write \(g(n)=2n^2+n\). Its difference quotient \(2(n+n')+1\)
is odd. Solve \(g(n_0)=e-(y_0^2-4)/36\bmod M\) uniquely by
Newton doubling from parity. Precompute
\[
 c=-By_0/(4n_0+1),\qquad d=L/(4n_0+1)\pmod M .
\]
For **every** lift \(v\) and rank \(i\), the unique possible
horizontal residue is
\[
                    n=n_0+cv+di\bmod M .                    \tag{1}
\]
The vertical change is \(By_0v+9B^2v^2\). Since \(B\mid L\)
and \(M\mid B^2\), the quadratic parts of both changes vanish
modulo \(M\). All axial comparisons below are valid even when
the coarse congruence has a false solution.

### Fixed-size updates and two extrema

Choose \(f=64\) or \(128\), \(R=2^{f+64}\). For an integer \(a\)
store \(h(a)=\lfloor R[a]_M/M\rfloor\), with nonnegative
remainders. Maintain
\[
 \alpha=\left[h(n_0+W/2)+\sum_{j:v_j=1}h(2^jc)\right]_R,
 \qquad \beta=h(d).
\]
Each increment of \(v\) changes fewer than two bit positions
on average starting at zero. The shifted words are just windows
in \(c\) with zero padding. They can be read at a carry without
materializing a table of all shifts. For the real test the high
bits of \(y\) come from \(18v+\lfloor y_0/B\rfloor\) since
\(r-h>f\), where here \(h=\log_2 B\). A second counter adding
18 suffices. A direct long implementation of this update would
have to pay its own cost.

Put \(\rho=W/S,\ D_*=4S^2,\ U=R/D_*\), and write
\(\alpha=aU+a',\ \beta=bU+b'\) with Euclidean remainders.
Measured in units of \(T\), lifting the rounded sum back to (1)
adds a nonnegative error less than
\[
  (1+\operatorname{popcount}(v)+i) M/(RT)<2^{-f-6},
\]
since \(v\) has fewer than \(2^{27}\) bits and \(M/T=2^{30}\).
This inequality is modulo \(M\), so a carry at zero is allowed.
For \(n+W/2\in[0,W)\) there must be an integer
\[
             -S\le w_i<S,\qquad w_i=a+bi\bmod D_* .
\]
In fact \((a'+i b')/U<S\) and the rounding error is less than
one \(\rho\). This explains the extra negative endpoint. Form
the approximate lift in units of \(T\) at each retained endpoint
\[
           z_i=\big(\rho(w_i+(a'+i b')/U)-W/2\big)/T .
\]
Every strip point has an exact integral lift solving (1) within
\(2^{-f-6}\) above \(z_i\), in \([-3W/2,3W/2)\) before scaling.

The difference determinant of any three strip points \((i,w_i)\)
is divisible by \(D_*\). Its magnitude is at most
\((S-1)(2S-1)<D_*\), by the maximum triangle in the box. Hence
the points and their approximate lifts lie on lines. Find just
the first and last indices by the [modular extrema](prime_norm_half_rows.py)
on the \(2s+2=40\)-bit modulus. Divide the image progression
by \(\gcd(b,D_*)\), take its modular inverse on the reduced
period and minimize the index and its reflection about \(H-1\).
This covers a zero step. Empty strips finish immediately.
Using \(M=2SW\) also passes the determinant bound with \(2S^2\);
the main construction retains \(4SW\).

### At most two long corrections

Let \([t]_f=\lfloor 2^ft\rfloor/2^f\). On the real interval
between the two extrema interpolate the values \([z_i]_f\)
linearly to get \(z(t)\). Use the sole endpoint directly in the
singleton case. At a strip point \(i\), the difference between
the exact signed lift divided by \(T\) and \(z(i)\) is at most
\((1+1/64)2^{-f}\) by convex interpolation. Keep integral ranks
in the interval where
\[
 \begin{aligned}
 Q(t)&=(12z(t)+[3/T]_f)^2+2[y/T]_f^2
                 -[N_0/X]_f-t[J/X]_f,\\
 |Q(t)|&\le\epsilon=2^{20-f}.
 \end{aligned}                                                \tag{2}
\]
For a strip point the error in the normalized norm difference
is below \(\epsilon\), since
\[
 2\cdot9220\big(12(1+1/64)+1\big)+4\cdot2049+1+2^{19}<2^{20}.
\]
Thus every true site passes (2) and a false proposal still on
the strip has some integral lift with absolute norm error at
most \(2\epsilon X\).

If \(|z'|<2^{-20}\), the horizontal square changes per unit
of rank by less than \(2\cdot2^{14}\cdot12\cdot2^{-20}\).
The subtracted step exceeds one, so at most one integer passes.
Otherwise the quadratic coefficient \(144(z')^2\) exceeds
\(2\epsilon\). Three distinct integer arguments with values in
the band would give second divided difference at most
\(2\epsilon\) in magnitude by differencing the two secant slopes.
There are **at most two** proposals in either case.

For an explicit computation shift to the left endpoint and
clear the square of the endpoint gap times \(2^{2f}\), using
gap one at a singleton. On a convex quadratic \(at^2+bt+c\)
the integer sublevel at \(K\) is
\((2at+b)^2\le b^2-4a(c-K)\) if \(a>0\).
Subtract the sublevel one integer below the lower limit from
the upper sublevel. The linear case uses division. For \(f=64\)
the discriminants need fewer than 390 bits, for \(f=128\) fewer
than 650. For example \(a<2^{2f+30},\ |b|<2^{2f+50}\)
and \(|c|<2^{2f+67}\) follow from the gap below \(2^{19}\)
and scaled horizontal magnitude below \(2^{14}\).

Retest strip membership at each proposed index. Recover the
exact integer from (1) by centering in \([-W/2,M-W/2)\),
reject outside the clip and check \(x^2+2y^2=N_i\) exactly.
These are all the triples for that \(y\). They can feed every
class and recovery by toggling the indicated rank bit. No
refitting of coefficients, selection of prime labels or
extrapolation of a classifier enters this identity.

### How many corrections and how much work?

Fix \(y\) before the draw. Condition on offsets and slope,
leaving the uniform long intercept on \(V=2^{173058884}\)
consecutive values. At any rank, each of the \(3W/A\) possible
signed lifts in the enlarged interval with the required residue
modulo \(A\) fixes one class of that intercept modulo \(M/A\).
This uses the odd wheel \(P\), as a unit modulo \(M/A\).
There are \(VA/M=2^{117693413}\) samples in each such class.
The corresponding labels differ by \(72PM\). For any fixed
signed lift the real error interval has length \(4\epsilon X\).
Counting all ranks and giving each qualifying pair one full
check bounds the expected number of corrections by
\[
 \frac{3H}{4S}
 \left(\frac{4\epsilon X}{72APV}+2^{-117693413}\right).
\]
Here \(APV>2^{-45}X\). This is below .051693 for \(f=64\)
and below \(2^{-68}\) for \(f=128\). No independence of
vertical inputs is needed. A vertical input chosen after seeing
the intercept has only the deterministic two-check guarantee.

The [calendar](prime_norm_window_wheel_dissect.md) retains the
conditional .500000130209 floor under Dirichlet GRH and timely
exact acquisition, the 75-day reserve, setup, tape, original
losses, base-3 proof and independent base-6 replay. In a full
rank-bit implementation the remaining service budget is at most
19,919,554.706349 seconds before the extra 17 seconds setup,
one second of proof allowance, visits, transfers and replies.
Every per-class root, inverse, shifted access, strip, band,
rejected proposal and output belongs in this budget. Even just
the two vertical classes through \(y\le T/2\) have more than
\(T/32\) inputs per panel. Both sets of \(B\) low words occur.
Literal traversal at one nanosecond per input would exceed
\(2^{166096344}\) years on a single stream. The outstanding
test is whether entire runs of the short counters can be summed
or skipped, with the exact final correction included.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_smallmatch.py
~~~

The [replay](prime_norm_window_wheel_smallmatch.py) matched all
42 direct positive triples on 7,875 vertical inputs at
\(r=9,10,12,13\), both signs and both boundary ranks.
Deleting the two endpoint fractions spoiled all 42 interpolations.
Shrinking by sixteen spoiled 26. On the \(S=8\) exhaustive
checks, 326 strips failed collinearity at modulus 64, none at
128 or 256. For the two precision settings, 24 planted hits
each survived, and 24 displaced labels each needed the final
check. All 24 ordinary hits failed at 16 accumulator bits.
At \(T=2^{97}\), \(n_0=5\lfloor T/50\rfloor\), \(n_1=n_0+T/16\),
\(y=16,\ N_0=(12n_0+3)^2+512,\ J=(12n_1+3)^2-(12n_0+3)^2\),
both ranks zero and one hit. This shows sharpness on a scaled
line with the required spacing and dyadic divisibility.

At \(r=126,194\), each of two executions timed both orders
of the 48-lift comparison at 509 ranks. Both methods found
the same single site, the new one with one full check per
case. The execution totals were 1.014 vs 41.957 ms and
1.104 vs 43.537 ms, giving 39.44–41.38× and 40.37× pooled.
The supplied inputs have planted sites and only one low class.
This comparison is against direct rank-by-rank square roots.
No measured saving against the earlier key inversion or in
end-to-end discovery follows. The four invocations including
the import failure used .58 CPU and .64 wall seconds on one
low-priority M4 thread, peak RSS 26,443,776 bytes. The
production exponents were handled symbolically. Independent
production validation remains open.
