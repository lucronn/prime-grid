# One full-width basis for a family of vertical words

## Protocol · December 20, 2026

The [short gate](prime_norm_window_wheel_shortgate.md)
still needs a full-width Newton root and reduced basis
for each low word. Test a family of \(R=2^b\) words
at once, keeping exactly \(V\) low words in total.
Set \(v=110730941,\ V=2^v,\ U=V/R,\ W=128\cdot2^r/V\),
\(M=2^{221459963},\ h=M/V,\ D=V/h\). Use 13 panels
of 483,584 positions from the [high wheel](prime_norm_window_wheel_highfilter.md)
with the corrected \(K=1919\) bits for \(D\).

* For \(0\le z_0<U\) solve one root \(n_0\bmod V\)
  at the base. Represent lifted points by
  \(n=n_0+Ui+Vu,\ z=z_0+Uj+Vw\), \(0\le j<R\).
  Find the signed \(i\) keeping the horizontal low word
  in range. Use one reduced basis at modulus \(U\) for
  every sibling and panel. Compile the six shifts
  \(1,i,j,\delta,2i^2+9j^2,c\), with \(\delta\) the
  small exact carry from the linear terms and \(c\)
  the panel digit. Impose the remaining congruence
  modulo \(R\) on two bounded basis coordinates.
  Test the full quotient modulo \(2^{83}\) using only
  short words before a final reconstruction. Include
  the signed carries, the quadratic and the mixed terms.
* When the coarse shortest length is below \(W/R^2\)
  charge the original full preparation on every such
  sibling. Bound the exception count by the earlier
  slope census. Otherwise bound both new coordinates
  by \(64(R^2+D)\). Round each coefficient to units
  \(W/2^{\max(2b,K)+64}\). Enlarge the lift rectangle by
  \(2^{-40}W\) on each side, then clip both new coordinates.
  Solve the final one-congruence lattice using this rounded
  two-coordinate image. Predict at most one determinant
  line per ordinary sibling and panel, short operations
  per tested point, and a deterministic bound on excess
  points from the enlarged edges. Final equality is mandatory.
* Verify complete miniature grids \((V,W,R,D)=(512,16,2,4)\)
  and \((2048,32,4,8)\) with alternating signs and
  duplicated panel digits. Test rank-bit decisions,
  exact congruence and quotient against independent signed
  integer lifts. Test exceptional fallback, singular
  residues, wraps and both interval endpoints. Drop the
  linear carry, mixed term and quotient correction to
  seek failures. Force actual coefficient rounding and
  at least one exterior point by modest supplied larger
  operands or a widened miniature. Reject on any true
  omission. Compare the original one-basis count with
  \(b=8,32,64,128,512,960\). Require at least \(2^{60}\)
  reduction of full preparations at 64 bits. Count
  all new short operations, conditional long work and
  proof charges. A ratio of preparation counts alone
  cannot update the physical calendar. Use one low-priority
  M4 thread under two CPU seconds, no cloud or GPU.

### Before replay

The remaining congruence has a primitive coefficient
because the coarse lattice contains \((U,0)\). Its row is
independent of the panel digit. Reduce its rounded image
once per sibling. A fixed 83-bit floor-sum test would
dominate the smaller setup count at the Markov tail.
Test both 83 and \(b+80\) bits, including the corresponding
two tail allowances. For rounding use supplied words at
\(V=2^{161},W=2^{80},R=8,D=16\) with a planted point
and a check against the earlier individual block solver.
Use seed 6419. Check the exact width endpoints on the
small complete grids and charge every extra point even
if it lies on the excluded upper boundary.

## Result

One large root and one reduced basis can cover \(2^{64}\)
siblings. Even with exceptional fallbacks there are fewer
than \((1+3\cdot2^{-128})V/2^{64}\) full preparations
at that setting. This leaves \(V=2^{110730941}\) smaller
reductions and up to \(13V\) line queries. The result
saves large-operand operations. It still requires an
exponential number of short decisions.

### Compiling the coarse lattice

Let \(F(n,z)=2n^2+n+9z^2-2z\). For common start \(F_*\)
and panel digit \(c\), require \(F(n,z)\equiv F_*+Mc
\bmod V^2\). Write \(\alpha=4n_0+1,\ \beta=18z_0-2,\)
\(e=(F_*-F(n_0,z_0))/V\). For each \(0\le j<R\), choose
\(i=-\beta j/\alpha\bmod R\) in the unique representative
interval giving \(0\le n_0+Ui<V\). Since \(R\mid U\)
the resulting low horizontal word is exact modulo \(V\).
All calculations of \(i\) use the top digit of \(n_0\)
and the low digits of \(\alpha,\beta\).

Writing
\[
 \delta=\frac{[\alpha]_R i+[\beta]_R j}{R},\quad
 Q=2i^2+9j^2,\qquad
 E=e-\lfloor\alpha/R\rfloor i-\lfloor\beta/R\rfloor j
     -\delta-(U/R)Q+hc ,
\]
gives the first condition \(\alpha u+\beta w=E\bmod U\).
Here and below the bracket is the nonnegative residue,
including on negative arguments. Use a Gauss basis
\((p,q),(s,t)\) of determinant \(U\) for its homogeneous
lattice. For each coefficient \(E_l\) on
\(m=(1,i,j,\delta,Q,c)\) compute \(a_l=E_l/\alpha\bmod U\).
Take the centered representatives \(x_l,y_l\) of
\(t a_l,-q a_l\bmod U\). The displacement
\[
 (u_l,w_l)=\frac{x_l(p,q)+y_l(s,t)}U
\]
is integral and solves the corresponding inhomogeneous
condition. Thus all coarse solutions are exactly
\[
 (u,w)=\sum_l m_l(u_l,w_l)+X(p,q)+Y(s,t).
\]
For each of the eight columns store the coefficient of
\(J=(\alpha u+\beta w-E)/U\), an integer. The original
modulus and the observed high code now follow from
\[
 P=J+4iu+18jw,\qquad P=0\bmod R,\qquad
 \frac{F(n,z)-F_*-Mc}{V^2}=\frac P R+2u^2+9w^2 .
\]
To get \(k\) bits, retain the columns of \(u,w,J\)
modulo \(R2^k\). The linear part of \(P\bmod R\) on
\(X,Y\) is primitive. The coarse homogeneous lattice
contains \((U,0)\), giving an increment \(\alpha+4iU\),
which is odd. Its kernel has index \(R\). Its basis
depends on \(j\) alone, so one short reduction serves
all panel digits. The right side changes with the panel.

### Exact inclusion with rounded coefficients

The original slopes modulo \(U\) again take every even
value twice. In the [short-vector census](prime_norm_window_wheel_skipblocks.md)
there are at most \(6(W/R^2)^2\) base words with
\(l_1<W/R^2\) for the shorter Gauss length. Use the
individual short-gate implementation for their siblings,
at most \(6W^2/R^3=3V/R^3\) further full preparations.

On the other words \(l_2\le2U/(\sqrt3 l_1)\le
4RW/\sqrt3\). Before subtracting displacements the
absolute determinant coordinates of real points in the
box are at most \(\sqrt5 Wl_2/(4U)<R^2\).
Each displacement contributes at most one half in either
coordinate, with \(\sum_l|m_l|\le1+4R+11R^2+D\).
Hence clipping at \(|X|,|Y|\le64(R^2+D)\) is safe.
Put \(P_b=\max(2b,K)+64\). Round both entries in each
column down in units \(W2^{-P_b}\). On the clipped set
this perturbs each lift by less than \(2^{-55}W\).
Test the rounded image on the symmetric box with half
widths \(W/2,W/4\), enlarged by \(2^{-40}W\) on both
sides. The true box is included, and every returned point
satisfies the enlarged bounds within another \(2^{-55}W\).

The two rounded homogeneous columns have determinant
error at most \(4l_2 W2^{-P_b}+2W^2 2^{-2P_b}\),
less than \(2^{-61}U\). After applying the index-\(R\)
kernel the image area is therefore \((1\pm2^{-61})V\).
Gauss reduction of this **short** matrix gives a shorter
length at most \(\sqrt{2\,\mathrm{area}/\sqrt3}\).
The second determinant coordinate ranges within .426
times the area of zero, using \(W^2=V/2\). Only one
translate is possible. Intersect that line with the
two rounded intervals and both exact coordinate caps.
The program carries the original \(X,Y\) coordinates
along in the short basis. There is one final interval
of integer points, possibly empty. This computation
uses \(O(\max(K,2b)+k)\)-bit operands after compilation,
including interval lengths. Every accepted long lift
gets the exact original bounds, rank, direct word and
CRT equality tests.

### Work with the extra edges

Every returned point is on its original congruence
modulo \(V^2\). Enlarging the actual lift widths by
\(1+2^{-37}\) still gives a unique determinant line in
that lattice. Repeating the shortest-vector census,
the total number of candidate points is below
\(13(V+11W^2)<85V\). Use the
[floor-sum test](prime_norm_window_wheel_shortgate.md)
on the \(k\) bits for all ranks, including fallbacks.
Inputs need only \(k+18\) seed bits. An arbitrary
candidate surviving the geometry passes with probability
at most \(2^{19-k}\). The \(2^{-32}\) Markov allowance
is \(85\cdot2^{51-k}V\) full reconstructions.
At 83 bits this cap is about \(1.98\cdot10^{-8}V\).
At \(k=b+80\) it is at most \(85\cdot2^{-29}U\).
An exact original-box check before full unranking keeps
the same second Markov allowance as the high wheel.
Neither independence between lifts nor an approximate
acceptance rule is required.

| \(b\) | \(\log_2 U\) | Gate bits | Full preparations and lifts divided by \(U\), at most |
|---:|---:|---:|---:|
| 8 | 110730933 | 88 | 1.000045935 |
| 32 | 110730909 | 112 | 1.000000159 |
| 64 | 110730877 | 144 | 1.000000159 |
| 128 | 110730813 | 208 | 1.000000159 |
| 512 | 110730429 | 592 | 1.000000159 |
| 960 | 110729981 | 1040 | 1.000000159 |

At 64 bits of grouping this removes more than
\(1-2^{-63}\) of the original preparation count.
Each new setup includes six origin columns. There are
up to \(V\) short Gauss reductions, \(13V\) panel
queries, \(85V\) short residuals and twice as many
floor sums. Even the expected count of actual original
modular pairs is \(3.25V\). The 13-panel probability
floor remains .500000493869, conditional on completing
all queries within the original cost including the
373,720,195-byte tape, 75 reserve days, guard, execution,
one proof and independent replay. The rate of long
preparations offers no physical speed measurement.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_coarsebasis.py
~~~

The [replay](prime_norm_window_wheel_coarsebasis.py)
covered 768 miniature families with 14 fallbacks. It
matched 2,507 ordinary sites and checked 38 fallback
sites. The enlarged symmetric edges admitted 282
additional points, all excluded by the exact bounds.
The low tests accepted 569 proposals. Omitting the
small carry changed 643 residuals, the mixed terms
1,823, and the final quadratic 2,666. Eight families
on 161-bit moduli used actual coefficient rounding and
matched all 48 sites. A separate implementation checked
28,800 expansions with 4,339 final congruence passes,
including negative shifts and carries. One M4 run used
.15 CPU and .17 wall seconds, peak RSS 20,922,368 bytes.
No physical draw, cloud or GPU. Next impose the gate
while locating the integer points themselves.
