# A shared rotation and two projections for the guarded packet

## Protocol · 2026-12-20

Use the original [packet law and guards](prime_norm_half_lottery_euler.md)
and the [preceding first-input method](prime_norm_half_lottery_telescope.md).
Replace the first-input scan by classes modulo \(T=2^p\), with
\(p=110730937\) chosen by the volume of the actual three-dimensional
box. Compare \(p-1\), where two top planes can be required, and the
original \(B=2^{110730997}\). Use the [joint projection
method](prime_norm_half_batch.md) as a control. Test the following
claims before treating any work reduction as established.

* One rotation of the signed norm should generate all low classes
  with the carries already attached. Reflect the first coordinate
  by the 2-adic constant \(-1/3\) to use one homogeneous reduction
  for both branches. Check coverage, both simultaneous lifts, the
  complementary branch and agreement with an independent inverse.
  Compare with the erroneous reflection that just changes the sign.
* Seek at most one top plane, below \(1.57T\) second-projection
  line clips including empties per branch and fewer than \(.06T\)
  nonempty lines per branch for every physical draw. Charge *both*
  reduced planar vectors on extra lines. Treat large common powers
  of two, even slopes, zero spatial components, the fixed-row
  directions and square congruences separately. Test the short
  difference counts by enumeration on small dyadic graphs. Count a
  parent projection even when it rejects both children. Test whether
  one can skip the initial inverse or a whole class in advance.
* On each line divide by \(2T^2\). For a moving row predict that
  \(2(b-p)+18\) residual bits leave at most two candidates. Test
  one bit less on deliberately aligned directions. For a fixed
  row solve the full quadratic by a union of at most two truncated
  progressions. Check the effect of the inert guards on three
  consecutive progression values and on three values across two
  interlaced progressions. Include an unguarded control with many
  hits and a four-hit polynomial obeying the forbidden turn band.
  Charge every full substitution and turn, including multiplicities.
* With random seed 161, test both branches, offsets of both signs,
  \(T=8,16,32,64,128\), two to eight rows and varying stride valuations.
  Compare every affine triple, exact hit, turn, parity and weighted
  reply with direct signed enumeration. Include short strips with
  a planted hit, empty top projections, underresolved grids,
  coincident rows modulo the affine precision, negative or zero
  turns and independent tests of singular quadratic congruences.
  Use small guarded examples with at least one actual inert prime,
  and check the formula for the concrete physical exponents by
  integer inequalities. Reject any claimed identity on one mismatch.
  These are arithmetic checks, with neither training nor inferring
  a prime rate from toy inputs. Keep one low-priority CPU process.
  No physical labels, GPU work or cloud tasks.

### Stronger transport test before the first replay

Try also moving the reduced basis and the affine offset by the
same rotation. Clear the denominator 49 and remove six factors
of seven from the lattice index. Use the invariant squared metric
with weights \(9,12,5\) on coordinates divided by \(Z,Z,R\).
Aim for \(1.51T\) clips per branch and a bounded number of reduction
steps per class. Check the initial basis separately. Compare
the transported affine lattice at every step with the direct
conic lift, the unweighted lattice as a control and the full
signed triples. Check a six-step saturation by its index and
all its basis vectors. Charge top misses and the entire transport
even on empty classes. A bounded number of big-integer operations
does not imply constant time.

### Follow-up after the signed replay

Test the following two refinements independently of the exact
triple counts already measured.

* Carry the Gram and exterior Gram matrices, the inverse basis
  numerator and its affine offset from one class to the next.
  Price every rejection by the first plane, including the
  modular residue of the offset. Derive a recurrence using
  only bounded multipliers and shifts after initialization.
  Check every maintained quantity against direct products,
  including both reflected endpoints and sign changes. Use
  the same panels. Check omission of the translation term.
* Hold the entire physical slope and all but the last 64
  relevant low anchor bits fixed, revealing the least
  significant bits first. Can even one row be ruled out
  uniformly over remaining suffixes on many classes? Predict
  that fewer than a \(2^{-42}\) fraction of classes on each
  branch could fail to have an affine witness for some offset.
  Check a worst-translate sufficient condition by computing
  every translate on reduced orientation grids, and include
  orientations with actual holes. Distinguish compatibility
  through the affine precision from an actual full hit.

### Whole packet by bounded updates after the carry replay

The first-plane recurrence passed. Test whether one can also
remove the long products *after* the first plane. Use a second
reader in place of the two projections. Keep a representative
centered in reduced basis coordinates on each branch. Propagate
all degree-two products of the basis and representative, plus
the row terms times the fixed stride. Use the norm bounds
\(20,13,10\) on integer multiples of each of the three basis
vectors, with no scan of a real parameter interval or the turn
list. Estimate the number of triples including the whole outer
box of misses by the same difference law with radius 44.
Aim for fewer than \(10^4T\) triples per branch and \(O(kT)\)
bit operations after polynomial setup, with explicit dependence
on the fixed packet sizes. Check every centered update, computed
norm, signed value and final hit against direct products and
signed enumeration on fresh small panels with seed 162. Include
a negative control omitting the change in the affine offset.
Keep the original projection counts separate from these costs.

A simplification before running this test is to carry the single
quadratic in reduced coordinates. The rational rotation preserves
the original norm and row exactly. Pull this polynomial back by
the inverse coordinate change rather than updating separate
monomials. Test the exact integral coefficients and retaining
only 20 bits above the residual precision for signed turns.

For the same test center the row at \(R/2\), shifting the origin
by \(\Delta R/2\). An independent Cauchy bound from the
prime-researcher reduces the three cutoffs to \(8,6,7\).
Test these tighter cutoffs and charge radius 22, including every
miss. Target \(600T\) triples per branch. Compare with the
uncentered bound analytically.

## Result

For one full guarded packet there is an exact algorithm using
**\(O(kT)\) bit operations and \(O(k)\) working bits** after
polynomial setup, at fixed row and turn counts and with the
size relations below. It takes one initial conic lift and one
initial lattice reduction. The arithmetic after setup can use
bounded multipliers, bounded exact divisors, shifts, comparisons
and additions. The two signed branches share the same sequence
of bases. The number of triples tested, including empty work,
is below \(45T\) per branch. Both branch evaluations can use
the same triple loop. Here
\[
 k=166096420,\qquad T=2^{110730937}.
\]
Even the number of outer updates alone rules this implementation
out for the annual budget. The bound concerns the packet query.
It establishes no lower bound for other ways to compute its parity.

A second, more selective implementation has at most one top
plane per class and branch, below \(1.51T\) line clips per branch
and fewer than \(.06T\) nonempty lines per branch. Each such
line uses at most one quadratic congruence and four substitutions.
The small constants from this version and the bit cost of the
first version refer to different algorithms.

### Set-up and shared orbit

Use the [original packet](prime_norm_half_lottery_euler.md).
Write \(H=2k,\ m=H-59,\ F=2^m,\ R=1024,\ n=32767\),
\(B=2^b,\ b=110730997,\ p=110730937,\ T=2^p\),
\(w=b-p=60,\ Z=2^{k-20-p}=2^{55365463}\).
The draw has \(E=E_0+BGa,\ \Delta=BG\lambda\), where \(G\)
and \(\lambda\) are odd and \(96E+31=-1\bmod T\).
The two lists are individually cut through \(I=434174.25F-1\).
For \(e=0,1\) seek
\[
 a_e(v)+g(t)=E+\Delta r\bmod F,\quad
 a_e(v)=6v^2+(6e-1)v+e,\quad g(t)=8t^2+3t,\quad 0\le r<R.
\]
There is no wheel on the two signed coordinates. The exact
turn \(i=(a_e+g-E-\Delta r)/F\) lies in \([-401408,466940]\)
on the rectangle. The 835,582 inert guards exclude every turn
outside \([0,n)\) in this band, even for points outside the
rectangle. Every representation of a core turn fits the rectangle
by nonnegativity. XOR \((1,\beta^{nr+i})\) for each hit, with
the original primitive degree-25 field element. Repeated hits
still count before this XOR.

Both polynomials have odd difference quotients. For each
\(v_0\bmod T\), there is a unique matching \(t_0\bmod T\).
For \(v=v_0+Tj,\ t=t_0+Tl\), put
\[
 X=12v_0+6e-1+6T,\quad Y=16t_0+3,\quad
 C=(E-a_e(v_0)-g(t_0))/T,\quad \delta=\Delta/T .
\]
The exact test through \(4T^2\) is
\[
                    Xj+Yl-\delta r=C\bmod4T.                 \tag{1}
\]
Indeed \(6T(j^2-j)\) and \(8Tl^2\) vanish modulo \(4T\).
The homogeneous lattice has basis
\((1,-X/Y,0),(0,4T,0),(0,\delta/Y,1)\) using modular quotients.
On the second branch take \(v'=-v-1/3\) in the dyadic ring.
Then \(a_1(v')=a_0(v)\), and the first coefficient in (1)
changes sign modulo \(4T\). Use the common real coordinate
\(x=(-1)^e v\). Its branch-one offset is displaced by \(1/3\)
in the dyadic ring. Each real box still uses integer coordinates.

Start with \(v=0,\ t=g^{-1}(E)\bmod 4T^2,\ r=0\) by precision
doubling. In branch-zero coordinates the next point is
\[
 \Psi_e(x,t,r)=\frac{D(x,t,r)^{\mathsf t}+c_e}{49},\qquad
 D=\begin{pmatrix}-47&-16&0\\12&-47&0\\0&0&49\end{pmatrix},
 \quad c_0=(5,-19,0)^{\mathsf t},\quad c_1=(37,-23,0)^{\mathsf t}.
\]
Branch one is conjugation by the translation \(1/3\).
Substitution preserves \(a_e((-1)^e x)+g(t)\) and the row
exactly over the rationals. For the first branch the changes
in the two coordinates are \(-(8X_*+Y)/49,(X_*-6Y)/49\)
where \(X_*=12v-1\). Both are odd dyadic units. The linear
part is the identity modulo four. For a step of length \(2^j\),
doubling multiplies the displacement by \(1+(D/49)^{2^j}\),
twice a matrix congruent to the identity modulo two. Odd
multiples preserve both valuations. Consequently the first
\(T\) iterates visit every low first class exactly once on
both branches. The projected reader can work from a transported
integer offset without separately extracting either low coordinate.

### Moving the lattice

Scale physical differences by \(1/(TZ),1/(TZ),1/R\)
with squared weights \(9,12,5\). Thus the metric on lift
differences \((a,c,h)\) is
\[
                9a^2/Z^2+12c^2/Z^2+5h^2/R^2 .
\]
Use the same scale on the two spatial axes. The map \(D\)
is exactly 49 times an isometry. The scaled determinant is
\(4T\sqrt{540}/(Z^2R)=8\sqrt{540}\). With basis columns in
physical coordinates, write \(M\) for the old basis.

The image \(DM\) lies in the next kernel by (1), since the
rotation transports the congruence and 49 is a unit. Its index
is \(49^3=7^6\). Pick a dependence modulo seven, normalize
the last nonzero coefficient to one, center all earlier
coefficients in \([-3,3]\), and replace that column by the
combination divided by seven. The next kernel has power-of-two
index in the ambient integer lattice, so the division stays
in the kernel. Repeat six times, reducing after each step.
Use exact LLL with parameter \(3/4\), fully size-reducing
before every swap. The resulting basis satisfies
\[
                   M'V=DM,\qquad |\det V|=49^3.               \tag{2}
\]
Here \(V\) is integral, being the product of inverse column
operations. For an integer representative \(y\), choose \(u\)
modulo 49 such that \(Dy+c_e+M'u=0\bmod49\).
The system is invertible, and dividing by 49 gives a representative
of the next class. All reductions and saturation choices can
be made from the common basis.

**Work per update.** Let \(r_i\) be the old orthogonal lengths,
\(P_1=r_1,\ P_2=r_1r_2\). Since \(r_i\le\sqrt2 r_{i+1}\),
any independent \(j\)-tuple in the old lattice has volume at
least \(P_j/2\) for \(j=1,2\). Take the last nonzero minor
in the triangular orthogonal expansion. Its integer multiplier
has magnitude at least one, and even the smallest possible
product of the pivots gives this bound. The reverse matrix
\(\bar D=49^2 D^{-1}\) is integral and takes the next kernel
into the old one by the inverse rotation. It too multiplies
lengths by 49. Thus every intermediate prefix volume is at
least \(P_j/(2\cdot49^j)\). Initially it is \(49^j P_j\).
A saturation divides each affected prefix volume by seven
and preserves the others. Each swap reduces the product of
squared first and second prefix volumes by a factor below
\(3/4\). The available ratio is at most \(16\cdot49^{12}\),
below \((4/3)^{172}\). This gives at most **171 swaps** in
the entire update.

The size-reduction quotients are bounded too. Before each
saturation every later to earlier orthogonal length ratio
is at least \(1/2\). The divided column reduces its own
orthogonal length by seven and leaves the others unchanged.
The resulting lower bound \(1/14\) persists under swaps.
Indeed with adjacent ratio \(t\), coefficient \(\mu\) and
\(d=t^2+\mu^2<3/4\), the new lengths lie between the two
old lengths and the new ratio is \(t/d\). A saturation gives
unrounded Gram coefficients of magnitude at most \(7/2\)
by triangular substitution. After a swap the new adjacent
coefficient has magnitude \(|\mu|/d\le1/(2t)\le7\).
For a later column with old coefficients \(a,b\) at this
pair, the two coefficients become
\((\mu a+t^2 b)/d,\ a-\mu b\), of magnitude at most 4 and
\(3/4\). Earlier coefficients are exchanged. Rounding in
descending predecessor order therefore needs quotients of
magnitude at most 11, including the one possible correction
of \(7/2\) to the first coefficient of column three.
There are at most \(3(171+6)\) shears. A deliberately loose
bound on the row-sum norm of \(V\) is \(7^6\,12^{531}\).
It is independent of the input length.

**Arithmetic for the first projection.** Clear common scales.
Carry the Gram matrix \(G_1\) and its cofactor matrix \(G_2\),
the Gram matrix of oriented exterior pairs. Each size reduction
or swap needs only entries of these two matrices. For example
the second Lovász comparison uses the squared areas of columns
\(1,3\) and \(1,2\). Under (2) the final updates are
\[
 G'_1=49^2 V^{-\mathsf t}G_1V^{-1},\qquad
 G'_2=V G_2 V^{\mathsf t}/49^2 .
\]
Apply the same change-of-basis identities at each elementary
step, including its determinant factor on the exterior square.
In the replay the two weight triples are \((9,12,5)\)
and \((60,45,108)\).

Put \(d_0=|\det M|=4T^3,\ L=d_0M^{-1},\ s=Ly\).
The new inverse and offset satisfy
\[
 L'=V L\bar D/49^2,\qquad 49s'=V s+L'c_e+d_0u.
\]
One may retain \(s\bmod d_0\) for the plane test. Carry
\(L\) multiplied by each fixed endpoint scalar using the
same linear recurrence, so evaluating the box extrema needs
no new wide products. The top coefficient range is read by
shifts and signed rounding. Omitting \(L'c_e\) is incorrect.

### A deterministic count of short differences

Let \(N(q)\) count all nonzero signed kernel vectors of
metric length below \(q\), summed over all \(T\) classes
on one branch. We use \(q\le44\). There are no pure row
vectors this short, since \(0<|h|<44R/\sqrt5\) gives
\(\nu_2(\delta h)\le74<p+2\). Put
\(d=\min(\nu_2 a,\nu_2 c)\), allowing valuation infinity
at zero, and write \(a=2^d A,\ c=2^d C'\).
For a fixed \(h\) the spatial ellipse has area
\[
          \pi Z^2 (q^2-5h^2/R^2)_+/\sqrt{108}.
\]

For \(d<60\) or \(h=0\), both reduced coordinates must
be odd. For fixed reduced coordinates the value \(AX+C'Y\)
changes with valuation exactly two plus that of the change
in \(v_0\), since the two points on the low graph have
equal input and output difference valuations. Thus there
are at most \(2^d\) solutions in \(v_0\bmod T\), and
the congruence modulo four selects exactly one sign of
\(C'\). This also covers \(d=59\) and odd \(h\), when
the right side after division is two modulo four.
Tile odd centers with side-two squares. In the weighted
plane the enlarged radius is at most the original radius
plus \(\sqrt{21}\) in unscaled reduced integer units.
Divide the area bound by four, halve for the sign and
sum with weights \(2^d\) over dilations \(2^{-d}\).
The leading bound is one quarter of the original area.
For clarity, with \(L_h=Z\sqrt{(q^2-5h^2/R^2)_+}\),
the summed bound is
\[
 \sum_{2^d\le16Z}
 \frac{\pi\,2^d}{8\sqrt{108}}(L_h/2^d+\sqrt{21})^2
 \le \frac{\pi L_h^2}{4\sqrt{108}}+2^{36}Z .
\]
For \(h\ne0,d\ge60,A\) odd the same valuation argument
gives at most \(2^d\) solutions. Crude square counts here
cost at most \(33^2 Z^2\sum_{d\ge60}2^{-d}\) per row gap
when \(2^d\le Z\), and the last four levels add \(O(Z)\).
The total rounding and high-odd terms divided by \(T\) are
below \(2^{-40}\), using \(Z^2R=T/2\).

The remaining possibility is \(A\) even and \(C'\) odd.
Then \(d=60+\nu_2 h\). Put \(D_*= \delta h/2^d\),
\(W=4C'^2+3A^2,\ X_*=X-6T\). The low norm
\(4X_*^2+3Y^2=-1\bmod T\) and the homogeneous equation
give
\[
 (WX_*-3AD_*)^2=-C'^2(W+12D_*^2)\pmod {2^{p-d}}.
\]
Here \(\nu_2 W\le4\). With \(s=\min(p-d,\nu_2(W+12D_*^2))\),
the square has at most \(4\cdot2^{s/2}\) roots. Undoing
the multiplier, \(12v_0\) and the lost bits costs at most
\(16\cdot4\cdot2^d\). Choose a power of two \(J\ge q/3\),
and put \(U=JZ/2^d\). There are at most \(U\) even \(A\)
in \((-U,U)\). For fixed \(A\), at most \(32U/2^i+4\)
odd \(C'\) in this range can give \(s\ge i\), by solving
one odd square modulo \(2^{i-2}\) for \(i\ge2\). Summing
the geometric bounds gives
\(\sum_{C'}2^{s/2}\le110U+14\sqrt{T/2^d}\).

Sum the ellipse sections by a central maximum plus an integral.
Since \(\sqrt T/Z<46\), the result for every slope is
\[
 \frac{N(q)}T\le
 \frac{\pi(q^2+4Rq^3/(3\sqrt5))}{8R\sqrt{108}}
 +\left(\frac q{\sqrt5}+\frac1{2R}\right)
 256J\left(\frac{110J}{2^{60}}+\frac{14\cdot46}{2^{30}}\right)
 +2^{-40}.                                                    \tag{3}
\]
For \(q=\sqrt{20}\) one can use \(J=2\) and exactly
\(|h|<2R\). In that case \(N(q)/T<2.017\).
For \(q=9.72,J=4\), the bound is below 20.70.

### The addition algorithm

Center the row by using \(h=r-R/2,\ E_c=E+\Delta R/2\).
The same low graph and kernels apply. Completion of squares
gives \(|v|<.373TZ,\ |t|<.323TZ\), so the scaled norm of any
point in the signed box is below 1.94. In each class and
branch center the representative \(y=M\theta\) by integer
basis shifts so that \(|\theta_i|\le1/2\). In (2) choose
the correction \(u\) centered modulo 49. Before recentering,
the next coordinates are
\[
               (V\theta+M'^{-1}c_e+u)/49 .
\]
The term \(M'^{-1}c_e\) is bounded independently of \(k\).
Indeed every nonzero basis vector has length at least \(3/Z\)
in the scaled metric, each orthogonal length is at least
\(3/(2Z)\) by reduction and the translations have norm
below \(140/(TZ)\). Triangular inversion now suffices.
The centering shift \(z\) thus has bounded size. Compute
it exactly from \(s,L'\), using the previous recurrence.
Set \(g_*=u-49z\).

Carry just one integral quadratic per branch
\[
 Q_y(j)=
 \frac{a_e((-1)^e x)+g(t)-E_c-\Delta h}{2T^2},
 \qquad (x,t,h)^{\mathsf t}=y+Mj .
\]
The pure quadratic part is integral and (1) gives integrality
of the constant and first differences. Norm preservation
under the rational rotation gives the exact polynomial identity
\[
              Q_{y'}(j)=Q_y\big(V^{-1}(49j+g_*)\big).         \tag{4}
\]
Its denominators divide \(49^6\) and cancel in the integral
coefficients. This carries all degree-two products at once,
including the row contribution. It suffices to retain
\(m-2p-1+20\) bits of the polynomial since the denominators
are odd, the lower \(m-2p-1\) bits test divisibility, and
the signed top 20 bits recover every possible turn on the box.
The replay also checks the exact untruncated coefficients.

For enumeration write a point as \(M(j+\theta)\).
Inverting the unit upper triangular factor of the basis gives
the three rows
\((1,-\mu_{21},\mu_{21}\mu_{32}-\mu_{31})\),
\((0,1,-\mu_{32})\), \((0,0,1)\), with column \(i\)
divided by its orthogonal length \(r_i\). By Cauchy,
\(|\mu|\le1/2\), \(r_i^2\le2r_{i+1}^2\) and
\(|j_i|\le2|j_i+\theta_i|\), every valid point satisfies
\[
 |j_i|\|M_i\|
 \le 2\cdot1.94\,(\sqrt{3.75},\,1.5,\,\sqrt{2.5})_i
 \le (7.52,5.82,6.14)_i .                                    \tag{5}
\]
For example the first squared inverse-row bound after
multiplication by \(r_1^2\) is \(1+2/4+4(3/4)^2=3.75\).
For the second the corresponding factor is
\((1+2/4)^2\) after including the full column length.
The third has \(1+(2+4)/4=2.5\).

Enumerate these signed integer intervals, charging their
whole product. On each axis advance \(j_i^2\|M_i\|^2\)
by successive additions until the first miss. Walk the
coordinates, quadratic value and gradient by signed first
and second differences. Check the actual box, row, residue
and tag. Each interval contains zero, so the initial walks,
loop entries and resets cost at most a constant times the
total visits. In particular no square root or long quotient
is needed in this enumeration.

Here is a tighter count than just applying (3) at 22.
Write \(S,D_2,D_3\) for the numbers of index triples with
one, two or three nonzero entries in one class. Every single
has norm below 9.72. At least half the sign choices on each
pair have nonpositive cross term, giving norm at most
\(\sqrt{7.52^2+6.14^2}<9.72\). All corresponding homogeneous
vectors are distinct. The product of the three positive
integer half-widths is bounded by
\(7.52\cdot5.82\cdot6.14/(8\sqrt{540})<2\)
by the determinant. If a triple occurs all three half-widths
equal one, so \(D_3=8,\ S=6\). In either case
\[
       1+S+D_2+D_3\ \le\ 3+2(S+D_2/2).
\]
Summation and (3) give **fewer than \(44.40T\)** visits per
branch, including the zero vector and every miss. The wider
radius-22 and radius-44 estimates give \(241T\) and \(1921T\)
respectively. The latter also covers the original uncentered
bounds by the same triangular inverse and radius 3.

All carried words require \(O(k)\) bits. For example the
scaled orthogonal lengths are bounded below by \(3/(2Z)\)
and their product is fixed, so even the largest basis
coordinate has \(O(k)\) bits. Every bounded rational update
above uses a fixed number of operations linear in word length.
The initial inverse, reduction, certificates of the lattice
indices, endpoint products and polynomials can use polynomial
setup. This proves the stated bit and space bounds for the
packet with fixed \(R,n\) and the displayed scale relations.
The replay deliberately recomputes determinants, dot products,
inverse lifts and direct values as oracles. Those checks do
not time an implementation of the bit bound.

### The two-projection algorithm

The real coordinate spans are below \(.744TZ,.644TZ\)
by the two discriminants \(24I+1,32I+9\).
Thus the metric diameter squared is below
\(9(.744)^2+12(.644)^2+5=14.958656<15\).
The Gram lengths obey \(8\sqrt{540}\le2\sqrt2\,r_3^3\),
so the top projection can contain at most one integer plane.
Gauss-reduce the planar pair on a copy of the LLL basis.
At most one swap suffices. If the squared length ratio
is below one it is at least \(3/4\). After exchanging,
the nearest quotient is zero or \(\pm1\), and the corrected
second length is at least the first by the old size reduction.

The first normal is the ordinary cross product \(n_0\).
With metric matrix \(W_0=\operatorname{diag}(9,12,5)\)
on equally cleared coordinates, the second projection uses
\((W_0^{-1}n_0)\times M_1\), up to scalar. It annihilates
the first column and the metric normal. If there are \(s\)
extra second-projection lines, \(s r_2<\sqrt{15}\)
using the new planar height. Both planar vectors have length
at most \(2r_2/\sqrt3\). Count both signs of their first
\(s\) multiples in (3) at radius \(\sqrt{20}\). This pays
for every extra clip, empty or occupied. There are at most
\(T+N(\sqrt{20})/4<1.505T\) clips per branch.

For occupied lines apply the [uniform interval estimate](prime_norm_half_uniform.md)
at exponent \(p+1\) and input length bound \(2^{k-20}\).
The older quadratic pair applies exactly on multiplying by
three. Its first argument is \(-3v\) on branch zero and
\(3v+1\) on branch one, both odd-step intervals.
The earlier stated lower endpoint for the exponent used
\(3p'/2\ge k\) in the last sum. Here \(3p'/2\ge k-20\)
for \(p'=p,p+1\), and the same proof gives the same
absolute error \(2^{p'-p'/128+100}\). Each occupied line
contains an affine triple. Summing over all rows gives fewer
than \((.744\cdot.644/8+2^{-864900})T<.06T\)
triples per branch through \(4T^2\).

At the parent \(T/2\) the top height bound permits two planes.
The corresponding affine count through \(T^2\) is below
\((.744\cdot.644/2+2^{-864900})T<.24T\).
Thus more than 52% of child classes can be rejected in pairs
using a parent occupancy calculation. That requires \(T/2\)
parent setups or updates, top tests, line clips and checks.
The addition algorithm also works there with determinant
\(\sqrt{540}\), doubled \(Z\) and eight times the leading
short-vector density per parent. Its wider radius-22 count
suffices to bound that entire extra pass by \(O(kT)\).
At \(T=B\) the number of low classes is \(2^{60}\) times
the chosen count.

### Residual lines and a failed precision prediction

Let the unscaled lift step on a nonsingleton clipped line
be \((a,c,h)\). The polynomial divided by \(2T^2\) has
leading coefficient \(3a^2+4c^2\). Write
\(d=\min(\nu_2a,\nu_2c)\). For \(h\ne0\), (1) implies
\(d\le60+\nu_2h\). The leading valuation is at most \(2d+4\).
The only equal-valuation cancellation reduces to
\(3u^2+v^2=4\bmod8\) for odd \(u,v\).
Write \(\ell=10-\nu_2h\). Three distinct parameters in a
span below \(2^\ell\) have, at each point, two differences
whose valuation sum is at most \(2\ell-3\). They cannot both
be multiples of \(2^{\ell-1}\). Interpolation of the leading
coefficient thus rules out three roots modulo
\(2^{2w+22}=2^{142}\). A singleton just needs substitution.

The registered \(2w+18\) prediction failed. Even 141 bits
can leave three. Take \(v=r=0,e=0\), and choose \(t\) with
\(g(t)=E_0\bmod B\). Step by \((2B,B,1)\) in physical
coordinates. Choose the two words to set
\[
 E=g(t),\qquad \Delta=B(-2+16t+3)+32B^2(R/4)
                   \pmod {2^{2b+23}} .
\]
The low anchor agrees and the stride divided by \(B\) is
odd. The two odd multipliers and word lengths suffice for
these residues. A small signed representative of \(t\bmod B\)
leaves all \(R\) steps inside the box. The residual is
\(2^{2w+4}j(j-R/4)\bmod 2^{142}\).
The parameters \(0,R/4,R/2\) pass at 141 bits. This
is sharp for an admissible line, without requiring a particular
LLL implementation to select that direction.

At fixed row solve modulo the full \(2^{m-2p-1}\).
Remove common powers of two first. An odd linear coefficient
gives at most two simple roots by precision doubling. Otherwise
an odd leading coefficient reduces by completion of the
square to a zero square target or an odd unit times \(2^{2j}\).
The zero case gives one progression. An odd valuation fails.
For the unit test use \((1+4z)^2=1+8(z+2z^2)\) and the
opposite sign. Merge the final free bit so there are at most
two progressions, including the small moduli checked separately.
An identically zero polynomial gives one full progression.

Every progression extends algebraically beyond the clip.
Three consecutive core turns would force the next integer
turn to be \(3i_2-3i_1+i_0\), still in the protected band.
It must be core, and iteration contradicts the positive
quadratic term. Thus there are at most two hits per progression,
four per line. In the two-progression case, three clipped
indices also force four. The residues interlace with equal
period. Rescale and if necessary reflect three consecutive
hits to \(0,\alpha,1\), \(0<\alpha\le1/2\). For the turn
polynomial \(P\) with leading coefficient \(a_*\),
\(a_*\alpha(1-\alpha)\le n-1\) by linear interpolation.
Consequently \(P(1+\alpha)\) lies between \(-(n-1)/2\)
and \(4.5(n-1)\), so it too is core and inside the box.
The polynomial \(507904x^2-491551x+30\) on the grid
\(x=j/16384\) has exactly four integral values in the
protected band, \(30,0,16383,16415\). This tests the band
argument alone. The example has no certified realization
with all the specified odd guard congruences.

### Early rejection and actual hits

Suppose the slope is given and the low 110,730,815 anchor
word bits are known. This leaves 64 relevant bits through
the affine precision. On dividing by \(T\), feasibility
over completions means (1) modulo \(U=4T/2^{64}\):
the missing bits have an odd multiplier and fill all remaining
possibilities. On a branch the orientation \(X/Y\bmod4T\)
runs once through one class modulo four, by the exact valuation
of its differences. Thus modulo \(U\) it is precisely uniform
on that class.

The planar homogeneous lattice at \(U\) has determinant \(U\).
If its shortest vector has length at least \(8U/Z\), both
Gauss basis lengths are at most \(2U/(\sqrt3\cdot8U/Z)\).
Rounding centered coefficients reaches every translate inside
the two lift intervals, each longer than \(Z/2\). For any
shorter vector remove its common \(2^d\). Both remaining
coordinates are odd. Up to overall sign, for each positive
odd pair only one relative sign works modulo four, and the
fraction of orientations it hits is \(4\cdot2^d/U\).
Summing the crude square count over \(d\) gives a fraction
below \(512U/Z^2=2^{-42}\). Thus on **all but this fraction**
of classes, every row has an affine witness for some completion,
for every observed low word. The completions need not agree.
This limits an early filter that is required to retain all
compatible affine triples. It says nothing about the full
quadratic test on a specified draw.

Conversely, even two *full* hits in a common branch and class
are extraordinarily rare on this law. Put \(A=2^k,\ V_0=A/T\).
At fixed row two distinct hits have differences \(T(x,y)\),
\(|x|,|y|<V_0\). Divide the difference equation by \(T\)
and the common \(2^d\). The remaining pair \(x',y'\) is odd
in both coordinates and \(x'X_*+y'Y=0\bmod T\), since
\(m\ge2p+d\). The low norm implies
\((4y'^2+3x'^2)X_*^2=-y'^2\bmod T\), giving at most
16 possible \(v\bmod T\). Each real \(v\) fixes \(t\)
by the exact difference equation and the two turns. At fixed
slope either hit fixes the anchor. The union bound is
\(2Rn^2(2V_0)^2\,16V_0/2^{178011516}<2^{-11915020}\).
For distinct rows choose \(v\) in fewer than \(A\) ways,
then the partner and both second-hit coordinates in at most
\(V_0^3\) ways using the low graph. The exact difference fixes
the slope, then the anchor. The corresponding bound is
\(2R^2n^2AV_0^3/2^{178011516+178011480}<2^{-23830076}\).
Together the probability is below \(2^{-11915019}\) per packet.
Neither implementation assumes uniqueness.

## Replay, costs and decision

Run [the replay](prime_norm_half_lottery_lifts.py) from the
repository root with the existing offline Python 3.12 environment.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_lifts.py
~~~

* The first mixed replay lost valid hits by applying the metric
  to the wrong vector in the second projection. The corrected
  covector above passed. An independent transport check initially
  reversed the matrix product in (2). The corrected check agrees
  with both the direct inverse and the integer kernel.
* The 150 mixed panels gave 7,440 shared updates, 8,573 top
  misses, 6,300 line clips including 3,078 empty clips, 5,130
  affine triples, 2,280 substitutions and 239 hits. Negative
  turns occurred 89 times. The 25 guarded examples gave 222
  affine triples, 194 substitutions and 47 hits, all at turn
  zero. All direct signed tuples, weighted words and guarded
  positive norm counts agreed. Of 15,680 first-plane checks,
  the parent screen could avoid 6,872 children on the toy grids.
  The maximum observed swaps in an update was 14. Omitting
  the translation changed 22,031 of the 23,520 offset entries.
* The 6,561 small quadratics, 32 precision counterexamples,
  65,040 regular residue counts and 33,600 exceptional square
  identities passed. The early test covered 1,033,984 translates
  on 2,816 orientations. All 264 certified orientations were
  hole-free. The other orientations included 420,664 missing
  translates.
* The separate 16 centered panels gave 480 updates, 960
  representative changes and 8,060 branch visits. The 61 affine
  triples gave 45 full hits. Every carried polynomial agreed
  with direct coefficients and every visited value with direct
  substitution. Omitting the offset change altered 901 constant
  coefficients. The toy panels include deliberately planted hits.
  They measure arithmetic equality and operation counts only.
* Nine low-priority local M4 invocations including failed checks
  and diagnosis used **14.03 CPU seconds**, 15.99 summed wall
  seconds and 60,899,328 bytes peak RSS. The final replay used
  2.53 CPU seconds and 2.66 wall seconds. Two prime-researchers
  independently checked the residual and collision bounds,
  rotation, reduction, projection pricing and centered enumeration.

The [sampler and pricing assumptions](prime_norm_half_lottery_euler.md)
still give over \(2^{178011489}\) proof-eligible prime anchors per
slot at fixed slope under Dirichlet GRH with zero prior exclusions.
Four 26-bit replies would give a .50888450 conditional floor if
the entire remaining acquisition work fit 15,375,460–17,368,890
seconds. The capped eight-packet version leaves
11,106,690–13,100,394 seconds at .51685424 conditional probability.
These budgets already charge setup, position and input costs,
execution and distance debits, a 75-day reserve, a trace-four
proof and an independent signed replay. Each proof path uses
553,654,609 squares at .0066899224 seconds and 996,578,221
linear steps at 0–.001 seconds. The new calculation includes
all classes and rejects. Even emitting a single bit per outer
update at 320 decimal GB/s would take over \(2^{110730870}\)
years for one packet. Neither algorithm supports an affordable
acquisition price. Keep the [direct estimate](prime_near_precision.md)
of **139,017–159,354 years** for 50% on one M4 thread and one
T4 under the independent-final-survivor model.

The next question is whether a long run of the bounded
basis transformations can be processed in aggregate. On
a fixed slope the reduced bases and elementary updates do
not depend on the upper anchor. Test repetition of the
actual change matrices, including the phase translations
and centered corrections, and whether a run can be certified
empty without reading each constituent state. Even an exact
fast jump to the final basis has to account for every interior
hit and its turn.
