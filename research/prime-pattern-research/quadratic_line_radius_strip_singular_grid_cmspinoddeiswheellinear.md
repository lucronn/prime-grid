# One linear bin at a prescribed height

## Protocol · 2026-12-19

For a [compatible slope](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeldecode.md) choose a
representative with both outputs fixed to full local
precision. Compare **an unsigned linear bin** with
the whole normalized primitive block on a clean mask.
For \(j=2m+4\) predict that the pivot-linear condition
at precision \(j-2\) detects exactly equality of the
four parameter coordinates modulo \(2^m\) at the true
lift. Try allowing \(v=0\) together with **all** offsets
not divisible by four. Test necessity of this restriction,
the precision, the fourth parameter, chart orientation and
signed versus unsigned bins. Search for further permitted
offsets by characterizing the valuation and unit of the
tangent remainder at odd primitive displacements.

Use direct simultaneous two-output lifts in all four charts
for \(j=6,8,10,12\), changes in each free parameter,
shifted outputs and several different representatives.
Use small complete displacement grids before sampling
larger ones, without fitting. Compare the predicted bin
against raw coordinate agreement. Look for a deterministic
way to sum over bin centers, explicitly charging the cost
of specifying their number and applying any new mask.
Check the [moment recurrence](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmoment.md)
extension to the second and third coordinates by direct
phase sums through eight bits. Require the claimed value
for all retained offsets, all projected slopes and all
four chart choices. Include an unrestricted third direction
and a deliberately disallowed offset as controls.

### Stronger mask registered before the first run

Write the address offset as \(v=(x-x_*)/4\bmod P\).
On the linear bin, the tangent norm in the real
quadratic field predicts a specific forbidden half
of the unit classes. At \(2\le e=v_2(v)\le j-5\)
require every bin hit to have
\(2^{-e}v/x_*\in\{1,3\}\bmod8\). Allow the two
remaining unit classes and all offsets with \(e<2\)
alongside zero. Compare the complete image for each
fixed center with this prediction, including the last
four valuation levels. Count fibers of the tangent bin
at precision \(P/4\) and test if every noncentral
fiber has even multiplicity relative to the central
one. This would let an average over lifts remove
most of the additional input mask. Use the displacement
of the physical point from the center for this check.
Averaging over centers requires an additional argument
since the linear form changes with the center.

For the reverse check take the first and last central
classes and representatives of both projected and
excluded unit classes. In both directions count all
free-coordinate pairs through \(j=10\) for the
forward check and \(j=8\) for the reverse check.
At \(j=12\) sample complete low residues with
deterministically varied upper choices. Predict
normalized multiplicities \(0,2\) for the resolved
unit tests, one on all multiples of \(P/16\) and
zero at valuations below two. Guard all fifteen
nonzero terminal offsets in a full window if this
works. Explicitly test deleting each guard on arrays
with a single displaced atom.

## Result for one center

Use the [signed coordinates and matrices](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcurvature.md)
and a start \(x_0,y\) from the [joint sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
Put \(j=2m+4,\ P=2^j,\ Q=P/4,\ n=j-2\). Work in
one compatible chart \((\epsilon,\delta)\). Choose a
center \(Z_*\) with outputs \(x_*=x_0,y\) over the
binary integers. It suffices to lift to output precision
\(4Q\) for the following bin. The two-row odd minor
in the [projective inverse](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeldecode.md)
permits the lift from any compatible low label.
Put
\[
 D'=(Z-Z_*)/4,\quad S_*=x_*A-2yB,\quad g_*=S_* Z_*,
 \qquad v=(x-x_*)/4\bmod P .
\]
The input \(Z\) has the same height and orientation
as the center. The unsigned bin is a **single linear
congruence** in the parameter coordinates,
\[
                          g_*^tD'=0\bmod Q .                 \tag{1}
\]

On the true lift \(v=0\) condition (1) is equivalent
to \(D'=0\bmod2^m\) in all four coordinates. Thus it
tests the entire low block, regardless of how the
center was extended. The first three parameter
congruences suffice given the graph. On the raw strip
\(x=x_0+iR'+4v,\ 0\le v<P\), one can additionally
retain every offset with \(v_2(v)<2\), and those with
\[
      2\le e=v_2(v)\le j-5,\qquad
                 (v/2^e)/x_*\in\{5,7\}\bmod8.                \tag{2}
\]
None of these added inputs ever hits (1). This retains
\(1+3P/4+(P/4-16)/2=7P/8-7\) offsets for \(j\ge6\).
On this mask one unsigned bin gives exactly the true
weighted contribution of its block. The mask itself
must be implemented, including the exceptional zero.

### Proof of the valuation and unit condition

Write \(l_A(z)=(AZ_*)^tz,\ q_A(z)=z^tAz\), likewise
for \(B\), and \(q_S(z)=z^t S_*z\). The output
equations and (1) give
\[
 l_B(D')=-2q_B(D'),\quad v=l_A(D')+2q_A(D')\bmod P,\quad
                    v=2q_S(D')/x_*\bmod Q .                   \tag{3}
\]
The first equality can also be taken modulo \(Q\).
For \(D'=2^\lambda z,\ z\) primitive, \(\lambda<m\),
the linear forms \(l_A(z),l_B(z)\) are even by (1)
and the height equation. Thus
\(z=(a,b,a,b)\bmod2\) with \((a,b)\ne(0,0)\).
In all cases \(4\mid q_B(z)\), and if \(a=b=1\)
then \(8\mid q_B(z)\). It follows that \(l_B(z)\)
vanishes modulo eight, or sixteen in the all-odd
case. So does \(l_A(z)\) since \(n-\lambda\ge4\).
By the odd minor replace \(z\) by the exact tangent
\(z^\circ\) with the same last two coordinates and
\(l_A(z^\circ)=l_B(z^\circ)=0\). It agrees with \(z\)
modulo eight, or sixteen respectively. Therefore
\(2q_S(z)/x_*\) agrees with its tangent value modulo
32, or 64 respectively.

Use \(\pi=\sqrt2,\ \eta=1+\pi\) and the
[quadratic representation](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
\(U=u+v_1+v_1\pi,\ V=c-w+c\pi\) with \(v_1\) the
second raw coordinate. Then \(U^2+3V^2=2\eta(x+y\pi)\).
The linear maps to the two pairs of coefficients
are unimodular and \(U_*\) is a unit. On the tangent
\[
     U_{z^\circ}=-3V_* t,\qquad V_{z^\circ}=U_*t,\qquad
                               t=A_0+B_0\pi .
\]
Indeed differentiation gives \(U_*U_{z^\circ}+3V_*V_{z^\circ}=0\).
The two outputs of the tangent alone combine to
\(3t^2(x_*+y\pi)\). Consequently
\[
          2q_S(z^\circ)/x_*
          =12\frac{x_*^2-2y^2}{x_*}(A_0^2+2B_0^2).           \tag{4}
\]
The map from the last two coordinates of \(z\)
to \(A_0,B_0\) is invertible. If \(a\ne b\) then
\(A_0\) is odd. If \(a=b=1\), \(A_0\) is even and
\(B_0\) odd. The norm on the right has valuation
zero or one respectively and its odd part is
one or three modulo eight. Both unit classes occur
equally often at fixed valuation, by varying the
parity of \(B_0\) in the first case or of \(A_0/2\)
in the second. Since \((x_*^2-2y^2)/x_*=x_*\bmod8\),
multiplication by \(3x_*\) gives the two unit
classes \(x_*,3x_*\bmod8\). The precision above
preserves all three bits of the odd part.

Thus at a bin hit the offset has valuation
\(2+2\lambda\) or \(3+2\lambda\) below \(n\).
At least three remaining bits give the restriction
(2). At \(\lambda\ge m\), both linear forms on
\(D'/2^m\) are even modulo two by the same equations,
hence \(q_S(D'/2^m)\) is even and \(Q\mid v\).
Conversely if \(Q\mid v\) and \(D'=0\bmod2^m\),
the two output equations force the same parity
condition and \(g_*^tD'=x_*v-2q_S(D')=0\bmod Q\).
This proves the equivalence. Reducing the bin
by one bit can admit the all-odd case at \(\lambda=m-1\).

## Exact multiplicities, including the reverse direction

For each fixed center, distribute the \(Q^2\) displacements
satisfying (1) and the height modulo \(4Q\) over all
\(v\bmod Q\). The number at a given offset is \(4Q K(v)\),
where
\[
 K(v)=
 \begin{cases}
  1,& Q/4\mid v,\\
  2,& 2\le e=v_2(v)\le j-5,\quad (v/2^e)/x_*\in\{1,3\}\bmod8,\\
  0,&\text{otherwise}.
 \end{cases}                                                 \tag{5}
\]
The **same** formula counts centers for a fixed input.

First fix the last two free coordinates of \(D'\) modulo
\(Q\). There is exactly one pair of first coordinates by
the odd minor, since the nonlinear height correction
has coefficient two. Thus the minimum valuation of the
free pair is that of \(D'\), by successive lifting from
zero. The \(Q^2/2^{2m}=4Q\) choices with \(\lambda\ge m\)
map to zero. At each \(\lambda<m\), fractions
\(2^{-2\lambda-1}\) and \(2^{-2\lambda-2}\) of the
entire box have respectively the two valuations just
derived. These are \(2^{1-e}\) for either choice of \(e\).

To see the uniformity above the three leading unit bits,
multiply the primitive free pair by \(\tau=1+2^h u\),
\(h\ge2,\ u\) odd, and solve again. If the old primitive
point was \(z\), then \(\tau z\) already satisfies the
linear equation, and its height residual in the primitive
equation is \(2^{\lambda+1}(\tau^2-\tau)q_B(z)\).
This is divisible by \(2^{h+3}\), or \(2^{h+4}\) in
the all-odd case. The unique lifted point agrees with
\(\tau z\) to at least that precision, capped at
\(n-\lambda\). After applying \(2q_S/x_*\) and removing
its valuation two or three, the normalized offset
changes by multiplication by \(\tau^2\) modulo \(2^{h+2}\)
whenever these digits are required. This toggles exactly
the next bit at position \(h+1\) without changing earlier
bits. The operation permutes the free pairs, proving
uniformity by induction. When \(n-e\ge3\) there are
\(2^{n-e-2}\) possible residues at valuation \(e\),
giving \(8Q\) per residue. The last two levels have
\(2^{n-e-1}\) residues instead, giving \(4Q\).

For reversal, each chart fiber at any compatible pair
of outputs modulo \(4Q\) has \(Q^2\) members. Lift two
inputs from the same fiber to common exact dyadic outputs.
Write \(\xi=x+y\pi\) and take
\[
 a=\frac{U_2U_1+3V_2V_1}{2\eta\xi},\qquad
 b=\frac{V_2U_1-U_2V_1}{2\eta\xi}.
\]
The common chart gives \(a-1,b\in2\mathbb Z_2[\pi]\),
and \(a^2+3b^2=1\). The integral invertible map
\((U,V)\mapsto(aU-3bV,bU+aV)\) takes the first input
to the second. It preserves both quadratic forms
identically and the chart since it maps one chart
point into it. Applied simultaneously to input and
center it preserves (1) by polarization. Every input
therefore has the same number of incident centers.
Double counting the two equal-size fibers proves (5)
in reverse. This argument was independently supplied
by a prime-researcher.

### What an average over centers buys

At fixed height let \(W\) include the full high window,
slot mask and arbitrary integral weights. Summing (1)
over **all** \(Q^2\) centers per compatible chart and
dividing by \(4Q\) gives exactly \(\sum_Z W(Z)K(v(Z))\).
Modulo two only the multiples of \(Q/4=P/16\) remain.
The [prime-square guard](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelguard.md) at all
fifteen nonzero multiples of \(P/16\) uses thirty
wheel primes and one odd dilation per row. In the
dilated window the physical offset in (5) is \(Cv\).
The oddness of \(C\) preserves this terminal test.
This gives the requested parity by an exact integer
division. It also gives a simpler interpretation,
the parity after coarsening the target address by
four bits with the fifteen other addresses blocked.

The raw average contains potentially many even
off-target terms. The small range guarantee for a
true count in an odd word does **not** apply to that
average. Directly keeping the carry requires
\(n+3=j+1\) bits to read bit \(n+2\) of the total.
Using (5) first instead returns the coarser mask.
In the one-bin method restricted by (2), only the
true points contribute, so bounded odd arithmetic
is possible there. Even that version has
\(2^{2m+1}\) centers across two charts when taking
one representative per low label. The full average
has \(2Q^2\) centers. Neither formula supplies a
cheap summation over the physical points.

## Replays

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheellinear.py
~~~

The [direct lift and phase checks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheellinear.py)
used all charts, two base triples and \(j=6,8,10,12\).
They checked 1,083,392 displacements in each of the
bin and fixed-output tests. The complete forward
images through \(j=10\) gave 2,688 exact fiber counts.
Reverse lifts through \(j=8\) gave 640 more. At
\(j=12\) the upper bits varied deterministically on
the full eight-bit grid in each free coordinate.
Across the bin tests 1,032,192 hits were in the
resolved noncentral classes and 38,400 were at
nonzero terminal residues modulo \(Q\). At fixed
outputs, coarsening the bin one bit introduced
12,800 false matches. The first three low entries
always gave the same block match as all four.
Changing the orientation negated the first
coordinate class in all cases. Deleting any one
terminal guard leaves the corresponding displaced
unit atom in the parity sum.

The independent [two-axis identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcollapse.md)
was checked by the explicit fourth-root phases at
\(j=6,8\), including a smaller case than needed
by the proof. For the projections \((e_2,e_3)\)
and \((e_1,e_1+e_2+2e_3)\), 133,120 individual
phases gave 707,072 projected offset checks. Adding
excluded offsets exposed 17,088 nonzero entries.
Keeping the third direction gave eight explicit
off-block counterexamples. This run used 2.03 M4
CPU seconds, 2.09 wall and 56,164,352 bytes peak
RSS. The high-copy identity reduces repeated
direction sums but leaves the requested masked
coefficient unpriced.
