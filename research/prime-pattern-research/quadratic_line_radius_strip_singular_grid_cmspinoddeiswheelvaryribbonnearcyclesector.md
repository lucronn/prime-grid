# What a real tangent saves on a shorter dyadic class

## Scope and result · 2026-12-19

Fix the [dyadic cube](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md),
including the actual anchor. Supply the **positive**
first coordinate modulo \(R=2^b\), with \(8\le b\le d-2\).
Write
\[
 k=166096404,\quad d=k-2047,\quad S=2^{d+1},\quad
 X=2^{2k},\quad a=\max(0,2k/3-b).
\]
The following bounds apply pointwise to every grid and
anchor and count empty regions as well as occupied ones.

* At most \(4\cdot2^a\) real sectors suffice per supplied
  residue. One two-dimensional reduction in each sector
  serves every slot. A single projection per slot leaves
  at most one line and two roots to check. This uses
  the full high equation before selecting a lift.
* For at least three quarters of the odd residues,
  covering the signed semicircle for **one** label by
  the projection certificates defined below requires
  more than \(2^{2k/3-b-12}\) band and line visits.
  This allows adaptive directions, unequal sectors,
  disconnected clips and projections spanning many
  integer levels.

Thus exchanging missing low bits for real sectors
preserves the exponential cost of a complete scan
in this model. The lower bound concerns the specified
linear projections. The [higher-degree angular
construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpatch.md)
uses additional polynomial constraints.

## The physical affine lattice

Take the [signed lifts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleplane.md)
for \(0<x_0<R\) odd. Choose \(0<y_0<4R\) with
\(y_0=1\bmod4\) and \(4x_0^2+3y_0^2=A_0\bmod8R\).
This root is unique since \(8R\mid S\) and every
label is \(2^d-1\bmod S\). Use
\[
       p=2x=2x_0+2Ri,\qquad q=y=y_0+4Rj,\qquad i,j\in\mathbb Z.
\]
The exact signed ellipse is \(p^2+3q^2=N_e\) with
\(p>0\). Take \(|q|\) at the end. The sign convention
retains each positive representation exactly once.
With \(B=R/2\), define
\[
      C_e=(4x_0^2+3y_0^2-N_e)/(8R).
\]
Dividing the exact equation by \(8R\) after subtracting
the label gives the necessary affine condition
\[
             x_0i+3y_0j=-C_e\bmod B.                         \tag{1}
\]
The quadratic terms disappear modulo \(B\). Since
\(3y_0\) is odd, one inverse gives a representative
at \(i=0\) and a homogeneous basis in \(i,j\) of
determinant \(B\). In \(p,q\) coordinates the
homogeneous lattice has determinant \(4R^3\), common
to every label. Only the translation varies. The
integers \(C_e\) are the empty-slot value minus the
subset sum of \(m\Delta_j/(8R)\).

## An exact sector test

For \(|q|\le p\) use slope \(q/p\). For \(|q|>p\)
use slope \(p/q\). In each chart subdivide
\([-1,1]\) into intervals of length \(\lambda=2^{-a}\),
half-open except for the final right endpoint.
Zero is a boundary. For a midpoint \(s\) take the
rational central direction
\[
     v=(1,s)\quad\text{or}\quad v=\operatorname{sgn}(s)(s,1)
\]
respectively. Write \(\kappa=v_1^2+3v_2^2\ge1\).
For \(z=(p,q)\) in the sector,
\[
     L(z)=v_1p+3v_2q>0,\qquad J(z)=v_1q-v_2p,\qquad
     L^2+3J^2=\kappa N_e .
\]
Indeed the sign in the second chart agrees with the
sign of \(q\). In either chart the slope interval gives
\(|J|\le\sqrt{N_e}\lambda/2\). Put \(D=2^k\lambda^2\).
The whole arc in the coordinates \((L,\lambda J)\)
lies in
\[
    [\sqrt{\kappa N_e}-3D/4,\ \sqrt{\kappa N_e}]
                   \times [-D/2,D/2].                       \tag{2}
\]
For the radial estimate divide \(3J^2\) by
\(\sqrt{\kappa N_e}+L\). This uses the actual label
radius, including the high anchor bits.

The rational map to these coordinates has determinant
\(\kappa\lambda\). Gauss-reduce the transformed
homogeneous lattice to an oriented basis \(w,z_1\)
of determinant \(\Delta=4\kappa\lambda R^3\),
shorter vector first. Thus
\(\|w\|\le(4/3)^{1/4}\sqrt{\Delta}\).
For transformed affine representative \(z_e\), every
possible point \(z'\) has
\[
            \frac{\det(w,z'-z_e)}{\Delta}\in\mathbb Z.
\]
The range over (2) has width at most
\[
     \frac{5D\|w\|}{4\Delta}
      \le \frac58(4/3)^{1/4}
                \frac{2^k\lambda^{3/2}}{\sqrt{\kappa}R^{3/2}}
      <1,                                                    \tag{3}
\]
by \(a+b\ge2k/3\). Test the two interval endpoints
by rational arithmetic with one square root. For
example, their floors follow by integer comparisons
after isolating the radical and checking the sign
before squaring. Reject an interval with no integer.
For the unique integer \(h\), invert the coordinate
map on \(z_e+h z_1+n w\) with \(n\in\mathbb Z\).
The norm along this line is a quadratic with positive
leading coefficient. Check its discriminant by integer
square root and the two exact divisions, deduplicating
a repeated root. Verify (1), the original norm, signs,
chart and half-open slope endpoints. Keep the slot tag
and test \(\gcd(x,|q|)=1\) for the primitive output.
An extra point from the rectangle cannot pass the
final sector test twice.

All steps cost polynomial bit work in \(k\) per
sector and slot. One can use integer Gauss reduction
after clearing a common dyadic denominator. The
lattice and reduced basis are shared across slots.
The translations and the square-root centers of
(2) are slot dependent. This test pays for each,
including slots whose projected interval is empty.

## Most low lattices have no very short direction

For the lower bound use the Euclidean coordinates
\((p,\sqrt3 q)\). The homogeneous covolume is
\(\mathcal D=4\sqrt3 R^3\). Divide both coordinates
by \(\sqrt{\mathcal D}\) to get a lattice \(\Lambda\)
of covolume one. We show that for at least
\(3R/8\) odd residues the shortest nonzero vector
has length at least \(1/16\).

Indeed a shorter vector comes from a nonzero
\((u,v)\in\mathbb Z^2\) with
\[
  x_0u+3y_0v=0\bmod B,\qquad
  \frac{u^2+12v^2}{\sqrt3 R}<\frac1{256}.
\]
In particular \(|u|,|v|<J_0=2^{\lfloor b/2\rfloor-3}\),
also for odd \(b\), since \(3^{1/4}<\sqrt2\).
Put \(h=\min(\nu_2(u),\nu_2(v))\), with infinity
at zero. For \((l,m)=(u,v)/2^h\) and \(n=b-1-h\)
we have \(n\ge3\) and
\(L_0=lx_0+3my_0=0\bmod2^n\), so \(l,m\) are both odd.
For \(C=l^2+12m^2\) and \(Z=4mx_0-ly_0\) the
[line identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin.md)
gives
\[
       3Z^2=-C\bmod2^n,\qquad Cx_0=lL_0+3mZ .
\]
Here \(C\) is odd and \(Z=-l\bmod4\), allowing at
most two odd roots modulo \(2^n\). Hence there
are at most \(2^{h+2}\) residues \(x_0\bmod R\)
per pair. At each possible \(h\), the number of
ordered odd pairs is \((J_0/2^h)^2\), since
\(J_0/2^h\) is an even integer at least two.
The union over \(h\) costs less than
\(8J_0^2\le R/8\) residues out of the \(R/2\) odd
residues. The good lattices are the same at every
anchor and slot.

## What the projection lower bound charges

Fix a good residue and **one** label. The normalized
circle has radius
\[
               H=\sqrt{N_e/\mathcal D}.
\]
Use angle \(\theta\) in the signed right semicircle
\([-\pi/2,\pi/2]\). For a direction represented by a
primitive \(w\in\Lambda\), the line index on the circle is
\[
      f_w(\theta)=H\|w\|\cos(\theta-\psi_w)+c_w,               \tag{4}
\]
where \(\psi_w\) is a normal angle and the shift comes
from the affine coset. This follows by taking the
determinant against \(w\) in a unimodular basis.
All rational linear projections in lattice coordinates
with their actual level spacing have this form up
to sign and translation. Applying an invertible
linear transformation first, as in the upper bound,
preserves the line index by determinant cancellation.

A certificate covers a requested set of angles by
projected interval bands \(f_w(\theta)\in I\).
The angles inside a band may be clipped to any
subset, even a disconnected one. Charge one visit
for the band and one for every integer level in
\(I\) to be checked on its line. Overlaps in the
same direction can be merged, and clipped pieces
sharing one band need only pay once. If intervals
are split to skip levels, charge the resulting
bands. Let \(V\) be the total charge. This model
allows arbitrary adaptive choices of directions,
intervals and number of levels after the entire
label is known. It represents an explicit scan of
the bands and their lines. A simultaneous test of
many disjoint bands or an additional constraint
discarding many levels at once needs its own
analysis.

For angular measure \(W_0\) covered in this way,
\[
          \boxed{\displaystyle
             W_0\le 1/64+2^{11} H^{-2/3} V .}                \tag{5}
\]
This bound charges only the measure assigned to the
projection tests if a different method handles the
rest. In particular the full signed semicircle has
measure \(\pi\), since omitting the axes removes
only finitely many points.

### Proof of the covering estimate

Subdivide each band at its integer levels. A band
with \(n\) levels gives at most \(n+1\) bands of
width at most one, including endpoint cases. On the
closed semicircle the full inverse image of each
such band has at most two intervals by monotonicity
of cosine on either side of an extremum. Enlarge any
disconnected clips to these full inverse images.
It suffices to bound a union of at most \(2V\)
intervals, each having projection range at most one.

Put \(\alpha=2^{10}H^{-2/3}\). Short intervals of
length below \(\alpha\) cost at most \(2V\alpha\)
in angular measure. For longer intervals we bound
the union over **all possible** lattice directions.
If \(\alpha>\pi\) this union is empty. Otherwise let
\(s\ge\alpha\) be the interval length and \(l=\|w\|\).
There is a monotone cosine subinterval of length
at least \(s/2\). The change there is at least
\(1-\cos(s/2)\ge s^2/(2\pi^2)\) before scaling.
Consequently
\[
             l\le 2\pi^2/(Hs^2)<20/(H\alpha^2).
\]
At the interval midpoint \(\theta_0\), subtracting
the endpoint cosines gives
\[
   2Hl\,|\sin(\theta_0-\psi_w)|\sin(s/2)\le1 .
\]
Using \(\sin(s/2)\ge s/\pi\) and allowing a further
\(s/2\) change in the sine, every angle of the
interval satisfies
\[
      |\sin(\theta-\psi_w)|
        \le\frac{\pi/2+\pi^2}{Hls}<\frac{12}{Hl\alpha}.
\]
The measure of this set on a full circle is at most
\(80/(Hl\alpha)\), since \(4\arcsin z\le2\pi z\)
for \(0\le z\le1\), and the full measure also
satisfies the bound for larger \(z\).

The nonzero vectors of \(\Lambda\) of length at most
\(L\) number at most \(2304 L^2\). For \(L<1/16\)
there are none. Otherwise pack disjoint open disks
of radius \(1/32\) about the vectors in the disk of
radius \(L+1/32\), getting \((32L+1)^2\le2304L^2\).
Summing over the dyadic shells inside radius \(L\)
gives
\[
       \sum_{0<\|w\|\le L}\frac1{\|w\|}\le9216 L .
\]
Take \(L=20/(H\alpha^2)\). The union of all long
intervals therefore has measure at most
\[
       \frac{80\cdot9216\cdot20}{H^2\alpha^3}
          <\frac{2^{24}}{H^2\alpha^3}=\frac1{64}.
\]
This proves (5) with no restriction on the number
of times a direction is reused.

## Cost at the current dimensions

For full coverage, (5) gives
\(V>H^{2/3}/2^{10}>2^{2k/3-b-12}\) since
\(N_e>3X/4\). Even for a single slot, visiting
all low classes separately costs more than
\(2^{2k/3-14}\) band and line visits on summing
over just the good classes. Shared calculations
across different residues lie outside this sum.

For \(b\le2k/3\) the explicit upper algorithm takes
at most \(2^{2k/3+1}\) reductions and
\(2^{2k/3+25}\) slot projections for the whole cube,
with at most one line per projection. For example,
at \(b=k/2\), a supplied residue costs up to
\(2^{27682736}\) sectors with \(2^{24}\) slot tests
in each. The method avoids enumerating the individual
signed lifts but still costs exponentially many
sectors. No gain in the annual acquisition estimate
follows. This was a paper calculation with no
arithmetic runs or timings.
