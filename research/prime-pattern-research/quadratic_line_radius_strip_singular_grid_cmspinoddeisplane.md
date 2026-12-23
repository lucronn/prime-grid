# When the two signed-shell conics coincide

## Protocol · 2026-12-19

On the [eleven-column lift](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
allow a two-dimensional rational space for the first four
coordinates. Classify the planes on which the height and
signed address have proportional quadratic parts. For
a fixed slot, test whether a common conic can contain a
genuine prime. Treat the case of an affine slot separately.
Charge the entire projected row and all signed positions.
Seek a direct low-residue bound on the occurrence of
either exceptional plane, including the doubled gap.

Independently check the classification by polynomial
values and rational minors on the nonzero direction
vectors in \(\{-1,0,1\}^4\) and then \(\{0,1,2\}^4\).
Test translations by zero, each coordinate vector and
the two directions. On every eligible low tuple modulo
eight and sixteen, construct tangent pairs of both
exceptional types and compute their index by the gcd
of the six integer minors. Check the index divisibility
and a prime example by direct substitution. Use one
local core with tiny integers and no production powers.

## What a rank-two projection buys

For a given low prefix take the rounded solution and
the early kernel rows of the [eleven-column construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md).
The weighted distance from the rounded solution to any
true lift is below \(128L^2\). Its last nonzero basis
coefficient therefore occurs no later than the cutoff
\(j_0\) there. Work on the affine space obtained by
adding the rational span of those rows to the rounded
solution. The hypotheses on the initial reduced basis,
size bounds and weighted reduction in that construction
are required here as well.

Suppose projection to the first four coordinates has
rational rank two. The map from those coordinates to
\(\gamma\) is affine and injective over \(\mathbb Q\).
Its image is a rational affine plane. Include the slot
\(i\) in the projection.

* If the rank stays two, \(i\) is an affine function on
  the plane. The height and signed address intersect
  in at most **four points for the whole row**, outside
  the exceptional planes bounded below.
* If the rank becomes three, the slot is free in this
  relaxation. There are at most four points **per slot**
  outside those planes. If the two equations share a
  conic at a fixed slot, the slot has a large common
  divisor of its height and signed coordinate. It
  cannot contain a prime at the indicated precisions.

In both cases check the original lattice membership,
the signed slot, integrality, all norm and real conditions
and the initial congruences on each proposed point.
A projection of rank greater than two on the first
four coordinates requires another argument.

### The two exceptional directions

Write \(F=\mathbb Q(\sqrt2),\ E=F(\sqrt{-3})\),
\(\pi=\sqrt2,\ \delta=\sqrt{-3}=1+2\omega,\ \epsilon=1+\pi\).
With bar fixing \(F\), use
\[
 Q(z)=z\bar z=\epsilon(x(z)+\pi y(z)),\qquad
 B(a,b)=a\bar b+\bar a b,\qquad
 [a,b]=(a\bar b-\bar a b)/\delta .
\]
The rational height \(y\) is positive definite by its
[two binary norm formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md).
On a plane \(w+V,\ V=\mathbb Q u+\mathbb Q v\) with
\(u,v\) independent, consider
\[
       y(\gamma)=y_*,\qquad
       x(\gamma)=x_0+(T/q)i(\gamma).
\]
The slot function can be constant or affine.
After centering the first equation on the plane it
is an ellipse, a point or the empty real set. The
last two cases require at most the unique center
check. A nonempty genuine ellipse has a nonsingular
projective conic, irreducible even over the algebraic
closure. A degree-at-most-two equation sharing its
component must be proportional to it, allowing the
zero polynomial. Otherwise Bézout gives at most four
isolated points. In particular a shared component
requires a rational \(\rho\) with
\[
                     x|_V=\rho\, y|_V.                      \tag{1}
\]

The directions satisfying (1) are precisely
\[
       V=uK_0,\qquad K_0=\mathbb Q(\sqrt{-3})
                          \quad\text{or}\quad
                          \mathbb Q(\sqrt{-6}).
\]
Indeed \(Q(u),Q(v),B(u,v)\) all lie on the same
rational line in \(F\). For \(t=v/u=a+b\delta\),
\(a,b\in F\), both \(t+\bar t\) and \(t\bar t\) are
rational. Thus \(a\in\mathbb Q\) and \(b^2\in\mathbb Q\)
with \(b\ne0\). Squaring in \(1,\pi\) shows that \(b\)
is rational or \(\pi\) times a rational. This proves the
claim, including the converse since the relative norm
on either \(K_0\) is rational.

For a **fixed slot** \(x_*=x_0+(T/q)i\), proportionality
of the linear terms also gives \(s_0+\bar s_0\in\mathbb Q\)
and \(s_0\bar t+\bar s_0 t\in\mathbb Q\), where \(s_0=w/u\).
Writing \(s_0=c+d\delta\) yields \(c,bd\in\mathbb Q\), so
\(s_0\in K_0\). The whole plane therefore passes through
zero. Conversely a plane \(uK_0\) through zero gives
a shared conic exactly at \(x_*=\rho y_*\). This selects
at most one signed slot and excludes all others. With
proportional leading parts on a plane missing zero,
subtract \(\rho\) times the height equation. A nonconstant
linear equation remains at every fixed slot, so at most
two points survive there.

For an **affine slot** the leading classification still
holds. The full criterion is the equality of affine
functions on \(w+V\)
\[
        (T/q)i(\gamma)=x(\gamma)-\rho y(\gamma)
                                  +\rho y_*-x_0 .
\]
The slot's linear term can cancel that of a translated
plane. The argument forcing \(w\in V\) applies only to
a fixed slot.

### Can a shared conic contain a prime?

Abstractly yes. The tuple \((-1,0,0,1)\) has
\(x=1,\ y=2,\ 2y^2-x^2=7\). For this tuple \(\gamma\),
either plane \(\gamma K_0\) contains it and satisfies
the required proportionality. The projected **short
directions** impose a further restriction.

Let \(K=166490646,\ d=111490646,\ T=2^K,\ m=2^l,\ q=2^s\),
\(P=(K-3l)/2+500,\ L=2^P\), and set
\[
                        R=2^{P+400}\sqrt m.
\]
Write \(b_0\) for the integral real determinant quotient
in the eleven-column lift.
Its two coefficients in \(1,\epsilon\) have magnitude
at most \(2^{617}\). Each early reduced kernel row has
weighted length below \(2^{12}L^2\) by the same size
and successive-length inequalities. Its first four
coordinates, before weighting, produce a physical
direction
\[
                     (m/b_0)U,\quad U\in\Lambda_r,\qquad
                     \|U\|_\infty<R ,
\]
where \(\Lambda_r=\{z:B(r,z)=0\bmod m\}\). Here \(U\)
is the linear combination of the two chosen tangent
vectors by the two real entries of that row. They have
respective coefficient bounds \(2^{307}\sqrt m\) and
\(2^{12}L\). The two directions used to span the projected
plane come from two such rows. The element \(m/b_0\)
is common to both.

Let \(\sigma\) be conjugation on \(F\). A nonzero
integral vector in the same rational direction is
\(v_0=\sigma(b_0)U\), obtained by multiplying by the
rational scalar \(N_{F/\mathbb Q}(b_0)/m\). Conjugation
in \(1,\epsilon\) costs a factor at most three and
multiplication costs at most four in coefficient sup
norm. Consequently
\[
       \|v_0\|_\infty<2^{P+1022}\sqrt m,\qquad
       y(v_0)\le6\|v_0\|_\infty^2<2^{K-2l+3047}.
\]
On a shared fixed-slot conic \(x(v_0)/y(v_0)=x_*/y_*\).
Reducing the latter fraction and using integrality
shows that \(y_*/\gcd(x_*,y_*)\) divides \(y(v_0)\).
Since \(y_*\ge T/4\), necessarily
\[
                   \gcd(x_*,y_*)>2^{2l-3049}.                \tag{2}
\]
Its square divides the absolute norm. Thus even a
squarefree norm is impossible here.

For the original parity query, one can charge the
event of omitting any such fixed slot directly. Put
\(G=2^{2l-3050}\), at either precision below. A common
divisor \(a\ge G\) is odd since \(x_*\) is odd.
Among the \(T/4\) allowed centers at most \(T/a\) are
multiples of \(a\). Conditional on \(y_*\), the origin
varies by an odd-modulus unit step \(2^d\) over
\(2^{55000000-s}\) consecutive choices. Thus a given
slot is divisible by \(a\) with probability at most
\(1/a+2^{s-55000000}\). Sum over \(G\le a\le T\)
and at most \(4q+1\) signed slots to get the per-draw
upper
\[
   4(4q+1)\left(\frac1{G-1}+(1+\log T)2^{s-55000000}\right).
\]
Across 4,096 draws with \(q=2^s\le2^{24}\) this is
below \(2^{-54999900}\). Alternatively the next bound
covers all proportional leading parts at once.

## Rare tangent planes, even with a varying slot

If (1) holds, two rationally independent integral
directions \(U,V\in\Lambda_r\) of sup norm below \(R\)
span a plane \(W=uK_0\), since multiplication by
\(b_0/m\) preserves this classification. Work in the
ordinary Euclidean metric of the four integral
coordinates. Let \(M=W\cap\mathbb Z^4\) have basis
\(e,f\). The pair \(U,V\) spans a sublattice of
index \(I\) in \(M\). We prove
\[
                   m/4\mid I,\qquad
                  \operatorname{covol}(M)\le16R^2/m.         \tag{3}
\]

By tangency and the unit property of \(r\), the
directions divided by \(r\) have trace zero modulo
\(m\), hence are \(\delta\) times real elements there.
This gives \(m\mid[U,V]=\pm I[e,f]\). Since \(M\) is
saturated, \(e\) is not divisible by two in the
ambient integer lattice. At the unique prime above
two in this ring, \(\pi^2=2\) and the polynomial of
\(\omega\) remains irreducible over the residue field.
Thus \(e\) has \(\pi\)-valuation zero or one and
\(Q(e)\) has valuation zero or two. For the first
field \(K_0\), \(\omega e\in M\) and
\([e,\omega e]=\pm Q(e)\). For the second,
\(\pi\delta e\in M\) and
\([e,\pi\delta e]=\pm2\pi Q(e)\). Each displayed
determinant is a nonzero integer multiple of \([e,f]\).
In either case its \(\pi\)-valuation is at most five.
Therefore the largest ordinary power of two dividing
\([e,f]\) is at most four. This proves the index
claim. The parallelogram on \(U,V\) has area at most
\(4R^2\), proving the covolume claim.

Let \(\lambda\) denote the Euclidean shortest nonzero
length of \(M\). The disk form of Minkowski's convex
body theorem gives \(\lambda^2\le2\operatorname{covol}(M)\).
For a dyadic bin \(A\le\lambda<2A,\ A\ge1\), there are
at most \(2(4A+1)^4<2^{11}A^4\) possible planes. One
shortest vector and the choice of \(K_0\) determine
the entire plane.

For a fixed plane and minimum ordinary valuation \(j\)
of \(U\), the vector \(U/2^j\in M\) lies in a disk of
radius \(2R/2^j\). If nonempty for nonzero vectors,
that radius is at least \(A\). Disks of radius \(A/2\)
about the points have disjoint interiors. The count
is at most \(36R^2 2^{-2j}/A^2<2^6 R^2 2^{-2j}/A^2\).
For each such \(U\), the [fixed-direction tangent
bound](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
on the uniform low space of \(3m^3/4\) tuples gives
\[
      \Pr(U\in\Lambda_r)\le(64/3)2^{-2(l-j-1)}
                                <2^7 2^{-2l+2j}.
\]
Here \(\log_2 R<l-3\) at both precisions. Use fewer
than \(2^{26}\) valuations and
\(\sum A^2\le(4/3)\cdot32R^2/m<2^6R^2/m\) from (3).
Multiplying the estimates gives the complete low
fraction
\[
        \boxed{\displaystyle
               \Pr(\text{exceptional plane})<
                   2^{56}R^4/m^3=2^{4P-l+1656}.}              \tag{4}
\]

| Gap \(K/3-l\) | \(l\) | \(P\) | \(\log_2 R\) | Exponent in (4) |
|---:|---:|---:|---:|---:|
| 2,819,000 | 52,677,882 | 4,229,000 | 30,568,341 | −35,760,226 |
| 5,638,000 | 49,858,882 | 8,457,500 | 33,387,341 | −16,027,226 |

The low event uses \(r\) alone and quantifies over
all such directions. For actual tuple mass add the
[absolute low-residue error](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
\(2^{-7499978}\) once, then multiply by \(17q\) for
the expected number of oriented tuples per draw and
by 4,096 draws. The additional probability of missing
any actual tuple by setting aside these planes is
below \(2^{-7499936}\). This assumes the initial
geometric bounds pass. Their own exceptions are
charged separately as in the [one-trace estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace.md).
The estimate concerns degeneracy only. At the
doubled gap the frequency of ranks above two still
requires separate control.

## Pricing a plane and independent small checks

With an affine slot, one conic intersection suffices
on the nonexceptional rank-two plane. With a free
slot, the positive shell has at most
\(\lceil2\sqrt2 q\rceil\) consecutive indices, at
most two of every three retained. At \(s=16\) these
counts are 185,364 and 123,576. Thus a literal scan
can require 123,576 intersections with up to 494,304
candidate validations per plane. Even giving one
such plane the entire [6,272–7,076 second budget](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
would allow only 50.75–57.26 ms per retained slot
at that count. Selection, reduction, other
prefixes and validation also consume that budget.
No production running time or rank distribution
follows from (4).

For independent checks, enumerate unordered rationally
independent nonzero direction pairs \(u,v\) in each
of the prescribed boxes. Compare the zero determinants
of \((x,y)(u)\) against \((x,y)(v)\) and
\((x,y)(u+v)\) with vanishing of all three-row minors
for the columns \(u,\omega u,v\) or \(u,\pi\delta u,v\).
For the seven translations \(w\) compare membership
in \(\mathbb Q u+\mathbb Q v\) by minors with vanishing
of \(x-\rho y\) on \(w+\{0,u,v,2u,2v,u+v\}\).

| Box | Independent pairs | First field | Second field | Translations | Shared at the matching slot |
|---|---:|---:|---:|---:|---:|
| \(\{-1,0,1\}^4\) | 3,120 | 144 | 16 | 1,120 | 576 |
| \(\{0,1,2\}^4\) | 3,145 | 109 | 35 | 1,008 | 550 |

Independently enumerate \(r\in[0,m)^4\) satisfying
\(x(r)=1\bmod4\) and \(2y(r)^2-x(r)^2=-1\bmod2m\)
at \(m=8,16\). Use \(U=\delta r\), with \(V=m\omega U\)
and then \(V=(m/2)\pi\delta U\). Check tangency by
the two norm differences at \(r\) and the index by
the gcd of the six two-row minors of \(U,V\). This
checked 768 and 6,144 pairs, respectively. All index,
classification, translation and prime example tests
passed. A local low-priority Python scalar replay used
**.09 M4 CPU seconds**, .11 wall and peak RSS
16,449,536 bytes. No production powers, model fit,
accelerator or cloud run.
