# Recovering more than one possible set of linear coordinates

## Protocol · 2026-12-19

Return to the [full signed test](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
at the [last scaled gaps](quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace.md).
Instead of stopping at the first possible ambiguity,
retain the exact affine span of all short differences.
Record both the number of rows and the rational rank of
their projection onto the four linear entries. Try the
improved cutoff from the distance between a true lift
and the already rounded answer. Use the known bound on
a true solution at each descending step. Check every
admissible true point against the retained space.

Predict a direct two-root test at rank one. At larger
rank try the exact identities \(p=z^2,\ h=zt,\ f=t^2\)
on this space and the two original high equations.
Require all possible integral points to survive. Measure
recall of planted tuples, certified emptiness on the
high-bit toggles, unresolved prefixes and how much work
is shared between all slots. Compare a fixed-slot control.
Require a certificate before declaring a prefix empty.

Use the twelve previous signed plants (seed 32419),
at the old and doubled gaps and at the intervening
even gaps. Compare fresh widths and a rotated seed
after the first pilot. Independently enumerate all
exact points at small heights. Include a short address
control with ambiguous last coordinates. Reject any
identity at one discrepancy. Treat ranks and counts
at these sizes as finite arithmetic checks. Give no
production probability credit without a finite bound
on the exceptional event. Use one local low-priority
core and no large powers or target search.

### Pilot and frozen follow-up

The first pilot used all 104 width, gap and signed-plant
combinations above with the existing geometric bound.
The projected rank at squared cutoff \(32L^4\) was zero or
four in every case. At all doubled gaps the full nine rows
survived. To test the transition, tighten the size with
the exact height ellipsoid, condition on the orthogonal
residual and use at most 32 visited nodes per right-hand
side. Descend until the projected rank is at most one or
there are just two free rows. Intersect their six product
equations with the height. Return unresolved if the budget
expires or a component cannot be isolated. Charge every
attempt and make no exclusions on unresolved cases.

Use fresh widths 480 and 960 with seed 33101, the same
four signed plants per width, and eight independent
uniform feasible prefixes per width at the doubled gap
with seed 33102. Compare fixing the true slot, a
privileged control, at every doubled gap. On the first
eight legal prefixes at each of the two tiny widths of
the column replay, allow 32 nodes first. Check all
points against a direct enumeration and use a larger
budget only as a separately charged arithmetic check.
Use the inclusive even gap range, \(s=2\) for the
large controls. A test hit is an exact tuple, with
unknown primality.

## Certified branching

For a true weighted vector of length at most \(R\), the
last nonzero basis coefficient of its difference from
the nearest-plane answer has Gram–Schmidt spacing at
most \(2R\). At this last difference the two paths
have identical higher coefficients and the true path
pays at least half the spacing. Thus retaining all
rows through the last such spacing suffices. In the
original metric the four linear entries are at most
\(L/2\), six products at most \(L^2\), and the signed
index at most \(2q\). This gives \(R^2\le8L^4\).
In the integer implementation multiply lengths by \(2q\).

For the geometric tests a linear coordinate is
\(f(\gamma-w)/m^2\) for a determinant form
\(f=(a,b,c,d)\). Its absolute upper is
\[
 \left\lfloor\frac{|f(w)|+
  \sqrt{4y(a^2+ab+b^2+c^2+cd+d^2)/3}}{m^2}\right\rfloor
\]
by inverting the height form. Take \(L\) twice the
largest upper, with minimum one. Real multiplication
in the basis \(1,\epsilon\) has nonnegative structure
constants. Evaluate the products on these four bounds
and sum all squared weighted bounds for a new \(R^2\).
The partial search subtracts the perpendicular residual
and the energy of all forced higher coefficients.
At each remaining level the next integer must lie
within the remaining radius divided by the orthogonal
spacing of its rational center. Integer square roots
give the exact interval. Every branch outside that
interval is impossible. Charge a node before exploring,
and return unresolved on exhausted budget or if the
interval already requires too many child nodes.

Rank zero fixes the four linear entries. At projected
rank one divide a nonzero projected row by its integer
content. Every possible integer change is an integer
multiple of this primitive direction. Substitute in
the positive definite height equation, giving at most
two integer roots. If exactly two rows remain and
their projections are independent, write the full
tuple as the current value plus these rows times
integers \(s,t\). Form the height and all six scalar
product residuals by exact interpolation. The height,
after clearing denominators, has the form
\(a t^2+b(s)t+c(s)\), with \(a>0\). Subtract a
multiple of it to eliminate the quadratic term of a
second residual, leaving \(u(s)t+v(s)\). Every common
solution has
\[
             a v^2-bvu+c u^2=0 .
\]
This has degree at most four. Always try the height
itself again at each integer root, including \(u=0\),
then verify all products. At least one eliminant is
nonzero. Otherwise the height, irreducible over the
rationals by its positive definite binary leading
form, divides every residual. But in either real
embedding a moving coordinate has square of rank
one in its quadratic part, incompatible with a
nonzero multiple of the rank-two height. This uses
the full product rows. The [separate conic argument](quadratic_line_radius_strip_singular_grid_cmspinoddeisplane.md)
covers a plane obtained by projection alone.

Reconstruct the actual tuple, then verify the signed
progression, selector, low tuple, height and address.
For the known-slot control also check the exact slot.
Each address toggle shares the elimination and reduced
basis with the original. No other prefixes share a
reduction here. The [fixed-radius obstruction](quadratic_line_radius_strip_singular_grid_cmspinoddeisbarrier.md)
and [rotation count](quadratic_line_radius_strip_singular_grid_cmspinoddeisrotation.md)
explain why a small projected rank is difficult at
the doubled gap.

## Measurements

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisproject.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisproject.py) first reproduced the pilot.
Of 104 tests, 57 had no retained rows at the old
cutoff and 70 at the tightened cutoff. The remaining
47 had 8 or 9 rows originally, and the remaining 34
had 6 or 9 after tightening, all of projected rank
four. The support bound and bounded branching gave
the following verified counts.

| Seed | Plants across gaps | Certified originals | Certified empty toggles | Nodes on both | Plane tests | Doubled gap certified |
|---|---:|---:|---:|---:|---:|---:|
| 32419 | 104 | 83 | 83 | 1,119 | 298 | 0/12 |
| 33101 | 56 | 48 | 48 | 589 | 178 | 0/8 |

There were 80 and 45 immediate zero-row certificates
on originals with the local radius. The 20 known-slot
doubled-gap controls failed even with the extra input.
Their 383 nodes included 159 plane tests. All 16 fresh
uniform doubled-gap prefixes remained unresolved in
503 nodes with 163 plane tests. The counts across gaps
reuse plants, so they are arithmetic checks with strong
dependence. They give no empirical prime enrichment.

Independent enumeration found 72 and 1,008 legal
points at the tiny heights. On eight prefixes each,
32 nodes sufficed for two and zero prefixes respectively.
At 4,096 nodes the first height gave eight complete
answers containing ten points, the second seven
complete answers containing 34 points. One case
remained unresolved. The first run had required every
4,096-node case to finish and failed that assertion.
The replay counts that budget failure and verifies
every reported point and every complete set against
enumeration. All tests checked the retained span of
every known witness. The pilot, incomplete run and
replay took **8.24 M4 CPU seconds**, 8.38 summed wall
and peak RSS 36,765,696 bytes.
