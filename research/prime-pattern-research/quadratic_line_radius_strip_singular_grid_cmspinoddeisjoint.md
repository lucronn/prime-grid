# One quadratic over the real field for all addresses and heights

## Protocol · 2026-12-19

Test a gap of 5,530,000 below \(K/3\) with one
[grid reduction](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
per low prefix. In the ten scalar coordinates before
the two index columns, use the [mean dual count](quadratic_line_radius_strip_singular_grid_cmspinoddeisrotation.md)
at the enlarged scale \(P'=P+30000\). Predict that
a short vector with both index changes zero forces
many dual points on a six-dimensional section.
Use the [absolute norm transfer](quadratic_line_radius_strip_singular_grid_cmspinoddeiscompletion.md)
on the exceptional pairs. Require loss of any
actual tuple below \(2^{-339}\) over 4,096 grids.

For the other short rows combine the two index
changes into one element of \(\mathbb Q(\sqrt2)\).
Test whether their five real entries must then
be proportional to this element, giving at most
two possible tuples over the whole grid. Require an
exact test of this property before use. Count all
prefixes, reductions, elimination, roots and validation.

Check field roots against explicitly generated square
and nonsquare values. Use two independent index changes
and both linear positions on synthetic lines with two
known points. Include repeated roots and a broken
proportionality control. Require every expected point
and reject a spurious point or exclusion. Check scaled
inputs of both signs at \(K=384,768,1152\) with seed
33106. For each sign use \((s,b)=(3,1),(14,3)\).
Try both the nearest even scaled gap and four bits
less, charging any unresolved case. Compare a toggled
high address with the same origin and kernel, and
require the correct point whenever the certificate
passes. These are small finite algebra controls. Avoid
accelerators, production powers and candidate tests.

### Additional control after the first replay

The initial scaled controls retained zero or ten rows.
Test nontrivial two-row recovery on actual grid equations
by exhaustive independent enumeration at \(K=7,d=4,l=2\),
\(s=3,b=1\). Use two tuples in a common prefix and
different positions. Their difference is a homogeneous
row. Construct a second such row using a multiple of
\(\epsilon\) to keep the index coefficients integral.
Translate the base by a linear combination of the two.
Require exactly the original two linear answers for
one pair per qualifying prefix. Include fixed-position
pairs as negative controls for the proportionality
test. These rows are imposed to test the solver and
may exceed the short-row threshold.

## Result

For \(K=166490646,\ d=111490646\), take
\[
 c=5530000,\quad l=K/3-c=49966882,\quad m=2^l,\quad
 P=3c/2+500=8295500,\quad L=2^P .
\]
Use the [grid law](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
with \(q=2^s,\ B=2^b,\ s+b\le24\) and the stated
admissible grid parameters, also allowing a single
height by taking the earlier one-index construction.
The following test either certifies a whole low prefix,
with **at most two possible lifts over the entire grid**,
or reports unresolved. The probability that any actual
tuple on 4,096 draws lacks this certificate is below
\(2^{-339}\). The probability of failure on a uniform
feasible low pair is also below \(2^{-339}\).
Both bounds are unconditional. The test uses the full
high right-hand side. Its cost is per prefix.

The new count is \(3m^2/2>2^{99933764}\) prefixes per
grid, a factor \(2^{5422000}\) smaller than at the
[old one-trace precision](quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace.md).
Even at one operation per class and \(10^{15}\)
operations per second, the time would exceed
\(2^{99933714}\) seconds **per grid**. This proof
does not yet address contracting the answers across
prefixes.

## Why a short zero-index direction is unlikely

Use the ten scalar columns for the five real entries
\((z,t,p,h,f)\) before adding grid indices. They form
a homogeneous kernel of rank eight over the integers.
Use the physical metric with weight \(L\) on the first
four scalar entries and one on the remaining six.
For analysis only, let \(P'=P+30000,\ L'=2^{P'}\),
and normalize the same integer kernel by multiplying
the two groups by \(1/L'\) and \(1/{L'}^2\).
Let the normalized lattice be \(\mathcal J\) with
covolume \(D_*\). Put \(d_0=2l-12P'=27764\).
Outside the three low removals in the
[dual-count appendix](quadratic_line_radius_strip_singular_grid_cmspinoddeisrotation.md), we have
\[
 \begin{aligned}
    D_* &\ge 2^{d_0-4100},\\
    \mathbb E\#\{z\in\mathcal J^*:\|z\|\le1\}
                         &\le 2^{d_0+50000}.
 \end{aligned}                                                   \tag{1}
\]
The first inequality follows from the fixed-slot
[degree-two pivot](quadratic_line_radius_strip_singular_grid_cmspinoddeisvolume.md).
Indeed the \(z^2\) minor contributes at least
\(2^{-1241}m^2{L'}^4\) to the scaled row volume,
the integer index is at most \(2^{2474}\), and the
product of all input scales is \({L'}^{16}\).
Only the two input weights have changed. The second
bound averages over uniform feasible low pairs with
the count set to zero on the removed sets. In
particular it counts distinct projected dual points,
including zero, regardless of the high target.

Suppose a nonzero zero-index row has physical length
at most \(2^{70} L^2\). Its normalized image \(v\)
has length at most \(2^{-29930}\). Multiplication by
\(\epsilon=1+\sqrt2\) preserves the kernel and has
operator norm \(1+\sqrt2\) on each of the five pairs.
The two normalized vectors \(v,\epsilon v\) are
real-linearly independent. The rational vector \(v\)
cannot have an irrational eigenvalue for this rational
matrix. Intersect their real span with \(\mathcal J\)
to obtain a primitive plane lattice of area
\[
                       A_*<2^{-59858}.
\]

Its annihilator in \(\mathcal J^*\) has rank six and
covolume \(A_*/D_*\) in its own span. Extend a basis
of the primitive plane to one of the full lattice and
project the six other vectors off the plane. They
generate a lattice of covolume \(D_*/A_*\), and
its dual is precisely the annihilator. Average the
number of lattice points in a translated radius-half
six-ball over a fundamental cell. The average is the
volume divided by this covolume of the annihilator.
Subtract one point of a maximizing translate. All
resulting differences lie in the unit ball, so the
dual count including zero is at least
\[
       \frac{\pi^3}{384}\frac{D_*}{A_*}
             >2^{-4+d_0-4100+59858}=2^{83518}.
\]
Markov's inequality and (1) bound the additional
uniform low-pair fraction by \(2^{-5754}\).

For actual tuples the [completion bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiscompletion.md)
applies at this gap with \(d-2l=11556882\) and cube
side \(2^{8294680}\). Its relative error is below
\(2^{-1770201}\), so the additional probability over
4,096 grids is below \(2^{-5703}\). The three excluded
low-tuple fractions are at most \(2^{-383},2^{-3498}\)
and \(2^{-2278}\). Add the [absolute low error](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
once and multiply by \(17qB\cdot4096\) to transfer
these three events. Their combined debit is below
\(2^{-340}\), giving the asserted bounds. This uses
the column basis chosen from the low data, with all
choices independent of the higher target digits.

## Combining both indices over the real field

Use \(R=\mathbb Z[\epsilon], F=\mathbb Q(\sqrt2)\).
Append the two index columns for \(i,j\) with physical
weights \(L^2/(2q),L^2/B\) respectively. Reduce the
integer kernel in these weights. Use the same checks
and high-coordinate rounding as for the grid. Retain
all rows through the last orthogonal spacing at most
\(128L^2\), or the smaller cutoff of twice a valid
true radius as in the [projection test](quadratic_line_radius_strip_singular_grid_cmspinoddeisproject.md).
All actual lifts differ from the rounded answer only
through these rows. The conservative cutoff gives
each retained row length below \(2^{12}L^2\)
by the checked adjacent squared spacing inequalities
and size reduction in rank at most ten.

In a retained row write \(X\in R^5\) for the five
entries and
\[
                  \theta=4B i+3q\sqrt2\, j\in R .
\]
The address and height columns in the real equation
are together a common nonzero multiple of \(\theta\),
since \(1+\epsilon=\epsilon\sqrt2\). Thus for two
retained rows \(v,w\) the vector
\[
                 \theta_w X_v-\theta_v X_w                     \tag{2}
\]
lies in the ten-column zero-index kernel. The index
changes satisfy \(|i|\le2^{13}q,\ |j|\le2^{12}B\).
In \(1,\epsilon\) the sup norm of \(\theta\) is below
\(2^{16}qB\le 2^{40}\). Multiplication costs at most
four times the product of coefficient sup norms.
Hence (2) has physical length at most
\(\sqrt{10}\cdot2\cdot4\cdot2^{40}2^{12}L^2<2^{70}L^2\).
Outside the exceptional event (2) vanishes exactly.
A retained row with \(\theta=0\) would already be a
short zero-index row, since the two index changes
are rational integers.

**The test checks proportionality directly.** If the
retained rows fix the linear entries, use the rounded
ones. Otherwise choose a row with a moving linear
entry and require its \(\theta\ne0\). Check (2) on
every other retained row against this row. A failed
check leaves the prefix unresolved. When they pass,
the true five entries lie on
\[
                    X=X_0+\lambda X_v,\qquad \lambda\in F,
\]
where \(X_0\) is the rounded answer. In the first
moving coordinate, say \(z\), enforce \(p=z^2\).
Writing subscripts for the base and direction gives
\[
  z_v^2\lambda^2+(2z_0 z_v-p_v)\lambda+z_0^2-p_0=0 .
\]
This is a genuine quadratic. If \(t\) moves instead,
use \(f=t^2\). There are at most two points even if
the two rational index directions are independent.
This avoids a loop over either the heights or the
signed indices.

The discriminant belongs to \(R\). A square root in
\(F\) belongs to \(R\) by integral closure. For
\(a+b\sqrt2=(u+v\sqrt2)^2\), compute the possible
values \(u^2=(a\pm\sqrt{a^2-2b^2})/2\) and
\(v^2=(a\mp\sqrt{a^2-2b^2})/4\), then check signs
by squaring. Use exact division with the conjugate
of the leading coefficient, require integral entries
and verify all three products. Reconstruct the tuple
and check the original relative coordinates, actual
grid indices, low residue, interval, progression and
selector. Apply the canonical orientation when
emitting the integer contribution. A failed recovery
after proportionality certifies emptiness. The proof
bounds how often a true prefix can be unresolved. It
does not label any individual unresolved prefix.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint.py) checked squares and roots on
81 small ring elements, 48 two-point lines and two
repeated-root lines. All 50 altered directions failed
the proportionality test. Exhaustive small-grid
enumeration gave 4,068 legal oriented tuples on
384 prefixes. Using one pair per available type in
each prefix, 372 changed-height and 384 changed-address
pairs gave both answers. All 384 same-position controls
were unresolved. These were imposed homogeneous rows,
not a frequency sample of the reduction.

For the scaled controls use the exact support from
\(T-1\) and the true squared radius from the coordinate
bounds, allowing for both indices. At widths 384,
768 and 1,152, the nearest scaled gaps 12, 26 and 38
gave ten retained rows and **zero of twelve certified**.
Four bits closer to \(K/3\), all twelve had zero
retained rows. The solver certified and recovered all
twelve and certified all twelve altered addresses empty.
The toggle shares the kernel because it changes only
the high right-hand side. These controls expose the
finite-size transition. They do not verify an
asymptotic frequency through extrapolation. The
production statement uses (1), its finite constants,
and the separate counting and transfer arguments.
The two runs took **1.42 M4 CPU seconds**, 1.53 summed
wall, peak RSS 35,094,528 bytes. No production powers,
accelerator or cloud work.
