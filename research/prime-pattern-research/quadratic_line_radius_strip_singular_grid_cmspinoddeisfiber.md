# Reuse of the same tangent module on a fixed grid

## Protocol · 2026-12-19

For the [two-index solver](quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint.md),
determine every low prefix with the same tangent on
one grid. Predict exactly eight at each \(l\ge3\) from
the square roots of one over the real quadratic
ring. Check the orientation effect and bound reuse
via a common reduced Gram triple. Test every admissible
low target at \(l=3,4,5\), including a direct comparison
of the tangent modules by Hermite normal form.
Count complete prefix fibers, sign pairs and distinct
targets. A varying count refutes the prediction.
This is a small exact enumeration, one low-priority
core. No production residues.

## Eight prefixes per tangent

Write \(m=2^l,\ \pi=\sqrt2,\ \epsilon=1+\pi\),
\(R=\mathbb Z[\pi]\), and use the
[relative trace convention](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md).
All low tuples on a fixed grid have the same
\(Q(r)=r\bar r\bmod m\), a unit at two. Thus they
are units modulo \(m\). The relative trace kernel
gives
\[
       \Lambda_r/m\mathcal O_E=\delta r (R/mR),
                    \qquad \delta=\sqrt{-3}.
\]
Consequently \(\Lambda_{r'}=\Lambda_r\) exactly
when \(r'=zr\bmod m\) for a real unit \(z\) modulo
\(m\). Equality of the low targets then requires
\(z^2=1\bmod m\), and this suffices. The action on
\(r\) is free.

With \(v_\pi(2)=2\), the two factors \(z\pm1\)
differ by an element of valuation two. If their
valuations sum to at least \(2l>4\), the smaller is
two and the larger at least \(2l-2\). Conversely
\(z=\pm1\bmod 2^{l-1}\) suffices. The two classes
are disjoint and each has four lifts in \(R/mR\).
This gives precisely eight, hence \(3m^2/16\)
distinct tangent modules on every target.

The sign quotient leaves four pairs per module.
For a shared choice of directions one can choose
opposite affine origins for \(r,-r\). Then both
give the same right-hand side and the linear
columns differ by a common sign. At most four
origin solves are required per module after this
identification. Other orientation symmetries can
relate distinct modules. Even allowing a further
factor of twelve for the entire orientation group
leaves at least \(2^{2l-6}\) modules for this
literal grouping. Apply the canonical orientation
to actual outputs. Simply cancelling opposite
tuples in the unnormalized count would lose them.

## How far do exact Gram matches extend?

Restrict to the checked direction sizes. For a
fixed ordered Gram triple \(A=Q(u),B_0=B(u,v),C=Q(v)\)
there are at most two determinant values
\(b=[u,v]/m\) by \(4AC-B_0^2=3m^2b^2\).
For fixed \(b\), the [integral multiplier argument](quadratic_line_radius_strip_singular_grid_cmspinoddeisbarrier.md)
gives fewer than \(2^{2500}\) ordered pairs \(u,v\)
realizing this data. Indeed any two pairs differ by a
common relative norm-one multiplier \(\mu\) with
\(\mu b\) integral and both complex absolute values
bounded by \(2^{619}\).

Each such pair allows at most \(2^{2472}\) tangent
modules by the [rotation calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisrotation.md).
Thus even a free solution for each **entire Gram
triple**, irrespective of all linear columns and
origins, covers fewer than \(2^{4976}\) checked
prefixes on a fixed grid. The fraction failing the
short-tangent bound on a uniform grid and prefix is
at most \(2^{-383}\). By Markov, except on at most
\(2^{-382}\) of grids, at least half of the prefixes
pass this geometric check. At \(l=49966882\) a scan
of every such triple on those grids still takes
more than \(2^{99928787}\) distinct triples before
further symmetry.

For the exact five real coefficients with determinant
sign fixed, the two linear entries determine \(w\)
once \(u,v\) are chosen. The trace pairing is
nondegenerate over the real field. Changing \(u,v\)
by \(\mu\) changes \(w\) by the same \(\mu\), so
\(Q(w)\) is fixed. Hence there is only one high
right-hand side on such a class of identical equations,
with fewer than \(2^{2500}\) possible prefixes.
Individual integrality, low-residue and orientation
checks can still differ. These are limits on literal
equality of data. Summation over varying Gram triples
or other equivalences remains open.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisfiber.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisfiber.py) compared the real multiplier
orbits with row Hermite forms of the independent
linear congruence bases. Across 4, 8 and 16 low
targets it checked 384, 3,072 and 24,576 prefixes.
There were 48, 384 and 3,072 fibers respectively,
each containing four sign pairs. One low-priority
run used **.41 M4 CPU seconds**, .49 wall, peak RSS
36,290,560 bytes.
