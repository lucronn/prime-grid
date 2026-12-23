# Cubic constraints on one signed row

## Protocol · 2026-12-19

The [short-row projection](quadratic_line_radius_strip_singular_grid_cmspinoddeisproject.md)
failed at every doubled gap, even given the slot.
Use three real equations, the full high equation and
its products by \(z,t\). Keep the slot \(i\) in the
equation and include \(iz,it\). Relax all the real
monomials through degree three independently except
the rational slot, which has weight two in the degree
count. The last two equations use the target on their
left side, so a changed address requires a new reduction.
Check the [weighted volume](quadratic_line_radius_strip_singular_grid_cmspinoddeisvolume.md)
prediction near \(l/P=14/3\) and the fixed-slot
prediction near \(l/P=4\), \(P=(K-3l)/2\) before
the geometric margin. Reject a volume-only argument
for correctness. Require exact rank, integer consistency,
basis checks, height bounds and the earliest-row
certificate on the first four scalar entries.

First use the initial positive and initial negative
plants at \(K=384,768\) of the seed 32419 replay,
then the first positive at 1,536. Test only the
doubled gaps where all the quadratic controls failed.
Charge the known-slot comparison separately. If
successful, compare fresh signed plants with a distinct
seed 33103 and a toggled address at \(K=576,1152\),
including a larger gap near \(K/24\) to test for
breakdown. Compare one budgeted quadratic attempt
on each original fresh plant. Require every actual
point in the certified cases and no false exclusion
anywhere. Count full signed queries, never assign
a primality label. Limit to a single low priority
core and avoid production powers.

## Equations and certificate

Write the [high equation](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
as \(Q=A z^2+B zt+C t^2+D z+E t-Gi-R=0\).
Stack \(Q,zQ,tQ\). The real entries in order are
\[
 z,t,z^2,zt,t^2,z^3,z^2t,zt^2,t^3,
 \qquad i,\qquad iz,it ,
\]
where \(i\) has only one scalar entry. The three
right-hand sides are \(R,0,0\). In the second and
third equations the linear terms include \(-Rz,-Rt\).
Changing the address therefore changes the matrix.
At fixed \(i\) move \(Gi\) into \(R\) before stacking,
and omit all three index terms. The scalar sizes
are 23 and 18, with rank six and kernel ranks 17
and 12 respectively. The repeated \(A\) pivot on
\(z^2,z^3,z^2t\) proves row independence over the
real field, with two rational rows per field equation.

Use the [height support bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeisproject.md)
and their \(L\). For monomial \(z^a t^b i^j\)
multiply by \(L^{3-a-b}(2q)^{1-j}\).
Evaluate the absolute coordinate upper with the same
products on the support bounds and \(2q\), including
the third powers. Its squared weighted norm defines
the radius squared. Compute the integer kernel by
checked Hermite elimination, reduce and round with
verified unimodular transformations and exact rational
orthogonal lengths. Up to the last spacing at most
twice the radius, require zero projection on the
linear entries. Every true moment vector lies within
the radius and must agree on those entries. Reconstruct
and validate the tuple in the original signed draw.
An inconsistent system certifies empty. Any unresolved
projection retains the unknown status.

## Evidence

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiscubic.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiscubic.py) obtained the following
certified results for the **joint** row. Widths
in the first three rows used a separate known-slot
cubic control. The other entries used a bounded
quadratic control without the slot and a separate
cubic address toggle.

| \(K\) | Gap | Joint recovered | Known-slot cubic | Quadratic | Toggle empty |
|---:|---:|---:|---:|---:|---:|
| 384 | 12 | 2/2 | 2/2 | 0/2 from previous run | |
| 768 | 28 | 2/2 | 2/2 | 0/2 from previous run | |
| 1,536 | 52 | 1/1 | 1/1 | 0/1 from previous run | |
| 576 | 20 | 2/2 | | 0/2 | 2/2 |
| 1,152 | 40 | 2/2 | | 0/2 | 2/2 |
| 576 | 24 | 0/2 | | 0/2 | 0/2 |
| 1,152 | 48 | 0/2 | | 0/2 | 0/2 |

All successful joint tests retained zero rows. The
larger-gap originals and toggles retained all 17 with
projected rank four. None of those originals rounded
correctly. An [independent coefficient and Gram check](quadratic_line_radius_strip_singular_grid_cmspinoddeiscrosscheck.md)
at \(K=600,c=20\) recovered both fresh signs, sharing
the affine inputs and height support. The pivot volume
calculation is consistent with the improvement and
does not give a population guarantee. No large-scale
recovery probability or speedup is credited.

The initial 384 check and full replay used **9.60 M4
CPU seconds**, 9.62 summed wall and 41,172,992 bytes
peak RSS. The independent check used .17 CPU and .33
wall. Any larger test must account for matrix changes
at each high target, the higher reduction dimension,
all attempted low classes and deterministic validation.
