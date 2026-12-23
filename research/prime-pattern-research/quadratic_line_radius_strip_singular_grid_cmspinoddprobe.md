# Recovering an odd-prime action from one row

## Protocol · 2026-12-19

The [joint indicator](quadratic_line_radius_strip_singular_grid_cmspinoddjoint.md)
at the step three gave an irreducible factor of degree
24 and another of degree 18. Try to recover the action
of an arbitrary commuting prime on each factor by
using just one output state. For each factor split the
projective product by the cyclic projector of order
three and the vertical reflection. Test nullity of the
factor at the known operator on the occupied component.
If it equals the degree, a single nonzero coordinate
functional probes the whole field by the powers of
the known operator. If not, require more information.
Verify the predicted multiplication against a small
independent prime action before attempting the actual
supplied prime. Keep the full joint strike. No list of
large-prime neighbors and no full supplied-prime matrix.
Reject a scalar claim at the first disagreement.

## One coordinate of a commuting operator

Write \(A=D_3\) on the product, \(P\) for the first
relation of \(f\), and \(g\) for one of the two simple
irreducible factors above. Set \(w=(P/g)(A)f\). Use the
[cyclic projection and reflection](quadratic_line_radius_strip_singular_grid_cmspinoddcommute.md)
**diagonally** on this product. The functions
\(w_0=\pi w,\ w_1=w+\pi w\) lie in
\(W_0,W_1\), since the original strike depends on the
physical \(x\) and is fixed by the simultaneous
vertical reflection. Both are nonzero for each \(g\).

The dimensions of \(W_0,W_1\) are 655 and 1,269. Form
\(g(A)\) by sparse column recurrence. Compute the
dimension of its image on each basis by bit elimination.
In each case its nullity is exactly \(d=\deg g\).
Consequently \(E_i=\ker(g(A)|_{W_i})\) is one-dimensional
over \(K=\mathbb F_2[z]/g\), with \(z\) acting by \(A\).
Every other good prime \(D_p\) preserves each \(E_i\)
and acts there by some \(h_i(A)\) of degree below \(d\).

Use \(v_j=A^j w_i\). At coordinate \(c\) let \(R_c\)
be the binary row of \(D_p\). Solve
\[
  \sum_{j=0}^{d-1}h_{i,j}(v_{j+k})_c
       = R_c\,v_k,\qquad 0\le k<d .
\]
The Hankel matrix is invertible whenever the coordinate
functional is nonzero on \(E_i\). Otherwise a nonzero
vector in its kernel would give a nonzero element of
\(K\) whose products with \(1,z,\ldots,z^{d-1}\)
are all killed by this nonzero functional. They span
\(K\). The replay checks rank explicitly.

## Reconstruction and independent replay

Use \(p=1,048,589\). The [residue theta method](quadratic_line_radius_strip_singular_grid_cmspinoddactual.md)
computes row one. The [direct quaternion implementation](quadratic_line_radius_strip_singular_grid_cmspinoddsecond.md)
computes row three by a different pairing of norm
coordinates and a different normalization check.
Seventeen varies fastest in the two projective orders.
Rows one and three contain 1,910 and 1,874 ones
respectively. The first six columns of this table
use the bit ordering of the product calculation.

| \(g\) hex | Part | Nullity | Weight of \(w_i\) | \(h_i\) hex | Minimal polynomial of \(h_i\) hex | Odd order |
|---|---:|---:|---:|---|---|---:|
| 1cfd0b9 | 0 | 24 | 1,764 | a5bab1 | 1c5b907 | 16,777,217 |
| 1cfd0b9 | 1 | 24 | 1,928 | a5bab1 | 1c5b907 | 16,777,217 |
| 7e481 | 0 | 18 | 1,902 | 3a916 | 7090f | 262,145 |
| 7e481 | 1 | 18 | 1,990 | 3a916 | 7090f | 262,145 |

Both rows independently give all four scalars. The
minimal polynomials come from the first relations of
\(1,h_i,h_i^2,\ldots\) in \(K\). Each is simple and
irreducible. If any polynomial in \(D_p\) kills the
joint \(f\), it also kills every \(w_i\) by commutation
with \(A,\pi\). Thus the [order criteria](quadratic_line_radius_strip_singular_grid_cmspinoddjoint.md)
apply to both last-column orders. They are coprime.
For \(G_a=0\) or for both tests their product
**4,398,063,550,465 must divide \(a\)**. For the
unstruck identity alone the least positive solution
of these two constraints is **2,164,126,775,264**,
allowing one order on each of two consecutive integers.
Both are necessary lower bounds from just two factors.
The full mask can have further requirements.

This excludes every proposed exponent from one through
1,150,000 on the universal two-strike space, already
before imposing any dyadic restriction. It explains
why the sufficient exponents for the two separate
spaces do not price the joint action. It leaves open
cancellation after summation over the actual integer
shell and any different acquisition method.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddprobe.py
~~~

At both 11 and 13 the [replay](quadratic_line_radius_strip_singular_grid_cmspinoddprobe.py)
first predicted the entire output at three orbit
vectors per component from row one. All 24 comparisons
matched the synchronized permutation action on all
3,808 coordinates. The second implementation also
checked three small rows inside this replay. Including
the nullity and coordinate pilots, first scalar run,
and .86 CPU second final run with both temporary
binaries, cost **2.37 M4 CPU seconds**, 2.57 summed
wall, peak RSS 57,884,672 bytes. Separate implementation
development and cross-checks are priced in the two
linked notes.
