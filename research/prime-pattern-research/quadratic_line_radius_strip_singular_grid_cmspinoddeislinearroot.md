# Scalar recovery on a checked field line

## Protocol · 2026-12-19

Keep the [joint quadratic certificate](quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint.md)
at gap 5,530,000, with the retained homogeneous rows
chosen from low data alone. Cancel the quadratic term
between the mixed product and the first moving square.
Test the other square on the same line. Predict that
a vanishing first slope puts every true tuple on one
fixed affine line in the two real entries. Count all
such tuples over the true population of grids. Require
the additional debit to be below \(2^{-5000000}\).

Compare with the existing quadratic routine on synthetic
singletons, second-slope recoveries, repeated roots,
secants and broken proportionality. Test signed shell
tuples at \(K=96,192\), seed 33112, with \(q=8,B=2\).
Use exact homogeneous rows on the original grid equations,
chosen to move the two indices separately. Include
honest two-position secants at \(K=7,d=4,l=2\). Require
each certified answer to agree with the quadratic solver
and reconstruct the exact integral tuple. These imposed
rows test the final line intersection. Use one low-priority
core, small local values and no production powers.

### Refinement after imposed-line controls

The imposed directions all passed. Check the actual
retained rows on the first plant of each sign with
seed 33113, \(K=192,384\), and the three consecutive
gaps one, two and three below the nearest even
scaled gap of the joint study. Use its geometric
support and the complete short-row prefix. Record
certified fixed points, moving lines and unresolved
projections separately. Count an empty retained
prefix only as a fixed-point test.

### Narrow transition control

The first twelve reductions had zero, five or ten
retained rows. To exercise a moving certified case with
the unmodified cutoff, try four fresh plants at each
\(K=198,204,210,216,222,228\), in this order, gap
four and seed 33114. Stop at the first nontrivial
certified original or after these 24 tests. Keep the
same high-address toggle. This is a directed search
for an algebra control, with no success-rate inference.

## A line intersection by exact division

For the [joint grid](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
take \(K=166490646,\ d=111490646,\ l=49966882\),
\(m=2^l,\ P=8295500,\ L=2^P,\ q=2^s,\ B=2^b\),
with \(s+b\le24\). The extra probability of losing
any actual tuple over 4,096 draws by replacing the
quadratic root step with scalar division is below
\(2^{-5032080}\). The previous total exceptional
probability still fits \(2^{-339}\).

Use the same geometric checks, integer elimination,
reduced basis and rounding as in the [joint calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint.md).
At fixed \(s,b\) the conservative \(128L^2\) cutoff
and the retained homogeneous directions must depend
only on the low pair \((r,y\bmod m^2)\). The full high
right-hand side may change the rounded base. If the
retained rows fix the four linear entries, use the
rounded entries as before. Otherwise require the
nonzero index weight and the checked field proportionality
of all the retained rows. A failed projection stays
unresolved.

Write \(R=\mathbb Z[1+\sqrt2]\), \(F=\mathbb Q(\sqrt2)\).
After the projection check, the five entries of every
possible true lift lie on one line over \(F\),
\[
        (z,t,p,h,f)+\lambda(a,b',c,e,g).
\]
Here the first vector is the rounded base, and the
second is one moving retained row. Use \(b'\) for
the second direction entry to distinguish it from
the height-band exponent. Choose this row by a fixed
low-data rule. Interchange \(z,t\), the two square
entries and the corresponding directions when necessary
so \(a\ne0\).

At the moving point let \(R_z,R_h,R_t\) denote the
residuals of the three products, obtained from
\(z^2-p,\ zt-h,\ t^2-f\) by adding the indicated
parameter changes first. Cancelling the quadratic
terms gives two linear equations.
\[
 \begin{aligned}
 aR_h-b'R_z&=D_1+C_1\lambda,\\
 aR_t-b'R_h&=D_2+C_2\lambda,\\
 C_1&=a(a t-b'z-e)+b' c,\\
 C_2&=b'(a t-b'z+e)-a g .
 \end{aligned}
\]
The constants are the same combinations of residuals
at the rounded base. The cross term \(a t-b'z\)
is unchanged along the line. Thus both slopes can
equally well be evaluated at any true point on it.

If \(C_1\ne0\), the only possible parameter is
\(-D_1/C_1\). If \(C_1=0\) and \(C_2\ne0\), use
\(-D_2/C_2\). Divide by multiplying by the conjugate
and dividing by the ordinary field norm. Require
integral changed entries, allowing a denominator in
the parameter, and check all three products. Reconstruct
the original tuple, recompute both indices and verify
the low residue, target, range, progression and selector.
A failed reconstruction in these cases certifies absence.
The original orientation rule applies to the result.

If both slopes vanish, any nonzero constant rules out
the line. Otherwise \(a\ne0\) makes the mixed and second
square residuals multiples of \(R_z\). In the repeated-root
case
\[
             (2az-c)^2=4a^2(z^2-p)
\]
one may still use \(\lambda=(c-2az)/(2a^2)\). Charge
the remaining case as unresolved. The original quadratic
routine can also be used there if both answers are
required. A line through two different exact product
points forces both linear polynomials to vanish identically.
The division-only rule therefore cannot always decide
a specific prefix.

## The vanishing first slope is rare on actual hits

For any true point \((Z,T)\) on such a line, \(C_1=0\)
implies
\[
                  a^2 T=ab' Z+ae-b'c.                     \tag{1}
\]
All coefficients are fixed at the low pair before
the high center and address are given. The [determinant
coordinate bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md)
give \(\|Z\|_\infty\le L/2\) in the two integral basis
coordinates. There are at most \((L+1)^2\) possible
\(Z\)'s. Each determines \(T\) by (1), then the original
tuple by the affine representative and Cramer's formula.
This count includes cases the second slope or repeated
root already decides. If more than one moving row could
be chosen, their exact proportionality also shows that
rescaling the direction multiplies \(C_1\) by a nonzero
square, preserving its zero set.

There are \(3m^4/4\) possible low pairs, since the even
low center has \(m^2/2\) choices and each relative target
has \(3m^2/2\) prefixes. Each actual tuple specifies one
of \(2^{2K-d-s-b-2}\) equally likely grids. A union bound
over all the true tuples on (1) and all 4,096 draws gives
\[
   \frac{2^{12}(3m^4/4)(L+1)^2}{2^{2K-d-s-b-2}}
      <2^{4l+2P+12-(2K-d-24-2)}
      =2^{-5032080}.
\]
Here \((3/4)(1+1/L)^2<1\). The frequency of zero slopes
on arbitrary empty prefixes remains open. The [existing exceptional
events](quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint.md)
cost less than \(2^{-340}+2^{-5703}\). Adding the
new term still gives less than \(2^{-339}\), without
assuming independence or a law for primes.

The change replaces a field square-root extraction by
at most one candidate from exact division. Each attempted
low prefix still needs the geometric and rank checks,
kernel reduction, rounding and validation. Even after
the [local orientation](quadratic_line_radius_strip_singular_grid_cmspinoddeistorus.md)
there are \(2^{99933761}\) possible prefixes. No new
production price or discovery probability follows from
this last intersection step.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeislinearroot.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeislinearroot.py)
matched the [field quadratic solver](quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint.py)
on 18 first-slope, 18 second-slope and 18 repeated-root
lines. On 18 secants the old solver returned two points
and the division test reported unresolved. All 72
broken projections and 18 inconsistent equations were
identified. Eight full signed-grid plants at \(K=96,192\)
were recovered on imposed homogeneous directions.
For these, set \(dz=di=1\), solve for the change in
\(p\) using its column and clear the denominator.
Multiplication of the five real entries by \(3\sqrt2\)
changes the signed index direction into the height
direction at \(q=8,B=2\). Both rows obey the actual
homogeneous equations. Eight genuine two-position
secants at \(K=7\) required the unresolved branch.

On the first twelve complete reductions, six original
tuples were certified and their high-address toggles
excluded, all with zero retained rows. The other six
projections were unresolved. The 24 directed transition
tests added 22 fixed certifications with 22 empty
toggles and two unresolved projections. No moving
certificate appeared in these natural reductions.
The imposed lines verify the division step directly.

The three local runs used **.68 M4 CPU seconds**, .76
summed wall, peak RSS 41,484,288 bytes. No target-size
powers, accelerator or cloud run.
