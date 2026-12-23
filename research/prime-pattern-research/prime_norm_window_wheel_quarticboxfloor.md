# How much can adaptive dyadic boxes save on one actual input?

## Protocol · December 20, 2026

The [joint walk](prime_norm_window_wheel_quarticjointbox.md)
has an \(O(X^{4/3})\) work estimate for fixed multiplier
width before bit costs. The upper bound leaves open
rare cheap inputs and varying depths. Try to prove an
actual lower bound of the same exponential order, even
when the prefixes are selected after seeing the input.
The prime-researcher agent proposed estimating modular
hits by complete exponential sums or the shortest vector.

* Use \(R=X^2,\ X=2^a,\ M=D^2\) at dyadic depth
  \(D\ge X\). Test the discrepancy for **every** subset
  of prefixes at arbitrary translates. Aim at the sharp
  error \(D\) for the product of two equal triangular
  windows. Verify complete Fourier sums directly at small
  moduli, including zero frequencies, and compare to the
  split-sum expansion. Test the equality for the Fourier
  mass at multiples of every dyadic divisor. Compare
  direct triangular sums against the exact worst subset
  above and below the mean for all shifts at small depth.
  Include a flat-graph negative control.
* On physical-shape quartics test the actual rectangle
  by direct lifting and by independent inversion of its
  odd coordinate. At \(a=8,9,10\) use \(v=-239,-4,1,239\)
  and both signs before the gate, with \(D=X,2X,4X\)
  and \(L=R/8\). Use aggregate extrema over **all**
  subset choices. Bound a fully adaptive prefix tree.
* Allow real subdivisions chosen in conjunction with
  prefixes, arbitrary overlaps and rotation of each
  rectangle. Require coverage only on integer second
  coordinates of a central arc. Test the charge against
  the union of actual integers. Permit vertical tolerance
  one. Seek an explicit \(R^{2/3}\) lower bound for
  axis-aligned tasks and at most a logarithmic loss
  for rotations. Check tilted autocorrelation masses
  by direct modular multiplicities, and the geometric
  margins by integer inequalities at short scales.
  Evaluate the constants at both physical endpoints.
  Identify which algorithms fall outside the proof.

One low-priority M4 process for the planned controls,
no physical expansions, GPU or cloud. Give calendar
credit only for a realizable saving in the full search.

## Actual work at a fixed address

For \(a\ge12,\ R=2^{2a},\ N=R^2+tR^{3/2}+vR+1\),
\(|v|\le239,\ t=\pm1\), the following bounds hold on
**each input**. A charged task chooses a dyadic \(D\ge2^a\),
a residue \(w=s\bmod D\) and a real rectangle in the
\((w,h)\) plane. Charge one per task and one per
distinct integer point it enumerates satisfying
\[
          h+4h^2+w^2=b\pmod{D^2},\qquad b=(N-1)/16 .
\]
Indeed \(x=1+8h,\ y=4w\) give this condition at
every exact Gaussian pair in this chart. The bounds
allow different depths and overlapping rectangles,
perfect reuse of points and free choice of all tasks.
They apply when all modular hits in a task are visited
before the remaining exact filters. A method computing
a parity without visiting those points is outside
the model.

* For the original whole rectangle, covering a fraction
  \(\rho\) of low prefixes costs at least
  \((15/16)\rho(\rho R^2/128)^{1/3}\) for any
  positive covered mass \(\rho\).
* For real subdivisions it suffices to cover
  \(\rho R\) integer \(w\)'s on the central positive
  arc, at the corresponding real height or within
  one of it. For axis-aligned rectangles the cost is
  at least \(\rho R^{2/3}(\rho/2^{19})^{1/3}/8\).
  For arbitrarily rotated rectangles it is at least
  \(\rho R^{2/3}(\rho/(2^{27}(a+1)))^{1/3}/256\).
  The two meanings of coverage are different here.
  In the second result each integer need only be covered
  by one task with its own matching residue.

These are work bounds for a particular enumeration
strategy. They allow the real position and low
prefix to be correlated, and do not average over
norms, random translates, sieve histories or primes.

### A discrepancy bound for every subset of prefixes

Put \(M=D^2\). The map \(h\mapsto h+4h^2\) is bijective
modulo \(M\), as every difference is the input difference
times an odd number. Let \(H(w)\) be the unique root of
the displayed congruence. Write \(e_M(z)=\exp(2\pi iz/M)\).
For **any** subset \(\Gamma\) of the \(D\) prefixes consider
\[
 S(m,n)=\sum_{w\bmod M,\ w\bmod D\in\Gamma}
                   e_M(mH(w)+nw).
\]
The prime-researcher agent suggested lifting the graph
inside this sum. For \(w=s+Dj\), the lift is affine
with slope
\(\theta_s=-2s/(1+8H(s))\bmod D\), so the inner
sum is zero unless \(m\theta_s+n=0\bmod D\),
and has magnitude \(D\) otherwise. Subtraction shows
\(H(s)-H(t)\) is divisible by the two-part of \(s-t\).
Consequently \(\theta_s-\theta_t\) has the exact order
\(1+\nu_2(s-t)\) up to the modulus. Thus for
\(2^i\Vert m,\ i<\log_2 D\), we need
\(2^{i+1}\mid n\) and \(|S|\le 2^{i+1}D\).
For \(D\mid m\) only \(D\mid n\) contributes and
\(|S|\le D^2\). The zero mode equals \(D|\Gamma|\).

For a dyadic \(L\le M/2\), take two translated tents
of height one and radius \(L\) on integer coordinates,
with arbitrary integer centers. Each tent is the
autocorrelation of an interval of \(L\) integers
divided by \(L\). Its normalized absolute Fourier
coefficients sum to one. Their mass on multiples
of a dyadic divisor \(d\mid M\) is exactly
\[
                   A(d)=\max(1/d,L/M).
\]
By orthogonality this mass is the number of ordered
pairs in the interval agreeing modulo \(M/d\) divided
by \(dL\). The two lengths are powers of two, so
one divides the other.

The absolute Fourier mass at order \(i\) in \(m\)
and order at least \(i+1\) in \(n\) is
\((A(2^i)-A(2^{i+1}))A(2^{i+1})\le2^{-2i-2}\).
The corresponding total error is at most \(D-1\).
The block \(D\mid m,n\) excluding zero has mass
at most \(1/D^2\), hence contributes at most one.
Writing \(\sigma=|\Gamma|/D\), the weighted count
therefore differs from
\[
                        \sigma L^2/D^2
\]
by at most **\(D\)**. A box containing the tents
has at least this main term minus \(D\) actual hits.
This argument still holds when the subset is chosen
by looking for the worst possible discrepancy.

### Prefix depth alone

Use \(L=R/8\), centered at \(h=0,w=R/8\). Both
supports fit the [original rectangle](prime_norm_window_wheel_quarticjointbox.md).
Let \(T=(\rho R^2/128)^{1/3}\), and \(D_0\) the
largest power of two at most \(T\). If \(D_0<2^a\)
then all tasks cost at least \(2^a\) per unit of
prefix mass, and \(2^a>T\). Otherwise let \(\sigma\)
be the mass covered at depths \(D\le D_0\).
At least \(2D_0(\rho-\sigma)\) deeper tasks are needed.
Every hit of the union of shallow prefixes lifted to
\(D_0\) also satisfies its original coarser test.
Thus the distinct points add at least
\(\max(0,\sigma R^2/(64D_0^2)-D_0)\).
The slope in \(\sigma\) of the untruncated term is
at least \(2D_0\). The sum is at least
\(2D_0(\rho-64D_0^3/R^2)\), or
\(\rho T(2z-z^4)\) for \(z=D_0/T\in(1/2,1]\).
Concavity gives the claimed \(15/16\) bound.

### Localizing real positions and depths together

Parameterize the positive arc by
\[
 h(w)=\frac{\sqrt{N-16w^2}-1}{8},\qquad
               R/8\le w\le3R/16 .
\]
Here \(1/4\le-h'(w)\le1\) and
\(1/R\le-h''(w)\le8/R\) by differentiation, using
\(.992R^2<N<1.008R^2\). A task covers an integer
\(w\) if it has that residue and its rectangle contains
a point of height within one of \(h(w)\). In the
axis-aligned case the real admissible parameter set
before the residue test is an interval. For a rotation,
expand the rectangle by a vertical segment of radius
one. Its at most six sides meet the strictly concave
graph at most twice each. Split into at most 32 intervals
or singletons, charging a task up to 32 times.

For each interval of positive length \(\ell\), group it
by \(S=R2^{-j}\le\ell<2S\). At scale \(j\) choose a
threshold \(T_j\) and call a task deep if \(D>T_j\).
Each such component covers at most \(1+2S/T_j\)
integers. Singletons cost at least one each.
For the others set \(D_j\) to the greatest dyadic
at most \(T_j\); necessarily \(D_j\ge\sqrt R\).

Group the shallow components by the grid cell of width
\(q=S/4\) containing their midpoint. The entire cell
lies in every component of the group. All components
are contained in an interval of length at most
\(2S+q\), correcting the possible shift of their
midpoints. Lift their prefix union to modulus \(D_j\)
with mass \(\sigma_g\). As \(D_j\le S\), the actual
number of covered integers in the group is at most
\(4S\sigma_g\). There are at most \(4R/S\) groups
per scale. We next place a common test window inside
every original rectangle in a group. Finer hits of
this window at \(D_j\) with the lifted prefix union
must have been enumerated by one of those tasks.

### Axis-aligned rectangles

Put \(T_j=\kappa R^{2/3}2^{-5j/6}\),
\(\kappa^3=\rho/2^{19}\). Every shallow scale has
\(S\ge R^{4/5}\), by \(T_j\ge\sqrt R\).
Across the common cell the height drops by at least
\(S/16\). Discarding a unit at each end for tolerance
leaves room for two integer-centered tents of radius
\(L=S/64\), one per coordinate. Keep their support
strictly inside the horizontal cell. If \(P_g\)
counts distinct modular hits there,
\[
              \sigma_g\le 2^{12}D_j^2(P_g+D_j)/S^2 .
\]
Let the total charged work divided by \(R^{2/3}\)
be \(Q\). Deep tasks account for at most \(3Q/\kappa\)
of the coverage when divided by \(R\). For the shallow
part, sum \(4S\sigma_g/R\) and use
\(D_j^2/(RS)\le\kappa^2R^{-2/3}2^{-2j/3}\).
At a fixed scale the windows are disjoint. Even with
complete reuse across scales the geometric sum of
weights is less than three. The remaining discrepancy
sum uses \(D_j^3/S^2\le\kappa^3 2^{-j/2}\).
Consequently
\[
 \rho\le3Q/\kappa+3\cdot2^{14}\kappa^2Q+
                       2^{18}\kappa^3 .
\]
With the chosen \(\kappa\), this implies
\(Q\ge\rho\kappa/8\).

### Rotated rectangles

Take \(T_j=\kappa R^{2/3}2^{-j}\) and
\(\kappa^3=\rho/(2^{27}(a+1))\). At a shallow
scale \(S\ge R^{5/6}\). Let the chord through the
cell endpoints have slope \(m\), and measure vertical
height above the chord. Let \(H=q^2/(8R)\).
The true midpoint height is at least \(H\), by the
second derivative bound. At all points of the middle
half of the cell the true height lies between
\(3H/4\) and \(8H\), by comparison with parabolas.
Each original rectangle contains a triangle formed
from the endpoints and midpoint, with vertical
perturbations at most one. Over the middle half,
each such triangle contains the heights
\([H/8,H/2-1]\): its base is at most one above the
chord and its upper sides are at least \(H/2-1\)
above it. Here \(H\ge64\) at the stated scales.

For lattice points \(P\) in the centered parallelogram
\[
           |w|\le q/16,\qquad |h-mw|\le H/32 ,
\]
take a translate of its difference set \(P-P\)
with integer center nearest to the cell midpoint
horizontally, and nearest to height \(H/4\) above
the chord there. Its horizontal displacement from
the midpoint is at most \(q/8+1/2\), and its heights
are \(H/4\) within \(H/16+1/2\). Thus it fits strictly
in the common region. The graph height minus the
height of each such point lies in \([H/4,8H]\).
Since \(H\) changes by a factor four per scale, a
point can occur at most three times across all scales
and cells, even with adversarial reuse.

Use the translate of \(1_P*1_{-P}/|P|\) as a weight.
It is at most one and has total mass
\(|P|\ge qH/512=S^3/(2^{18}R)\).
There is no wrapping ambiguity because the support has
coordinate widths less than \(M=D_j^2\). Write
\(A=q/8,\ B=H/16,\ U=M/d\). The absolute Fourier
mass on frequencies divisible by \(d\) in both
coordinates is the count of ordered pairs agreeing
modulo \(U\) in both coordinates divided by \(d^2|P|\).
Each residue class has at most \((1+A/U)(1+B/U)\)
points by scanning vertical lines, and
\(|P|\ge(A-1)(B-1)\). Subtract the zero mode
\(|P|/M^2\). The remaining mass is at most
\[
                 1/d^2+2S/(Md).
\]
This subtraction retains the needed dependence on
the tilt and area.

The earlier complete-sum bound gives
\(|S(m,n)|\le2D_j\gcd(m,n,D_j)\), using \(S(m,n)\)
for the Fourier sum here. Decompose the gcd into
the contribution one and the increments \(2^{i-1}\)
on multiples of \(2^i\), \(1\le i\le\log_2 D_j\).
The error is bounded by
\(E_j D_j\) with \(E_j=3+4(1+a)S/M\).
Thus
\[
        \sigma_g\le 2^{18}R D_j^2(P_g+E_jD_j)/S^3 .
\]
There are at most \(2a+1\) shallow scales, and
\(\sum E_j\le16(a+1)\) using \(M\ge R\).
Charge each rectangle at most 32 times for its deep
components, and each modular point at most three
times in the shallow windows. Summing as before gives
\[
 \rho\le96Q/\kappa+3\cdot2^{20}\kappa^2Q+
                              2^{26}(a+1)\kappa^3.
\]
Hence \(Q\ge\rho\kappa/256\). The agent independently
checked the midpoint placement, discrepancy and
coverage arguments. The proof is deterministic even
for a heavily overlapping cover of actual integers.

## Finite checks and decision

The [replay](prime_norm_window_wheel_quarticboxfloor.py)
compared 39,312 frequencies and 76,896 translated
subset extrema, with no mismatch. A flat graph at
\(D=8,L=16\) gives error 12, violating the bound
without curvature. For the shape controls the same
code compared fixed-point lifting with direct inversion
and checked both signs of discrepancy over all subsets
by taking all positive or all negative terms.
All 324 tilted multiplicity checks and 168 slope and
curvature checks passed.

| \(a\) | \(D=X\) | \(2X\) | \(4X\) | Free optimal depth choice | Worst tent error divided by \(D\) |
|---:|---:|---:|---:|---:|---:|
| 8 | 34,938 | 12,294 | 10,296 | 9,560 | .27691 |
| 9 | 135,418 | 41,112 | 24,846 | 24,350 | .25965 |
| 10 | 532,986 | 147,390 | 65,498 | 65,010 | .29782 |

The columns sum task plus point costs for eight
independent signed inputs per height. Only the central
tent support was used for this comparison. The adaptive
choice takes the cheaper of stopping and processing
both children for each prefix, with no internal-node
cost. The best possible reduction against the best
fixed column at height ten was 488/65,498, about .745%.
This is an enumeration count, not a runtime measurement.

At the first physical exponent \(a=83,048,202\),
conservative lower bounds in powers of two are
\(2^{110730932}\) for all prefixes in the original
rectangle, \(2^{110730921}\) for axis-aligned subdivision
and \(2^{110730904}\) for rotation. The last two use
\(\rho=1/16\), the central arc alone. At the last
exponent the powers are 110,872,926, 110,872,914 and
110,872,898. The [one-proof allowance](prime_norm_window_wheel_quarticthreeforms.md)
is only on the order of a hundred seconds per exponent
for all labels. Even if all labels could share one
such enumeration, the bounds rule out this implementation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticboxfloor.py
~~~

One low-priority M4 process used 1.90 CPU and 2.01
wall seconds, peak 80,592,896 bytes. No GPU, cloud or
target verdict. Retain the newer
[263,653.84-year projection](prime_norm_window_wheel_quarticshears.md)
at .500090532 with a T4, a concurrent M4 thread, proof
and independent replay. Further geometric work needs
a different operation, such as counting or cancelling
whole congruent sets before enumerating their members.
The bounds do not cover such a computation.
