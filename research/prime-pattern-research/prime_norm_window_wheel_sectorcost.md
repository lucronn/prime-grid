# Angular patches, shared bases and selection after the low word

## Protocol · December 20, 2026

The [full ring bound](prime_norm_window_wheel_harmoniclimit.md)
leaves open dividing a narrow annulus into short arcs.
Try \(K=2^k\) sectors, squared radial thickness of order
\(K^{-2}\) and the [single-band draw](prime_norm_window_wheel_sameband.md)
with high exponent \(n'=110730928-2k\), cut
\(b'=11073092+k\), \(0\le k\le6900000\). A single patch
should have spatial lift volume of order \(K^{-12}\).
The shorter period should cost \(K^2\) in target density.
Test whether patching can save a power of \(K\) after
paying all preparations, panel checks and inverse tuples.

1. Allow arbitrary measurable unions of angular, radial
   and rank patches covered by \(M\) parallelotopes using
   \(L\le M\) different row bases in physical harmonic
   coordinates. For covered fraction \(\alpha\) predict
   a lower bound proportional to
   \(\Delta H\alpha^{10}/(M^3L^6)\) on the sum of their
   continuous volumes. Try the first four angular derivatives
   at a common point, deleting a small set near the zeros
   of each derivative of order one. Recheck dependence on
   radius, skew, repeated roots and rank discreteness.
   Seek a matching construction with \(M=K\) at every
   dyadic \(L\). Include a control that ignores the
   cost of translating the target to the thinner band.
2. Challenge the bound by allowing the patch list to be
   selected after seeing the low geometry and common
   slope, separately at every rank and word. Try a
   [two-coordinate Selberg bound](prime_norm_window_wheel_singleton.md)
   on the reduced coordinates, allowing \(K\) six-strip
   boxes, including overlaps. Condition on the start
   through \(8U^2\) with \(U=V/2^{b'}\). Use
   \(Z=2^{3000000}\) in the analysis only. Seek an
   unconditional upper bound below .50 for mean
   coverage at most \(1/300\) across the old 9,834,280
   positions, even with free tests and no execution
   losses. Check the power of two in the conditioning,
   the slope census, wheel, finite seeds and common
   supply. Do not transfer the old positive prime floor
   to the thinner draw without a new proof.
3. Check the angular determinant and derivative signs
   independently with integer arithmetic, including
   orientations with multiple roots, and compute actual
   enclosing widths on small patches for varying \(K,L\).
   Compare \(L=1\), an intermediate power and \(L=K\).
   Require a negative control for the extra gain claimed
   by ignoring the shorter period. Verify on toy full
   laws the conditional marginals, all eight low classes,
   direct sites, overlapping quadratic windows, projected
   line variations and finite sieve majorization. Require
   a counterexample to using the same marginal after
   revealing the high intercept. No label fitting, GPU,
   production candidate or cloud. Target under two CPU
   seconds on one low-priority M4 thread.

### More visible low bits after the initial checks

The first pass gave a base-two rounding margin of
259,570 before summing ranks. Extend the visible
modulus from \(8U^2\) to \(D_0 U^2,\ D_0=8\cdot2^a\)
for \(0\le a\le259000\). Retain all replay inputs.
Count \(D_0\) low residue pairs and use
\(D_0 Z^2\le R^{3/2}\) to absorb their constant error.
Require over 500 bits of total remaining margin. On the
toy arithmetic check all classes through \(D_0=16\),
at \(U=16,32\), and verify failure when knowledge of
the intercept is added. On a second toy law with
\(U=256,\ R=16\) test the class count by a direct
quadratic expansion through \(D_0=256\) on four fixed
words \(0,7,103,255\).

## Result

A thinner band and smaller angular patches do **not**
improve the exponent in the existing volume accounting.
For \(M\) boxes using \(L\) distinct orientations, a
covered fraction \(\alpha\) requires total volume at least
\[
  c\,\Delta H\,\frac{\alpha^{10}}{M^3L^6}
  \tag{1}
\]
in the physical harmonic coordinates, for an absolute
\(c>0\). The powers of \(M,L\) are sharp on the thin
annulus at \(M=K\). Using fewer bases has a sixth-power
cost. This covers disconnected and nonuniform patches
and unequal allocation across ranks.

Skipping most angles is also limited for this draw.
Even given the low-word geometry, rank, common slope
and **259,000 additional low bits** beyond the old
mod-eight carry, preselecting at most \(1/292\) of
the annulus on average gives probability below
**.499963** of reaching even one prime on 9,834,280
positions. This is an unconditional upper bound for the
stated strips. It gives free recovery, proof and replay
of every prime reached. No independence of prime flags
or hypothesis about the distribution of prime angles
enters.

### Volume for arbitrary measurable patches

Write \(\rho=|p|^2\in[1-\Delta,1]\), with \(1-\Delta>.93\).
Use the first four coordinates
\[
 v(\theta,\rho)=(\sqrt\rho\cos\theta,\sqrt\rho\sin\theta,
                 \rho\cos2\theta,\rho\sin2\theta)
\]
followed by \(\rho,i\). Normalize measure on angle,
squared radius and rank by \(2\pi\Delta H\). A covered
point at an integer rank gets the whole unit interval
centered on that rank, as in the charged rank cube.
Enlarge every row by its rank projection to cover these
intervals. The argument also applies directly to a
continuous rank interval. A box is the inverse image of
six intervals by an invertible real row matrix \(B_j\).
Its volume is the product of the widths divided by
\(|\det B_j|\). Row scaling, permutations and translations
are free. Changing the orientation in physical coordinates
generally counts a new matrix.

For the union of fraction \(\alpha>0\), set
\(r=\alpha/(48L)\). At each **fixed radius**, take
the derivative \(g\) in angle of each of the six rows
of each matrix. It is \(z^{-2}P(z)\) at
\(z=\exp(i\theta)\), where \(\deg P\le4\). Omit
identically zero derivatives, whose entire angular
parts vanish. Delete the points of the unit circle
within distance \(r\) of any root. A disk meeting the
circle covers normalized arc length at most \(r\):
from any intersection point all others are within
chord distance \(2r\), hence angular distance at most
\(2\arcsin r\le\pi r\). The \(24L\) disks remove
at most \(\alpha/2\) at each radius. The excluded
set is measurable by projecting the compact zero
and distance conditions with \(|z_{\rm root}|\le1+r\).
Using a single global root list independent of the
radius would be invalid.

Assign the remaining union disjointly to the \(M\)
boxes. Consider a piece of positive fraction \(\beta\).
Let \(s\) be the essential supremum of the angular
fraction on its fibers at fixed \((\rho,i)\), so
\(s\ge\beta\). Use a fiber with fraction at least
\(s/2\). For a row of width \(w\), the integral of
\(|g|\) over the selected angles is at most \(5w\).
There are at most four stationary points, and on
each monotone arc the image of the selected subset
has length at most \(w\), even with gaps. Integrate
the sum of the six ratios \(|g|/w\). There is one
angle at which every row satisfies \(|g|\le 10w/s\),
since the fiber length is at least \(\pi s\) and
\(30/\pi<10\). A positive-measure piece cannot have
a zero-width row.

At this angle the derivative of order \(j\) of
\(P\), divided by \(P\), has absolute value at most
\(j!\binom4j r^{-j}\) by the product rule. Applying
\(z\,d/dz-2\) successively to \(P\) bounds the first
four derivatives of the original row by
\[
 \frac{10w}{s}\,(1,\ 6/r,\ 28/r^2,\ 96/r^3).
\]
Indeed the three coefficient lists in the basis
\(z^jP^{(j)}\) are \((-2,1),(4,-3,1),(-8,7,-3,1)\).
This also handles multiple roots.

Take the four angular derivative columns of orders
one through four, with zeros in trace and rank.
Their angular determinant has absolute value
\(72\rho^3\), by rotation to zero angle and the
two odd and even blocks. The projection of the
piece onto \((\rho,i)\) has area at least
\(\Delta H\beta/s\) by Fubini. Choose two chords
from the selected point to points in the piece
whose projected determinant is at least a fixed
fraction of that area. For example take a projected
point at least half the supremal distance away,
then one at least half the supremal perpendicular
distance from its line. The rectangle covering the
projection gives a factor \(1/16\). One can use
the measurable set of positive-length fibers here.

The determinant of these six columns before applying
the rows is therefore at least
\(72(.93)^3\Delta H\beta/(16s)\). After applying
the rows, the two chords cost at most one width each.
Expand the determinant in permutations and use the
four derivative bounds. The volume of this box is at
least an absolute constant times
\[
 \Delta H\beta\,s^3 r^6\ \ge\ \Delta H\beta^4r^6 .
\]
Finally \(\sum\beta\ge\alpha/2\) and
\(\sum\beta^4\ge(\alpha/2)^4/M^3\), proving (1).
The prime-researcher independently reviewed the root
excision, determinant and integration arguments.

### A matching geometric construction

Let \(M=K\) and divide the circle equally into \(L\)
groups of \(K/L\) consecutive patches. In each group
rotate the origin to the middle angle and use
\[
 x=\sqrt\rho\sin t,\qquad y=1-\sqrt\rho\cos t,
 \qquad (x,y,xy,y^2,\rho,i).
\]
These are affine in the harmonic lift. The determinant
of the new coordinate map has absolute value \(1/4\),
since \(\rho=x^2+(1-y)^2\). In a group,
\(|x|=O(L^{-1}),\ |y|=O(L^{-2})\). Inside one patch
with \(\Delta=O(K^{-2})\), the first four widths
are bounded by absolute constants times
\[
 K^{-1},\quad K^{-1}L^{-1},\quad
 K^{-1}L^{-2},\quad K^{-1}L^{-3}.
\]
This follows by differentiating in \(t\) and charging
the full radial displacement. The other widths are
\(\Delta,H\). Summing proves the matching order in
(1) for full coverage. These are real orientations.
Implementing them with a basis of the required
congruence lattice is a further constraint.

There is also a limitation to assigning a finite
integer code to every sector and running a single
larger affine query. For a connected continuous
domain covered by finitely many closed coded pieces,
the intersection graph is connected. At every edge
a vertical chord has zero physical part and the
difference of two codes as its label part. Remove
redundant real dimensions and take \(d\) independent
edge differences. Their determinant is at least the
covolume of the label-difference lattice. Append six
physical chords spanning volume of order \(\Delta H\)
and lift their endpoints with any available codes.
For instance take four chords from five equally spaced
angles at the outer radius and one chord in each of
trace and rank. The determinant is block triangular.
For fixed \(d\), the permutation bound in \(6+d\)
dimensions forces volume at least a constant times
\(\Delta H\) times the label covolume. A congruence
index on the labels alone cancels that factor. This
argument concerns full continuous coverage with a
fixed number of extra coordinates. Mixed constraints
restricting the physical projection require separate
analysis.

### Can a selector cover a vanishing fraction?

Use the [original band](prime_norm_window_wheel_sameband.md)
with \(T=2^{166096404},\ V=2^{110730935}\),
\(B=2^{110730963}\) and wheel \(P\) of primes from five
through \(2^{25}\). Set
\[
 \begin{split}
 K&=2^k,\quad n'=110730928-2k,\quad
 R=2^{11073092+k},\quad U=V/R,\\
 J'&=1+6P\left\lfloor\frac{2^{n'}-P}{6P^2}\right\rfloor,
 \qquad m=R^2PJ',\qquad G=P/\varphi(P)<10.289.
 \end{split}
\]
At \(k=6900000\), \(n'=96930928\),
\(J'>2^{48528008}\), and the omitted fraction is
below \(2^{-125087}\) using \(P<2^{48402919}\).
Throughout, \(m>UR^3/(256K^2)\). All labels are in the
original 100-million-digit band with no later strikes.
The previous GRH prime-supply lower bound and conditional
pair price would need recalculation for the narrower
band. Only an upper bound on reaching primes is used here.

Fix the shared slope and condition on \(F_c\bmod D_0U^2\),
where \(D_0=8\cdot2^a,\ 0\le a\le259000\).
The [low and panel digits](prime_norm_window_wheel_sameband.md)
at one rank give a uniform progression of step \(B\)
and length \(V^2/B\) before conditioning. Indeed
\(B\mid D_0U^2\mid 2^{221459963}\mid V^2\).
After conditioning the start has the form
\(F_{\min}+D_0U^2 j,\ 0\le j<R^2/D_0\).
A uniform wheel unit fixes the high residue modulo
\(P\), and the affine high intercept gives a uniform
index modulo \(J'\) even at fixed slope. Thus each
allowed value
\[
 F_{\min}+D_0 U^2 t,\qquad 0\le t<m/D_0,
 \qquad \gcd(17+72F,P)=1
\]
has ideal mass \(D_0G/m\). The conditional annulus
is \(F_{\min}\le F<F_{\min}+U^2m\). Its relative
squared-radius width \(\Delta\) is of order \(1/K^2\).

Before the remaining start bits, wheel unit and
intercept are known, allow at most \(K\) boxes of
six affine strips in the lifted coordinates per
word. They may use the conditioning above, independent
coins and the rank. At each integer rank take the
**union** of the boxes after substituting the genuine
monomials. Measure the covered area fraction
\(\alpha_w\) inside the annulus separately for each
vertical word \(w\). Using independent choices at
each rank is permitted in the probability bound.
For volume accounting, separate rank-specific queries
must each be charged or be part of the same covering
boxes.

For this word the lattice map from \(X,Y\) to the
signed \(x,z\) has determinant \(U^3\). The full
annular area in \(X,Y\) is \(\pi m/(\sqrt{18}U)\).
The [local power coordinates](prime_norm_window_wheel_moments8.md)
give exactly \(D_0\) valid pairs modulo \(D_0\).
Indeed \(D_0\mid R^2\mid U\), the linear change
\((X,Y)\mapsto(W_0,L_0)\) is invertible at two, and
the low equation is \(W_0+\kappa L_0^2=h\bmod D_0\).
For any squarefree \(d\) coprime to six the change to
\(12x+3,18z-2\) has determinant \(216U^3\), invertible
modulo \(d\). The number of zero norm pairs is
\(c_d=\prod_{p\mid d}(p+(p-1)(-2/p))\).
There are \(D_0c_d\) residue pairs modulo \(D_0d\).

We need the rounding error for a union, including
overlaps and isolated points. On any axis-parallel
line each quadratic inequality has indicator variation
at most two. The two sides of six strips plus the two
annulus inequalities cost at most \(28K\) in total
variation, since min and max preserve the sum bound.
Use the [reduced extents](prime_norm_window_wheel_sameband.md)
\(H_1+1,H_2+1\) on either side of the origin, allowing
for the continuous boundary. At spacing \(h=D_0d\)
sum first over one coordinate and then over the other.
The error per residue pair from area divided by \(h^2\)
is bounded by
\[
 28K\left(1+\frac{2(H_1+H_2+2)}{h}\right).
\]
The first sum uses discrepancy at most the indicator
variation on each line. For the second, the variation
of integrated lengths is at most the integral of the
line variation over the other extent.

The [slope census](prime_norm_window_wheel_skipblocks.md)
gives at most \(\min(U,6t^2)\) words with shortest
weighted length \(\ell_1\le t\). Integrating against
\(dt/t^2\) gives \(\sum_w1/\ell_1\le7\sqrt U\).
Since \(W^2=V/2,\ \ell_2\ge\ell_1\), the sum of
\(H_1+H_2+2\) is below \(7UR^{3/2}\), including
skew words. With \(Z=2^{3000000},\ d\le Z^2\)
we have \(D_0d\le R^{3/2}\) and \(c_d\le d\,\tau(d)\).
Thus the error summed over every word and pair is
at most \(420 K U R^{3/2}\tau(d)\). The main term
for the number of sites divisible by \(d\) is
\[
 \frac{\pi m}{\sqrt{18}D_0}
       \left(\frac1U\sum_w\alpha_w\right)\frac{c_d}{d^2}.
\]

Apply the [two-dimensional Selberg square](prime_norm_window_wheel_singleton.md)
at level \(Z\) with no extra local mask. Ignore the
remaining wheel restriction in this upper estimate
because every prime passes. The denominator is at least
\((2/9)\pi(\log Z-4)/(2\sqrt2)\) by summing reciprocal
ideal norms, and the weights have magnitude at most
one. Multiplying the main term by \(D_0G/m\) now gives
the prime-hit bound at one rank
\[
 \frac{3G}{\log Z-4}\,\frac1U\sum_w\alpha_w+
 \frac{420D_0G K U R^{3/2}}{m} Z^2(1+\log Z)^2.
 \tag{2}
\]
Here \(\tau([d,e])\le\tau(d)\tau(e)\) controls the
two weight sums. The second term is less than
\(2^{24+a}K^3 Z^2(1+\log Z)^2/R^{3/2}\).
Using \(1+\log Z<2^{22}\) gives at least 259,570
bits of margin at \(a=0\), or 570 bits at the largest
\(a\), before summing positions.

Average (2) over the visible data and sum over all
9,834,280 rank positions. With \(\bar\alpha\) the
resulting average over data, ranks and words, the
probability is at most
\[
 145.989182\,\bar\alpha+2^{-546}+2^{-110}.
\]
The last term covers finite-seed total variation.
Repeated labels do not harm the union bound. At
\(1/300\) the ceiling is below .486631 and at \(1/292\)
below .499963. The argument permits random boxes
depending on all the stated low data. Conditioning on
the high intercept destroys the uniform marginal,
as the toy controls demonstrate.

### Effect on the work model

Map (1) back to the original lift. The spatial
Jacobian contributes order \(R^{12}\). The existing
[continuous counting certificate](prime_norm_window_wheel_harmonic.md)
divides by \(32m\), up to the earlier shift and
wheel corrections. The factor \(\Delta\) cancels the
loss in \(PJ'\) when the band narrows. At fixed panel
and rank counts, with \(M=K\) and \(L\) orientations,
the scale of the resulting volume term summed over
all words is therefore bounded below by a constant
times
\[
 \frac{U R^{10}}{2^{110730928}}\,
       \frac{\bar\alpha^{10}}{K^3 L^6}.
\]
The average uses Jensen's inequality, and (2) prevents
\(\bar\alpha\) from vanishing at the desired odds.
At the proposed cut \(R\) grows by \(K\) and \(U\)
falls by \(K\). Relative to the original scale the
resulting factor is at least of order \((K/L)^6\).
At \(L=K\) the preparation count \(LU\) and the
number \(KU\) of separate patch checks are both back
at their old scale. Forgetting the shorter period
would instead report a spurious \(K^2\) saving.

These are exponent comparisons for the full-volume
certificate. They leave open constant savings, a way
to decide many branches without individual checks,
or a method using the unrevealed target. In particular,
an upper bound on actual integer enumeration can be
much smaller than an enclosing volume. The previous
20 × 491,714 model at \(k=0\) still requires the full
reader within 19,682,996.541249 seconds after setup,
transfers, scan, 75 reserve days and 4,999,095.757407
projected seconds for a guarded proof and independent
replay on a T4 plus one concurrent M4 thread. The
[direct .50 estimate](prime_norm_window_queueprice.md)
remains about 138,000 years.

### Checks

The [replay](prime_norm_window_wheel_sectorcost.py)
verified 272 angular determinants with integer rotations,
the repeated derivative root at zero of
\(4\cos\theta-\cos2\theta\), and the four derivative
bounds by a separate coefficient recurrence. For
\(\Delta=1/(16K^2)\) the table gives the sum of the
constructed enclosing volumes divided by \(\Delta H\)
and multiplied by \(K^3 L^6\). It uses trigonometric
extrema on each patch and interval products for the
mixed entry. Floating estimates illustrate scaling.

| \(K\) | \(L=1\) | \(L=\sqrt K\) | \(L=K\) |
|---:|---:|---:|---:|
| 16 | 3823.50 | 541005.24 | 93566.14 |
| 64 | 3919.87 | 1017819.24 | 95886.23 |
| 256 | 3925.28 | 1210426.74 | 96033.02 |
| 1024 | 3925.41 | 1265422.91 | 96042.20 |
| 4096 | 3925.36 | 1279608.92 | 96042.77 |

On the wheel at five with period seven, all 1,680
conditional distributions were uniform on the allowed
support. Fixing the intercept removed six sevenths
of that support each time. All 3,168 low residue
classes through modulus 256 had the asserted size.
On 656 directed lines the maximum observed variation
was six. Direct and reduced enumerations agreed on
414 and 419 signed sites at \(U=16,32\). Overlapping
windows selected 405 and 414 sites, including 109 and
97 primes by trial division. The finite Selberg
squares at 41 were 254.60826 and 251.18558, equal
exactly to their independently expanded sums and
above the respective prime counts. These are
arithmetic checks on small labels.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_sectorcost.py
~~~

The initial and extended runs used .44 CPU and .50
wall seconds on one M4 thread, peak 25,690,112 bytes.
No GPU, cloud, training or production labels. The
prime-researcher also independently checked the
conditional marginal, variation estimate, dyadic
classes at eight, error exponents and the limitation
on conditioning. The next decisive question is how
to use a revealed high target to eliminate many
patches with one operation, including setup and all
surviving offsets.
