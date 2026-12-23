# How many convex regions can certify the absence of a Gaussian pair?

## Protocol · December 20, 2026

The [partial-coordinate decoder](prime_norm_window_wheel_quarticresidue.md)
still has \(2^{138662164}+1\) input classes. A possible
escape is to reject whole groups with no individual
coordinate or lattice work. The earlier
[adaptive box calculation](prime_norm_window_wheel_quarticboxfloor.md)
charged each distinct modular hit. Now allow an exact
modular emptiness query at cost one, regardless of how
many points or steps it takes to answer.

Use \(R=2^{2a},M=R/16\), \(w=y/4,\ x=1+8h\), and
one prime or composite quartic N in the panel. The
signed arc is \(h=(\pm\sqrt{N-16w^2}-1)/8\) over
the M integers in \([2M,3M)\). Test arbitrary convex
regions, tilted or axis-aligned, with holes in the set
of positions claimed. Require coverage of each w within
one vertical unit of its arc value, using a congruence
class compatible with the graph at that w. Allow any
number of simultaneous linear dyadic congruences in w,h
and an adaptive square test modulus. Permit single
queries for isolated positions or actual hits.

1. Derive the exact pooled second moment of square
   windows on the implicit root graph, including low
   w prefixes. Check all dyadic window and prefix sizes
   for small complete periods, nonzero target constants
   and a flat negative control. Check the valuation of
   mixed differences and the distribution it implies.
2. Show a feasible affine dyadic class traces at most
   two equal-step progressions on w. Test primitive
   constraints and intersections independently on
   complete small graphs. Check the maximum index of
   such a class against the step from a three-point
   determinant. Preserve sharp examples and any failures.
3. Use curvature and the triangle of three covered
   positions to fit axis-parallel squares. Require a
   price of order at least \(M^{1/6}\) per complete
   central arc at the base precision. Test both signs,
   multiplier endpoints, arc tolerances, thin and wide
   triangles. Account for all slopes, gaps, classes and
   possible overlaps. Seek the same exponent when the
   test precision grows with the class index. Count
   explicit constants including the largest first-bin
   bound. Check a small actual cover with free exact
   rectangle queries. Do not treat this restricted
   coverage result as a general primality lower bound.

Use exact algebra and small controls on one low-priority
M4 thread. No cloud, GPU or physical verdict. Report
conditional discovery cost including proof and replay.

## Lower bound with free modular emptiness

One complete central arc at the first physical exponent
needs **more than \(2^{27682725}\)** queries in this
model. The same bound allows a more precise test on a
more restrictive affine class. No modular hit is charged
individually within a region. This rules out using convex
exclusions alone to supply the missing coordinates.

Write \(b=(N-1)/16\). At each power of two Q define
the integer graph modulo Q by
\[
 H(w)+4H(w)^2=b-w^2\pmod Q .
\]
The left side is a permutation because the difference
quotient is odd. The graphs nest. A regional query
specifies any convex set in the real \((w,h)\) plane
and simultaneous affine congruences modulo divisors of
Q whose joint solution is a translate of a lattice of
index I. It must contain no integer point satisfying
both those restrictions and \(h\equiv H(w)\bmod Q\).
A position w can be discharged by this query if

* its modular point \((w,H(w))\) satisfies the affine
  restrictions, and
* the convex set contains some point over w within one
  vertical unit of the chosen signed arc.

One can pay one unit for an individual position instead.
The rule allows holes in the covered set, overlapping
regions, any tilt, either sign and arbitrary adaptation.
We require coverage for one chosen sign on the full
central interval. The bound includes the use of the
nearest integer in place of the exact arc. It addresses
a geometric scan, leaving algebraic cancellation and
oracles for the exact nonlinear curve open.

Let \(C=2^K,\ K\ge0\). Allow test depths up to
\[
                 Q\le MC\max(1,\sqrt{I/2}).             \tag{1}
\]
This is the modulus after the division by 16. Allowing
\(Q\le MC\) alone is a special case. In particular the
extra precision may depend on the data and the region.

### Exact variance of modular windows

For a difference \(\Delta_t\) the graph changes by
a multiple of the two-part of t. Taking two differences
of the equation gives an odd multiple of
\(\Delta_s\Delta_t H\) equal to
\(-2st-8\Delta_sH\Delta_t H\) modulo Q. Consequently
\[
 \nu_2(\Delta_s\Delta_t H)=1+\nu_2(s)+\nu_2(t)
\]
truncated at \(\log_2 Q\). For fixed nonzero t,
\(\Delta_t H\) is uniform on one residue class of
step \(d=\min(Q,2^{1+\nu_2(t)})\), each value d times.
Indeed two arguments agree in the difference value
exactly when they agree modulo \(Q/d\).

For dyadic \(D\mid B\mid Q\), count w in a cyclic
horizontal interval of B integers starting at i,
\(w\equiv s\bmod D\), whose graph value is in a cyclic
interval of B integers starting at j. Call this count
\(F_{ijs}\). Across all \(Q^2 D\) starts and residues,
\[
 \sum_{i,j,s}\left(F_{ijs}-\frac{B^2}{QD}\right)^2
                    = B^2(Q-B).                       \tag{2}
\]
To see this, the diagonal in the sum of squares
contributes \(QB^2\). Distinct offsets in the horizontal
window can pair only when they differ by a multiple
of D. For their difference \(0<|t|<B\) we have \(d\mid B\).
Among pairs of vertical offsets exactly \(B^2/d\)
have the required difference modulo d, each attained
d times over horizontal starts. Hence the off-diagonal
contribution is \((B^2/D-B)B^2\). Subtracting the
squared mean gives (2). At most \(Q^3 D^2/B^2\)
triples are empty.

### Reduction of all affine restrictions at once

Cancel the common power of two in each congruence.
With odd coefficient on w and even coefficient on h,
substitution of H gives an isometry in the two-adic
metric, hence a single class. With odd coefficient
on h, write \(h=rw+s\). The resulting quadratic in w
has leading coefficient \(1+4r^2\) and linear coefficient
\(r(1+8s)\). An odd linear coefficient gives at most
two simple roots, each lifting uniquely. Otherwise
complete the square after normalizing the leading term.
A zero square residue gives one class. For a nonzero
residue remove its even valuation \(2j\) and divide
the root by \(2^j\). The odd roots up to sign agree
modulo half the remaining modulus, with the one- and
two-bit cases immediate by direct inspection.
Thus the trace is a union of at most two equal-step
classes. Intersect all restrictions by taking the
finest step and retaining only classes satisfying the
others. Merge siblings at the end. Write D for this
minimal common step.

For each surviving class the lattice contains the
first displacement between graph points at \(w,w+D\)
and the vertical second difference at \(w,w+D,w+2D\).
It also contains \((0,Q)\). The valuation identity gives
\[
                     I\le D\min(Q,2D^2).
\]
This is sharp. Restrict w to a class modulo D and h
to its secant line modulo \(\min(Q,2D^2)\). The slope
is integral and the second differences vanish at that
precision. In particular (1) implies \(Q\le MCD^{3/2}\).
For every D lift all the tests to the one common level
\(Q_D=MC\,2^{\lfloor3\log_2(D)/2\rfloor}\). Every
deeper point on the same w class satisfies the original
congruences. Emptiness persists without summing over Q.

For two distinct minimal classes separated by a
difference whose two-part is F, even \(I\le DF^2\)
holds, with \(F\le D/4\). Lift the graph to arbitrarily
high precision. Its first divided difference at x,y is
\(-(x+y)/(1+4(H(x)+H(y)))\). At fixed x the difference
between this expression at y and at z has two-adic
order exactly \(\nu_2(y-z)\), by the odd denominator
and divisibility of \(H(y)-H(z)\). Thus the three-point
determinant has order equal to the sum of the orders
of the three pairwise differences. Apply this to the
two representatives and the first plus D. The example
\(w\equiv0\bmod F\) with the secant through 0,F
modulo \(DF\le Q\) attains the bound. The residual
has order \(\nu_2(w(w-F))\), giving precisely classes
0 and F modulo D on that progression.

### From square windows to arbitrary convex exclusions

Let \(A_0\) be the least dyadic integer at least
\((16 M^5 C^3)^{1/6}\). Put \(A=D A_0,\ B=A^2/M\).
At the physical sizes \(D\mid B\) and \(B\ge1\).
For one progression in one task, take the extreme
covered positions, and a covered w at distance at
least \(16A\) from both. Thus \(A\le M/32\), so
\(B\le A/32\). The absolute slope of the arc is
\(2w/\sqrt{N-16w^2}<3/5\) and its absolute second
derivative \(2N/(N-16w^2)^{3/2}\) exceeds \(1/R\)
with fixed sign. The signed distance vertically
between the chord and the middle arc point has
magnitude at least the product of the two horizontal
distances divided by \(2R\), by comparison with the
quadratic of curvature \(1/R\). Moving all three
vertices by at most one vertically leaves a gap
at least \(8B-2\) and chord slope of magnitude below one.

Convexity supplies the entire triangle. Throughout
\([w,w+2A]\) its thickness is at least
\(7(8B-2)/8\). For every one of the A integer starts
\(i=w,\ldots,w+A-1\), the chord varies by at most B
over the next B positions. Hence there is a common
vertical interval longer than \(2B\) throughout that
square width. At least B integer starts j therefore
give empty modular squares at step D and level \(Q_D\).
All starts for one w are distinct modulo the period
since the horizontal length is small and \(B<Q_D\).

Count each interior w just once at that D. A triple
\((i,j,s)\) can be charged by at most \(A/D\) original
w, since the horizontal start pins w to A consecutive
positions in its progression. There is no wrap ambiguity
on the central period of M positions. By (2) all such
interior w at that D together number at most
\[
 \frac{Q_D^3D^2}{B^2}\frac{A/D}{AB}
 \le \frac{M^6 C^3}{A_0^6} D^{-1/2}.
\]
Summing over **dyadic** D costs a factor below four.
Thus fewer than \(M/4\) positions are ever interior.
The remaining positions within \(16A\) of either
endpoint contribute at most \(32A_0\) per progression,
at most \(64A_0\) per task. This also handles tasks
too short to have an interior. In particular the
query count is strictly greater than \(M/(128A_0)\).

At \(a=83{,}048{,}202,\ \log_2 M=166{,}096{,}400\)
the rounded bounds are

| extra bits K | log base two of A₀ | query count exceeds |
| ---: | ---: | ---: |
| 0 | 138413668 | \(2^{27682725}\) |
| 27434237 | 152130786 | \(2^{13965607}\) |
| 50000000 | 163413668 | \(2^{2682725}\) |

The prime-researcher agents supplied the variance,
the extra multiplicity from horizontal starts, the
affine trace and independent curvature checks. A
tilted rectangle argument also gives the base exponent.
Using inscribed squares avoids a sum over their slopes.

## Finite checks and decision

The [replay](prime_norm_window_wheel_quarticconvex.py)
checked 866,388 mixed differences and 240 moment
identities covering 3,453,072 windows. The flat control
gave 2,048 against a predicted 512. All 41,184
single-class and 2,796 two-class traces met the index
bounds, with 54 and 39 sharp examples. All 6,144
triangle checks passed using outward integer bounds
on both signs and at both multiplier extremes.

On four signed arcs per height, the optimum consecutive
axis-aligned cover of the nearest-integer graph used
9 to 13 queries at height six, 19 to 32 at seven and
46 to 49 at eight, on 256, 1,024 and 4,096 positions
respectively. Extend each interval until the first
nonempty bounding rectangle, using a single explicit
visit when even a singleton fails. This greedy rule
is optimal for that comparison by heredity under
restriction. All four real hits across these controls
matched direct equality. The small counts measure the
restricted cover and give no target timing.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticconvex.py
~~~

One M4 run used .85 CPU and .96 wall seconds, peak
56,393,728 bytes. No GPU, cloud or physical verdict.
Retire convex emptiness alone at these precisions.
Keep the [mixed price](prime_norm_window_wheel_quarticportfolio.md)
of 228,403 to 233,079 projected years at .506294409
under its existing assumptions, including proof and
independent replay. Next check whether the actual
mixed queues allow concurrent verification without
losing the guaranteed list or adding waiting time.
