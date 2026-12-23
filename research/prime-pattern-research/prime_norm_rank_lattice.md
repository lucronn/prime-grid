# Prime yield from adaptive filters with false positives

## Protocol · 2026-12-19

An [exact reader](prime_norm_interpolate.md) may fail
because even one false positive invalidates its answer.
Test a weaker requirement. A filter may admit arbitrarily
many composites, provided a draw from the resulting
distribution has high enough prime probability to justify
a full primary.

In a fixed slope, slot and passing guard residue allow
a decision tree using integer affine registers and floors.
Each path has a unique integer lift of its anchor index.
Allow general weights with convex superlevel sets in
these lifted coordinates on each path, including constants
on disjoint leaves. Compare with uniform selection on the
whole cohort. Condition on prior failures and allow each
new law to depend on them. Price the same full primary
on every submitted label and one independent replay on
success. Reject the claimed annual half odds for a class
if even free sampling and perfect execution fall short.

Try partitioning the integer points of each lifted cell
into disjoint long lines, a small relative loss, and a
bounded absolute number of exceptions. If a dual vector
is short, cut the cell into lower-dimensional sections.
Otherwise use nearest-plane rounding and the inner ball
of a maximal simplex. Prove every constant, covering
translated and lower-dimensional lattice sections. Test
\(L=2^{800}\), relative loss \(2^{-12}\), at most
120,000 lifted dimensions and at most \(2^{1000000}\)
leaves. Allow a factor \(2^{7000000}\) in the maximum
weight above uniform, with a second case at 60,000
dimensions in a low fiber. Try for a .125 cap. Charge
the totient ratio for **every** prime in the projected
line step. Verify the calendar using the earlier
outward price functions.

Check geometry on inexpensive exact models before
using any physical constants.

* In dimension two use all integral shears from −3
  through 3, three shifts of the origin and scales
  1 through 16 of a right triangle. Use horizontal
  and sloping chords and a primitive projection to
  the scalar label index. Check uniqueness, contiguity,
  arithmetic steps, thickness, the count of short-line
  points and decomposition by levels of a nonconstant
  affine weight. Use a thin rectangle and a single
  point as controls. Exercise a noninjective projection.
* Independently check the thick-cell inequality on
  integer triangles with both legs at least \(2^{20}\)
  by floor sums, avoiding a large grid. Test lengths
  2, 5, 16 and 127, translated origins, and both axes.
  Check the short dual slicing count for thin triangles
  using exactly the same coordinate normalization.
  Verify the lattice volume and rounding estimates on
  small skew bases and translations. A count based
  only on the longest physical edge should fail.
* On actual small progressions \(31+24^2j\) compare
  exact FLINT labels, direct weighted sums and integrated
  counts over long and short lines. On the toy stress
  panels choose length 3 and include disjoint integer
  floor cells with negative numerators. Do not use
  the observed prime fractions to infer physical yield.
  Reject any decomposition on one mismatch.

### Sensitivity before further evaluations

Use the same guard population, one million branch
bits and seven million bits of possible concentration.
At dimensions 1, 64, 1,024, 8,192 and 60,000 increase
the progression length until the rounded exception
bound just fits. Allow \(2^{-36}\) each for the
relative and absolute losses up to 8,192, and
\(2^{-20}\) each at 60,000. Price the resulting
upper bounds without credit for screening time.
These comparisons explore how the proven bounds
vary with dimension. They do not measure classifiers.

## A lattice decomposition with two explicit losses

Let \(\mathcal S\) be the finite intersection of a
convex region with a translate of a full lattice in
dimension at most \(r\), for integer \(r\ge1\).
Fix integer \(L\ge2\) and \(0<\epsilon<1\).
There is a collection of **disjoint** ordinary
arithmetic progressions in \(\mathcal S\), each of
at least \(L\) points, leaving at most
\[
             \epsilon|\mathcal S|+
             (9Lr^4/\epsilon)^r                              \tag{1}
\]
points uncovered. The proof is existential. It does
not require finding the progressions efficiently.

### Normalization and the short dual case

Ignore empty sections. Work in the affine hull of
the lattice points. Its direction is spanned by
lattice differences, so intersecting the lattice with
this hull again gives a translated full lattice in
the new dimension \(d\). Replace the region by the
convex hull of its lattice points. This preserves
the set, even for strict inequalities. Keep a
singleton as one absolute exception.

In positive dimension take a simplex of greatest
volume with vertices among the points. Send its
vertices affinely to \(0,e_1,\ldots,e_d\). In these
coordinates the hull \(C\) is inside \([-1,1]^d\),
since replacing vertex \(e_i\) by any point multiplies
the volume by the absolute value of coordinate \(i\).
The simplex contains a ball of radius \(1/(2d)\)
centered at \(c=(1/(2d),\ldots,1/(2d))\). The
distance to the inclined face is \(1/(2\sqrt d)\).
Transform the lattice as well. Call its difference
lattice \(\Lambda\) and let \(\delta\) be the length
of a shortest nonzero dual vector.

If \(\delta\le4Ld^{7/2}/\epsilon\), cut along that
dual vector. The scalar products on the lattice
translate differ by integers. The number of nonempty
slices is at most
\[
          1+2\sqrt d\,\delta\le9Ld^4/\epsilon .
\]
Recurse independently on each lower-dimensional
slice. The affine map back preserves all progressions.

### A short primal direction and rounding

For a lattice in Euclidean dimension \(j\), a
shortest nonzero vector has length at most
\(\sqrt j\,\det(\Lambda)^{1/j}\). Indeed a cube of
volume greater than the determinant contains two
points differing by a lattice vector, by integrating
its translates over a fundamental domain. Pass to
the limit. Applying the same statement to the dual
gives the upper \(j/\delta\) on the primal minimum.

A shortest vector is primitive and extends to an
integer basis. Project orthogonally to its complement,
where the projected lattice has full rank and its dual
is the old dual intersected with this subspace. Its
new dual minimum is at least \(\delta\). At each
stage choose a shortest projected vector and lift
it into the current lattice. Induction gives a basis
with orthogonalized lengths at most \(j/\delta\)
at the stage of remaining dimension \(j\).
Rounding in reverse order along these orthogonal
directions leaves a residual of length at most
\[
        \rho=\frac{\sqrt{\sum_{j=1}^d j^2}}{2\delta}
                \le\frac{d^{3/2}}{2\delta}.
\]
This bounds the covering radius for any translate.

### The thick case

For \(\delta>4Ld^{7/2}/\epsilon\) take a shortest
primal vector \(v\). Put
\(\beta=2Ld^2/\delta,\ \gamma=2d\rho\).
Write \(C_s=c+s(C-c)\). Any lattice point in
\(C_{1-\beta}\) has its next \(L-1\) translates
by \(v\) inside \(C\), by the inner ball and
\(\|v\|\le d/\delta\). Take every full line
parallel to \(v\) containing at least \(L\) points.
The points on each line are consecutive by convexity
and primitivity. Distinct lines are disjoint.

The Voronoi cells of the lattice points in \(C\)
are contained together in \(C_{1+\gamma}\). Those
of the points in \(C_{1-\beta}\) cover
\(C_{1-\beta-\gamma}\), since adding a ball of
radius \(\rho\) to the latter fits in the former
inner region. Each cell has volume equal to the
lattice determinant, with ties of measure zero.
Hence the fraction of points on long lines is at least
\[
 \left(\frac{1-\beta-\gamma}{1+\gamma}\right)^d
        \ge1-d(\beta+2\gamma)>1-\epsilon ,
\]
using \(d(\beta+2\gamma)\le4Ld^{7/2}/\delta\).
This works independently of the shift. Sum the
relative loss over disjoint thick sections. The
recursion has depth at most \(r\) and branching at
most \(9Lr^4/\epsilon\), bounding the total number
of singleton leaves as in (1).

## From paths to selection laws

Fix a slope, slot and passing guard residue as in the
[single-index proof](prime_norm_interpolate.md).
The remaining input \(x\) varies over a consecutive
interval of \(n\ge2^{114094290}\) integers. A path
with \(f\) quotient operations and convex branches
is the projection of a convex integer set of dimension
at most \(r=f+1\). The lifted point is unique for each
input, from the successive floor conditions. More
generally require an injective affine projection to
the input, so that a nonconstant lattice progression
projects to distinct labels. Multiple witnesses per
input could otherwise charge the same label repeatedly.

For an arbitrary nonnegative probability mass function
\(w(x)\), assume each superlevel set \(\{x:w(x)>t\}\)
is a disjoint union of at most \(B\) such projections.
The witnesses and regions may change with \(t\).
This covers a uniform draw on accepted leaves, or
weights with convex superlevel sets on each lifted
path. Assume \(\max w\le 2^b/n\). The uniform draw
on survivors satisfies the cap whenever their fraction
is at least \(2^{-b}\).

For a projected progression with \(J\ge L\) terms
the positive label step after orientation is
\(s=mP_g u\), where \(1\le u<2^{114094291}\)
by the [guard width](prime_shared_inverse.md).
All prime factors above \(2^{27}\) must divide \(u\).
Using the [Mertens upper bound](quadratic_line_radius_strip_square_budget.md)
through that cutoff, and \(1-\prod(1-z_i)\le\sum z_i\)
on the rest, gives
\[
 \frac{s}{\varphi(s)}
 \le\frac{1.782(27\log2)(1+1/(2(27\log2)^2))}
          {1-114094291/(27(2^{27}-1))}<34.5 .
\]
A common factor of the first term and the step
permits at most one prime. Otherwise the
[interval Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
on an interval of length \(Js\) bounds the fraction
of primes by \(69/\log J\). Apply (1) separately
to each part at level \(t\). Integrating in \(t\)
gives the prime probability bound
\[
 \boxed{\displaystyle
 \Pr(\mathrm{prime})\le \frac{69}{\log L}
         +\epsilon+\frac{2^b B}{n}(9Lr^4/\epsilon)^r.}       \tag{2}
\]
Indeed the integrals of superlevel sizes sum to one
and their vertical extent is at most \(2^b/n\).
The same calculation for unnormalized randomized
acceptance masks can average the prime and survivor
counts over seeds before dividing. Use the reciprocal
of the **overall** survivor fraction in place of
\(2^b\) if the per-seed leaf and dimension bounds
are uniform.

For \(L=2^{800},\ \epsilon=2^{-12},\ r\le120000\)
the absolute exception per piece is below
\(2^{884\cdot120000}=2^{106080000}\). Even with
\(B\le2^{1000000},\ b\le7000000\) the last term
of (2) is below \(2^{-14290}\). Rounding that term
up to \(2^{-12}\) gives a prime probability below
**.124921**. A uniform choice from a whole accepted
guard class has the stronger direct bound
\(58/(114094290\log2)<.000000734\), since the
unsubsampled step has the original prime support.

On a fixed high fiber substitute \(s=F^2K u\)
with \(u<2^{55535464}\) in the ratio calculation,
giving \(s/\varphi(s)<34\). Here \(n\ge2^{55535463}\).
Use \(r\le60000,\ B\le2^{96000},\ b\le500000\)
and the same \(L,\epsilon\). The margin in the
absolute loss is 2,139,463 bits. Using 68 in (2)
gives a prime cap below **.123118**. Both calculations
allow arbitrary choices of the conditioning class
provided the resulting draw inside it obeys the
specified restrictions. Extremely concentrated
single guesses and general nonlinear rankings need
a different argument.

## Full-primary calendar

Each conditional draw can use the preceding failures.
If each obeys the .125 cap, successive conditioning
bounds \(k\) attempts by \(1-(7/8)^k\). Charge each
attempt a full primary and on success one independent
replay using the [existing prices](prime_norm_budget.md).
Both cost 553,315,605 squares at .0066899224 T4
seconds each and 774,438,373 linear steps at zero
or .001 T4 seconds each. Include 75 reserve days,
two setup hours and 12 or 60 seconds for input.
With perfect execution and free candidate selection,
a 365-day year permits five or four primaries,
giving ceilings **48.7092% and 41.3819%**.
At least six primaries would be needed, costing
at least 1.02665 or 1.19843 years with replay.
These are optimistic necessary costs. A new
screen affecting the actual law of which candidates
reach full primaries must be included in that law.

For the same guard-class leaf and concentration
allowances, the [outward price calculation](prime_norm_rank_lattice.py)
also gives the following sensitivity. The line
exponent is the largest fitting the per-dimension
rounded loss used in that calculation. Prime caps
round up, times round down in 365.25-day years.

| Lifted dimension | Line exponent | Prime cap | Primaries required at least | Years at the two prices, at least |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 106,094,210 | .000000939 | 738,720 | 86,650.58 / 104,779.14 |
| 64 | 1,657,654 | .000060053 | 11,543 | 1,354.29 / 1,637.58 |
| 1,024 | 103,523 | .000961584 | 721 | 84.89 / 102.61 |
| 8,192 | 12,854 | .007744357 | 90 | 10.87 / 13.11 |
| 60,000 | 1,680 | .059255454 | 12 | 1.73 / 2.04 |

The trial minima use the unrounded upper bounds.
The increase in these upper bounds at larger
dimension measures the weakening of the proof.
It supplies no evidence of higher actual prime yield.

## Checks

The [replay](prime_norm_rank_lattice.py) matched
direct FLINT-weighted sums on 1,016 panels with
62,713 point visits and 1,519 distinct labels.
There were 107,250 long and 40,081 short line levels,
including both signs of the projected step.
The two independent floor-sum orientations agreed
on 48 thick cases and 48 sliced cases. The
longest-edge control failed in 21 cases. All
11,340 skew-lattice rounding tests passed.

Use the [single-thread command](prime_norm_merge.md)
with SCRIPT set to prime_norm_rank_lattice.py.
The initial replay used .47 CPU and .48 wall
seconds. Adding the sensitivity calculation and
reversing the triangular sum used .47 CPU and .49
wall seconds. Total **.94 M4 CPU seconds**, .97
summed wall seconds and 51,576,832 bytes peak RSS.
The explicit dimensional bound follows from the
proof. The reduced panels test its arithmetic
and the transfer from lines to weighted labels.
