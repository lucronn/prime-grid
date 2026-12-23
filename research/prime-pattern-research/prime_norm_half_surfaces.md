# Separate coordinate dependence in a parity sum over the signed grid

## Protocol · 2026-12-19

Try the two-direction parity telescope on the actual
[signed rectangle](prime_norm_half_quotient.md). Give
the potentials full access to both coordinates via
integer polynomials, including the valuation and
low odd-part bits of each result. Permit arbitrary
Boolean combinations and input-dependent coefficients.
The [common norm proof](prime_norm_half_flow.md)
cannot assume that adjacent edges lie on a short
list of norm levels in this test.

* Compare an explicit, low-degree rational or Boolean
  solution with the cost of the four boundary sums.
  Control the entire set of changed edges after a large
  horizontal translation. Try to place their origins
  in a small real square on exact algebraic curves by
  an integer determinant. Count powers of each gate in
  the polynomial filtration even when its reduction
  loses degree. Target \(2^{67}\) polynomial evaluations
  of degree at most \(2^{17}\) each, seeing the valuation
  and 128 low unit bits for free. Also check 192 bits
  at total degree \(2^{67}\).
* Use the actual norm population to find an odd inner
  square with an empty surrounding band, simultaneously
  for all masks with odd output. Split the auxiliary
  curves into straight lines and nonlinear components.
  Test whether a nonlinear component can transmit flow
  far without meeting another curve. Combine with the
  [line argument](prime_norm_half_diagonal.md), including
  the extra exceptional residues from the unit bits.
  Charge adaptive choices and possible visits to the
  ends of the real rectangle.
* Use integer monomial matrices through degree six,
  with \(F=y-f(x)\) of degrees one, two and three,
  coefficients with even leading term, lifts off the
  real curve and translated centers. Compare determinant
  valuations with the full filtration and an overcharge
  for the top powers. Test exact support when the box
  is small enough and loss on a wider box. Include
  vanished polynomials on a complete line, contacts of
  translated parabolas and parallel lines, and all
  small grid offsets on signed source sets. Verify the
  unit-bit exception count over both signs on reduced
  quadratics and check the four boundary cancellations
  directly. No production labels or fitted prime rates.

### Refinement before arithmetic

Use the integer filtration at auxiliary degree \(32d\)
for input degree \(d\). Test 192 low unit bits even
at \(2^{67}\) gates of degree \(2^{17}\) each. For
the deterministic version replace the global point cap
by the two-point bound on a short ellipse arc. Pair
nearby vertices after translating the sources and
test whether an odd alternating cycle can be confined
to a few lifted copies of this arc. Check coincident
copies without deleting them. Separately use spatial
separation to cover even nonempty masks. The target
side length for the integer determinant is \(2^{590}\).
On the toy grids include a long chain whose projection
winds and fails the small-arc hypothesis.

## Result

On either physical three-row law there is **no** parity
telescope of the following form for **any odd output bit**.
At every edge origin \((r,s)\) give both edge functions
access to all of the following.

* Up to \(2^{67}\) different polynomials in **both**
  coordinates, each of total degree at most \(2^{17}\).
  The coefficients may be arbitrary 2-adic numbers.
* For each polynomial value, its exact valuation and
  the first 192 bits of its odd part, or a special
  output at zero.
* Arbitrary Boolean processing, with read sharing and
  adaptive selection from the list. The entire list
  and both Boolean functions may be chosen after
  observing all actual labels.

This includes factored quotients with unrestricted
multiplicities when their parity is determined from the
valuations. It includes the raw low 192 bits of each
coordinate by taking the two coordinate polynomials.
The only point-dependent information is the displayed
list of observations. The obstruction applies to a
pointwise difference identity modulo two on the actual
finite grid. It gives no unconditional time bound for
a method computing only the aggregate, or using other
functions. The odd-output result is deterministic.
A second version excludes every nonzero pointwise
mask, including an even total, except on the
[spatial separation exception](prime_norm_half_flow.md)
below \(2^{-947545}\).

### Moving a source

Take \(k=166096420,\ X=2^{2k}\) and the [signed grid](prime_norm_half_quotient.md)
\[
 -2^{k-3}\le r<2^{k-3},\quad -2^{k-4}\le s<2^{k-4},
 \quad E(r,s)=2r^2+r+24s^2+9s .
\]
Use any binary combination \(f\) of the indicators
\([E=(N_i-31)/32]\). Its support \(S\) counts a point
only once after cancellation. Suppose the two edge bits
satisfy the identity
\[
 f(v)=P(v)+P(v+e_1)+Q(v)+Q(v+e_2)\bmod 2.               \tag{1}
\]
Here \(e_1,e_2\) are the positive unit vectors.
Compare (1) with its horizontal translate by
\(L=2^t,\ t=k-15\). On the common grid draw an
edge from \(v\) to \(v-e_1\) for a changed \(P\)
value and to \(v-e_2\) for a changed \(Q\) value.
A point in \(S\) is farther than \(2L\) from every
physical side, by \(N_i<511X/512\). Thus the interior
odd vertices are exactly the changed support
\(S\mathbin\triangle(S-Le_1)\). We will only work
in squares far inside the common grid.

## Isolating an odd core without a prime model

Let \(B=2^{590}\). Use the following local bound on
**actual** points, including for repeated labels.
For any one label at most two points lie in any
square of side \(U=2^{39}B\). Under the affine map
\[
          (r,s)\longmapsto(2(1+4r),\sqrt3(3+16s))
\]
all such points lie on the circle of radius
\(\sqrt{N_i}>2^{k-14}\). Three distinct points
are noncollinear, and their triangle has area at
least \(64\sqrt3\) by the integer determinant before
scaling. But the three chord lengths are each at
most \(32U\), so the area is at most
\((32U)^3/(4\sqrt{N_i})<1\). Consequently such a
square contains at most \(2^{24}\) points of \(S\)
since there are at most \(2^{23}\) slots.

**Close matching.** Keep separate copies at coincidences
in the multiset \(S\sqcup(S-Le_1)\). Join any two
members within sup distance \(B\). Each component
has at most \(2^{25}\) members. Otherwise the first
\(2^{25}+1\) vertices in a connected traversal all
lie in a square of side \(U\), contradicting the
bound for the two copies. At least one component
has odd cardinality when \(|S|\) is odd.

To prove the last assertion, suppose each component
has even size. In a spanning tree pair vertices at
**path distance at most two**. Indeed process the
tree from leaves to root. A child subtree leaves at
most its own root unpaired. Pair the remaining child
roots arbitrarily, using the parent for an odd one
left over. At the top the even size leaves nothing.
The resulting matching has displacement at most
\(2B\) in the grid. Add the matching by translation
of length \(L\). Their alternating cycles include
one with an odd number \(m\) of translation edges
since \(|S|\) is odd. The signed horizontal sum
of those edges has magnitude at least \(L\), forcing
\(2mB\ge L\).

Project horizontally modulo \(L\). Consecutive
translation edges now give original points of \(S\)
differing by at most \(2B\) in each coordinate
using the shortest horizontal lift. These original
points are distinct since each matching edge occurs
once on the cycle. The first \(2^{38}+1\) fit,
after lifting, in an interval of width \(U\) on
each axis. In the original grid of horizontal length
\(2^{k-2}=2^{13}L\), this uses at most \(2^{13}+2\)
shifted copies of a square of side \(U<L\).
The arc bound gives fewer than \(2^{38}\) points
in total. This contradicts the necessary length
of the cycle. The close-matching argument uses
the [translation idea](prime_norm_half_align.md)
but needs only local packing of the real ellipses.

**An empty band.** Partition one odd component into
squares of side \(B/4\) with freely chosen integer
offsets in both directions. For any specified band
thickness \(A\), the fraction of offsets putting
any component member within \(A+1\) sites of the
partition edges is at most
\[
                    4\cdot2^{25}(A+3)/(B/4).              \tag{2}
\]
When this is below one, choose an offset avoiding
all these strips, then a cell containing an odd
number of component members. Other components
cannot contribute a point to the cell since its
diameter in sup distance is below \(B\). Identical
pairs cancel, leaving odd parity. Discard at most
one outer layer to get an odd-sided square with
integer center. Thus we have a square of radius
\(R\), with an odd total of odd vertices in its
core of radius \(R_0=R-A\) and none farther out
through radius \(R\). The square and adjacent
vertices are inside the common grid by the large
side margins. We verify (2) for our required \(A\)
below.

Alternatively, on the separation event pick the
rightmost point of any **nonempty** support. It is
isolated even after the horizontal translation
since every translated point is at least \(L\)
to its left. A square of radius \(B/4\) about it
suffices directly. This simpler version with a
small exception was suggested by an independent
prime-researcher.

## From highly divisible values to ordinary curves

Normalize a nonzero polynomial \(F\) to integral
coefficients with at least one unit, removing a
fixed common power of two. This just shifts its
reported valuation. A change after translating
the coordinates by \(Le_1\) requires
\[
                   F(r,s)=0\bmod 2^a,\qquad
                       a=t-b+1,\quad b=192 .              \tag{3}
\]
The two values agree modulo \(2^t\), so a valuation
at most \(t-b\) preserves all \(b\) unit bits as
well. The implication covers a zero at either
point. Only nonconstant polynomials are needed.

Translate the local square to nonnegative coordinates
below \(B=2^p,\ p=590\). Integer translation retains
a nonzero polynomial reduction over the binary field,
since the inverse translation is integral. For
degree \(d\) put \(h=32d,\ N=\binom{h+2}2\).
Take any \(N\) sites satisfying (3) in this square
and the integer evaluation matrix of all monomials
of total degree through \(h\) on them.

The determinant is divisible by \(2^{aJ}\), where
\[
       J=\sum_{j=1}^{32}\binom{h-jd+2}2
         =5208d^2+744d+32 .                              \tag{4}
\]
Indeed write \(V_j\) for binary polynomials of total
degree through \(j\). Inside \(V_h\) take the nested
subspaces \(\bar F^j V_{h-jd}\), beginning with
\(j=0\). Multiplication is injective since \(\bar F\)
is nonzero. This retains exactly the stated dimensions
even when the degree drops on reduction. Choose a
basis adapted to the flag, extending from its deepest
space. Lift each basis element of maximal membership
level \(j\) as \(F^j\) times a polynomial of degree
through \(h-jd\). The column change is invertible
modulo two. The corresponding column of evaluations
is divisible by \(2^{aj}\), proving (4) by adding
the levels. The changed columns can be 2-adic.
The original determinant is an ordinary integer.

If nonzero, its base-two logarithm in absolute value
is bounded above by
\[
             p\,h(h+1)(h+2)/3+\log_2(N!).
\]
The first multiplier is the sum of monomial degrees.
For all \(1\le d\le2^{17}\),
\(N\le561d^2<2^{44}\), and the degree sum is at
most \((10923d+1046)d^2\). Consequently the upper
bound falls short of \(aJ\) by more than
\(20,325,761,647d^2\) bits. Thus every such
determinant vanishes. This filtration, including
the case of a degree drop, was independently audited.

All sites for that polynomial in the square therefore
lie on a nonzero **ordinary rational polynomial**
of degree at most \(32d\), by linear dependence of
the columns. This holds also when there are fewer
than \(N\) sites. Ignore empty supports. Over all
polynomials, the changed edge origins lie on curves
of total degree at most
\[
       H=32D,\qquad D=2^{67}2^{17}=2^{84}.                \tag{5}
\]
This conclusion concerns where changes can occur,
without constructing the auxiliary curves.

## Preventing transport through the nonlinear curves

Factor the auxiliary curves over the complex numbers
and drop repetitions. Lines with only one integer
point in the square can be replaced by an arbitrary
rational line through that point. Discard lines
with no integer points. Every other line already
has a rational parametrization. Assign each active
edge to a factor through its origin, breaking ties
arbitrarily. Each endpoint is on the assigned curve
or on its translate by \(-e_1\) or \(-e_2\).

Take this enlarged family of irreducible curves,
of total degree at most \(3H\), dropping repetitions
again. Mark the intersections of distinct curves.
By the plane Bézout bound there are at most
\(9H^2/2<5H^2\) marked sites. At an unmarked
vertex all incident edges use the same endpoint
curve. In particular no edge assigned to a line
can meet one assigned to a nonlinear factor there.

A simple path on nonlinear edges whose intermediate
vertices are unmarked has length at most \(3H\).
An irreducible nonlinear curve has no nonzero
integer translation stabilizer. Otherwise its
defining polynomial would be a multiple of its
translate, and comparison of top terms fixes the
multiple to one. In coordinates parallel and
transverse to the translation, periodicity makes
it a polynomial in the transverse coordinate only,
which splits into lines over the complex numbers.
Thus in a nonlinear orbit write each endpoint
curve uniquely as \(C+v\) for a translate of a
fixed representative. On an edge the difference
between the endpoint location and its translation
vector is the same at both ends. This quantity
is preserved through every unmarked intermediate
vertex. A repeated endpoint curve on the path
would repeat a vertex. There are at most \(3H\)
distinct curves. The argument includes coincident
translates, where counting intersections alone
would fail.

### Straight lines and the empty band

On every ordinary line with primitive integer step,
each observation restricts to the valuation and
unit bits of a univariate polynomial. For a modulus
\(2^q\) with \(q\ge b-1\), inspect each ball at the
coarser modulus \(2^{q-b+1}\). If its [normalized
local degree](prime_norm_half_quotient.md) is zero,
the valuation is constant there. At two indices
congruent modulo \(2^q\) the normalized arguments
agree through \(b-1\) bits, and every nonconstant
coefficient is even. Thus the \(b\) unit bits also
agree. Constant and identically zero restrictions
are harmless. There are at most \(d\) exceptional
coarse balls for one polynomial, each giving
\(2^{b-1}\) finer residues. The same count is
trivial at smaller \(q\). The two evaluations in
each changed edge bit therefore have at most
\(2D'\) exceptional classes, \(D'=2^{b-1}D\),
even for arbitrary Boolean processing.

Use the [line-support lemma](prime_norm_half_diagonal.md)
with at most \(H\) lines, this \(D'\), and the
larger marked family above. Set
\[
 \begin{aligned}
 W&=4HD',\quad T=W+8H+8,\quad K=5H^2,\\
 A&=(K+1)T+2.
 \end{aligned}
\]
Here \(A\) has 547 bits, so (2) holds. Some annulus
of width \(T\) beyond the core contains no marked
point, by considering the \(K+1\) disjoint bands.
Write \(R_1\) for its inner radius. Work at radius
\(R_2=R_1+3H+1\) inside this annulus.

For clarity, split the edges into line and nonlinear
parts. Within the annulus both parts have even
degrees separately, because their contacts would be
marked. A nonlinear component containing a vertex
of radius at most \(R_1\) cannot reach beyond
\(R_2\). Otherwise it would have a path segment
of length greater than \(3H\) with all intermediate
vertices unmarked. Thus the nonlinear part has
even total degree parity through radius \(R_2\),
by summing over the contained components and the
even vertices in the annulus. For the line part
there are no contacts for at least \(W+2H+2\)
layers beyond \(R_2\). Group parallel lines into
intercept bands as in the lemma. On the comparison
cuts all line values agree with the original changed
bits because any ambiguous assignment would be
marked. Each band has equal crossing parities on
both sides, hence even total degree parity inside.
Together the two parts contradict the odd core.
This completes the proof for (1).

## Boundary work and limits

On a full side of \(2^h\) points, pair corresponding
points in the two halves. Split the positive-local-degree
balls of the restricted polynomials down to depth
\(h-b\) and enumerate the \(2^{b-1}\) half-period
classes per surviving ball. Outside these classes
the pair values cancel. Thus at most \(8D'\)
endpoint evaluations over all four sides are needed,
in addition to preparing the polynomials, evaluating
their coefficients on the sides, and inspecting at
most \(1+2d(h-b)\) tree nodes per nonconstant
polynomial per side. A constant restriction needs
no splits. These counts need not be small for long
unit words. They charge the worst-case work even
when the endpoint parity is zero. There is a much
smaller [boundary algorithm](prime_norm_half_align.md)
for specific low-degree shifted arguments.

The theorem excludes up to \(2^{67}\) distinct gates
of the specified size even with all the coefficients
given. Explicitly visiting more gates once, at one
bit per gate and 320 GB/s, costs over 667 days.
Compressed higher-degree evaluation, nonpolynomial
queries and direct aggregate identities remain open.
No bit of improvement to the [direct calendar](prime_near_precision.md)
has been demonstrated. With zero prior exclusions
and Dirichlet GRH the [full-width mixed model](prime_norm_half_quotient.md)
requires a complete reader within 16,196,707–17,719,841
seconds after setup, per-position costs, a T4 primary,
signed independent replay and 75 days reserve.
Its conditional net floor is .5024741660. If only
an all-zero reply is possible for an exact reader,
the natural-address decoder can succeed on that reply
only at its fixed first B address, with prime probability
below \(1.341\cdot10^{-7}\) under the same prime law.

## Replay

Use the [single-thread runner](prime_norm_half_jump.md)
with [prime_norm_half_surfaces.py](prime_norm_half_surfaces.py).
The integer matrix checks covered 81 wide and 81
narrow grids, including 54 reductions losing degree.
Three generic lifts failed an overcharge using the
reduced degree in (4). The area calculation passed
3,018 triples. Of 128 shifted source patterns 74
contained coincidences. There were 29,376 safe cell
offsets. A long chain with many points per period
defeated the local matching conclusion when the
packing bound was removed. The contact checks found
1,644 nonlinear components, 1,568 using several
edges, after separating 740 touching edges. On
1,000 side restrictions, 61,240 pairs canceled
before reading the 2,760 remaining pairs. Using
the unadjusted precision would have missed 1,888
changing pairs. The low-priority checks took .29
M4 CPU seconds, .32 wall seconds and 37,650,432
bytes peak RSS. No measured toy frequency enters
the proof.
