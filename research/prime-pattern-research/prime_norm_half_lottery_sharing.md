# Sharing the angular calculation

## Protocol · 2026-12-20

Use the [fixed-turn polynomial](prime_norm_half_lottery_grades.md)
with the [unguarded two-packet law](prime_norm_half_lottery_runs.md).
The target is a signed representation parity for each retained
label. Charge grouping, exception correction, reduction, root
recovery, screening, primary proof and independent replay.

* Classify exact isometries preserving the nested spaces of
  frequencies for the selected binomial lifts and the projection
  of all binomial products. Include constants, the actual chart
  offsets, different radii, both branches and reflection.
  Test whether one can align groups by rational angle changes
  at the price of enlarging local grids. Count how many
  reductions a direct grouping could save.
* Use all polynomials through degree \(n\) integral on the
  specified local conic points. Derive the optimal local
  evaluation determinants on the dyadic chart, at three for
  one and two signs, and at odd primes with unit label. Use
  Laurent Vandermonde and an independent integral matrix check.
  Compare one label and a merged reflected pair with the
  earlier binomial bound. Test the dependence on an arbitrary
  union of low addresses. Compare grouping by cardinality to
  grouping by a common low prefix and to arbitrary rational
  rotations and reflections. Account for split prime
  denominators introduced by rotations.
* Look for a common low-norm polynomial serving many turns
  of the same chart. Compare the leading lattice to lower
  harmonics evaluated at several radii. Try to rule out
  sharing on a specified number of turns or find a
  constructive example. Include actual lifts, direct
  comparison and limitations of any claimed obstruction.
* Seed 170. Exhaustively check both branches through \(S=64\)
  for the first-grade flags and up to degree 12 for top
  lattices. At small orders compare complete dyadic local
  determinant minima for arbitrary address subsets through
  eight residues by dynamic programming and by direct
  evaluation. Check primes 2, 3, 5, 7, 11 and 13, including
  at least one true multiple-hit panel. Compare all recovered
  integer sites, after unfolding the reflected sign, to
  direct signed enumeration on small complete windows.
  Include planted endpoints and certified empty turns at
  scaled legal widths. Require exact recovery including
  cancellations. Reject a guarantee on any discrepancy.
* For physical comparisons use \(n=2,4,8,32,17934\)
  and powers of two from \(2^{19}\) through \(2^{27}\).
  Bound the large-prime tail analytically using a short
  initial sum. Check both sides of each integer crossing
  or report a bracket. Optimize the combined group count
  and dense rank cost. Retire a method when even the
  stated implementation's minimal data movement rules
  out a year. Use no full-size labels, GPU or cloud work.

## Refinements before numerical work

Use \(m=2n+1\) real coordinates \(1,\operatorname{Re}U^j,
\operatorname{Im}(U^j)/\sqrt3\) on \(U=X+\sqrt{-3}Y\).
For a single label compare \(g=1,2,4\) charts per
calculation. Fold branch one by \(R:(X,Y)\mapsto(-X,Y)\).
On the folded branch use the involution
\[
  T:(X,Y)\mapsto((X-12Y)/7,-(4X+Y)/7)
\]
to take both parities of the first folded coordinate
to the even one. In the four-chart case use rational
coordinates with denominator seven and test both
inverse images. At primes through \(m\) with a unit
label, use the full local conic at the good primes.
At seven for four charts include both valuation shells.
Use the integral physical basis at other good rational
primes. For the physical prime search remove known
composites with a divisor through \(m\) before these
calculations. Count that screening cost. For small
checks keep every label, skipping division at the bad
primes and using denominator clearing at seven where
needed. Check exact multiplicity on unfolding, including
when a label has a factor seven.

Use six turns at small \(S=2,4,8\), origins 4, 0,
20 from the preceding replay, plus 3, 8, 6. Include
both branches in every panel. First use order five.
Compare the same output sets for the three group sizes.
Check determinant and norm bounds individually. If a
sufficient norm bound fails, report how many rows
still certify directly and use a larger order or full
enumeration for the remaining small controls. For the
physical tail compare exact excesses over ordinary
factorials through 4096 and integrate a bound on the
rest. Include an independent small-order computation
of the whole product.

A separate test uses the first four edge coefficients
of one ordinary-grid integer-valued polynomial on four
or more turns. Test the dyadic difference identities
and the two-by-two minors, including degrees with
vanishing leading coefficient on one ellipse. Do not
transfer a restriction on ordinary-grid polynomials to
all polynomials integer-valued only on the prescribed
local conic points.

## Result

The exact angular lattices distinguish all chart and
label pairs under filtration-preserving isometries.
A larger lattice of allowed evaluation points permits
actual reuse by reflection and a rotation with
denominator seven. On six complete small panels,
the four-chart construction recovered the same
44 signed sites and ten odd positions as direct
enumeration, using 86 reductions against 336.

At the physical orders most of the saving comes from
using the full local conic constraints at each prime.
At \(n=2^{21}\) this lowers the sufficient exponent
of the chart count from 83,048,209 to **83,048,199**
on the screened labels. Two- and four-way folding
give the same effective exponent there. On the tested
grid the lowest total dense entry count uses
\(n=2^{26}\) with a further one-bit saving from folding.
Even allowing arbitrary rational angle changes gives
a bound against making the reduction count affordable.
A separate calculation limits sharing a single
ordinary-grid polynomial across turns.

## Exact isometries

Use the [signed notation and top lattices](prime_norm_half_lottery_grades.md).
With \(S=2^s,\ C=8S,\ \omega=\sqrt{-3},
z=2\lambda+\omega,\ L=\sqrt\ell/(384S^2)\), write
\[
 X=24v+12e-2,\quad Y=16t+3,\quad
 U=X+\omega Y,\quad U\overline U=\ell=96(E+iF)+31.
\]
The integer chart coordinates are defined by
\((v,t)=P+S(x,\lambda x+4Sy)\), with one chosen
\(v\bmod S\). The \(S\) slopes on a branch cover
one residue modulo four in \(\mathbb Z/(4S)\).
Across both branches these are all odd slopes.
Let \(n\) be the degree and \(m=2n+1\).

Consider either the previous triangular selection
of two binomial lifts at each grade, or the image of
all products \(\binom xa\binom yb,\ a+b\le n\).
An isometry of the angle-mean-square lattices preserving
all lower degree spaces must preserve the area of the
top quotient. By the [index formula](prime_norm_half_lottery_grades.md)
it is proportional at fixed \(n\) to
\(\ell^n/S^{4n-1}\). Since \(\ell\) is odd, this
determines both \(S\) and \(\ell\).

Even the centered top shape at one order \(j\)
determines the slope up to sign. After extracting
\(L^j/j!\) the lattice \(\Gamma_j\) is, at two,
the primitive line through \(z^j\) modulo
\(C2^{\nu_2j}\). Indeed every other generator is
zero modulo that precision, and the index has
exactly that two-part. At three the lattice is
\(\mathbb Z_3+3^{\nu_3j}\omega\mathbb Z_3\),
and it is full at other odd primes. Any isometry
of such plane lattices is a rational norm-one
multiplier, possibly with conjugation. Its denominator
can have prime factors only two and three from
the index. The norm equation excludes three.
A dyadic solution of \(a^2+3b^2=1\) is \(\pm1\)
or one of \((\pm1\pm\omega)/2\) in complex notation.
For a nontrivial minimal denominator both numerators
are odd, so the squared denominator is four modulo
eight. A half unit sends \(z^j\), whose coordinates
have opposite parity, outside \(\mathbb Z[\omega]\).
The previous identity
\[
 \nu_2\det(z(\lambda)^j,z(\lambda')^j)
       =1+\nu_2(\lambda-\lambda')+\nu_2 j
\]
then forces \(\lambda'=\lambda\bmod4S\) or
\(\lambda'=-\lambda\bmod4S\) after conjugation.
This uses the added valuation of \(j\) in the
binomial index. Dropping that factor would give
spurious coincidences at even orders.

The constant term removes the apparent reflection.
Normalize the overall sign to fix 1. For the selected
triangular basis, degree one is precisely the integral
affine forms in \(x,y\). An orthogonal map there must
take the physical affine grid to its counterpart by
duality. Independent sign changes on \(X,Y\) are the
only centered possibilities. All our grids have
\(X=-2\bmod12,\ Y=3\bmod16\), excluding both flips.

For the full binomial image, cancellations of higher
terms could enlarge the affine part. Locally at two
all its affine restrictions are still integral in
\(x,y\). At each \(y\) the two simple roots for \(x\)
are unit-separated on the conic. At three, in \(v,t\)
coordinates, take \(t=0,1,-1\). The corresponding
simple solutions \(v=e+2t^2-E-iF\bmod3\) are three
affinely independent points modulo three. They
force integrality of the affine coefficients there.
At every odd prime the projected affine linear
lattice for fixed label is chart independent. Changes
of chart are invertible integral affine maps locally,
including the half-step change of branch in \(v\).
The projected lattice is invariant under conjugation
by \(t\mapsto-t-3/8\). After removing conjugation any
orthogonal map on the first harmonic therefore has
integral trace at every odd prime. From \(2a\) and
\(a^2+3b^2=1\) both entries are integral there.
The same dyadic argument excludes half units. The
affine condition at three excludes flipping \(X\)
and that at two excludes flipping \(Y\). Thus identical
filtered lattices require the same branch and chart
in both models. This concerns exact filtered reuse.
Arbitrary unfiltered changes of basis are a separate
question.

## A basis from the actual local conic

Instead of requiring polynomial integrality on the
entire ambient grid, require integrality on the
specified local points of this particular conic.
Every integer hit is among those points. Use the
rational functions on the conic with ordered basis
\[
      \mathcal B=(1,\operatorname{Re} U^j,
                  \operatorname{Im}(U^j)/\sqrt3)_{j=1}^n .
\]
For physical prime selection first strike multiples
of primes \(5\le p\le m\), and include seven for
four-way folding. Every physical label is larger.
At primes above the cutoff retain the integral basis
unless a transport introduces a denominator. On
a prime label the omitted primes supply no additional
index, as shown below.

For a prime \(p\) take the span of the evaluation
rows over \(\mathbb Z_p\). If the minimum determinant
valuation of \(m\) such rows is \(V_p\), rows
attaining it span all evaluations by Cramer's rule.
Their dual consists of all integral-on-these-points
functionals. When denominators occur first clear a
common scaling. The coefficient lattice covolume
therefore changes by \(p^{-V_p}\). Patch finitely
many local bases by the Chinese remainder theorem.
Equivalently take the dual of the global integral
row lattice specified by the local evaluation spans.
This construction includes the lower harmonics,
not just the leading indices.

### Determinants

Put \(P_m=\binom m2=n(2n+1),\ T_n=n(n+1)/2\).
For \(t\) classes write
\[
 B(m,t)=t\binom{\lfloor m/t\rfloor}{2}
          +(m\bmod t)\lfloor m/t\rfloor,\qquad
 H_p(m,t)=\sum_{b\ge0}B(m,tp^b),\qquad F_p(m)=H_p(m,p).
\]
The first number counts equal-class pairs in a
balanced allocation. It is minimal by moving one
point from a larger to a smaller class. Nested
partitions with equal branching can be balanced
simultaneously, by cycling first through the low
digits. Thus \(F_p(m)=\sum_{j=0}^{m-1}\nu_p(j!)\).

Use the extension valuation with \(\nu_p(p)=1\).
In a split algebra choose one of the two projections.
The Laurent basis \(U^{-n},\ldots,U^n\) and
\(\overline U=\ell/U\) give the evaluation determinant
valuation
\[
 T_n\nu_p(\ell)-n\nu_p(2\omega)
  +\sum_{i<j}\nu_p(U_i-U_j)-n\sum_i\nu_p(U_i).          \tag{1}
\]
This follows by multiplying rows by \(U_i^n\) to form
a Vandermonde and using the two-by-two harmonic
change of basis at each order.

* At two the dyadic chart is one ball. In each branch
  \(t\) is determined by \(v\) through the inverse of
  \(8t^2+3t\), preserving difference valuations in
  its argument. Thus \(\nu_2(U-U')=3+\nu_2(v-v')\).
  At fixed low \(v\) the ball starts at precision
  \(s+3\) and has two children at every further digit.
  The minimum is
  \(V_2=(s+3)P_m+F_2(m)-n\).
* At three the ordinary chart has \(X=1\bmod3\).
  Every \(Y\) occurs with a unique \(X\) in this
  branch. Subtraction in \(X^2+3Y^2=\ell\) gives
  \(\nu_3(U-U')=1/2+\nu_3(Y-Y')\). Hence
  \(V_3=n^2+F_3(m)\). When both signs of \(X\)
  occur, differences across the signs are units.
  Split the samples evenly between them to obtain
  \(V_3=n(n-1)/2+F_3(n)+F_3(n+1)\).
* For \(p\ge5,\ p\nmid\ell\), let
  \(\chi=(-3\mid p)\) be the Legendre symbol.
  There are \(p-\chi\) unit points modulo \(p\)
  on the norm fiber, each with \(p\) children at
  successive levels. This follows from the split
  product or the finite quadratic field norm,
  followed by simple lifting. Equality in the chosen
  \(U\)-coordinate to a given precision also fixes
  \(\overline U\) since \(U\) is a unit. The minimum is
  \(V_p=H_p(m,p-\chi)\).

For one signed chart on the rough population the
uniform-angle covolume is therefore
\[
 \begin{aligned}
 K_m&=\prod_{5\le p\le m}p^{H_p(m,p-\chi)-F_p(m)},\\
 \Delta&=\frac{r^{n(n+1)}}{
      (8\sqrt3 S)^{P_m} K_m\prod_{j=0}^{m-1}j!},
            \qquad r=\sqrt\ell .                         \tag{2}
 \end{aligned}
\]
Indeed the original orthogonal basis has covolume
\(\ell^{T_n}/(2\sqrt3)^n\). Relative to the [binomial
calculation](prime_norm_half_lottery_grades.md), there
is no additional dyadic factor because
\(F_2(m)=n^2+F_2(n)+F_2(n+1)\).
At three and at the other small primes the added
conic-specific divisions matter.

The replay forms the evaluation matrix modulo
\(p^{V_p+1}\) at odd primes with nonzero index.
At two it uses \((m-1)(s+3)+\nu_2((m-1)!)+2\) bits.
Lagrange interpolation after multiplication by \(U^n\)
bounds denominator valuations by this precision,
using consecutive chart indices. Conversion back
from powers of \(U\) uses only units and integral
multiplication here. The code adjoins the precision
modulus times the coordinate basis, checking the exact
Hermite determinant. This last check also certifies
sufficiency of the precision since the resulting
span contains the exact minimizing rows. It then uses
the dual basis and rational Gram LLL. A polynomial
with
\[
           \sqrt m\,2^{n/2}\Delta^{1/m}<1                \tag{3}
\]
is guaranteed by the [previous sup norm argument](prime_norm_half_lottery_grades.md).
The replay checks the returned vector directly,
so a sufficient volume miss need not force a retry.

## Actual joint reductions

### Two mirrored charts

Take \(R:(X,Y)\mapsto(-X,Y)\). Reflection of
branch one has branch-zero dyadic coordinate
\(v'=-v-1/3\), with \(t'=t\). The transformed
low chart is exactly the one with that residue
modulo \(S\). Both charts can therefore use the
same local grid at two. At three both signs are
required. At all remaining odd primes the local
point sets already agree. The multiplicative
covolume penalty from (2) is
\[
       3^{T_n+F_3(m)-F_3(n)-F_3(n+1)}.                    \tag{4}
\]
For each integer root of the resultant try the
corresponding \(Y\)'s on the conic. The sign of
\(X\bmod3\) determines which branch to unfold.
Recheck integrality, the original signed equation
and the low class. Every source appears exactly once.

### Four charts using a second involution

In the folded branch use
\[
 T(X,Y)=((X-12Y)/7,-(4X+Y)/7),\qquad
 (v',t')=((v-8t-1)/7,-(6v+t+1)/7).
\]
It preserves the norm, squares to the identity and
exchanges the two parities of \(v\) over the dyadic
integers. It acts on whole low classes since \(t\bmod S\)
is determined by \(v\bmod S\). Use only even centers.
The identity and \(T\), each after the optional \(R\),
then cover four disjoint source charts. At three
both signs are still allowed.

At seven, \(U\) goes to \((1-4\omega)\overline U/7\).
Choose the splitting with \(\omega=5\bmod7\).
The two possible valuations of \(U\) for a unit
label are 0 and \(-1\). In (1) the valuation
correction for different shells \(a,b\) is
\(-|a-b|/2\) per pair, after distributing the
last term over the pairs. Inside each shell add
the unit difference valuations. The minimum is
obtained with \(n,n+1\) samples in the two shells
by convexity of the within-shell costs and the
maximal cross count. The additional multiplicative
penalty over (4) is
\[
        7^{T_n+H_7(m,6)-H_7(n,6)-H_7(n+1,6)}.             \tag{5}
\]

Use integer coordinates \((X',Y')=7(X,Y)\) on the
target circle with label \(49\ell\). This increases
\(V_7\) by \(2T_n\), exactly canceled by the change
of radius in the basis determinant. For each root,
try the rational point \((X',Y')/7\) and its \(T\)
image. Keep each integral preimage and unfold its
branch, with all original checks. The two preimages
need separate counts even when they produce one
root. The low parity ensures disjoint source classes.

For the small unsieved panels the first run skipped
the seven-adic improvement when \(7\mid\ell\).
At \(S=2,\ E+iF=516\), both orders five and seven
missed the direct norm bound, and order nine succeeded.
The revised code uses \(X'-\omega Y'=0\bmod7\)
on both images, for the indicated root of \(-3\).
Thus at seven take \(1,(X'+\omega Y')^j,
(X'-\omega Y')^j/7^j\). Their dual rows at each
grade are \((\omega,1)\) and \(7^j(\omega,-1)\)
up to units. This guarantees the index contribution
\(T_n\) in the scaled coordinates even on these
labels. At any other unsieved \(p\ge5\) dividing
a small label the code simply keeps the ordinary
physical basis locally. These controls do not
require that an input be prime.

## How much can arbitrary rational angle changes save?

Here a batch covers any collection of low charts
of the **same prime label** at fixed depth. Each
gets a rational linear isometry of \(X^2+3Y^2\).
Use one real polynomial in the resulting coordinates,
integral on all transported local conic points.
The saving below is relative to the unrounded
single-chart bound (3). It is a limitation on
this volume criterion and this integrality model.
A short vector can sometimes be found outside
a sufficient volume cutoff.

Each transformation is multiplication by a rational
norm-one element of \(\mathbb Q(\sqrt{-3})\), possibly
after conjugating \(U\). For each split prime let \(w_p\)
be the spread of valuations of its multipliers in
one splitting. Let \(\epsilon=1\) if both \(X\)
signs occur at three, zero otherwise. At two let
\(h\) be the number of distinct transported
precision-\(s+3\) balls. For \(q\) source charts
we have
\[
          q\le h\,2^\epsilon\prod_p(w_p+1).              \tag{6}
\]
Indeed the nonsplit valuations of a norm-one element
are zero. Equal split valuations determine the
multiplier up to one of the six units in the maximal
Eisenstein ring. Two transformations with these
valuations reaching the same dyadic ball can differ
only by a signed coordinate change on the source.
Half units take twice-odd \(X\) and odd \(Y\) to
nonintegral dyadic coordinates. Flipping \(Y\)
violates \(Y=3\bmod16\). The remaining reflection
flips \(X\) and requires the second sign at three.
For fixed transformation the dyadic source balls
are disjoint. This proves (6).

### Price of spreading over dyadic balls

Write \(B=s+3\). Each source fills a norm-fiber ball
to precision \(B\), with exactly binary branching
after the first digit. This follows from the distance
formula and simple lifting, or by counting the norm
kernel at two. Normalize the three possible first
residues in \(\mathbb F_4^\times\) to a common one
by cube roots of unity. This cannot decrease the
minimum determinant valuation. Intra-residue distances
are preserved and previously different residues had
valuation zero. At worst three first residues could
overlap under this normalization, so for the following
bound count distinct balls **after** normalization
and use this count for \(h\) in (6) as well. The
normalizing units keep the split valuations and the
sign at three, since their real part is \(-1/2=1\bmod3\).
Preimages of hypothetical duplicated sample points
may be chosen independently in the original batch.

Take \(m\) independent uniform points in these \(h\)
balls, weighted equally. With \(a=\lceil\log_2 h\rceil\),
the expected valuation of a pair difference is at most
\[
 \sum_{j=0}^{B-1}\min(1,2^j/h)+1/h
              =B-a+2^a/h.
\]
At each coarser depth a cell contains at most the
specified number of balls. Beyond depth \(B\) use
the binary tail conditional on the same ball.
Some choice achieves at most this pair-sum bound.
Thus relative to a single ball the determinant
penalty in bits divided by \(P_m\) is at least
\[
 a+1-2^a/h-\delta_m\ \ge\ \log_2 h-\delta_m,\qquad
 \delta_m=1-F_2(m)/P_m.
\]
Use \(1-t+\log_2 t\ge0\) on \([1,2]\).
Binary digit sums give
\(\delta_m\le2\lceil\log_2 m\rceil/m<.04\)
for \(m\ge513\).

For \(h=2^a\) the exact minimum penalty is \(a\)
bits on this normalized scale. It is attained by a
full sibling cluster, which is one parent ball.
For the lower bound on any cluster, order the \(h\)
balls by their low-bit tree, continuing inside them
by binary digits, and divide the uniform probability
interval into \(m\) equal arcs. Take a common random
shift of the \(m\) equally spaced points. A cell of
mass \(w\) then gets either \(\lfloor mw\rfloor\)
or \(\lceil mw\rceil\) samples. Its expected pair
count \(\phi(w)\) is the piecewise-linear interpolation
of \(\binom{mw}2\) at integer \(mw\), convex with
\(\phi(0)=0\). Above precision \(B-a\) bound each
level by \(P_m\). At precision \(B-a+j\) every
cell has mass at most \(2^{-j}\), so the sum is
at most \(2^j\phi(2^{-j})=B(m,2^j)\) by convexity.
Sum over \(j\ge1\) to obtain the same bound as
the parent. The nonpower claim uses just the expectation
bound. The replay checks all address sets through
eight residues.

### Price of the odd primes

At three pay (4) if both signs are used. At any
split \(p\) with \(w_p>0\) choose \(n\) and \(n+1\)
points at the extreme valuation shells. On a unit
label the extra base-two cost divided by \(P_m\)
is at least
\[
 b_p=\frac{\log_2 p}{P_m}
 \left(w_p T_n+H_p(m,p-1)-H_p(n,p-1)-H_p(n+1,p-1)\right).
\]
An additional shell can only make the determinant
valuation smaller. If \(p\) is the prime label,
it exceeds \(m\) in the useful range. In the original
local conic the two extremes are 0 and 1. The
extra spread becomes \(1+w_p\), whose original
unit of spread cancels \(T_n\nu_p(\ell)\) in (1).
There are enough different unit residues to attain
zero within-shell cost. Thus the formula still
applies. No coprimality assumption about the chosen
angle denominators is needed on prime labels.

For \(n\ge256\), (4) costs more than .74 normalized
bits. Use
\(F_3(m)-F_3(n)-F_3(n+1)\ge n\nu_3(n!)\ge n(4n/9-2)\).
For seven and thirteen the corresponding difference
of the \(H_p\)'s is at least
\(n\lfloor(n+1)/(p-1)\rfloor\), by summing the
first-level differences of increments. The first
unit of spread therefore costs more than .92 bits
at seven and more than one at thirteen. At larger
split primes pay at least \((\log_2 p)/4>1\).
Each further increment costs at least
\((\log_2 7)/4>\log_2(3/2)\), the largest possible
increment of \(\log_2(w_p+1)\) after the first.
Combining with (6) bounds the saving by
\[
             .04+(1-.74)+(1-.92)=.38\text{ bits}.
\]
Even if depths vary between batches, each batch
covers a fraction of the original dyadic addresses
at most \(2^{.38}\) times that of one chart at
the continuous threshold. Rounding the single-chart
depth to an integer costs less than one more bit.
The number of reductions therefore improves by
less than **\(2^{1.38}<2.61\)** at equal order.
This argument covers arbitrary disjoint or overlapping
batches, since the sum of the covered fractions must
be at least one for exhaustive coverage.

## Additional protocol after the first replay

Test a different kind of common reduction. Map several
prime labels to one circle by rational linear similarities.
Allow a distinct map on every chart. The prediction is
that every foreign prime label \(p>m\) costs at least
\(T_n\) powers of \(p\) in the covolume relative to
one anchor chart. At that prime the foreign conic has
two valuation shells. At most one aligns with the
ordinary anchor shell. Check whether the gain from
grouping many charts can pay this cost.

Use the three signed prime norms \(31,127,223\)
from \(X=-2,10,-14\) and \(Y=3\). At each foreign
prime take both other anchors and orders \(1,2,3,5,7,9,12\).
Use the rational multiplier given by the ratio of
the displayed representations. Compare the native,
transported and joint local evaluation indices, with
and without the third label. Test both shell extremes
and integral matrix determinants independently of
the real-norm volume scan. Reject the prediction on
any index smaller in cost and record any excess.

## Sharing a reduction across prime labels

For a rational linear similarity carrying several
circles to one circle, undo the map on a chosen
anchor chart of label \(\ell_i\). Every other map
then has the form \(U\mapsto\alpha U\) or
\(U\mapsto\alpha\overline U\) with
\(\alpha\in\mathbb Q(\omega)\) and
\(\alpha\bar\alpha=\ell_i/\ell_j\).
Distances in the uniform angular metric are
unchanged by this choice of coordinates. Require
integrality on the transported local conic sets,
with a single restriction in the common coordinates.

Suppose all the distinct prime labels exceed \(m\).
They are split. At \(p=\ell_j\ne\ell_i\), native
evaluation rows on label \(j\) have minimal determinant
valuation zero. Take \(n,n+1\) points on shells
0 and 1, with distinct leading units in each shell.
The cross term cancels \(T_n\) in (1). Transport
has determinant of absolute value
\((\ell_i/\ell_j)^{T_n}\) on the harmonic coordinates.
Thus the joint row span has determinant valuation
at most \(-T_n\) at \(p\), compared to zero for
the anchor alone. At all other primes adding rows
can only enlarge the span. In particular
\[
 \Delta_{\rm joint}\ \ge\ \Delta_i
                \prod_{j\ne i}\ell_j^{T_n}.               \tag{7}
\]
The sign is important. A larger evaluation span
allows fewer integral polynomials.

The additional replay checked 126 native and
transported determinant pairs and 84 joint ranks.
Choose \(\omega=-X_j/3\bmod p\) and lift it.
Use split coordinates \(u=X+\omega Y,\ v=X-\omega Y\).
In shell zero take successive units \(u\) and
\(v=\ell/u\). In shell one reverse the coordinates.
After applying the quotient of the given norm
representatives, scale each column \(u^h\) by \(p^h\)
and leave \(v^h\) alone. The scaled determinant
valuations were \(T_n\) for both ordinary labels
and zero for the foreign label. Every union had
full rank modulo \(p\) after this scaling, attaining
the predicted price. The calculation used only
small known primes as controls. Constructing such
a multiplier from already known representations
would itself require those representations.

### Combining the label and chart counts

Write \(L_0\) for the number of distinct prime
labels in a batch. For any one label \(i\), let
\(q_i\) be its number of covered source charts
at depth \(s\), counting overlaps once. Different
depths can be refined on paper to the deepest
one, giving each descendant its parent's map.
This partitions a dyadic ball and keeps the same
odd local sets. Work in the coordinates of an
anchor from \(i\) and use (6) for that label.

At a foreign \(p=\ell_j\), let \(W\) be the
spread of all the transported shells. It is at
least one and at least the spread \(w_{p,i}\)
of the multipliers for \(i\). The extreme shells
cost at least \(WT_n\log_2 p/P_m\) normalized bits.
There are enough distinct units in each shell.
The grouping credit at that prime is at most
\(\log_2(w_{p,i}+1)\le W\). Thus even perfectly
aligned multipliers leave a net penalty exceeding
\((k-17)/2-1\) per foreign prime, where
\(k=166096420,\ \sqrt{\ell_j}>2^{k-17}\).
At \(p=\ell_i\) the two native shells already
give spread \(1+w_{p,i}\) before other labels
are included. Use the previous single-label
bounds elsewhere. For \(n\ge256\), writing
\(\sigma_i\) for the single-chart continuous
threshold below, (3) now requires
\[
 s>\sigma_i+\log_2 q_i-.38+
         (L_0-1)((k-17)/2-1).                            \tag{8}
\]
This avoids charging the same split-prime spread
twice. Summing the coverage over labels gains
at most \(\log_2 L_0\le L_0-1\) bits. Even granting
free identification of the prime labels, there
is no saving from merging their reductions here.

## One grid polynomial on several turns

An independent obstruction applies to a different
model. Fix the same \(x,y\) chart across the turns.
Take a polynomial \(P\) of degree at most
\(D=2^{21}\), integer-valued on **every** integer
pair. Require \(|P|<1\) everywhere on each of
several real ellipses, with a nonzero restriction
on at least one of them. At \(s=83048209\), outside
a fraction below \(2^{-1000000}\) of the low
addresses on each branch, it can serve **at most
two** surviving turns. It suffices that each turn
has a local chart point at every prime through \(D\),
as ensured by the physical screen at this order.
This strengthens the initial four-turn test. It
does not impose ordinary-grid denominators on the
larger conic-specific lattice used in (2).

### Outer coefficients

Use \(M=F/(2S^2),\ Q=(f-E)/(2S^2)\) from the
[fixed chart](prime_norm_half_lottery_grades.md).
Choose three of the turns, including a nonzero
restriction. By binomial interpolation \(R=D!P\)
has integer coefficients. The top form of \(Q\) is
\(q=3x^2+4(\lambda x+4Sy)^2\). While the top form
of \(R\) is divisible by \(q^3\), subtract its
quotient times \(\prod_i(Q-iM)\) over these three
turns. Primitivity of \(q\) preserves integrality.
Degree drops and the three restrictions are preserved.
A constant remainder divided by \(D!\) is locally
integral at every denominator prime by evaluating
the original \(P\) on a local point. It would be
an integer of magnitude below one, a contradiction.

For the remaining top degree \(d>0\) put
\[
 \sum_j c_j w^j=R_d(C(1+w),-z-\bar z w),\qquad
 L_i=\sqrt{\ell_i}/(384S^2),\quad \eta=\bar z/z,\quad
 C=2^a,\quad a=s+3 .
\]
At frequency \(d-2j\ge0\), divide the Fourier
coefficient on turn \(i\) by \(L_i^{d-2j}\).
Because the centers are fixed, the result is a
polynomial in \(L_i^2\) of degree at most \(j\)
with leading coefficient \(c_j\). The Fourier
coefficient has modulus below \(D!\). The spacing
of the squared radii is at least \(96F/(384S^2)^2\).
Interpolating on \(j+1\) ordered turns gives
\[
 |c_j|\le D! L_{\min}^{-d}
        (2\ell_{\min}/(96F))^j/j!,\qquad j=0,1,2,\quad 2j\le d .
\]
Use \(L_{\min}>2^{-24},\ \log_2 D!<41014654\)
and \(\ell_{\min}/(96F)<434175\).
If \(c_0=0\), the two conjugate factors give
\(q\mid R_d\). For maximal exponent \(h=1,2\)
the identity \(q(C(1+w),-z-\bar z w)=12C^2w\)
makes \(c_h\) a nonzero multiple of
\((12C^2)^h\) in \(\mathbb Z[\omega]\), impossible
by the bound. For \(d<4\) the nonzero \(c_0\)
belongs to \(\Lambda_d\) and has modulus below
\(2^{41018000}\). The [short-direction count](prime_norm_half_lottery_grades.md)
bounds their combined fraction by
\(18\cdot 2^{82036000}\sum_{d=1}^3 2^{\nu_2d}/S\).

### Dyadic constraints on the edges

For \(d\ge4\) write
\[
 B=2^{21}\binom d1\binom d2,\quad
 b_j=Bc_j/\binom dj,\quad e_j=\eta^{-j} b_j,\qquad
 A=92000000.
\]
All \(b_j\) are integral at two, since the binomial
valuation counts at most 21 binary carries. The
first three and last three are ordinary algebraic
integers with modulus at most \(2^A\), and
\(b_{d-j}=\bar b_j\). Work locally in the maximal
Eisenstein ring, where two is inert. For a monomial
\(x^h y^{d-h}\) the contribution to \(e_j\) is
\[
 BC^h(-z)^{d-h}
 \sum_{l=0}^{\min(j,h)}
 \frac{\binom jl\binom hl}{\binom dl}(\eta^{-1}-1)^l .
\]
This follows by drawing the \(j\) negative-frequency
positions from the \(d\) factors. A difference of
order \(r\) kills all terms \(l<r\), so
\(\Delta^r e_i\in C^r\mathcal O_2\) at every index
where it is defined. In particular, with \(N\) the norm,
\[
 D_0=b_0\bar b_1-b_1\bar b_2,\qquad T=N b_0-N b_2,\qquad
 D_0\in C^2\mathcal O_2,\quad T-2\eta D_0\in C^3\mathcal O_2 .
\]
Indeed the first differences at 0 and \(d-2\)
agree modulo \(C^2\), and the second differences
agree modulo \(C^3\). Expand the two minors using
\(e_{d-2}-e_0\in C\mathcal O_2\).

### Counting the possible addresses

At fixed branch,
\(\nu_2(\eta-\eta')=4+\nu_2(v_0-v'_0)\).
For a positive power \(h\), the valuation for
\(\eta^h-\eta'^h\) increases by \(\nu_2h\), by
successive squaring and the odd-power sum.
Hence specifying that power to precision \(b\)
costs at most \(2^{\max(0,s+4+\nu_2h-b)}\)
possible addresses. A disk of radius \(2^t\ge1\)
contains at most \(16\cdot2^{2t}\) Eisenstein
integers, by the two coordinates of its integral
basis. All valuations in this count use the maximal
ring.

1. For \(D_0\ne0\), put \(v=\nu_2D_0\), between
   \(2a\) and \(2A+1\). The ratio \(T/(2D_0)\)
   specifies \(\eta\) to precision \(3a-v-1\).
   Both \(T/2^v,D_0/2^v\) are integral with
   modulus at most \(2^{2A+1-v}\). Counting the
   pair and then the addresses gives at most
   \(2^{8(A-a)+O(1)}\) addresses for each \(v,d\).
2. Otherwise \(T=0\) by size. If \(b_1=0\), then
   \(C\mid b_0\) and \(b_2+\eta^2b_0\in C^2\mathcal O_2\).
   After removing \(C\), the two numerators have
   at most \(2^{4(A-a)+O(1)}\) choices jointly.
   Their ratio with the minus sign specifies
   \(\eta^2\) to precision at least \(2a-A\).
   This gives at most \(2^{5(A-a)+O(1)}\) addresses.
3. If \(b_1\ne0\), put \(u=b_1/\bar b_1\), so
   \(b_2=u\bar b_0\). With \(E'=N b_0-N b_1\),
   \(uE'=b_0b_2-b_1^2\in C^2\mathcal O_2\).
   When \(E'\ne0\), the integer \(uE'/C^2\)
   and sign of \(E'\) specify \(u\) in at most
   \(2^{4(A-a)+O(1)}\) ways. Set \(w=b_1-\eta b_0\)
   and \(p=u\eta^{d-2}\). The affine progression
   \(e_j=e_0+j\Delta e_0\bmod C^2\) at the far
   edge gives
   \[
     b_1\equiv p[b_1+(d-2)w],\qquad
     b_1+w\equiv p[b_1+(d-1)w]\pmod{C^2}.
   \]
   Subtraction gives \((1-p)w\equiv0\). The first
   congruence then yields together with this
   \[
   \nu_2(1-p)\ge\max(2a-\nu_2w,\min(\nu_2w,2a)-\nu_2b_1)
                  \ge a-A/2 .
   \]
   For \(w=0\) use the second term alone. Thus
   the address exponent is at most
   \(4(A-a)+A/2+O(1)+\nu_2(d-2)\).
4. In the remaining case \(E'=0\), let \(t=b_1/b_0\).
   Then \(Nt=1,\ b_2=b_0t^2\). For \(v=\nu_2b_0\)
   the second difference gives
   \(\nu_2(t-\eta)\ge a-v/2\).
   Unique factorization in the maximal Eisenstein
   ring gives \(t=\epsilon\bar\delta/\delta\)
   with coprime numerator and denominator and
   \(\epsilon\) a unit. Thus \(\delta\) is odd,
   \(b_0=2^v\gamma\delta^2\) and
   \(|\gamma||\delta|^2\le2^{A-v}\).
   If \(|\delta|\le2^{A/3-v/4}\), count \(\delta\)
   and use the precision of \(t\) to obtain at most
   \(2^{2A/3+O(1)}\) addresses at fixed \(v,d\).
   Otherwise \(|\gamma|\le2^{A/3-v/2}\). Since
   \(b_0\in\Lambda_d\), we have
   \(\bar b_0/b_0\equiv\eta^d\bmod 2^{a-v}\).
   The ratio on the left equals
   \((\bar\gamma/\gamma)(t/\epsilon)^2\).
   Therefore \(\eta^{d-2}\) is fixed to precision
   \(a-v\) by \(\gamma,\epsilon\). Counting them
   gives exponent at most \(2A/3+O(1)+\nu_2(d-2)\).
   For nonpositive precision the trivial address
   count suffices.

The largest of the four leading exponents is
\(4(A-a)+A/2=81807152\). Allow 128 further bits
for disk constants, signs, units, the four cases,
at most \(2^{21}\) degrees, fewer than \(2^{28}\)
valuations and the powered-slope losses of at most
21 bits. The bound including \(d<4\) is below
\(2^{-1000000}\) as a fraction of all \(S\) addresses.
The counted sets do not depend on the choice of
the three turns. This is a statement about low
addresses, with no assumption about where actual
primes land.

## Additional protocol for short vectors outside the volume bound

Try to remove the sufficiency assumption (3) by
interpolating the leading Fourier coefficient locally.
Allow a common angular polynomial after arbitrary
real rotations, reflections and radial normalization.
Require rational restrictions on the source conics
and integrality on their specified local points.
Use the gcd of its active frequencies to deal with
irrational angles. Price the full degree and state
separately any conclusion that does not require
materializing a dense polynomial.

Before the additional replay, predict that \(2d+1\)
equally spaced quantiles on \(h\) dyadic balls at
depth \(B\) have maximum interpolation denominator
valuation at most \(2d(B-\log_2 h)+2(2d+1)\).
Use every nonempty subset of the low addresses
at depths 1 through 3, both branches of label 127,
\(d=1,2,3,5\) and powers \(1,2,6\).
Compute distances on the powered local conic points.
Check the odd-prime interpolation bound separately
on label 127 at \(3,5,7,11,13\) through \(n=12\)
and the summed bound at every order through 256.
Any counterexample rejects the corresponding bound.

## Direct obstruction for arbitrary angles

The volume test is sufficient. It can miss short
vectors, as the small panels show. Here is a separate
necessary condition for an actual successful polynomial.
It allows sparse support, irrational angles and scaling
to a common circle. It applies to each **prime** label
that must be covered, however many other labels share
the polynomial. For this bound it suffices to keep the
charts of just that prime in the batch.

Let the common angular polynomial be nonconstant
and of sup norm below one. Require that on each
source it be a rational polynomial restriction,
integral on its entire prescribed local conic at
each prime. Allow an overall sign per source.
Choose one source as reference. In its coordinates
the polynomial is
\[
 a_0+\sum_{j=1}^n(a_j U^j+\bar a_j\bar U^j),\qquad
 a_j\in\mathbb Q(\omega),\quad a_n\ne0,\quad
 |a_n|<r^{-n}.
\]
The last inequality follows by taking a Fourier
coefficient. Put \(m=2n+1\). We may assume
\(m<2^{k/2-28}\), since a single larger full
harmonic array already exceeds the rank bound below.
In particular \(\ell>m\).

Let \(t\) be the gcd of the active positive
frequencies and \(d=n/t\). Absorb each reflection
by using \(\bar U\) on its source. For the relative
rotation \(\alpha\) we have \(\alpha^j\in\mathbb Q(\omega)\)
for each active \(j\), by comparing the two rational
coefficients. Bézout gives
\(\beta=\alpha^t\in\mathbb Q(\omega)\), of norm one.
At two work in \(W=U^t\). At all odd primes retain
the original \(U\) coordinates.

### Dyadic interpolation

Refine source depths to a common \(s\) as in (8).
In a single branch all \(U\)'s agree modulo eight.
Successive squaring and the odd-power sum give
\[
 \nu_2(U^t-U'^t)=\nu_2(U-U')+\nu_2t .
\]
Consequently each transported \(W\)-ball has
precision \(B=s+3+\nu_2t\) and binary branching
thereafter. Indeed it fills this ball since both
source and target have two children at every step
and distinct children stay distinct. Let \(h\)
count distinct balls after normalizing the first
residues as before. Let \(w_p\) count the spread
of valuations of the \(\beta\)'s in one projection
at each split prime. The number \(q\) of distinct
source charts satisfies
\[
                   q\le24h\prod_p(w_p+1).                \tag{9}
\]
Fixing the valuation vector leaves at most six
units, two orientations and two branches. Within
one such choice all first residues coincide and
the distance formula makes the map on balls
injective.

Order the normalized balls by low digits and give
them equal mass. Inside each continue by uniform
binary digits. Take \(m'=2d+1\) equally spaced
quantiles, using original preimages for evaluation.
Undoing the normalization can only decrease pair
valuations. For any one point the sum of the
valuations of its differences from the other
selected points is at most
\[
           2d(B-\log_2h)+2m'.                            \tag{10}
\]
Indeed pay \(2d\) companions per level through
\(B-\lceil\log_2 h\rceil\). At each finer level
\(j\) a cell has mass at most \(2^{B-j}/h\),
including inside the balls. Its count is at most
the ceiling of \(m'\) times its mass. Subtract
the given point, then sum the geometric series,
obtaining at most \(m'2^{\lceil\log_2h\rceil}/h\).

Multiply the restriction by \(W^d\) to get an
ordinary polynomial of degree \(2d\) with leading
coefficient \(a_n\). Interpolate on those \(m'\)
nodes at two. Values are integral and the
denominators are exactly products of differences.
Thus the integer part of (10) suffices as the
two-adic denominator exponent of \(a_n\).

### Odd interpolation

On each original source multiply the restriction by
\(U^n\). Its leading coefficient in the chosen
orientation is \(\pm a_n\beta^d\). At three take
\(m\) consecutive \(Y\)'s, paying at most
\(n+\nu_3((2n)!)\) in each interpolation denominator.
At \(p\ge5\) with unit label, cycle through the
balanced residues and their children. Any selected
point has at most
\(\lfloor 2n/((p-\chi)p^b)\rfloor\) companions at
level \(b+1\). At \(p=\ell>m\) use \(m\) distinct
unit residues separately in each split projection.
This also costs zero. Thus take exponents
\[
 d_p=\sum_{b\ge0}\left\lfloor
           \frac{2n}{(p-\chi)p^b}\right\rfloor
 \ \le\ \nu_p((2n)!)+1+\frac{4n}{(p-1)^2}
                   \quad (5\le p\le m)
\]
and zero above \(m\). The inequality compares the
first floor with \(\lfloor2n/p\rfloor\) and sums
the remaining terms geometrically.

Write \(D_o\) for this odd denominator. The sum
of \(\log_2 p\) over \(p\le m\) is at most \(3m\)
by induction, using that the primes above
\(\lceil m/2\rceil\) divide \(\binom m{\lfloor m/2\rfloor}\).
Also \(\sum_{p\ge5}\log_2 p/(p-1)^2<1.3\) by
summing \((1+\log_2 j)/j^2\) over all \(j\ge4\),
bounding the tail after 4 by its integral from 4.
Consequently
\[
 \log_2 D_o\le 2n\log_2m+n\log_2 3+3m+5.2n
                   <2n(\log_2m+8).
\]

### Coverage, including exceptional short vectors

Let \(D_*\) combine \(D_o\) with the power of two
from (10). Then \(D_*a_n\) is integral. At any
split prime, use the two extremes of the valuation
of \(\beta\). The two projections of \(\beta\)
have opposite valuations, so integrality on every
source gives
\(\nu_p N(D_*a_n)\ge d w_p\).
The nonzero integer norm therefore satisfies
\[
           \prod_p p^{d w_p}\le D_*^2|a_n|^2
                       <D_*^2r^{-2n}.
\]
After taking logarithms and applying (9) this yields
\[
 s-\log_2 q>
 t\big((k-17)/2-\log_2m-8\big)
                 -6-\nu_2t-\log_2 24-.38 .               \tag{11}
\]
Here \(m'/d\le3\), and the sum of
\(\log_2(w_p+1)-w_p\log_2p/4\) is below .38.
Only first increments at seven and thirteen can
be positive. For our range of \(m\) the coefficient
of \(t\) exceeds one and \(\nu_2t\le t-1\). Thus
\[
                 s+\log_2m-\log_2q> k/2-28.
\]
Each polynomial covers at most \(q/2^{s+1}\)
of all addresses across both branches. Sum these
fractions, allowing any overlaps, degrees and
depths. Exhaustive coverage of even one prime
label costs **at least \(2^{83048182}\)** full
harmonic coordinates in total. For \(m\le2^{128}\),
(11) alone forces **more than \(2^{83048054}\)**
polynomials, even if only a sparse subset of each
array is explicitly used. This bound needs neither
LLL nor (3). It concerns this common angular
restriction with local integrality. It does not
price a compressed calculation using different
restrictions or a method that never covers all
addresses.

There is also a short independent check for distinct
prime labels. If the top Fourier magnitude is the same
\(0<c<1\) on each, clear denominators separately
using (10) with \(h=t=1,\ d=n\) and the greatest
depth \(s\), along with the common \(D_o\).
For every label,
\(D_*^2 c^2=\ell_i^n N(D_*a_{n,i})\) is a positive
integer divisible by \(\ell_i^n\). Thus
\(\prod_i\ell_i^n<D_*^2\). This test needs only
equal leading magnitudes, including for an
irrational change of scale.

The replay checked 6,552 dyadic maxima by evaluating
the norms of the actual powered point differences,
60 odd local maxima and 256 products of odd
denominators. All passed. The comparisons to (10)
and to \((256m)^{2n}\) use integer arithmetic.

## Directed scan and physical cost

Put \(\kappa_m=\log_2 K_m/P_m\). For one chart,
(3) is equivalent to \(s>\sigma\), where
\[
 \sigma=\frac{n+1}{m}\log_2r-\log_2(8\sqrt3)
 -\frac{\sum_{j=0}^{m-1}\log_2(j!)}{P_m}
 -\kappa_m+\frac12+\frac{\log_2m}{2n}.
\]
For two charts add the base-two logarithm of (4)
divided by \(P_m\), and for four also add that
of (5) divided by \(P_m\). Use
\(r\le2^{k-30}\sqrt{192\cdot434175}\) and the
[directed superfactorial bounds](prime_norm_half_lottery_grades.md).
For \(n\le32\) also assemble the original physical
basis determinant locally, including the scaled
seven-adic basis for four charts.

For the tail in \(\kappa_m\), interpolate \(B(m,x)\)
as \(\lfloor m/x\rfloor m-x\binom{\lfloor m/x\rfloor+1}2\).
Its absolute slope decreases as \(x\) grows.
At an integer left endpoint \(x<m\) it is at most
\(m(m-1)/x^2\). For quotient one use \(x\le m-1\),
and for larger quotients use \(m\ge x\lfloor m/x\rfloor\).
Comparing the terms of \(H_p\) and \(F_p\) over
intervals of width \(p^b\) beginning no earlier
than \((p-1)p^b\), then summing, bounds each
absolute normalized contribution by
\(2p\log_2p/(p-1)^3\). The tail beyond \(A=4096\)
is therefore at most
\[
 \frac{2}{A}\left(\frac A{A-1}\right)^3
       (\log_2 A+1/\ln 2)<.006568626
\]
by integrating over all larger integers. Keeping
only the positive split-prime bounds through 4096,
then this tail, proves \(\kappa_m<.323430\) for
all orders. As a cross-check, weighted AM-GM with
multiplicities \(m-j\) on \(j=1,\ldots,m-1\) gives
\(\prod j!\le((m+1)/3)^{P_m}\).
Using \(r>2^{k-17}\), this yields
\(\sigma+\log_2m>k/2-11\), consistent with (11).

The following are the first integer depths passing
(3) at the radius upper bound. Both adjacent
integers were separated by the interval calculation
in every case. The effective depth is
\(s_*=\min(s_1,s_2-1,s_4-2)\). The last column
counts dense entries before any discount for
the screen, \(2^{s_*+12}\cdot32767\,m^2\) across
both packets and both branches.

| Order | One | Two | Four | Effective | Dense entries, \(\log_2\) |
|---:|---:|---:|---:|---:|---:|
| 2 | 99,657,839 | 99,657,840 | 99,657,840 | 99,657,838 | 99,657,869.64 |
| 4 | 92,275,776 | 92,275,776 | 92,275,777 | 92,275,775 | 92,275,808.34 |
| 8 | 87,933,385 | 87,933,386 | 87,933,387 | 87,933,385 | 87,933,420.17 |
| 32 | 84,325,860 | 84,325,860 | 84,325,861 | 84,325,859 | 84,325,898.04 |
| 17,934 | 83,050,501 | 83,050,502 | 83,050,503 | 83,050,501 | 83,050,558.26 |
| \(2^{19}\) | 83,048,260 | 83,048,261 | 83,048,262 | 83,048,260 | 83,048,327.00 |
| \(2^{20}\) | 83,048,220 | 83,048,220 | 83,048,221 | 83,048,219 | 83,048,288.00 |
| \(2^{21}\) | 83,048,199 | 83,048,200 | 83,048,201 | 83,048,199 | 83,048,270.00 |
| \(2^{22}\) | 83,048,188 | 83,048,189 | 83,048,190 | 83,048,188 | 83,048,261.00 |
| \(2^{23}\) | 83,048,182 | 83,048,183 | 83,048,184 | 83,048,182 | 83,048,257.00 |
| \(2^{24}\) | 83,048,178 | 83,048,179 | 83,048,180 | 83,048,178 | 83,048,255.00 |
| \(2^{25}\) | 83,048,176 | 83,048,177 | 83,048,178 | 83,048,176 | 83,048,255.00 |
| \(2^{26}\) | 83,048,175 | 83,048,175 | 83,048,176 | 83,048,174 | 83,048,255.00 |
| \(2^{27}\) | 83,048,173 | 83,048,174 | 83,048,175 | 83,048,173 | 83,048,256.00 |

At \(2^{21}\) the effective depth saves ten bits
over the earlier binomial certificate. The local
conic divisions account for all ten. At \(2^{26}\)
folding saves one more bit over the new single-chart
calculation at that order. The best dense cost
on the grid is \(83048254.999956\) in logarithms,
barely below the values at \(2^{24}\) and \(2^{25}\)
since the rank is \(2n+1\). Even **one** surviving
label across both branches needs
\(2^{83048175}(134217729)^2>2^{83048229}\) entries
at that setting. One bit per entry at 320 decimal
GB/s costs over \(2^{83048162}\) years. Actual
entry sizes, matrix construction, reduction,
root isolation, substitution and parity updates
all increase the cost.

For the physical screen, generate the primes from
five through \(m\), including seven even at smaller
orders for four charts. Charge reductions of the
anchor, stride and turn step at each prime, 2,048
row starts per prime and up to
\(2048\sum_p(1+\lfloor32766/p\rfloor)\) strikes.
The turn step is a unit at each such prime. No
label can equal a screening prime here. Removing
known composites preserves every prime and can
only improve the lower bound for selecting one
from the first nonempty bitmap, including when
a formerly nonempty packet loses all its marks.
Exact signed parity on discarded composites is
unnecessary for discovery. The small controls
kept all labels to test multiplicity.

## Replay and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_sharing.py
~~~

* Seed 170. The [replay](prime_norm_half_lottery_sharing.py)
  checked 1,008 affine sign cases and 3,024 top
  lattices, giving 1,512 shapes up to reflection.
  All 1,092 address-subset minima passed, including
  218 independent direct counts and 36 sharp
  power-of-two tests. The 108 local evaluations
  gave the predicted indices. Extending the rows
  by 1,512 samples preserved those indices.
* The six six-turn panels gave 44 signed sites and
  ten odd slots by direct enumeration. Singles,
  pairs and fours matched every site in 336, 168
  and 86 reductions respectively. Four-way folding
  had 84 initial groups, 19 sufficient-volume misses
  over all attempts and two failed direct norm
  tests, both resolved at order seven after the
  correction at seven. Thirteen folded groups
  contained multiple sites. The four scaled endpoint
  plants and ten empty folded cases also matched.
* The common-polynomial checks exercised 7,854
  differences through order three, including the
  fourth edge coefficient, and 238 endpoint minors.
  They covered degrees 4 through 20 and dyadic
  depths 1 through 7 with both arbitrary forms and
  forms divisible by \(q\). The added radius and
  leading-coefficient controls are reported above.
  These are identity and recovery checks on small
  inputs. They measure no prime-yield enrichment.
* Eight low-priority local invocations including
  the initial failure used **11.00 M4 CPU seconds**,
  12.92 summed wall seconds and 68,780,032 bytes
  peak RSS. The final complete replay used 2.13 CPU
  and 2.25 wall seconds. No GPU or cloud computation.

Retain the [unguarded sampler](prime_norm_half_lottery_runs.md)
with two independently randomized packets of 1,024
rows, 32,767 positions per row and no prior exclusions.
Under Dirichlet GRH the eligible fixed-slope anchor
counts per position exceed \(2^{221461753}\) and
\(2^{166096735}\). The [conditional floors](prime_norm_half_lottery_grades.md)
.52667404 and .52470821 at proof depths 110,731,001
and 166,096,019 require finishing acquisition within
15,375,589–17,368,916 and 16,448,608–18,109,703 seconds
respectively. These windows charge input, 10,800
seconds of setup, four .001-second actions per slot,
the 4,194,176-byte bitmap and rank selection, 75
reserve days, primary deterministic proof and an
independent signed replay. Each proof path uses
553,654,609 or 498,289,591 squares and 996,578,221
or 830,483,167 linear steps at .0066899224 and
0–.001 T4 seconds respectively. The acquisition
windows cannot accommodate this construction.
Keep **139,017–159,354 years for 50%** under the
[direct projection](prime_near_precision.md) with
one M4 thread, one T4, pilot prices and independent
final survivors.

Retire explicit common angular polynomial coverage.
The next distinction to test is whether one can
compute a parity **sum** over many genuinely
different restrictions without constructing the
individual polynomials. Start with a complete
dyadic sibling tree on small labels. Compare the
parity obtained from the parent and the two children,
track the bits of the root data required for exact
cancellation, and charge parent-to-child transfers
and every exceptional root. A useful method must
avoid visiting a positive fraction of the leaves.




