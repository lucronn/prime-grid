# The four-reflection case of the quintic screen

## Protocol before the parent calculations · December 21, 2026

Among rational functions \(f=A/C\) of degree five and height
at most \(2^{159}\), the [last main-grid case](gfn_discovery_affine_descent.md#result-and-remaining-cases)
has geometric group \(D_5\) of order ten. Each of four branch
values has fiber multiplicities 2, 2, 1. Allow the map and
rational argument to vary freely at each production row.
The intended shortcut needs \(A^D+C^D\) to factor over the
rationals and ultimately supply a proper integer divisor.
Try to rule this out on both \(D=2^{21},2^{23}\) by finding
a single irreducible fiber among all primitive roots at a
suitable prime. Grant zero cost for finding such templates.
Rate a family as eliminated only on a proof with an independent
check. No inference about primality from absence of an identity.

* Use the trace-zero and norm-one substitutions from the
  [cyclic study](gfn_discovery_affine_descent.md#three-ways-to-reduce-the-ratios).
  In contrast with the fifth-power test they need no condition
  modulo five. Frobenius interchanges two quintic fibers.
  Its square should detect a five-cycle by the virtual
  character \(2+2\epsilon-\chi_V\) with the sign on
  reflections and the degree-four standard character.
  Compare the full tensor bound \(40\sqrt q+25\) with
  the reviewer's reduced bound \(24\sqrt q+25\).
  Verify every compatible affine pair over the five letters,
  the two frequency blocks, the invariant dimensions and
  the cost of inertia on one or both coordinates.
* If the four branch values are stable by both negation
  and inversion, test the separate obstruction using the
  degree-five cover of the double cover. The independent
  reviewer predicts three exceptional sets with four points
  over the field of order three and a cyclic 20-isogeny
  contradiction on the remaining orbits. Check all stable
  four-sets on projective lines at 13, 17, 29 and 41, the
  commuting permutations and their actions on pair partitions,
  and the three small point counts.
* Independent progression sieving predicted prime products
  of at least 5,645 bits at level 21 and 19,774 bits at
  level 23 with the smaller coefficient. Verify the exact
  inventories by sieving and individual primality checks.
  Require enough distinct product for bad reduction, all
  branch mergers and involution congruences. Check one
  more rational target transformation of equal height as
  a separate extension. Check the next integer height where
  the certificate fails. Test the branch coefficient
  comparison against direct set transformations.
* Independently replay the [map experiment](gfn_discovery_dihedral_panel.md)
  on every specified small field using arithmetic over its
  quadratic extension. Check the two defining rational
  differential identities, degree and ramification. Compare
  counts per map, mode and field. Retain failures of a single
  fixed mode on symmetric examples as controls. Use a
  low-priority offline thread, no target powers or new
  candidate labels. Any discrepancy reopens that part.

### Additional control before the parent run

An independent calculation found that the odd rational
function
\[
 T\,(T^4-750T^2+28125)/(5(T^4+250T^2+3125))
\]
has all 65,536 primitive trace-zero fibers of type 221 at
\(q=65537,\ D=65536\), despite meeting the size bound.
Verify its even branch form and count the fibers from
a rational twist and the discriminant. Test the same
ordinary map on the first available norm-one field with
\(D>24\sqrt q+25\) at D = 4096, 8192, 16384 or 32768
in that order. Use the least k. Find a single regular
irreducible fiber by direct quadratic-field powering
and require agreement with the branch-set test. Stop at
the first such fiber or exhaust the field.

## Result for the production grids

Let A and C be relatively prime binary quintics over the
rationals, with integral coefficients of magnitude at most
\(2^{159}\). Assume \(f=A/C\) has degree five and four
geometric branch values, each of type 221. **For each
of \(D=2^{21},2^{23}\), \(A^D+C^D\) is irreducible over
the rationals.** This holds even without restricting the
rational values taken by f. Rational changes on the source
preserve the assertion.

For the main grid \(D=2^{23}\), combine the following results
at the same height, always assuming f represents the retained
integer base at some rational argument.

* The [large-group theorem](gfn_discovery_grid_fivecycle.md#result-and-scope)
  treats the alternating and symmetric groups.
* [Reflection of branch loops](gfn_discovery_affine_descent.md#reflection-of-the-branch-loops)
  excludes geometric monodromy of order twenty.
* The [rational total point proof](gfn_discovery_grid_quintic.md#result)
  handles rational total ramification, including the dihedral
  case with a unique total point. Its two-total-endpoint
  argument uses the grid valuation condition.
* [Conjugate branch values](gfn_discovery_affine_descent.md#a-common-fifth-power-class)
  cover the remaining cyclic maps. The enumeration of
  [possible branch tuples](gfn_discovery_grid_fivecycle.md#which-branch-patterns-matter)
  then leaves precisely the four-reflection case proved here.

Consequently **every rational degree-five substitution of
this height on a retained main-grid base** fails to produce
a factorization identity. Actual values may have proper
integer divisors. The earlier large-group result at
\(D=2^{21}\) has narrower scope for four or more branch values.

## Two simultaneous symmetries are impossible

Write S for the set of four branch values. Consider the
two involutions \(Y\mapsto-Y\) and \(Y\mapsto1/Y\).
Suppose both preserve S. They generate a group of order
four with three orbits of length two,
\(\{0,\infty\},\{1,-1\},\{i,-i\}\). Every other orbit
has length four. Thus S is one regular orbit or the union
of two short orbits.

Take any double cover E of the target over the rationals
branched at S, for example the square root of the primitive
branch quartic. Form the normalized fiber product X of E
with f. This is geometrically connected since adjoining
a square root cannot become trivial inside an odd-degree
extension. Above each branch, the two double preimages
lose the quadratic ramification, while the simple
preimage retains it. Thus \(X\) and \(E\) are genus-one
curves by Riemann–Hurwitz. The map \(X\to E\) has degree
five and is unramified. It induces a rational isogeny
of degree five on Jacobians. Indeed over the algebraic
closure, choosing compatible origins identifies the
map with its pushforward on Jacobians. This argument
does not require either curve to have a rational point.
By duality \(J=\operatorname{Jac}(E)\) has a rational
cyclic subgroup of order five.

On a regular orbit, Galois commutes with the two rational
involutions. The centralizer of this regular action is
the same group of order four. It fixes each partition of
the four points into two unordered pairs. These three
partitions correspond to the three nonzero two-torsion
points on J. To see this, choose one ramification point
as origin over the algebraic closure. The cover involution
is negation, so the four ramification points are exactly
the two-torsion, and the two pairs in each partition give
the same nonzero difference. Galois fixes all three
differences, so J has full rational two-torsion.

Choose two different subgroups U and V of order two.
Compose the dual of the quotient by U with the quotient
by V, giving \(J/U\to J\to J/V\). The first map sends
\((J/U)[2]\) onto U since composing it with its dual
gives multiplication by two and its kernel has order two.
Thus the composite does not kill all two-torsion, so
its order-four kernel is cyclic. The order-five subgroup
on J maps injectively to \(J/U\). The two rational
kernels together give a rational cyclic subgroup of
order twenty, impossible by the rational isogeny
classification. [Mazur–Kenku classification, Theorem 6](https://arxiv.org/pdf/1607.01920v2#page=5)

For the unions of short orbits choose the double cover
given by \(w^2=x^3-x,\ x^3+x,\ x^4-1\), respectively.
Each has good reduction at three and exactly four points
there, including two points at infinity for the quartic.
All have rational points, so their Jacobians have trace
zero at three. The characteristic polynomial \(T^2+3\)
on five-torsion is irreducible modulo five, contradicting
a rational subgroup of order five. This deals with all
simultaneously symmetric sets, without any height bound.

## Selecting a reduction that separates the branches

Choose negation if it moves S, otherwise choose inversion.
In the second case S contains both 0 and infinity or neither,
because it is negation-stable of even cardinality. Thus the
two sets differ **away from zero and infinity** in either
case. We maintain the same property on reduction.

Let F be the primitive integral binary quartic cutting out
S. Its fourth-degree homogeneous coefficients are indexed
from zero to four. For the chosen involution write \(F^*\)
for the form obtained by changing alternate signs or by
reversing the coefficient list. Both \(F^*-F\) and \(F^*+F\)
are nonzero. Select a nonzero coefficient from each and
exclude primes dividing their product. For a squarefree
reduction, equal sets would imply proportional forms,
and the proportionality factor must square to one.
If the original branch set is negation-stable it retains
that symmetry. This proves the required separation away
from the endpoints even in the inversion case.

Choose an odd prime q greater than five away from the
homogeneous resultant and these two coefficients, with
no merger of branch values. Such primes in the required
progressions are certified below. The [specialization
argument](gfn_discovery_grid_fivecycle.md#every-merging-pair-costs-two-valuations)
preserves all four partitions. The reduced geometric
group is dihedral as well. For a direct verification,
the group is transitive in \(S_5\), hence tame, and the
regular cover has genus one by the four order-two
inertia groups. On a genus-one curve in characteristic
greater than five an order-five automorphism is a
translation, since the automorphism group fixing an
origin has order 2, 4 or 6. These translations commute,
and a subgroup of order 25 is impossible in \(S_5\).
Thus the subgroup of order five is unique, placing the
geometric group inside its affine normalizer. Inertia
generates this group because the geometric projective
line has no nontrivial connected unramified cover.
Every affine involution has slope −1. The group therefore
consists of all translations and reflections, of order ten.

## Two conjugate fibers on one parameter line

Write \(K=\mathbb Q(\zeta)\) for a primitive \(2D\)-th
root. A root of \(A-\zeta C\) recovers \(\zeta\) by
evaluation of f. A degree-five irreducible fiber over K
therefore proves degree \(5D\) over the rationals.
It suffices to have one irreducible reduced fiber at
a primitive root y in \(\mathbb F_{q^2}\). Every such
y comes from a place above q by factoring \(T^D+1\).
Good reduction preserves degree in homogeneous coordinates.
Gauss's lemma over that valuation ring carries a split
over K to a split of the same degrees in its residue field.

Use the [two parametrizations](gfn_discovery_affine_descent.md#three-ways-to-reduce-the-ratios)
with an arbitrary primitive root \(y_0\).

| Chosen involution | Prime q | h | Parameterization | Conjugate |
| --- | --- | ---: | --- | --- |
| Negation | \(Dk+1,\ k\) odd | k | \(y=y_0t^h,\ t\in\mathbb F_q^*\) | \(-y\) |
| Inversion | \(2Dk-1\) | \(2k\) | \(y=y_0t^h,\ t^{q+1}=1\) | \(1/y\) |

In the second row the parameter line is the projective
compactification of the norm-one torus. Its two endpoints
are conjugate and it has \(q+1\) rational points. In both
rows the indicated rational parameters traverse all D
primitive values, each h times, since the h-th powers
have order D. Over the algebraic closure the coordinate
t is multiplicative. The two maps in the last two columns
are exchanged by arithmetic Frobenius, including the
inversion of the torus coordinate.

Pull back the two splitting covers by these maps. Each
geometric group stays dihedral. The cyclic power extension
could meet the original splitting field nontrivially only
in the unique quadratic quotient, which ramifies at all
four branches, whereas the power extension can ramify only
at the two endpoints. After pullback the two branch sets
differ away from the endpoints, where the power map is
unramified. Thus their quadratic quotients differ.
Any common nontrivial Galois quotient of two dihedral
groups of order ten has a quadratic quotient. The two
geometric splitting fields are therefore linearly disjoint,
and the group on the joint parameter line is
\(H=D_5\times D_5\).

The original arithmetic action normalizes \(D_5\) and
is contained in the order-twenty affine normalizer of
its unique translation subgroup. Its quotient by \(D_5\)
has order at most two and acts through the constant
field. Consequently over \(\mathbb F_{q^2}\) it acts
inside \(D_5\), including after pullback. The joint
arithmetic group is generated by H and a switching
Frobenius lift. After labeling both fibers over
\(\mathbb F_5\), any element of the switching coset has
form
\[
 (x,y)\longmapsto (a y+b,c x+d),\qquad ac=\pm1 .
\]
Here x and y are sheet labels. Each factor map is affine
since it conjugates the order-five translation groups.
The product of slopes is a multiplicative character
\(\epsilon\) valued in \(\{1,-1\}\) on the group, also
for elements that do not switch. On the switching coset
this is the slope of the square acting on one fiber.
At a regular rational parameter that square gives precisely
the degree-two Frobenius needed for the fiber test.

## A rank-eight trace for the five-cycle count

Let V denote the four-dimensional permutation representation
on five letters with its constant line removed. On \(V\otimes V\)
apply the two affine permutations and interchange the
coordinates for a switch. Its trace on a switch is the trace
on V of the product of the two permutations. If the square
has r fixed letters, the trace is \(r-1\). Its type is an
identity, reflection or nontrivial translation, with 5, 1
or 0 fixed letters. Hence on the switching coset
\[
        5\,{\bf1}_{\text{five-cycle}}=2+2\epsilon-(r-1).
\]

Only half of the sixteen tensor dimensions are needed.
Over characteristic-zero coefficients containing a primitive
fifth root, take nonconstant Fourier modes \(i,j\) on the
two sets of letters. A switch sends a pair of modes to
\((j/a,i/c)\) up to a scalar. The class of a up to sign
is the same for the entire switching coset. Retain only
the eight pairs \(j=\pm ai\). This subspace W is stable
under H and the switch, and it contains all potentially
fixed pairs of modes. The omitted modes contribute zero
to every switching trace, including averages over inertia.
Neither W nor \(\epsilon\) has H-invariants. Translations
in one factor act by nontrivial modes on W, and a single
reflection negates \(\epsilon\).

Use the [projective trace calculation](gfn_discovery_grid_fivecycle.md#a-field-bound-including-odd-arithmetic-frobenius)
on the joint cover. For each of these representations
the degree-one cohomology dimension is the sum of
inertia codimensions minus twice its rank. The degree-zero
and degree-two contributions vanish. The Weil bound
therefore limits its total trace in absolute value by
that dimension times \(\sqrt q\). This uses the smooth
projective normalization and inertia averages at branch
points. The argument applies to the joint cover because
its group has order prime to q and the full arithmetic
representations act on the invariant spaces.

The endpoints together cost at most twice the rank.
Away from them, inertia is generated by a reflection
in one or both factors. In W it pairs off all eight
modes, hence has codimension four. The sign costs at
most one, weighted by two. There are at most \(8h\)
such points. The total error in the five-cycle statistic
is at most \(48h\sqrt q\). It is between zero and five
even after inertia averaging. Removing all branch points
and both endpoints costs at most \(5(8h+2)\). The sum
on the remaining rational parameters is at least
\[
        2(q+1)-48h\sqrt q-5(8h+2).
\]
This is positive for \(D>24\sqrt q+25\) in either family.
The full tensor instead gives codimension eight, yielding
the sufficient bound \(D>40\sqrt q+25\).

## Integer height and finite prime lists

Allow original coefficient height \(H_0=2^b\). Write
\[
 Z=220^4 H_0^8/125,\quad
 R_0=6^5H_0^{10}.
\]
The [homogeneous height calculation](gfn_discovery_grid_fivecycle.md#transferring-the-bound-to-characteristic-zero)
bounds the absolute resultant by \(R_0\) and the Mahler
measure of the branch discriminant by Z. That discriminant
is an integer multiple of \(F^2\) since all four indices
are two, so \(M(F)\le\sqrt Z\). Thus
\[
 |\operatorname{Disc}_4 F|\le 2^{12}Z^3 .
\]
Each merger at a good prime costs at least two in its
valuation by the [critical-value argument](gfn_discovery_grid_fivecycle.md#every-merging-pair-costs-two-valuations).
The product of distinct good primes with mergers is at
most the square root of this bound.

Each coefficient of F is bounded by \(6\sqrt Z\), so
the two nonzero coefficients chosen to enforce separation
have product bounded by \(144Z\). If a fractional linear
change of target with matrix entries of magnitude at
most T is allowed, discard the primes of its determinant,
of magnitude at most \(2T^2\). Transform F by the adjugate.
Each of its four linear factors grows in maximum norm by
at most \(2T\), so the two-coefficient charge grows by
at most \((2T)^8\). The merger charge still uses the
original form. Set \(m=2T^2(2T)^8\) in this case and
\(m=1\) with no extra change.

Let P be the product of all primes satisfying the specified
congruence and size bound in one row. A sufficient condition
for at least one usable prime is
\[
           P^2>(R_0\,144Z\,m)^2\,2^{12}Z^3.
\]
The [driver](gfn_discovery_dihedral.py) evaluates this
inequality over the rationals. It sieves the progression
with all possible divisors through the square root of the
limit, then rechecks each retained prime with FLINT.
For each row it also checks failure of the comparison at
the next integer b. The height columns give b for the
original map and for an extra target change with \(T=2^b\).

| Level | Coefficient of \(\sqrt q\) | Mode | Primes | Largest q | Product bits | b | b with change |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 21 | 40 | Trace | 71 | 2673868801 | 2101 | 67 | 50 |
| 21 | 40 | Torus | 71 | 2713714687 | 2133 | 68 | 50 |
| 21 | 24 | Trace | 181 | 7618953217 | 5646 | 185 | 138 |
| 21 | 24 | Torus | 182 | 7633633279 | 5707 | 187 | 140 |
| 23 | 40 | Trace | 200 | 43880808449 | 6780 | 223 | 167 |
| 23 | 40 | Torus | 222 | 43838865407 | 7530 | 248 | 185 |
| 23 | 24 | Trace | 571 | 121878085633 | 20218 | 671 | 503 |
| 23 | 24 | Torus | 560 | 122003914751 | 19775 | 656 | 491 |

Taking the smaller height across both modes proves the
four-reflection result at b = 185 and 656 respectively,
or 138 and 491 with the additional change. The full
quintic conclusion above uses the common scope of the
separate theorems.

## A counterexample to relying on the size bound alone

The [two-map experiment](gfn_discovery_dihedral_panel.md#a-symmetric-reduction-can-hide-every-five-cycle)
gave 240 out of 240 reflections on a symmetric reverse
map at the trace primes congruent to \(\pm2\bmod 5\).
An independent example passes even the numerical threshold.
Use
\[
 P(T)=T(T^4-750T^2+28125),\quad
 Q(T)=5(T^4+250T^2+3125).
\]
For \(J=P'Q-PQ'\) the driver checks
\[
 25(P^4+190P^2Q^2-1215Q^4)=(T^4-1250T^2-9375)J^2,
\]
and \(\operatorname{Disc}_T(P-yQ)=
5\cdot3125000000^2(y^4+190y^2-1215)^2\).
The Jacobian has eight simple zeros. The displayed
discriminant and simplicity give two double roots and
one simple root at each of the four branch values.
They are stable under negation, and inversion moves them.

Take \(D=65536,\ q=65537,\ \theta^2=3\) in the
quadratic field. Every primitive target is \(\theta r\)
for a nonzero rational field element r. Substitute
\(T=\theta t\) in \(P-\theta rQ\) and divide by
\(\theta\). This is a polynomial over the prime field,
whose discriminant has gained a factor \(\theta^{12}\),
a square there. The remaining quartic factor is also
rational and nonzero in the field. Since five is a
nonsquare, every twisted permutation is odd.

A sweep of the 65,536 nonzero t shows **exactly one**
rational preimage for every r and no poles. With one
fixed letter the only odd possibility is a four-cycle.
Its square has type 221. Thus no primitive target gives
a five-cycle here. At the first tested norm-one field
\(D=4096,\ q=8191\), the first primitive value tried
gives an irreducible quintic. The direct check uses the
degree-five finite-field criterion over \(q^2\), including
the full power through \(q^{10}\). The difference between
the modes is the reason to enforce separation in advance.

## Reproduction and impact

The switching check covered 200 affine pairs, giving
20 identities, 100 reflections and 80 nontrivial
translations on squaring. The quartic check compared
143,396 four-sets over four fields with the coefficient
test. Of the invariant sets, 20 were regular and 12
were unions of short orbits. All 80 centralizer actions
on the regular sets fixed each pair partition. The
three point counts at three were four. Independent
checks covered the representation, symmetric exceptions,
valuation and field bounds, four reduced prime products
and the 65,537 control.

For [the two explicit rational maps](gfn_discovery_dihedral_panel.md#two-rational-maps)
the parent calculation expanded the two differential
identities and checked simple Jacobian zeros away from
source branches. It selected the field panels anew,
constructed all primitive roots in quadratic fields,
and counted fixed points by
\(\gcd(X^{q^2}-X,P-yQ)\). On zero or one fixed point
it required splitting over extensions of degrees five
or two respectively. All twelve [aggregate count rows](gfn_discovery_dihedral_panel.md#enumeration-and-cost)
matched the independent norm factorization across 96
panels, 2,880 fibers and eight ramified exceptions.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_dihedral.py
~~~

The two parent runs and environment check used 1.22 M4
CPU / 1.24 summed elapsed seconds, peak RSS 45,268,992
bytes. The separate maps study used .55 CPU / .72
elapsed, peak 30,949,376 bytes. Independent group,
inventory, example and symmetry calculations used .43
CPU / .48 elapsed, peak 45,105,152 bytes. All runs used
low-priority local arithmetic. No new candidate labels,
training, physical tests, GPU or cloud allocations.

At zero cost for recognition, the new case eliminates
zero of the 4,301,440 measured five-factor survivors
through 32 bits and zero of the 3,600,000 selected
shift-four bases through 40 bits, including 3,129,803
through 46 bits. The result applies to any later subset.
Keep the [funded comparison](gfn_discovery_survival.md#joint-support-and-revised-50-price)
at 112,524.691365 / 113,642.000729 T4-years, with
generation, screening, transfers, testing, retries,
recovery, deterministic proof, independent replay and
audit. Credit 0% savings, 1×. The modeled supply, prime
rate and sustained hardware costs retain their previous
uncertainty. A new shortcut on this grid needs a different
necessary condition, a predictor validated after the
existing sieve, or less work per complete test.
