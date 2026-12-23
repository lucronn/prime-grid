# Rational quintic substitutions without a totally ramified point

## Protocol before testing the new class · December 21, 2026

The [quartic study](gfn_discovery_grid_quartic.md) left degree
five open. The [parallel quintic study](gfn_discovery_grid_quintic.md)
uses a rational point of ramification index five. Here drop that
condition. Allow a different rational homogeneous quotient \(A/C\)
on every row, with all twelve integer coefficients of absolute
value at most \(2^{159}\). For \(D=2^{21},2^{23}\) test whether
factorization of \(A^D+C^D\) can expose proper divisors of
generalized Fermat candidates. Grant representation and evaluation
for free. A useful filter needs to remove at least 1% of paid
rows at identical sieve depth. No labels or fitted cutoffs.

In the initial polynomial exploration, trial division found
22 / 20 split primes with products of 665 / 651 bits under
\(5\mid k,\ q=1+2Dk,\ D>32\sqrt q+6\). That test used .36
CPU / .41 elapsed seconds on one M4 thread, peak 17,301,504 bytes.
The polynomial case is covered separately. The new class allows
any k, with a different arithmetic Frobenius coset at each field.

* Predict that a single good reduction with geometric monodromy
  containing the alternating group on five roots suffices, subject
  to a numerical size bound. Check all cycle classes, including the
  odd coset with no five-cycle, using exterior powers of the standard
  representation, the permutation action on unordered pairs and
  the two possible rational factor degrees. Bound the errors by
  projective curve point counts after pulling back the entire coset.
  Check the obstruction from affine groups independently.
* Bound the density of uncovered coefficient tuples in the full
  integer box by reducing the degree-eight branch discriminant and
  the resultant at several split primes. Require less than \(2^{-80}\)
  uncovered at each level. Take increasing k with \(D>64\sqrt q+64\)
  until another factor would exceed the box side length. Verify
  every selected prime by a half-power witness and trial division.
  This box count does not impose a random-map assumption on a
  search algorithm. Any surviving exceptional map stays eligible.
* For
  \[
   f=t^3(t^2-25)/(t^2-1),\qquad
   g=t^2(t-1)^3/(t-1/25)^3,\qquad
   u=(t^5+t+1)/(t^4+2t+3)
  \]
  check branch values and signs, using the first two to exercise
  triple ramification and a double-plus-triple fiber. Test the last
  for a squarefree branch form. If it fails, retain the failure and
  vary the numerator constant in ascending order through 12.
  Test all nonzero fibers at 41 and 241, then both cosets of the
  squares at 65,537. Cross-check cycle and invariant-subset counts
  by direct finite powering at the smaller levels. Include a
  repeated fiber, a vanishing leading coefficient, an affine
  permutation example and failures outside the sufficient range.
  Check an irreducible composition directly at a reduced D.
  Use one low-priority offline CPU thread and no production powers.

### Refinement before the fiber controls

The independent CRT calculation predicts fewer than \(2^{-100}\)
and \(2^{-111}\) uncovered tuples in the unrestricted box.
Test the same estimate when \(A(0)=B,\ C(0)=1\) for any fixed
base B, using all ten remaining coefficients. This forces each
map to encode its actual row. Try to cover every base at once
with a common choice of the ten coefficients. Count a common
exception only by a union bound. Use q = 13 and 19 to exercise
the affine cases of a fifth-power map and the value 1 of
\(u/(u-1)\) to exercise a root at infinity. The final sufficient
inequality suggested by the two virtual characters is
\(D>48\sqrt q+27\). Use the original stronger threshold for the
box count.

### Additional height test after the first replay

All ten fields admit the first proposed u as a simple-branch
example. The independent reviewer noted that a common root of
the original pair already forces the branch discriminant to vanish.
For every map having squarefree branch form in characteristic zero,
apply Hadamard to both derivative resultants, using Parseval on
the unit circle between them. Multiply **every** distinct split q
obeying \(D>48\sqrt q+27\), then find the largest integer b such
that the derived bound for coefficient heights \(2^b\) is below
this product. Require positive b before claiming any further
deterministic scope. Check every q by a half-power witness and
trial division. Add the two-element cosets in the smaller fields
to test losing one of the two necessary obstructions.

### Stronger valuation and repeated-branch protocol

The first height check gave b = 5 and 37. Independent review
suggested following individual critical values at each prime of
good reduction. A bad transitive reduction can have at most four
branch values. Two generic branch values merging there should
contribute at least two units of valuation to the discriminant
of the primitive radical of the branch form. In particular, eight
distinct generic values should contribute at least eight units.
A preliminary independent estimate predicts full height 159 at
level 23 even with a target fractional linear transform costing
319 bits of the prime product. Test this with exact integer
arithmetic for r = 3 through 8 distinct characteristic-zero
branch values, using the predicted conductor \(16+4r\), radical
height and \(2\max(1,r-4)\) valuation. Require the bound for every
r before claiming uniform coverage. Check extra primes by the
progression sieve and Proth witnesses. Compare the type-dependent
conductor and transposition bounds over every permutation.

Enumerate possible transitive branch tuples without a transposition,
three-cycle or disjoint pair and triple. Require that none generate
the alternating or symmetric group. Test the local valuation on
small integral perturbations of f, g and a fifth power at 41 and
241, keeping a control with a common factor modulo the prime.
Use exact integer branch discriminants and check that all asserted
lower bounds hold. The larger theorem still leaves affine monodromy
in characteristic zero open.

### Three branch points at the smaller level

The first r-dependent calculation covers b = 132 at \(D=2^{21}\)
with a 319-bit debit. Independent review predicts full 159 by
treating \((2,3,3)\) separately and using cost 25 on the other
two signatures. Check this proposal over every permitted inertia
type, with a different second character for the full group, and
verify the two height inequalities. For the smaller level this
is the last refinement of the current run.

## Result and scope

For \(D=2^{23}\), let A,C be coprime integral binary quintics of
height at most \(2^{159}\), giving a rational map of degree five.
**If its geometric monodromy is \(A_5\) or \(S_5\), then
\(A^D+C^D\) is irreducible over the rationals.** Geometric monodromy
contains \(A_5\) exactly when some geometric fiber has multiplicities
\(2111,311\) or \(32\). One may first apply any
rational fractional linear change on the source and an additional
fractional linear change on the target with integer matrix entries
of magnitude at most \(2^{159}\) and nonzero determinant.
At \(D=2^{21}\) the same conclusion holds for three distinct branch
values and at smaller height limits in the other cases below.

The proof also gives a test for any single reduction, independent
of coefficient height. It uses two different witnesses against
factorization. At some good reductions **no** relevant fiber is
irreducible, yet the two witnesses still contradict a common
factor degree. The characteristic-zero groups left over embed
in the affine permutation group of a field of five elements.

## Which branch patterns matter

Over the complex numbers let r count distinct branch values.
The index of a permutation on five letters is five minus its
number of cycles, including fixed points. The local index of
ramification at a branch value is the sum of local degrees minus
one at each preimage, equivalently the index of its branch cycle.
The total is eight by Riemann–Hurwitz.

A transitive group on five letters containing a transposition
is the full symmetric group. The graph of its conjugate edges
is connected since its components have equal sizes dividing
five. A three-cycle forces the group order to be divisible by
15. An order-15 subgroup would normalize its unique Sylow
five-subgroup, whose normalizer has order 20. An order-30
subgroup would either intersect \(A_5\) in order 15 or be an
index-two subgroup of \(A_5\), which is generated by elements of
order three. Order 60 gives the unique index-two subgroup of
\(S_5\). A cycle of type 32 cubed gives a transposition. These
arguments apply also at a separable reduction of characteristic
greater than five.

For the converse take simple loops about the complex branch
values in any chosen order, with product one. Their permutations
generate the geometric group. Without the three listed types
only 221, 41 and 5 remain, of indices 2, 3 and 4. The [driver](gfn_discovery_grid_fivecycle.py)
fixes the first permutation up to conjugacy, enumerates the
intermediate ones and forces the last by inversion. These are
all the possible lists of indices.

| Indices | Intransitive tuples | Transitive tuples | Transitive group order |
| --- | ---: | ---: | ---: |
| 4,4 | 0 | 1 | 5 |
| 4,2,2 | 0 | 5 | 10 |
| 2,2,2,2 | 23 | 48 | 10 |
| 3,3,2 | 1 | 8 | 20 |

Each listed transitive group normalizes its unique subgroup
of order five. Thus r ranges from three through eight in the
claimed class. Maps with any simple branch value belong to it.

## Two obstruction characters

Write \(P=A/C\) and let \(\zeta\) be a primitive \(2D\)-th root.
A solution of \(P(t)=\zeta\) generates a field containing
\(\mathbb Q(\zeta)\), of degree D over the rationals. Irreducibility
of \(A-\zeta C\) over that cyclotomic field suffices. A proper split
would have a factor of degree one or two. At a prime
\(q=1+2Dk\) of good reduction all D primitive roots occur on
reducing at the different places above q. A single degree split
would persist at every one, by the homogeneous Gauss lemma over
the local valuation rings. Good reduction means q does not divide
the homogeneous resultant of the pair. Counting homogeneous
factors keeps roots at infinity.

Write \(h=2k\). The D field values form a coset Y of h-th powers.
On a regular fiber an invariant singleton of Frobenius means a
linear factor. An invariant unordered pair means a degree-two
factor. Let V be the standard four-dimensional representation,
\(T=\bigwedge^2 V\), \(\epsilon\) the sign, and W the permutation
representation on pairs minus the permutation representation on
points. The point representation embeds by taking the incidences
with each pair. Use the characters of
\[
 L=1-V+T/2+(W-\epsilon W)/2,\qquad
 J=1-(V+\epsilon V)/2+T/2-(W-\epsilon W)/2.
\]

| Type | Points fixed | Pairs fixed | L | J | Maximum weighted codimension |
| --- | ---: | ---: | ---: | ---: | ---: |
| 11111 | 5 | 10 | 0 | 0 | 0 |
| 2111 | 3 | 4 | 0 | 0 | 6 |
| 221 | 1 | 2 | 0 | 0 | 6 |
| 311 | 2 | 1 | 0 | 0 | 8 |
| 32 | 0 | 1 | 3 | 0 | 10 |
| 41 | 1 | 0 | 0 | 2 | 9 |
| 5 | 0 | 0 | 5/2 | 5/2 | 10 |

In particular L and J are nonnegative and positive exactly when
the corresponding factor degree is missing. Each averages one on
the even permutations and one on the odd permutations. To check
the table use \(\chi_T(g)=(\chi_V(g)^2-\chi_V(g^2))/2\). For each
nonconstant term U, subtract the average of its character on
\(\langle g\rangle\) from its dimension. Weight this codimension
of invariants by the absolute coefficient of U and take the larger
total for L and J. The last column is at most twice the index
plus four. The script checks all 120 permutations.

### A field bound including odd arithmetic Frobenius

Suppose the reduction has geometric group containing \(A_5\)
and at most r branch values. Pull back the splitting cover along
\(y=y_0z^h\), \(y_0\in Y\). The intersection with this geometric
Kummer extension has cyclic Galois group, so the new geometric
group H contains \(A_5\) too. This uses the commutator subgroups
of \(A_5,S_5\). The arithmetic group can be larger. Every
nonconstant U in either formula has zero \(A_5\)-invariants
by averaging its character on the even permutations.

For clarity, apply the curve trace formula on the z-line with
the finite-monodromy representation U, taking inertia invariants
at every branch point. On a regular rational point this traces
Frobenius on the five roots through U. On a ramified rational
point it averages the trace over the Frobenius coset of inertia,
by the invariant projector. Here are details of the error bound.
Over the algebraic closure let X be the smooth connected projective
Galois cover with group H, after normalization. For an auxiliary
characteristic different from q, the cohomology giving the traces
is \((H^i(X)\otimes U)^H\), up to the dual convention. This follows
by finite pushforward and the invariant projector on the fibers.
The arithmetic lift acts on both factors, since it normalizes H.
Degrees zero and two vanish for U by the invariant calculation.
The curve Weil bound gives absolute Frobenius eigenvalues
\(\sqrt q\) in degree one. In case of a constant extension this
follows also by taking a power of Frobenius defining the component
and trivializing its action on the finite representation.

The dimension in degree one is
\[
 -2\dim U+\sum_b\operatorname{codim} U^{I_b},
\]
where b runs over geometric branch points of the pullback and
\(I_b\) is inertia. Indeed the alternating cohomology character
of X is twice the regular character minus the sum, over b, of
the regular character less the permutation character on \(H/I_b\).
At identity this is Riemann–Hurwitz. At a nonidentity deck
transformation the tame fixed-point formula counts its fixed
points in these fibers. All group orders here are prime to q.
Taking inner products gives the displayed dimension.

The two endpoints zero and infinity cost at most \(2\dim U\),
canceled by the first term. Every other branch value lifts to
h points without a change of inertia. Thus the weighted error for
either character on the projective line is at most
\(h(16+4r)\sqrt q\). Its constant term contributes \(q+1\).
Deleting at most \(rh+2\) points to keep only regular fibers
away from the endpoints costs at most three per point, by the
table and inertia averaging. Divide by h. The remaining sum
over Y of **each** character is at least
\[
 D-(16+4r)\sqrt q-3r-4/h .
\]
Consequently \(D>(16+4r)\sqrt q+27\) suffices. This tests one
reduction. If the geometric group is \(A_5\) and the arithmetic
coset is odd, the two positive sums require types 32 and 41
respectively. They cannot be supplied by a five-cycle.

## Transferring the bound to characteristic zero

Use the homogeneous branch form
\(\Delta(X,Y)=\operatorname{Disc}_5(YA-XC)\). At any good prime
larger than five its zeros are exactly the branch values with
multiplicities given by the local indices. For example one may
compute the discriminant locally on each fiber using a parameter
with \(y-y_*=t^e\) up to a unit. Tameness gives discriminant
multiplicity \(e-1\) for this branch. Distinct points in the
same fiber give unit cross-resultants. The same applies over
characteristic zero. Let R be the homogeneous resultant of A and C.

Take a primitive integral binary form F of degree r with exactly
the distinct factors of \(\Delta\), each once. Let \(M\) denote
Mahler measure, the product of the maximum coefficient magnitude
of each complex linear factor with the overall scalar included.
Gauss's lemma and the lower bound one for nonzero integral forms
give \(M(F)\le M(\Delta)\). At coefficient height \(H_0=2^b\),
Hadamard's inequality yields
\[
 |R|\le6^5 H_0^{10},\qquad
 M(\Delta)\le (2\sqrt{55}H_0)^8/125=:Z .
\]
For the latter, evaluate on the unit circle. The two partial
derivatives of the binary quintic have coefficient norms at most
\(2\sqrt{55}H_0\). Their resultant divided in absolute value by
\(5^3\) is its discriminant. Each determinant of two linear
factors of F is bounded by twice the product of their maximum
norms. Therefore
\[
 0<|\operatorname{Disc}_r F|\le 2^{r(r-1)}Z^{2r-2}.
\]

### Every merging pair costs two valuations

Fix \(q\nmid R\) in the progression. Take local source and target
coordinates over an unramified extension with all critical points
and their values finite on the special fiber. Near one critical
point choose a lift as origin. The map has integral power series
\[
 P(t)=b_0+b_1t+\cdots+b_e t^e+\cdots,\qquad
 v_q(b_i)\ge1\ (1\le i<e),\quad v_q(b_e)=0,
\]
where e is its local degree on reduction. For any generic critical
point specializing here, \(v_q(t)>0\). If \(v_q(t)<1/(e-1)\) then
\(eb_e t^{e-1}\) is the unique term of minimum valuation in the
derivative, impossible. Thus \(v_q(P(t)-b_0)\ge1\). Lifts of
different special points in the same fiber have constant terms
congruent modulo q, since these constants are unramified.

The branch forms commute with good reduction, and every special
branch value arises by reduction of some generic one. This follows
by factoring the integral forms into linear forms normalized at
q. The nonzero reduction of \(\Delta\) makes the remaining scalar
a unit. For the primitive radical F the scalar is a unit as well.
Hence a pair of distinct generic values merging in reduction
contributes at least two to the valuation of \(\operatorname{Disc} F\)
by the squared determinant formula, even for ramified lifts.

If no values merge, all branch partitions persist. At each value,
the total index stays fixed by specialization of \(\Delta\).
Specializing the five points with multiplicities can only join
parts of a partition, and each join would increase the index.
Thus a good reduction outside the claimed group class requires
at least one merger. It has no transposition and therefore has
at most four branch values, since each costs at least two of the
eight indices. The resulting valuation lower bound is
\[
 v_q(\operatorname{Disc} F)\ \ge\ e_r=2\max(1,r-4).
\]
This reasoning uses only q of good reduction of the original map.
An optional target transformation remains invertible away from
the primes of its determinant. Source transformations preserve
rational irreducibility directly.

### Integer height certificates

Let \(P_r\) be the product of the primes \(q=1+2Dk\) satisfying
\(D>(16+4r)\sqrt q+27\). For a target matrix of height
\(2^{159}\) its nonzero determinant has magnitude at most \(2^{319}\).
Set c = 319 to permit this change, or zero with none. If no
prime supplies the field bound, the preceding valuation count
requires
\[
 P_r^{e_r}
 \le (2^c\,6^5 H_0^{10})^{e_r}\,2^{r(r-1)}Z^{2r-2}.
\]
The [replay](gfn_discovery_grid_fivecycle.py) tests the strict
opposite inequality by integer arithmetic. Entries under b give
the last passing integer exponent for c = 0 / 319. These are
sufficient heights and the extra refinements below apply separately.

| r | Fields at 21 | Product bits | b at 21 | Fields at 23 | Product bits | b at 23 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 123 | 3,817 | 144 / 132 | 403 | 14,058 | 538 / 525 |
| 4 | 96 | 2,947 | 83 / 74 | 313 | 10,799 | 314 / 305 |
| 5 | 74 | 2,247 | 50 / 43 | 259 | 8,864 | 208 / 200 |
| 6 | 59 | 1,775 | 56 / 45 | 213 | 7,230 | 238 / 227 |
| 7 | 42 | 1,244 | 45 / 32 | 173 | 5,821 | 221 / 208 |
| 8 | 35 | 1,027 | 40 / 26 | 138 | 4,597 | 188 / 175 |

All fields use the [progression sieve](structure.py) and individual
half-power witnesses. The odd part of \(q-1\) is smaller than its
two-part, so each witness certifies primality. The original
48-coefficient lists also passed direct trial division.

The first calculation for r = 8 used only that every failed q
divides \(\operatorname{Disc}_8\Delta\). At a common root modulo q
the discriminant of the linear factor times the residual quartic
has a squared resultant factor or vanishes identically. At good
reduction failure requires a collision. By Parseval the coefficient
norm of \(\Delta\) is at most Z. The two degree-seven partials
then give \(|\operatorname{Disc}_8\Delta|\le8^8 Z^{14}\).
This preliminary calculation covered b = 5 and 37 at c = 0.

### Three branch values at level 21

The possible index signatures are \((2,3,3),(4,1,3),(4,2,2)\).
For \((2,3,3)\) any merger would have index at least five, so
every good reduction preserves the types. The product at cost
28 already exceeds \(2^{319}6^5 2^{1590}\), paying for both
the determinant and the original resultant.

For the other two signatures, use cost 25. If after the pullback
the geometric group is still \(S_5\), replace J by
\(1-W+\epsilon W-\epsilon\). This is four on type 41 and zero
elsewhere. The sign representation has zero invariants here.
On \((4,1,3)\) the weighted codimension costs for L are at most
10, 5, 10 and for the replacement at most 8, 6, 10. Deleting
ramified points with cost four instead of three is covered by
the same additive allowance 27 since r is only three.

If the pullback has geometric group \(A_5\) all non-endpoint
inertia is even. On an even Frobenius coset both characters reduce
to \(1-V+T/2\). On an odd coset they reduce to \(1-V+W\) and
\(1-W\), since T vanishes there. Thus local costs at types 5,
311 and 221 are at most 8, 6 and 4. The odd inertia of the
original cover can occur only at the two endpoints. For
\((4,2,2)\) all inertia is even to begin with, so geometric
monodromy lies in \(A_5\) by the inertia generators. Both
signatures cost at most 20 here. These bounds are needed only
with no mergers, when the original partitions persist.

The cost-25 product has 148 primes and 4,631 bits. In the
r = 3 height comparison its squared magnitude exceeds the
right side by a factor greater than \(2^{226}\) at b = 159
and c = 319. This completes the smaller-level refinement.

## Counting all maps and maps encoding a given row

The following alternate bound applies even at height 159 on the
smaller level. Vanishing of
\[
 R\operatorname{Disc}_8\Delta
\]
is necessary to escape any of the selected field obstructions.
Its total degree in the twelve coefficients is \(10+14\cdot8=122\).
The replay uses the first five split fields at each level with
\(D>64\sqrt q+64\), the longest initial products fitting the
box side length \(S=2^{160}+1\). Their k values are
25, 27, 33, 37, 39 and 10, 28, 45, 66, 73 respectively.
The simple-branch example u in the protocol has homogeneous
resultant 225 and branch form with descending coefficients
\[
 6480,-5184,-1728,130848,68904,-244944,151440,-37560,3381 .
\]
Its degree-eight discriminant is nonzero in all ten fields.
This also proves nonvanishing as a polynomial when imposing
\(C(0)=1,A(0)=B\) for any fixed integer B in range. Divide
the pair for u by 3 and translate the output by \(B-u(0)\)
over the field. The branch multiplicities are preserved.

At q the zero set in m free coordinates has at most
\(122q^{m-1}\) points by the polynomial zero bound. If P is
the product of these five primes, CRT and the largest residue
class in each interval of S integers bound the escaping fraction
by
\[
 \frac{122^5}{P}\left(\frac{\lceil S/P\rceil P}{S}\right)^m .
\]

| Free coefficients | Level 21 upper bound | Level 23 upper bound |
| --- | ---: | ---: |
| Twelve, unrestricted | \(6.477622\cdot10^{-31}\) | \(3.349728\cdot10^{-34}\) |
| Ten, forced base | \(6.477622\cdot10^{-31}\) | \(3.349667\cdot10^{-34}\) |

For a common choice of the ten coefficients on all rows, the
fraction escaping on even one of the 4,301,440 or 3,600,000
respective inputs is at most \(2.79\cdot10^{-24}\) or
\(1.21\cdot10^{-27}\) by summing over rows. These are counts
in a box. An adaptive search can deliberately select special
maps, and the uniform theorem above determines which maps
are actually excluded.

## Checks and cost

The first f and g have discriminants respectively
\(-108y^2(y^2-3125)^2\) and
\(-768867187500000000000000000000y^3(y-5)^2\).
At f the four branch fibers each have a triple point.
At g the two fibers of type 32 have opposite ends of the
target as values, and the remaining one has a triple point.
Neither map has any totally ramified fiber.
The script builds branch forms by integral interpolation of
resultants. Against the inferred cycle classes, it checks
\(\deg\gcd(T^{q^j}-T,A-yC)\) for j from one through five
on regular fibers at 41 and 241. It tests 840 nonzero fibers
including the ramified exceptions, and a separate simple root
at infinity. All nine rational compositions for \(D=2,4,8\)
are irreducible by direct factorization.

At 65,537, with 32,768 elements in each coset, the following
are the **doubled** sums on regular fibers. The small fields
also used all nonzero values. Root and discriminant histograms
and independent determinant arithmetic agree in all three fields.

| Map | Squares, L / J | Nonsquares, L / J |
| --- | ---: | ---: |
| f | 65,220 / 65,856 | 65,220 / 65,856 |
| g | 65,220 / 65,856 | 65,800 / 65,800 |
| u | 65,255 / 65,235 | 65,307 / 65,789 |

Among 413 regular two-element cosets at 41 and 241, 195
missed the first obstruction and 176 the second. On the
fifth-power map, all 12 nonzero fibers at 13 had type 41,
and all 18 at 19 had type 221. These illustrate the affine
exceptions. At 41 and 241, perturb A by \(q(t+j)\) and C
by \(q(t^4+jt+1)\) for j from one to four. The 24 valuations
for f, g and \(t^5\) were at least 12, 17 and 30 against
bounds of 8, 14 and 24. A pair with a common factor
\((t^5+t,t^4+2t)\) gave valuation nine in eight controls,
where only one was required. Independent checks included the
branch formulas, group weights, prime lists, finite spectra,
height margins and the critical-point valuation proof.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_grid_fivecycle.py
~~~

Including exploratory counts, the environment check, earlier
versions and the separate three-branch control, M4 use was
2.14 CPU / 2.24 summed elapsed seconds, peak RSS 45,694,976
bytes. Independent work used 1.09 CPU / 1.25 elapsed seconds,
peak 28,377,088 bytes. No target power, GPU, cloud allocation,
fitting or prime-label sampling.

The proved class eliminates zero of the [4,301,440 five-factor
survivors](gfn_aligned_octet_quota.md) through 32 bits and zero
of the 3,600,000 shift-four survivors through 40 bits, including
the 3,129,803 still present through 46 bits. Any later subset
inherits this conclusion. Even free template recognition saves
0%, 1×. The [funded campaign](gfn_discovery_survival.md#joint-support-and-revised-50-price)
keeps conditional 50% costs of 112,524.691365 / 113,642.000729
T4-years including generation, screening, transport, tests,
retries, recovery, deterministic proof, independent replay and
audit. A polynomial irreducibility statement leaves individual
integer factorizations open. A further template screen would
need to treat the affine groups, or the higher coefficients
outside the smaller-level guarantee.
