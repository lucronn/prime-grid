# A quintic shortcut for generalized Fermat candidates

## Protocol before the full checks · December 21, 2026

The [quartic screen](gfn_discovery_grid_quartic.md) left open a
quintic splitting into degrees two and three. Test whether a base
represented by a rational function of degree five can be excluded
by a polynomial identity before paying for the long power. Allow
every row a different rational argument and two coprime homogeneous
integer quintics A and C with coefficients of magnitude at most
\(2^{159}\). Require a rational point of ramification index five,
including every polynomial as a special case. Charge zero for
recognition even when the point and coefficients are chosen after
seeing the row. If such identities can cover at least 1% of paid
rows, an actual screen must still exhibit proper integer divisors.

For \(D=2^{21},2^{23}\), test irreducibility over the rationals of
\(A^D+C^D\) for maps representing a retained base. A proposed
argument counts permutations with no invariant singleton and those
with no invariant pair separately. Initial checks on the 120
permutations suggest a sufficient bound \(D>34\sqrt q+20\).
The independent prime list for the polynomial case stopped above
644 bits. Recompute the list with a 647-bit requirement and this
new bound, using \(q=1+2Dk\), k divisible by five, increasing k.
Check every certificate prime by a half-power witness. Recheck the
integer height estimate using forced rational changes of coordinates.

* Verify the trace weights, tame inertia costs and positivity against
  every subgroup of the symmetric group on five letters containing a
  prescribed five-cycle. Verify the pullback claim for every cyclic
  quotient. Check the special case where both forms are fifth powers
  up to scalar, and a counterexample if the base itself is a fifth
  power. Preserve small examples with insufficient coset size and
  with the wrong prime congruence.
* At q = 41, 241 compare with independent direct quotient powering on
  \(F=T^5+T, 1/F,(F+1)/(F-1)\). Test all monic depressed quintics at
  q = 11 and their fractional transforms. Include a pole, a branch
  yielding a root at infinity, inseparable fibers and a class of
  type (3,2). Cross-check polynomial factor degrees by powering.
  At q = 655,361 and D = 65,536 test the sufficient inequality and
  both obstruction sums on ordinary, reciprocal, translated-power,
  Dickson and fractional examples. Retain failures as counterexamples.
  Generate the primitive roots directly, using the same roots on
  each arm. These are support checks with no training, prime labels
  or extrapolation of observed frequencies.
* Apply any proved exclusion uniformly to the three existing
  populations, preserving their sieve depths and counting repeated
  representations once. Use a single low-priority CPU thread. Keep
  the fully funded 50% price until a verified net saving is available.

Before generating any fibers, the primality check rejected 655,361.
Use the smaller prime 163,841 with D = 16,384 and the same h = 10.
It passes the stated inequality. Keep the composite as a control.

### Correction before the fiber census

The first pullback argument incorrectly assumed that inertia above
infinity had order five. The distinguished ramification point can
map elsewhere. For \(F=T^5-5T^3+5T\), include
\((F-2)/(F+2)\) at 163,841. Predict that **every** regular fiber
passes both split tests, since the even pullback can leave a
reflection coset. Include a nonsquare rescaling as a control.

Check the two obstruction weights separately over the alternating
group and its odd coset. Add a 2,060-bit unrestricted split-prime
product for a centered coefficient test, and a 1,700-bit product
with \(q=1\bmod5\) and \(D>14\sqrt q+20\) for separable endpoints.
Keep the original 647-bit check. For two reflection endpoints,
use \(q=2Dk-1=1\bmod5\) with even k and a 652-bit product. Test
the norm character over the quadratic field for \(b=\pm1,\pm2,
\pm3,5\) at \(q=31,8191\) against a separate signed-lift census.
The independent checks already supplied these last comparison
counts. Use exact trial division for the latter prime lists.

## Result

Under the protocol **every such \(A^D+C^D\) is irreducible over
\(\mathbb Q\)**. This rules out using a rational polynomial
factorization in this family to skip even one test. Primality
of an individual value still requires separate evidence.

The original argument fails on a whole set of 16,384 fibers.
In the exceptional case the replacement proof uses primes where
the roots of unity have degree two. The remaining cases use
completely split primes. All constants below are for the two
specified D and \(H=2^{159}\).

### What a split would imply

Let \(R=A/C\), take a primitive \(2D\)-th root \(\zeta\), and
put \(K=\mathbb Q(\zeta)\). The D conjugates are the roots of
\(X^D+1\). A root T of \(A-\zeta C\) determines \(\zeta=R(T)\).
Irreducibility of this quintic over K therefore gives degree
\(5D\) over the rationals. Infinity cannot be a root in
characteristic zero, since its image is rational or infinite.

If the quintic splits, it has a factor of some fixed degree r
equal to one or two. At a good prime \(q=1+2Dk\), every
\(x\in Y=\{x:x^D=-1\}\) in \(\mathbb F_q\) occurs as a
reduction of \(\zeta\). At each place make both homogeneous
factors primitive over the valuation ring. Their product has
unit content by Gauss's lemma, as does \(A-\zeta C\) by good
reduction. Thus a factor of degree r survives, including possible
roots at infinity. On each regular fiber Frobenius must preserve
an r-element subset. A permutation of type (3,2) preserves a pair
despite fixing no individual point.

### Integral coordinates and coefficient bounds

Write the rational totally ramified point as a primitive pair P of
height M, with \((A(P),C(P))=g(u,v)\) and \((u,v)\) primitive.
For a primitive integral linear form L vanishing at P,
\[
 vA-uC=\lambda L^5,\qquad
 |\operatorname{Res}(A,C)|=|\lambda g|^5,\qquad
 0<|\lambda g|\le 6H^2.
\]
Indeed choose \(uw+vz=1\) and take second row \(wA+zC\)
in the determinant-one output change. Its value at P is g.
The homogeneous resultant identity follows by multiplicativity,
and the last bound by Hadamard on the ten Sylvester rows.
At \(q\nmid\lambda g\) the map keeps its degree and total
ramification at P.

For finite P the affine Wronskian \(A'C-AC'\) has a fourth
power of the primitive linear factor of P. Its coefficient sum
in absolute value is at most \(70H^2\) by summing \(|i-j|\).
Mahler measure is multiplicative, at most that sum, and at least
one on nonzero integral polynomials. Thus \(M^4\le70H^2\),
also true at infinity. Complete P to a unimodular input matrix
with entries at most M in magnitude using Bézout. It sends
infinity to P. In these coordinates both affine polynomials
belong to the span of 1 and a single quintic because
\(vA-uC\) becomes constant. Their heights are at most
\(60HM^5<2^{577}\), by expanding each of the six monomials.

For either transformed component with coefficients \(a,b,c,d,e,f\)
in descending order put
\[
 J=25a^2d-15abc+4b^3,\qquad
 L_1=20ac^2-100a^2e+5abd-7b^2c .
\]
For degree five, translating by \(-b/(5a)\) gives coefficients
\(c',d',e'\) of powers three, two, one with
\[
 25a^2d'=J,\qquad
 20a(c')^2-100a^2e'=L_1+7bJ/(5a).
\]
Vanishing of both is equivalent, after translation, scaling and
addition of a constant, to
\[
 D_5(T,s)=T^5-5sT^3+5s^2T,\qquad s=-c'/(5a).
\]
Both expressions vanish on a constant. If either expression I
is nonzero, \(|\lambda g I|<2^{2060}\) by the bound
\(132(2^{577})^3\) on I. Avoiding this integer keeps the
component nonconstant, hence quintic, and preserves the obstruction.

### Geometric groups

In characteristic zero or at the good primes used here all
ramification is tame. The geometric monodromy G acts transitively
on five sheets and contains a five-cycle. The possibilities are
the cyclic group of order five, dihedral group of order ten,
affine group of order twenty, \(A_5\) and \(S_5\). For a finite
verification fix the five-cycle and repeatedly adjoin each
permutation outside each group found. The [driver](gfn_discovery_grid_quintic.py)
closes the list at those five groups.

The total branch index is eight by Riemann–Hurwitz. The index of
a permutation is five minus its number of cycles. The totally
ramified point uses four. The affine group would need an element
of order four among inertia generators, costing three, and has no
element of index one to fill the remaining unit. This excludes it
because geometric inertia generates the group over the projective
line. In the cyclic case both branches are total, giving a
translated fifth power in polynomial coordinates. In the dihedral
case the other two branches have type (2,2,1).

To see the dihedral normal form over the algebraic closure, send
the two finite critical values of the polynomial to \(2,-2\)
by an affine change, and their single simple preimages to \(2,-2\)
by another affine change. The resulting polynomial P satisfies
\(P^2-4=(T^2-4)Q^2\) by its root multiplicities and leading
coefficient. Substituting \(T=w+w^{-1}\) makes
\((P\pm(w-w^{-1})Q)/2\) reciprocal Laurent units. Their extreme
degree and value at \(w=1\) imply they are \(w^{\pm5}\).
Thus \(P=D_5(T,1)\). Conversely
\(D_5(w+s/w,s)=w^5+s^5/w^5\) gives the dihedral cover for
\(s\ne0\) by rotation and inversion, and \(s=0\) is cyclic.
These descriptions apply after any fractional change on the output.

### Counting on the completely split fields

Let \(h=(q-1)/D\) and \(x_0\in Y\). Pull back by \(x=x_0z^h\),
which covers Y on the nonzero field elements. The geometric group
N of the pulled-back splitting field is normal in G with cyclic
quotient, by intersecting the geometric splitting field with
this Kummer extension. The intersection can ramify only at zero
and infinity. In particular \(G=A_5,S_5\) gives \(N=A_5\) or
\(S_5\). For smaller G we will use this count only after proving
\(N=G\), with \(q=1\bmod5\). In that case the arithmetic group
is also G. A Frobenius lift at the rational total branch conjugates
a generator of inertia to its q-th power. Its permutation therefore
centralizes a five-cycle, whose centralizer lies in G. This lift
generates the arithmetic quotient, and pullback restricts that group.

The following count allows either parity of Frobenius when
\(N=A_5\). On the smooth projective geometric splitting curve X
over the z-line let \(\sigma\) denote a Frobenius lift and
\(\mathcal C=N\sigma\) its permutation coset. For a representation
W of \(S_5\), restricted to N, put
\[
 m(W)=\dim\operatorname{Hom}_N(W,H^1(X))
 =2\dim W^N-2\dim W+\sum_b\operatorname{codim} W^{I_b}.
\]
Here \(H^1\) is first étale cohomology with characteristic-zero
coefficients away from q and \(I_b\) is geometric inertia. The
identity follows by averaging the character against the traces on
\(H^1\). At a nonidentity deck transformation the trace is two
minus its fixed-point count by tame Lefschetz. At the identity
insert Riemann–Hurwitz. Each branch orbit then contributes its
invariant-space codimension.

For a nonnegative class function \(\theta=\sum a_W\chi_W\),
average the fixed-point counts of \(g\sigma\) with weights
\(\theta(g\sigma)/|N|\), \(g\in N\). The main term is
\((q+1)\operatorname{mean}_{\mathcal C}\theta\). The absolute
error is at most \(\sqrt q\sum |a_W|m(W)\). Indeed the average
on \(W^\vee\otimes H^1\) projects to N-invariants, and the
Frobenius eigenvalues there have magnitude \(\sqrt q\) by the
curve Weil bound, taking a power over a field of definition if
needed. The characters here are real. A regular rational fiber
contributes exactly its Frobenius weight by simple transitivity.
At any excluded rational fiber the unweighted average is one by
transitivity, so the loss is at most \(\max\theta\).

In the formula for m the contributions at zero and infinity
are absorbed by the first two terms since \(W^N\subset W^{I_b}\).
Each other original branch contributes h copies of its drop.
For B original branch values, discard at most \(hB+2\) base
points including the two endpoints.

Use the representations \(1,\epsilon,V,\epsilon V,W,\epsilon W,
\wedge^2V\) where \(\epsilon\) is sign, V the standard four-space
and W the unordered-pair representation minus \(1+V\).
For m fixed letters and j two-cycles their last three unsigned
characters are \(v=m-1\), \(w=\binom m2+j-m\) and
\((v^2-v-2j)/2\). The following weights vanish whenever an
invariant r-subset exists, for r equal to one and two respectively.

| Weight | Coefficients in that order | Mean on each parity |
| --- | --- | ---: |
| \(5[5]+6[3,2]\) | \(2,0,-2,0,1,-1,1\) | 2 |
| \(5[5]+4[4,1]\) | \(2,0,-1,-1,-1,1,1\) | 2 |

Brackets indicate cycle type. For each weight the absolute
coefficient sum of drops is 20 on a five-cycle and at most
12 on a transposition. The drop at index j is at most j times
the transposition drop by intersecting fixed spaces in a
transposition decomposition. For \(N\supseteq A_5\) the error
is therefore at most \(68h\sqrt q\) and the boundary at most
\(6(5h+2)\). The two positive main terms \(2(q+1)\) each
exceed these losses combined when \(D>34\sqrt q+20\).
This excludes both possible splits whenever J or \(L_1\)
is nonzero, by the 2,060-bit inventory.

For full cyclic or dihedral G use the single weight
\(5[5]=\det(1-g\mid V)\) with coefficients
\((1,1,-1,-1,0,0,1)\). Its mean is four or two, respectively.
The drops are 12 for a five-cycle and eight for (2,2,1).
The error is at most \(28h\sqrt q\), the boundary at most
\(5(3h+2)\). Thus \(D>14\sqrt q+20\) suffices.

### Endpoint cases for the centered family

Suppose the two invariants vanish for both transformed components.
At every good reduction at least one component remains quintic.
The vanishing identities still hold and the geometric group is
cyclic or dihedral as above.

* If either original form F is squarefree, the nonzero resultant
  of its two partial derivatives has magnitude at most
  \((55H^2)^4\) by Hadamard. Together with \(\lambda g\) this
  fits the 1,700-bit inventory. One endpoint stays unramified.
  A nontrivial tame cyclic cover of the projective line cannot
  ramify at just one point, by Riemann–Hurwitz. Thus \(N=G\).
* A form with coefficients \(a_j\) of \(X^{5-j}Y^j\) is a
  scalar fifth power of a linear form exactly when all adjacent-row
  minors vanish for the two rows \((b_0,\ldots,b_4)\) and
  \((b_1,\ldots,b_5)\), \(b_j=10a_j/\binom5j\). This follows
  by a geometric progression when the first row is nonzero,
  with a pure final monomial when it vanishes. Each minor has
  magnitude at most \(200H^2\). If both endpoints ramify and
  just one is total, avoid a nonzero minor of the other together
  with \(\lambda g\), a product below \(2^{647}\). The total
  endpoint prevents a common quotient of order two, and a common
  quotient of order five would require both endpoints total in
  the cyclic case. Hence \(N=G\) and the split count applies.
* If both are total, \(R=cM(T)^5\) for a rational Möbius map M.
  Every retained base has an odd-prime valuation indivisible by
  five. The two five-factor grids have five distinct large odd
  factors of valuation one, and the [shift-four grid](gfn_shift_four.md#inventory-and-the-shared-calculation)
  requires primitive odd valuations. A rational representation of
  the base forces the same valuation modulo five for c. Since K
  is unramified at odd primes, \(\zeta/c\) cannot be a fifth power
  in K. The prime-degree binomial criterion proves irreducibility.
  Off-grid \(R=T^5\) gives a factor \(T^D+1\) as a control.

### Two reflection endpoints

The remaining case has fibers of type (2,2,1) over zero and
infinity, with the total branch over a rational \(b\ne0,\infty\).
The simple preimages at the two endpoints are unique and thus
rational. Send them and the totally ramified point to \(2,-2,\infty\)
over the rationals. The earlier Laurent argument applied to
\(P=2(b+R)/(b-R)\) yields
\[
 P=D_5(T,1),\qquad R=b(P-2)/(P+2).
\]
In this case the dihedral quadratic quotient ramifies exactly
at the two endpoints. An even pullback can leave only reflections
in the Frobenius coset, all preserving both a singleton and a pair.

Let \(t^2=\zeta/b\) in \(E=K(t)\) and \(W=(1+t)/(1-t)\).
Then \(W+W^{-1}=2(b+\zeta)/(b-\zeta)\). If W is not a fifth
power, \(w^5=W\) gives degree five over E. Since w is at most
quadratic over \(E(w+w^{-1})\), this last field also has degree
five over E. Its generator solves the required quintic. A split
over K therefore forces W to be a fifth power in E.

Write \(b=u/v\) in lowest terms. A prime dividing u forces A
to be a scalar fifth power or zero modulo that prime by
\(vA-uC=\lambda L^5\). Likewise a prime dividing v forces this
on C. Pick a nonzero minor from each form. Their product of
magnitude at most \(40000H^4<2^{652}\) contains every bad prime
for b. All subsequent reductions use the normalized W directly.

Take a prime \(q=2Dk-1=1\bmod5\) with k even avoiding this
product. The reductions x of \(\zeta\) run over the primitive
\(2D\)-th roots in \(\mathbb F_{q^2}\). They have norm one.
Both signs of \(t=\sqrt{x/b}\) lie in this field. The extension
at q is unramified and split over each residue field since this
square root is a unit with distinct reductions. If W is a fifth
power then so is its reduction for every sign, as switching sign
inverts W. Neither denominator nor numerator vanishes since
\(x\notin\mathbb F_q\).

Let U be the norm-one torus. For \(z^2=x\) one has
\(z^{q+1}=(-1)^k=1\). As x and the sign vary, z runs over one
coset of \(U(\mathbb F_q)^k\), of size \(2D\). Fix one choice
\(t_0=z_0/\sqrt b\), so \(t=t_0 y^k\) for \(y\in U(\mathbb F_q)\).
Put \(a=N(t_0)=\chi_q(b)/b\). In particular \(a\ne-1\), since
that equality would force \(b=\pm1\), both giving \(a=1\) as
\(q=3\bmod4\). The norm on this torus is
\[
 f(y)=N(W)=\frac{(1+t)(t+a)}{(1-t)(t-a)}.
\]
It is defined over \(\mathbb F_q\), since conjugation sends
t to \(a/t\). Over the algebraic closure it has \(4k\) distinct
simple zeros and poles combined, or \(2k\) double ones if \(a=1\).
There are no additional zeros or poles at the compactification
points. Write r for this total number of distinct points.

The projective torus compactification has genus zero and \(q+1\)
rational points, all in U since the two added points are conjugate.
The smooth projective cover \(s^5=f(y)\) is geometrically connected
by the zero orders. Its genus satisfies \(2g=4(r-2)\) by
Riemann–Hurwitz. If every norm were a fifth power, it would have
\(5(q+1)\) rational points. The curve Weil bound contradicts this
when \(q+1>(4k-2)\sqrt q\). The last inventory meets that
inequality, completing the argument.

## Finite checks and cost

The [replay](gfn_discovery_grid_quintic.py) forms the following
products in increasing order until they exceed the requested
power of two. Split lists use \(q=1+2Dk\) and the specified
constant c in \(D>c\sqrt q+20\). Each prime has a half-power
witness of minus one and \(k<2D\), a Proth certificate. The
degree-two lists use even k and direct trial division. An
independent trial-division run agreed on each count and endpoint.

| Required bits | Fields | Level 21 count, last k, product bits | Level 23 count, last k, product bits |
| ---: | --- | ---: | ---: |
| 647 | split, c=34, \(5\mid k\) | 22, 865, 665 | 20, 1215, 651 |
| 2060 | split, c=34 | 69, 742, 2089 | 65, 733, 2092 |
| 1700 | split, c=14, \(5\mid k\) | 54, 2500, 1711 | 51, 2520, 1732 |
| 652 | degree two, \(q=1\bmod5\) | 21, 1758, 669 | 20, 1832, 676 |

The driver prints SHA-256 digests over decimal q, a space, the
least half-power witness (k for degree two) and a newline.
It checked all 120 permutations, the five groups containing a
fixed cycle, their cyclic quotients, 240 coordinate changes and
three off-grid identities. All 14,641 depressed quintics at 11
and their transforms passed direct factorization versus degrees
of gcds with \(T^q-T,T^{q^2}-T\), including the point at infinity.
The original panel had 1,331 singular fibers and 2,200 regular
fibers of type (3,2). Independent powering at 41 and 241 matched
all 36 regular fibers, including 18 five-cycles. At 13 the
translated fifth power permuted the field.

The eight panels at 163,841 each had 16,384 regular fibers.
Entries below are the two sums on Y, before the h-fold pullback.

| Map | Five-cycles | Singleton weight | Pair weight |
| --- | ---: | ---: | ---: |
| \(T^5+T\) | 3,228 | 33,156 | 32,156 |
| Reciprocal | 3,228 | 33,156 | 32,156 |
| Fractional transform | 3,378 | 34,230 | 33,218 |
| \(T^5+1\) | 12,976 | 64,880 | 64,880 |
| \(F=D_5(T,1)\) | 6,506 | 32,530 | 32,530 |
| \(T^5\) | 0 | 0 | 0 |
| \((F-2)/(F+2)\) | 0 | 0 | 0 |
| Same map scaled by a nonsquare | 13,107 | 65,535 | 65,535 |

Every entry of the reflection panel had type (2,2,1). For
\(b=1,-1,2,-2,3,-3,5\), the fifth-power counts among 2,048
values at 8,191 were 378, 378, 426, 426, 408, 408, 412.
At 31 the corresponding counts among eight were 2, 2, 0, 0,
2, 2, 2. Independent extension-field arithmetic and the
rational circle parametrization agreed on 28,784 signed lifts.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_grid_quintic.py
~~~

The final single-thread M4 replay used 1.95 CPU seconds, 1.96
elapsed and 45,400,064 bytes peak RSS. The first run used 1.91
CPU seconds. No accelerator allocation or full-size prime tests.
This screen eliminates zero of the [4,301,440 ordinary](gfn_aligned_octet_quota.md#proof-and-survivor-checks)
or [4,701,323 parity](gfn_discovery_parity_grid.md#census-and-candidate-supply)
survivors through 32 bits and zero of the 3,129,803 shift-four
survivors through 46 bits. These populations are separate.
Even with free recognition the incremental saving is 0%, 1×.
The [funded 50% prices](gfn_discovery_survival.md#joint-support-and-revised-50-price)
are 112,524.691365 / 113,642.000729 T4-years under the two
density assumptions, including screening, retries, proof and
independent verification.
