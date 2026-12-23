# Can nonlinear base selection remove full primality tests?

## Protocol · 2026-12-22

Try to improve the [production list](gfn_discovery_prefix42.md) by
changing the way the bases are assembled from known inputs. Compare
the same \(D=2^{21}\) and common depth, grant generation for free,
and require enough distinct outputs for a matched comparison. Use
1% fewer primary jobs as a diagnostic scale. Any demonstrated
saving at comparable discovery odds still counts.

* A geometry pilot using the actual [parity axes](gfn_discovery_parity_grid.py)
  found that a new multiplier lies between 437 and 892 even allowing
  all pairs of keys. Test whether the common residue of the five
  primes forces an arbitrary integer-valued polynomial on the raw
  keys to choose a single replacement per old multiplier. Then
  require a single polynomial on the two stored keys. Try to prove
  that 1,591,069 marked cells force the original product through
  total degree 594 or bidegree (316,316). A mark must return an
  integer in the original radix strip divisible by the same five
  distinct primes. Include all pairings before eligibility, ownership
  or screening. Compare algebraic capacity with direct row counts,
  allow sparse marks, and test the first failures of the degree
  and residue arguments separately.
* For alternative inputs use the complete-period local survival
  product above \(2^{82}\) against a uniform base, as in the earlier
  [two-list result](gfn_discovery_pencil.md). Extend to a fixed
  polynomial on any number of uniform parameters with an
  irreducible plane section and coefficient 1-norm through
  \(2^{159}\). Include nonzero and distinct input restrictions.
  Test whether the relative gain through degree 2,048 is below
  one continuous job in the current quota. Give each prime its
  own unrestricted bivariate polynomial in a separate comparison
  assuming geometrically integral generic fibers. Test whether a
  1% gain is possible through degree 159, up to the square root
  of a 340-million-bit candidate. No assumption on zeros of
  zeta functions. Conversion to prime yield requires a separate
  distributional assumption.
* Test the rank condition against exact reducible, repeated and
  degree-dropping curves. Include a split and a nonsplit conic,
  a counterexample without the generic condition, and one
  higher-dimensional polynomial with no free linear parameter.
  Compare exact counts with independent powers and sums on small
  fields. Use degrees 2, 4 and 8 for development and 16 and 32
  separately. Check progression and probability arithmetic
  independently. Work offline, one low-priority CPU thread,
  no target labels or GPU requests. Preserve the original
  43-bit outcomes and five-set tags 7–15.

### Additional check before measuring replacement supply

The residue restriction suggests using the old multiplier as a
separate input. For every disjoint pair/triple from the two axes,
consider the full range of even replacements e coprime to three.
Require the strip and \(T\ge5450 e^2 S\) with S the product of the
five fields. Count all distinct feasible \((e,S)\), their overlap
with the 5,801,814 originals and the maximum from any table e(d)
before collisions between different groups. Try one injective
assignment maximizing *additional* distinct bases with one new
setting per d. Require a dual certificate or independent exact
optimizer and direct reconstruction before using a positive
coverage result. Compare the new supply with 1,591,069 and with
the observed survival fraction. Extra supply alone earns no time
credit. Evaluate only geometry.

## Decision and the actual grid

The existing 5,801,814 bases maximize total distinct coverage over
**all** tables replacing each of the 61 old multipliers with one
new value, including tables with repeated values. An alternative
table reaches **2,478,899 additional bases** when used alongside
the original. This is optimal for additional bases among injective
tables. It changes which candidates can be reached. Prime yield,
screening costs and timing on the new bases are open.

The [enumeration](gfn_discovery_fibers.py) and [independent merge](gfn_discovery_fibers_check.py)
agree on all counts for the original and the new assignment. Counts
precede screening. For a fresh assignment alone to supply 1,591,069
new jobs, its additional bases need **64.1845%** survival. For scale,
the original grid retained 3,603,715 of 5,801,814 through 42 bits.
Applying that fraction gives 1,539,733 additional bases at 42 bits.
This illustration extrapolates an observed rate to unmeasured bases.
The planned screen continues to 82.232432 bits.

| Geometry | Count |
| --- | ---: |
| Pair and triple positions with five distinct fields | 6,523,917 |
| Distinct five-sets available with all multipliers allowed | 873,821 |
| Five-sets represented at the original settings | 868,875 |
| Feasible replacement multipliers, even and coprime to 3 | 72 |
| All feasible bases over the union of settings | 14,221,090 |
| Outside the original population over that union | 8,419,276 |
| Output of the assignment maximizing fresh bases under injectivity | 4,736,222 |
| Already represented on the original grid | 2,257,323 |
| Fresh from this one assignment | 2,478,899 |
| Fresh using multipliers outside the old 458–638 range | 23,267 |

Here feasibility means the five factors are distinct, the base is in
the existing strip, and the carry ratio clears 5,450. In particular,
using new settings outside the measured range requires checking the
proof schedule and device bounds. The union of settings would require
more than one table. No data from the original 43-bit band or reserved
labels 7–15 enter any calculation.

### Why there are only 61 choices to make

Write the input keys as \(X=dR,\ Y\), where R is a product of two
grid primes and Y of three. Set \(S=RY\). The old base is XY.
A marked position supplies a new base \(C=eS\) inside the strip
\([L,H]\) of [the original grid](gfn_discovery_parity_grid.md).
Only disjoint pairs and triples may be marked. Give the proposed
map access to every such position, including those previously
ineligible. The extremes of R and Y imply
\(437\le e\le892\). Enforcing \(T\ge5450e^2 S\) cuts the upper
bound to 652. T is the original product of six fixed primes.

Every variable field prime is one modulo \(2^{19}\). For a polynomial
integer-valued on the entire integer lattice and of degree below
\(2^r\) in each variable, changing an input by a multiple of
\(2^{19}\) changes the value by a multiple of \(2^{20-r}\) for
\(1\le r\le19\). Indeed, repeated finite differences give integral
coefficients in the product binomial basis. Vandermonde expansion
of a shift h uses positive-index terms
\(\binom hj=(h/j)\binom{h-1}{j-1}\) with
\(v_2(j)\le r-1\). The argument also covers negative inputs.

Consequently for a polynomial F acting on the two keys,
\(e\equiv F(d,1)\bmod 512\) through degree 2,047 on each axis.
In the guarded strip the congruence modulo 256 through degree
4,095 suffices. The interval is shorter than the modulus, so
there is at most one possible e at that d. The same conclusion
holds for any integer-valued polynomial acting on d and the five
unmodified field primes, by replacing the primes by ones. At the
next degrees \(\binom{2^{19}}{2048}\bmod512=256\) and
\(\binom{2^{19}}{4096}\bmod256=128\). The congruence proof
therefore loses the needed precision. A selector using extracted
high bits, arbitrary real scores, or different carry factors
requires separate analysis.

### When the two-key polynomial has to equal XY

Use the 2,675 distinct X and 2,675 distinct Y. If \(k=\deg_Y F\),
each row has at most \(\max(k,1)\) marks unless
\(F(X_i,Y)=e(d_i)R_iY\) identically in Y. This follows from
the residue result and the root count of the difference.
For \(k\ge2\) every exceptional row zeros the leading coefficient.
At total degree t there are at most \(t-k\) such rows. At bidegree
\((u,v)\) there are at most u. For \(k=1\) and nonzero intercept
polynomial \(F(X,0)\), the corresponding bounds are t and u.
For \(k=0\) at most one mark per row is possible.

Let \(H_j\) be the sum of the j largest row counts of disjoint
triples. They are computed by inclusion-exclusion on the two
prime indices. With j exceptional rows the capacity bound is
\(H_j+(2675-j)\max(k,1)\). Increasing j up to the indicated caps
is safe since even the smallest row has 2,022 disjoint triples.
Through total degree 594 the maximum is 1,588,950. At 595 the
bound admits 1,591,625. Through bidegree (316,316) the maximum
is 1,589,840 and at (317,317) it admits 1,594,538.

It remains to check \(F=A(X)Y\). The polynomial \(A=F(X,1)\)
is integer-valued. Every marked row has
\(0<A(X_i)\le W=\lfloor H/\min Y\rfloor<2^{70}\). For degree
\(j\ge1\), the leading coefficient has magnitude at least \(1/j!\).
On \(j+1\) marked X values spaced by at least g, interpolate after
subtracting \(W/2\). The denominators have magnitudes at least
\(g^j i!(j-i)!\), forcing \(g^j\le2^{j-1}W\).
The minimum X gap is 2,323,644,416, excluding \(j\ge3\) as soon
as there are \(j+1\) marked rows. Five marked rows allow three
nodes with gaps at least 184,760,085,250,090, excluding \(j=2\).

For \(A=aX+b\) both coefficients are integers. At 11 or more
marked rows the extreme X values differ by at least
15,178,775,251,648,528. Thus
\(|b|\le W+\lfloor W/15178775251648528\rfloor\max X\)
is below the cube of the smallest field prime. Every marked
pair divides b. A nonzero b therefore allows only one pair,
occurring on at most 30 rows. If \(b=0\), positivity and
\(2\min X\min Y>H\) force \(a=1\).

These inequalities force **polynomial identity** at the following
quotas, even before asking for distinct values or sieve survival.
Each degree column is a separate sufficient condition.

| Fraction of nominal jobs | Required marks | Total degree through | Degree on each axis through |
| ---: | ---: | ---: | ---: |
| 100% | 1,591,069 | 594 | 316 |
| 99% | 1,575,159 | 588 | 312 |
| 95% | 1,511,516 | 565 | 299 |
| 90% | 1,431,963 | 535 | 282 |
| 50% | 795,535 | 296 | 153 |
| 10% | 159,107 | 58 | 29 |

### Optimizing the separate multiplier table

Group all presentations of a five-set by its combinatorial rank.
For each source d let \(A_d\) contain all its reachable sets.
For each e let \(B_e\) contain the sets passing the new interval
and carry constraints. The [independent checker](gfn_discovery_fibers_check.py)
merges sorted streams of actual products and uses the endpoints
\[
 \lceil L/S\rceil\le e\le
 \min(\lfloor H/S\rfloor,\lfloor\sqrt{T/(5450S)}\rfloor).
\]
Different pairs \((e,S)\) yield different bases since e is smaller
than every field prime. For total supply use \(U_{de}=A_d\cap B_e\).
For additional supply remove \(A_e\) from this set, using the empty
set at an unused e. If all chosen settings are distinct, the objective
is the sum of selected cardinalities. The assignment solver returns
distinct settings and integer prices \(\alpha_d,\beta_e\) satisfying
\(\alpha_d+\beta_e\ge |U_{de}|\), \(\beta_e\ge0\) and
\(\sum\alpha_d+\sum\beta_e\) equal to the measured objective.
This proves both injective optima.

**Allowing collisions.** The sum of row maxima for total supply
was 5,827,207. Test whether repeated choices of e can realize the
extra 25,393. For a fixed e sort positive demands
\(h_d=|U_{de}|-\alpha_d\) in descending order. Nonpositive demands
can be paid entirely from their source price. Among the selected
positive entries let i come first. The union in excess of source
prices is at most
\[
 h_i+\sum_{j\text{ after }i}
 \max(0,h_j-|U_{ie}\cap U_{je}|).
\]
Each added set contributes at most its size outside the first
set. Maximizing over i and zero, then summing over e and adding
the source prices, gives **5,801,814**. Of 6,473 intersection
comparisons only five had positive residuals. This proves the
original total optimum even allowing repeated settings.
For additional supply the injective result is a lower bound and
the sum of separate maxima gives 2,761,267 as an upper bound.

## Complete-period test on other polynomial families

This comparison concerns uniform residues on complete periods.
It does not assume that the short physical grid follows that law.
Use \(D=2^{21}, B=2^{82}\) and all primes in any subset of
\(B<q\le Y\). A uniform single base has survival \(1-D/q\)
at \(q\equiv1\bmod 2D\) and one elsewhere. This follows from
cyclicity. At each split q write \(\rho\) for a root of
\(t^D+1\). Let R be the product of the proposed survival fractions
divided by the product for this control.

### Fixed map on many inputs

Take an integral polynomial F of total degree \(2\le d\le2048\)
and coefficient 1-norm at most \(2^{159}\), in any number m of
variables. Require some complex affine plane restriction of one
level to be irreducible of full degree d. Allow up to
\(H_0=2,098,176\) excluded affine hyperplanes per prime, enough
to require 2,048 coordinates to be nonzero and distinct. Draw
uniformly on the allowed tuples. The argument permits any finite Y.

Substitute \(a_i+b_i X+c_i Y'\) for each variable with independent
plane parameters and put \(G=F|_{\rm plane}-t\).
Apply the [closed differential matrix](gfn_discovery_pencil.md#one-polynomial-detecting-every-bad-level)
\[
 (U,V)\longmapsto G(U_{Y'}-V_X)-UG_{Y'}+VG_X .
\]
Use all separate monomials of degree at most d−2 in either slot
and \((Y'M,-XM)\) for homogeneous monomials M of degree d−2.
The resulting \(r=d^2-1\) columns enforce a vanishing top radial term.
At the full-degree irreducible witness the only closed numerators
on the unrestricted domain are constant multiples of the gradient
by the residue argument in the linked proof. Euler's formula
excludes the gradient from the restricted domain. Choose one
nonzero full-column minor.

In characteristic \(q>d\), full column rank guarantees a full-degree
geometrically irreducible section. Two distinct geometric components
A and C give a nonzero closed form
\(\deg(C)\,dA/A-\deg(A)\,dC/C\) with vanishing radial top term.
A repeated component A gives \(d(1/A)\). Multiply by G to
obtain the allowed numerators. A nonconstant degree drop admits
the gradient and a constant admits a constant numerator pair.

The t terms occur only in rows of degree at most d−2. Pick one
nonzero coefficient \(m(t)\) of the minor in the plane parameters.
It has degree at most \(d(d-1)/2\le2096128<D\).
Thus it is coprime to the cyclotomic \(t^D+1\). Each column has
coefficient 1-norm at most \(K=d(3^d2^{159}+1)\), summing over
all output rows. For the top columns the expression is M times
\(dG-XG_X-Y'G_{Y'}\). The determinant expansion is bounded by
the product of the column 1-norms. Each common root modulo q
contributes a factor q to the integer resultant, by independent
evaluations in the quotient by \(t^D+1\). Its magnitude is at
most \(K^{rD}\) by evaluation at the complex roots. Thus at most
\(E=Dr\log_2 K/82\) exceptional prime-root pairs need full loss.

For each other pair, independent uniform plane parameters lose
at most \(rd/q\) of sections by polynomial zero counting. On a
good plane, normalization and Hasse–Weil give at least
\(q+1-(d-1)(d-2)\sqrt q-d^2\) affine points. This subtracts
at most d branches at infinity and \(d(d-1)\) over singularities
by intersection with a nonzero partial derivative. Averaging
over planes gives the uniform m-variable count because a fixed
point on a random plane maps to a uniform tuple. A good section
also witnesses irreducibility of \(F-\rho\), since a global
factorization would persist or lower the degree. Hence on each
excluded hyperplane the restricted equation is nonzero and costs
at most \(d q^{m-2}\) points. Renormalization can only increase
the resulting lower bound.

Write \(A=(d-1)(d-2),\ C=d^2-1+rd+dH_0\). Per ordinary root
the strike deficit is at most \(A/q^{3/2}+C/q^2\). The
[Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
bounds the progression count through x by
\(2x/(D\log(x/(2D)))\) for \(x\ge B\).
Integrating against the negative derivatives of the two
decreasing powers, and using \(\log(1+u)\le u\), gives
\[
 \log R\le \frac{(6A/\sqrt B+4C/B)/\log(B/(2D))+E/B}{1-D/B}.
\]

### Changing the map at every prime

Allow a different bivariate polynomial at each q with no height
restriction, degree at most d and geometrically integral generic
fiber. Use uniform pairs, with no exclusions in this comparison.
One component defined over the prime field suffices for the good
point bound. At most \(\lfloor d/2\rfloor\) levels can lack one.

To prove this, work over \(k=\overline{\mathbb F}_q\) on the
normalized projective generic curve \(F(X,Y')=t\) over an
algebraic closure of \(k(t)\). Every component factor of
\(F-\rho\) is a unit on the generic affine curve. Its divisor
is supported on the set S of at most d points over infinity.
For each rational level take the rational vector space on its
distinct geometric components modulo the multiplicity vector.
The direct sum embeds by divisors into the degree-zero space
on S. Indeed, clear denominators in any relation. A product
with zero divisor is constant over the algebraic closure of
\(k(t)\), and belongs to \(k(t)\) by geometric integrality.
Comparing valuations with this rational function of F shows
that all exponents at each level are proportional to its
multiplicity vector.

Frobenius on k extends fixing t. The injection respects its
permutations of components and infinity points. Dimension minus
trace is additive and nonnegative on these finite-order rational
representations and their quotients. A level with no fixed component
contributes its number of components, at least two, since removing
a fixed line has zero effect. The target contributes at most d.
This proves the count. A fixed component descends by normalizing
a nonzero coefficient to one.

Now take \(Y=2^{170000000}\), covering the square root of every
candidate up to 340 million bits. Put \(J=\log(Y/(2D))\) and
\(L_0=\log(B/(2D))\). Partial summation of the same progression
bound gives
\[
 \sum_{B<q\le Y,\ q\equiv1\bmod 2D}1/q
 \le (2/D)(\log(J/L_0)+1/J).
\]
Use the fixed-map formula with \(C=d^2-1\) and replace \(E/B\)
by this reciprocal bound times \(\lfloor d/2\rfloor\).
Without the generic condition one may choose a scalar times
\((X+Y')^2\) with character opposite to the roots at each q.
It then misses all those roots. Independently chosen scalars
at many primes need a separate construction at the target size.

### Arithmetic checks and interpretation

The [local verifier](gfn_discovery_fibers_local.py) checked 308
ranks over the rationals and three finite fields, including
degree drops, repeated components and a composite polynomial.
There were 42 development and five separate confirmation panels.
Each split and nonsplit conic pair gave one improvement and one
loss, covering 2,350,654 ordered pairs. For a shift by a target
root, the two strike counts are \(nq\pm(q-n)\) at reduced
power n. The three-square histogram checked 244,290,343 triples
by multiplicity against the independent character sum
\(nq^2+q\chi(-1)\sum_\rho\chi(\rho)\). The excluded generic
case missed all 254 root opportunities.

For interpretation only, assume a relative prime probability at
most R and independent flags. The continuous saving at equal
gross discovery odds is at most
\(1591069[1-\log(1-p)/\log(1-pR)]\) with the archived nominal p.

| Base rule | Upper fractional yield increase | Continuous tests saved at most |
| --- | ---: | ---: |
| Fixed, degree through 159 | 0.000000001628 | 0.002590 |
| Fixed, degree through 2,048 | 0.000000274846 | 0.437298 |
| Variable by prime, degree through 159 | 0.001119957 | 1,779.935 |

An independent rational calculation rounded K up to 3,417 bits
at degree 2,048 and bounded the continuous saving by .437298.
With the [original delivery charges](gfn_discovery_prefix42.md)
even relative rate 1.000000274845103 at 1,591,068 jobs scores
.500088866229491, below .500088989126348 at the original quota.
This compares the exact original score. Both scores exceed 50%.
Sparse selections and actual prime rates on a changed grid still
require evidence. Keep 95,750.485438 conditional T4-years,
including screening, proof, independent replay and recovery.
The next useful test is a selection rule with a specified mechanism
for changing the **finite** prime frequency at fixed sieve depth.
The coverage result alone supplies no such mechanism.

## Reproduction

Use the [single-thread offline environment](gfn_discovery_trits.md#validation-and-resources)
with assertions enabled. The script prints replacements in
increasing order of original d. The independent checker accepts
that list directly.

~~~sh
python -B gfn_discovery_fibers.py
python -B gfn_discovery_fibers_check.py 442,446,452,448,454,458,460,464,466,470,476,472,478,482,494,518,520,524,496,526,506,508,512,514,542,550,554,532,530,556,536,538,544,572,580,578,584,548,560,586,562,568,566,574,604,602,610,608,614,590,592,596,620,622,626,628,632,634,638,640,644
python -B gfn_discovery_fibers_local.py
~~~

| Final M4 run | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Geometry, assignment, intersection checks | 2.52 | 2.82 | 205,029,376 |
| Independent ordered-product merge | 6.79 | 7.60 | 94,683,136 |
| Rank, character sums and price | 2.50 | 2.85 | 80,084,992 |

These are CPU checks of the mathematics and supply. GPU use and
Colab charges were zero.
