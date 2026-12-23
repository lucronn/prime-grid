# Joint conversion and evaluation for odd transforms

## Protocol before constructing and pricing the maps · December 21, 2026

The [staged schedule](gfn_discovery_smooth_twist.md#wider-check-and-the-most-favorable-length)
lost after the separate projections. Test a joint rational map
from signed pairs to product channels, and its transpose back.
For the inverse, use the adjoint with the conjugate-pair factors
handled by the earlier sign step. Work on the same smooth-base
geometry and guarded 419 layouts. Do not open new candidate
outcomes or allocate a device.

* Build an exact joint formula for the cosine and sine sectors
  of the Rader maps. Use sector products of monomial cyclotomic
  projections followed by degree-below-n evaluation at 2n−1
  rational nodes, including infinity. Absorb row scalings in
  the fixed kernel. Use a transpose built by pairing the
  convolution with a test vector. Check direct signed
  convolutions on all sectors of the two subgroups (5,7,13)
  and (11,31) of r = 465,465. Include nontrivial repeated
  components and DC. Use all fourteen fields, seed 20261221985,
  check complete compressed transforms against direct
  evaluation on a reduced length with at least two nontrivial
  axes. Require failure when damaging the kernel or sign.
* A separate analysis predicts that even if pair formation,
  output sign sums and all scalar channels are free, direct
  evaluation without any shared sums loses by at least 1,219
  T4-years on the most generous of the earlier prices. Derive
  and check that statement independently including both ends.
* For circuits with arbitrary reuse of additions and subtractions
  and a fixed scalar per product channel, use maximal minors
  of the joint matrix. Compute the integral projection index
  by discriminants. Check it against explicit integer matrices
  on all single-axis sectors and each signed sector in the
  two subgroups above. Bound Vandermonde minors by averaging
  pairwise projective coincidences modulo prime powers and
  separately by an explicit large minor of the actual nodes.
  Include the effect of transposition. Check a price floor
  for independent partition blocks on the entire inventory.
  State which bounds survive arbitrary rational node choice,
  which require monomial coordinates and which apply to actual
  finite-field circuits.
* Compare signed-addition prices .25, .5, 1 and wide products
  1 and 2 at the same depth and the [reciprocal-depth
  relaxation](gfn_discovery_smooth_twist.md#price-audit).
  Show fused and unfused control dot costs. Test the earlier
  best grouping, the two subgroups with the third axis
  separate, and the best reoptimized partition. Treat a loss
  even at an optimistic floor as grounds to stop the specified
  circuit at that price. If a design remains, measure an
  explicit shared implementation or another necessary charge.
  Include normalization and range costs before any gain.
  Require independent confirmation for favorable claims and
  credit no GPU speedup from a bound. Use one low-priority
  CPU thread offline.

## Follow-up before bounding the sum of squared minors

The largest-minor test still allowed 1,452.488 modeled
T4-years of savings in the continuous depth relaxation with
arbitrary rational nodes. Strengthen it using the Gram
determinant of all live linear forms including inputs, with
initial input weight 4/3. Test an upper factor of four on
each gate, a factor of three on each sum of distinct wires
and an output count from pairwise nonproportionality.
Use Cauchy–Binet and the same average over projective node
minors to include every maximal minor formed by selecting
n rows for each degree-n component. Charge the transposed
return. Check this stronger arbitrary-node inequality and
the exact Gram determinant of the specified nodes on all
reduced signed sectors. Verify the gate invariant on actual
signed sum circuits including repeated doubling and exact
integer rows. Use the same complete inventory, partitions,
fees, reference and comparison. Keep the distinction between
integral additive circuits and general modular operations.

## Follow-up before the sharper gate bound and implementation

The first Gram bound left 807.540 years at the central prices
with unfused control dots. Take the later wire v of a
distinct pair as the last column appended to the Gram matrix.
Measure the combined leverage with the immediately preceding
inverse matrix and test the resulting factor 11/4. Test the
bound even when the later wire is a doubling or shares every
input with the earlier wire. Count only the signed sectors
having exactly one cyclotomic component as possible locations
of coordinate rows. Check that count against explicit
projection matrices. For the independent direct bound and
the shared Gram bound keep the control's binary and terminal
fees as in the previous protocol.

For a concrete shared circuit on (5,7,13), (11,31) and (3),
compute each signed-sector joint matrix using signed binary
digits, cached doublings and a common subexpression graph.
Price the transposed return by reversing all edges, verify
the resulting forward and reverse matrices, check all
intermediate signed-word ranges after modular centering,
and damage a live gate. Record the sum count, even granting
free loads, centering, rational DC constants and transfer.
If this generous count loses on both wide prices, stop
this implementation.

## Result

The joint map works on the tested rings. Its shared signed
binary circuit costs **462.125 additions per field word** in
the round trip for evaluation and its transpose. An alternative
circuit can use arbitrary sharing within each block. A new
Gram determinant bound for exact integral additions still
puts the cheapest of the 419 layouts **1,743.436 modeled
T4-years above** the optimized incumbent at wide cost 2 and
half-price sums. Counting the incumbent dot sums separately
leaves a deficit of 338.267 years. This bound depends on
the arithmetic model and the required linear maps.

## From signed pairs to one matrix and its transpose

For an odd prime axis \(\ell\) put \(a=(\ell-1)/2\). Order the
nonzero indices by \(g^{-t}\) and \(-g^{-t}\) for a primitive
residue g and \(0\le t<a\). Write the prime-length roots as
\(z^{g^{-t}}=c_t+\theta s_t,\ \theta^2=-3\). Then
\(c_{t+a}=c_t,\ s_{t+a}=-s_t\). The paired input variables
are sums y and differences w together with the zero input.
Form \(D=x_0+\sum y_i\). The real output at index \(g^{-u}\)
is \(D+\sum_t(c_{t+u}-1)y_t\), the sine coefficient is
\(\sum_t s_{t+u}w_t\), and the DC output is D. The sign
at the opposite index reverses the sine. Use the tensor
product of these axis identities with the [existing
sign recombination](gfn_discovery_smooth_twist.md#addition-counts).

The three choices on each axis are DC, cosine and sine, of
dimensions \(1,a,a\). Within one sector the nontrivial
variables satisfy \(X_i^{a_i}=\epsilon_i\) with signs +1
and −1 respectively. In the monomial basis the signed
Hankel matrix H of that sector represents the bilinear
form \(h(xy)\). Its functional h is the tensor product of
the constant one, the kernel \(c_t-1\), or the kernel
\(s_t\), according to the sector. Thus one maps into
cyclotomic components and uses the **transpose of the
same map** for the return.

Specifically let B take the signed monomial coefficients to
the product of the order-d components by unit orbits as in
the [previous construction](gfn_discovery_smooth_twist.md#real-maps-and-rational-components).
Write \(w=B^{-T}h\). In each component of degree \(n=\varphi(d)\)
use \(2n-1\) distinct projective nodes and let V evaluate
polynomials of degree at most \(n-1\) there in homogeneous
coordinates. Infinity reads the highest coefficient. The
scalar weights \(\lambda_i\) solve
\[
 \sum_i\lambda_i u_i^j v_i^{2n-2-j}
   = w(Z^j\bmod\Phi_d),\qquad 0\le j\le2n-2
\]
for nodes \([u_i:v_i]\). The matrix here is a nonsingular
projective Vandermonde matrix. The nodes from the [earlier
pilot](gfn_discovery_smooth_twist.md#addition-counts) are
distinct in all tested fields. It follows by bilinearity
that \(H=E^T\operatorname{diag}(\lambda)E\) for
\(E=(\bigoplus V)B\). Row scales enter the fixed weights.
Runtime needs the two joint linear maps and the diagonal.
The proof applies separately to every field of the test.

### Checks

The [reference](gfn_discovery_smooth_joint.py) constructed 45
signed sectors across (5,7,13), (11,31) and (5,7), and tested
all fourteen physical fields of the 465,465 layout. All 630
matrices, totaling 499,170 entries, matched direct signed
index addition. All weights were nonzero. Adding one to a
coefficient of the weighted evaluation matrix changed every
test. Direct integer determinants agreed with the index
formula below, including both signs for all ten single axes.

The first complete transform replay exposed an omitted return
of D to the nonzero cosine outputs. Restoring that term made
all 490 frequencies agree with independent order-35 root
evaluation. Dropping D again changed 476 outputs, all except
the zero frequency in each field. Changing the sign on the
double sine changed all 336 frequencies with both coordinates
nonzero. This checks a complete reduced transform and the
individual large-layout blocks. The target-length execution
and native throughput remain open.

## A bound without shared intermediates

In a group of length \(g=\prod \ell\), let C be the number
of rational components and \(m=2g-C\) the number of scalar
channels before the free-constant allowance. For a signed
sector of size t every monomial maps to a unit in every
component. Each nonzero polynomial of degree below n in a
degree-n component evaluates nonzero on at least n of the
\(2n-1\) projective nodes. Summing over components gives
at least t nonzeros per input column. The transpose has
the same total support. Thus independent rows require
at least \(2T-g-m\) sums per direction, with
\(T=\sum t^2=\prod_\ell(1+2a_\ell^2)\). This also holds
under the generic rank-optimal argument for output entries
since translation takes every coefficient to every other
coefficient up to sign within a sector.

There are \(3^{\#\text{axes}}\) scalar components. The sum
of their sector sizes is g because the three scalar choices
on each axis contribute \(1+a+a\). Removing their addition
charges gives the more generous floor
\(\max(0,2T-3g-m+3^{\#\text{axes}})\). Grant pair formation
and the signed Walsh recombination for free as well. Across
419 layouts, all partitions, the two wide prices and three
addition prices, even the best unfused-control comparison
loses **1,219.561 T4-years** at optimized depths. A separate
enumeration agreed. This closes direct independent rows in
the stated model.

## A bound with arbitrary reuse of exact sums

### Projection index and projective minors

The discriminant of the signed monomial ring of dimension t
is \(t^t\) in absolute value. Indeed the trace matrix on a
single axis is a signed permutation times the axis length,
and the trace matrix on a tensor product is its Kronecker
product. Comparing with the integral cyclotomic power bases
gives
\[
 |\det B|^2
 =\frac{\prod_{\rm sectors} t^t}
 {\prod_d \left(d^{\varphi(d)}
   /\prod_{p\mid d}p^{\varphi(d)/(p-1)}\right)^{c_d}},
\]
where \(c_d\) counts copies of order d. For all six axes
of 465,465 the index is \(2^{243474}3^{529980}5^{273000}\).
Each individual projection is onto its integral component.
The coordinate roots generate all d-th roots and the missing
half of a negative axis only changes signs. In particular a
primitive integer Vandermonde row stays primitive after B.
Allowing an arbitrary rational rescaling before the diagonal
does not shrink the integral row below its primitive size.

For \(N=2n-1\) projective nodes represented by coprime integer
pairs, a maximal n-row determinant of V is the product of
the pair brackets, up to sign. Modulo \(p^j\) there are
\(b=(p+1)p^{j-1}\) projective classes. A pair in the same
class contributes one to the bracket valuation count at
that level. With \(N=kb+v,\ 0\le v<b\), even the most
balanced occupancy has at least
\(b\binom{k}{2}+vk\) such pairs. A uniform n-subset contains
each pair with probability \(n/(2N)\) for \(n>1\).
Consequently the average log base two absolute determinant
is at least
\[
 D_n=\frac{n}{2N}\sum_{p^j:\,b<N}
 \left[b\binom{k}{2}+vk\right]\log_2 p .
\]
Set \(D_1=0\). At degrees 2, 4, 8 and 16 the bounds are
0, 3.736233, 38.568655 and 265.948249 bits. Selecting the
first and last \(n/2\) finite nodes of the specified equally
spaced set gives respective explicit minors of 0, 7.906891,
60.023427 and 358.110715 bits. Cauchy–Binet and the arithmetic
mean versus geometric mean inequality give
\[
 \log_2\det(E^TE)\ \ge\ L =
 2\log_2|\det B|+\sum_d c_d
 \left(2D_n+\log_2\binom{2n-1}{n}\right),
 \quad n=\varphi(d).
\]
This uses all maximal minors formed by choosing n rows in each
component. The [pricing code](gfn_discovery_smooth_joint_cost.py)
uses directed interval logs with 48 fractional bits. Integer
ceilings are taken after grouping.

### A sharper bound for adding distinct wires

Let a wire be the column of integer coefficients of a linear
form. Start with \(G=(4/3)I_g\) on g inputs. For each new
wire \(w=u\pm v\), append \(ww^T\) to G by addition. Keep
every wire, including intermediates which can be reused
arbitrarily. The determinant grows by \(1+w^TG^{-1}w\).
Every wire has leverage \(w^TG^{-1}w\le3/4\) after insertion.
This is true on the inputs. Before insertion the new wire
has leverage at most 3 by the triangle inequality, and
afterwards the rank-one update replaces x by \(x/(1+x)\).
Old leverages only decrease. Each gate therefore increases
the determinant by a factor at most four.

For distinct wires let v have been created later. Just before
that insertion put \(a=u^TG^{-1}u,\ b=v^TG^{-1}v,\ c=u^TG^{-1}v\).
Immediately afterwards the leverage of their sum or difference
is
\[
 a+1-\frac{(c\mp1)^2}{1+b}\le7/4.
\]
Two distinct inputs begin at \(3/2\) for this expression.
Later insertions can only decrease it. A gate using two
distinct wires thus has growth factor at most **11/4**.
The looser first bound used three, from the projection on
the span of all wires.

The m rows are projectively distinct. A coordinate row can
only occur in a sector having one component. Otherwise the
projection has a nonzero kernel invariant under transitive
signed translations, and every coordinate is nonzero on some
kernel vector. A cosine sector is simple only at length one.
A sine sector is simple when its half length is a power of
two. Two such axes of half length greater than one split
further in the tensor, since both fields contain a fourth
root of unity. An upper bound t on the total coordinate rows
is therefore
\[
 t=3^{[3\text{ in group}]}
 \left(1+\sum_{\ell>3:\,a_\ell\text{ a power of two}}a_\ell\right).
\]
At least \(m-t\) distinct-wire gates are necessary to create
the required directions. Final G dominates \(E^TE\) since
primitive integer rows occur up to nonzero integral multiples.
The number of forward additions must satisfy
\[
 A\ge\left\lceil
 \frac{L-g\log_2(4/3)+(m-t)\log_2(16/11)}{2}
 \right\rceil .
\]
For the transpose the bound is \(A+m-g\). Reversing a
trimmed circuit with s additions, m inputs and g outputs
accumulates \(2s+g\) incoming contributions over \(s+m\)
wires, costing \(s+g-m\) additions. Every channel must be
live for this count.

These bounds concern the specified monomial projections,
projective evaluations and transposes implemented with
integer additions, subtractions and free signs. They allow
arbitrary reuse within each independent block. The price
sums separately executed blocks with their multiplicities.
Field-specific modular identities, cheap arbitrary shifts,
different subspaces, removing zero channels or interleaving
successive block operations require separate bounds.

## Prices and circuit replay

Use the [same parity reference, carries, screen tariff and
continuous depth comparison](gfn_discovery_smooth_twist.md#price-audit).
The paid scalar count grants two free rational channels on
each axis, three for length three, with tensor products of
these channels free. This is favorable to the joint proposal.
For example the shifted cosine contributes a rational DC
factor \(-\ell/(\ell-1)\) which can itself require operations.
The model grants free DC preparation and return, recentering,
loads, synchronization and additional basis scaling outside
the two required maps. Positive gaps mean extra T4-years.

| Minimum over layouts at wide 2 and sum .5 | Fixed depth | Optimized | Optimized with unfused control dots |
| --- | ---: | ---: | ---: |
| Direct independent sums | 27,497.351 | 25,534.518 | 23,784.302 |
| Direct, scalar and sign sums free | 18,638.567 | 16,495.527 | 14,876.403 |
| Shared, arbitrary nodes, largest minor only | 1,086.341 | −1,452.488 | −2,811.304 |
| Shared, specified nodes, explicit minor | 5,749.523 | 3,321.235 | 1,893.182 |
| Shared, arbitrary nodes, first Gram bound | 3,072.020 | 580.765 | −807.540 |
| Shared, arbitrary nodes, ordered gate bound | **4,207.816** | **1,743.436** | **338.267** |

The best ordered bound groups (3,5,7,13) and (11,31),
with 1,573,983 paid constants and at least 9,018,089 sums
per direction. Keeping (3) separate needs at least 9,018,771.
Independent calculations reproduced the (5,7,13) and (11,31)
pre/post amounts of 1,309/1,588 and 2,082/2,354 and the
1,744.795 and 339.606 year gaps for that partition. Including
3 in the first group saves two additions per copy through
rounding. A separate .00001-bit price grid for that minimum
gave 100,506.811452 at 78.91421 against 98,763.375910, a
**1.7653% penalty**. With unfused control dots it gave
99,101.642624 at 78.89424. Full fusion of the five axes
besides 3 requires 15,677,463 additions and loses 6,743.340
years at optimized depth.

At wide price 1 and half-price sums the ordered floor allows
2,958.452 years of possible savings, with only one layout
below the control at fixed depth. At wide price 2 and quarter
sums the optimistic floor allows 10,851.167 years. These are
open margins under different prices. Charging a whole product
per addition rejects all tested layouts at either wide price.

The [concrete circuit](gfn_discovery_smooth_joint_gates.py)
caches signed binary planes, repeated subexpressions and
doublings. Its transpose reverses every edge. Exact 48-bit
packing of the basis inputs checked 62,123 matrix entries
in both directions. Replacing all edge signs by plus first
bounded coefficients to prevent overlap. All 34 sectors with
a live gate detected a sign mutation. At the largest field
a centered reduction after each gate keeps magnitudes before
reduction at most \(P-1<2^{31}\). Both circuits matched the
direct matrix at seed 20261221986. Exact Gram determinants
agreed on every tested sector, and all 333 individual growth
checks passed including a chain of 64 doublings.

| Group | Forward additions | Transposed additions | Unshared row additions |
| --- | ---: | ---: | ---: |
| (3) | 0 | 0 | 0 |
| (5,7,13) | 6,164 | 6,443 | 27,863 |
| (11,31) | 34,536 | 34,808 | 70,516 |

The last column counts sums with free rational scales.
Multiplying by the block copies gives **107,551,521**
implemented additions per direction. At the central prices
the optimized arithmetic proxy costs 195,909.792 extra years.
Even the best of the six tested price pairs costs 98,701.433
extra years. Stop this implementation. The exact shared
integral maps also fail at the central prices before charging
movement or reductions. The next distinct option is a
field-specific map. For the 14 chosen fields \(P=-1\bmod15\)
and \(P=1\bmod4\), so \(P^2=1\bmod60\). Every order in the
465,465 layout divides 60. Its finite-field components thus
have degree at most two. A new test must charge projection
constants and sharing in those fields.

## Reproduction

Use the prefix from the [prior checks](gfn_discovery_smooth_twist.md#reproduction)
on each script above, one low-priority thread at a time.

| Script | M4 CPU seconds | Elapsed seconds | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| [Joint maps](gfn_discovery_smooth_joint.py) | 1.38 | 1.39 | 82,608,128 |
| [Prices](gfn_discovery_smooth_joint_cost.py) | 1.69 | 1.71 | 86,917,120 |
| [Circuits](gfn_discovery_smooth_joint_gates.py) | 1.07 | 1.22 | 89,391,104 |

The table covers individual final replays. All runs were
offline. No new labels, device time, candidate search or
target proof entered these comparisons.
