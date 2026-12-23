# Can the final split, both squares and the join share one root?

**Yes, using a fifth inverse power one level earlier and 98
precomputed sign changes across the field grid.** An initial
version overflowed. The corrected version passes independent
integer bounds with 136,560 units of headroom. Restoring the
coefficient order in the middle adds arithmetic and could
reduce root requests from 42 to 40–41 sectors per warp.
The effect on elapsed testing time is unmeasured.
[Correction](#a-correction-with-one-common-shift) ·
[Resource comparison](#storage-and-cost)

## Protocol before the reduction and range tests · December 23, 2026

The [B middle](gfn_family_column_middle.md) uses the last binary
split, two squares modulo X⁸ ∓ w and an inverse join. There are
131,072 selectors per field. Each needs two 32-bit quotients
for the ordinary and reciprocal roots plus an exact low limb
for the oriented split. Test a layout using only the ordinary
quotient and its low limb. Preserve the preceding forward
splits and initial six fields of every 11-field plan.

1. Give the square arbitrary diagonal changes of scale on all
   its inputs and output rows. Count one for each input site
   requiring more than one scale and one for each exceptional
   output row allowed arbitrary product weights. Require each
   monomial to stay in its original row. Try to beat four
   charges per octet. Check the general argument by independent
   modular elimination at n = 1, 2, 4, 8. Check the compact
   product menu on the mandatory fields and exhaust four-way
   quotients on the largest. Test lower-bound equality and the
   case where a geometric scale exists.
2. Use w for the final split, both wraps up to sign and
   the high inverse product. Compare complete polynomial squares
   with direct multiplication, including rotation and sign
   damage controls. At the final output rotate each high
   eight-word stripe back by one coefficient in Y = X¹⁶.
   Include dense deterministic and boundary inputs in all 64
   fields. Keep the inverse normalization explicit.
3. Use the physical first-nonsquare roots and actual encoded
   residuals in the signed bound. Restore the natural join at
   d = 16, retaining the previous orientation at d = 15. Test
   the original order and also permit flipping the orientation
   choice at 15 between its two siblings. Check both terminal
   stripes and all fields. If the sufficient bound fails,
   search for integer overflow on admissible boundary inputs
   and state precisely which boundary they reach. Distinguish
   this from an actual failure on a full primality test.
4. Price extra folds, root requests, and any outer addressing
   changes. Require a range certificate in all mandatory fields
   and a plausible net improvement before a device comparison.
   No timing credit for static counts. Use a single low-priority
   CPU thread with offline data. Keep reserved outcomes sealed.

## Follow-up protocol after the first overflow

With natural joins at depth 16 the generic bound failed on 44
of 1,048,576 groups in the high stripe when both inputs were
weighted. Allowing the two depth 15 orientations to exchange
left three failures. A constructed example exceeds the signed
limit on the original order. The following is a separate repair.

* Permit a uniform change in the inverse d16 weighted product
  from t⁻¹ to t^(2a−1), for a in 0, ±1, ±2, …, ±16 and
  multiples of 8,192 modulo 65,536. For Z = Y² this multiplies
  the odd part in Y by Z^a. Undo both signed rotations after the
  inverse. Use a common shift across fields. Allow a choice at
  each d14 node of which child comes first by replacing the
  forward root and its inverse by their negatives, changing
  descendant root order accordingly. This exchanges d15's
  orientations without an extra runtime selection. Check the
  signs for the swapped d14 join too.
* First minimize the number of failed groups over all 64 fields,
  then the absolute shift, then the count of reordered subtrees.
  Check both low and high stripes. For a range winner propagate
  the actual d14 limits to the carry bound, and verify the
  algebra on dense inputs with the selected shift and both
  orders. Verify the constructed overflow with a separate
  evaluation of the row. Charge setup, rotations, extra root
  slots and memory requests. If the new table requires more
  physical loads than it saves, check a packing alternative
  before considering a device experiment.

## Local correction protocol after finding a = −2

The shift −2 was the only tested shift to clear every range.
Mirroring the 49 d14 exchanges gives 98, with the same peak
2,147,347,088. The mirrored order allows the existing reflected
d15 and forward d16 loads. Test an alternative to changing the
outer column, carry and restart addresses.

Complete the rotation after d13 inside each polynomial modulo
X²⁵⁶ − C where C = t² for the depth 13 root t. Write a local
index as 16j + 8b + i, with i below eight. The destination
row is j + 4(j mod 2) − b. Fold the carries with C on rows
13 and 15, and with 1/C on row zero only when b = 1. Change
the existing d13 weighted root first, then count any extra
plain products. Check both orientations on actual selector
roots and compare against direct polynomials. Require the
old signed and carry limits. Derive the shared transpose
source indices and check all lane banks on the B layout.

Enumerate a table packing at fixed total field bytes, including
the added roots, mirror signs, coalesced 32-byte sectors per
warp, and both reuse and reload of the extra correction root.
Compare against 42 B root sectors before caches. Separate
the arithmetic trade from the load count. No new GPU run.

## What diagonal rescaling can remove

### A sharp bound for a power-of-two row length

Let n be a power of two, and form the square of a polynomial
modulo Xⁿ − w. A monomial goes to its usual row, including the
ordinary factor two for off-diagonal terms. Work additively in
the multiplicative field group modulo signs, with W the class
of w. Allow arbitrary scales inherited from any number of earlier
layers, one arbitrary compensation per output, and free signs.

Charge one for each input allowed multiple scales and one for
each exceptional output row allowed arbitrary weights within
the row. Even this relaxation requires **at least n/2 charges**
if W has no n-th part. The usual upper-half weighted copies
attain equality. The claim concerns scalar products with this
row assignment. Mixing coordinates, reusing combinations across
rows or changing the bilinear decomposition is outside its scope.

Let U be the single-scale sites, with scales aᵢ, and E the
exceptional rows. Otherwise the row scale c must satisfy

    aᵢ + aⱼ = c[(i+j) mod n] + floor((i+j)/n) W.

Extend U periodically to the integers and put aᵢ₊ₙ = aᵢ + W.
Equal integer index sums give equal scale sums whenever the
row lies outside E. Fewer than n/2 charges would give
|U| > n/2 + |E|. For any displacement d the set of i with
both i and i+d in U has at least 2|U| − n > 2|E| residues.
For any two such i, choose a third j in this set avoiding
both exceptional sums i+j+d. Comparing (i+d,j) with (i,j+d)
shows that each increment equals aⱼ₊d − aⱼ. Consequently
all equal-sum relations hold, including in exceptional rows.

For completeness a majority set with all these relations
has affine scales. Induct on n, starting at 1 where the lift
has increment W. Translate by one if necessary so more than
n/4 entries are even. Restricting to the even entries and
halving their indices gives a₂ⱼ = c + jD and (n/2)D = W
by induction. Their differences cover all even displacements.
Thus every increment on U of length 2k is kD. Pick an odd b
in U and even e,f in U with e+f = 2b. Such a pair exists by
the even majority and periodic lifting. Then

    2(a_b − a_e) = (b−e)D,
    t = a_b − a_e − ((b−e−1)/2)D,
    2t = D,      nt = W.

All even displacements already have increment kt at distance k.
The pair e,b now gives the same rule for all odd displacements
between available sites by combining with the even ones. The
required n-th part contradicts the hypothesis. Conversely
when nt = W the choice aᵢ = it solves every equation.

The [independent exact checker](gfn_family_gauge_check.py)
combined the original equations modulo n and checked the
multiplier of every variable in the resulting certificates.
In each nonvacuous strict case it obtained 0 = W modulo n.

| n | Masks below the bound | Nonzero W cases excluded |
| ---: | ---: | ---: |
| 1 | 1 | 0 |
| 2 | 1 | 1 |
| 4 | 9 | 27 |
| 8 | 697 | 4,879 |

All eight-word selectors have primitive order 2¹⁹ before
quotienting by signs. Either signed weight admits an eighth
root precisely when 2²² divides q−1. Seven of the 64 fields
qualify, all outside the six mandatory fields. The 57 others
require four charges per child. This extends the
[geometric-scale check](gfn_family_sparse.md) to arbitrary
diagonal scales and exceptional rows.

### Compact products and the two siblings

At q = 1,099,431,937, w is a nonsquare and q ≡ 1 modulo 24.
The numbers −1, 2, 3 and R = 2³² are squares. This covers the
[compact menu](gfn_discovery_short_products.md) ±j/R for
1 ≤ j ≤ 4, its reciprocals and all products of these elements.
In row 2i the diagonal terms at i and i+4 have required
coefficient ratio w up to inversion, for 0 ≤ i < 4. Any
single input scaling enters its diagonal twice. Any common
row compensation cancels from the ratio. Each of the four
disjoint pairs therefore needs a nonsquare adjustment. For
separate ordinary dot products on both children, eight such
adjustments are necessary even with free compact products.

There is also a restriction on inverse compensation before
the next join. Let zⱼ be a common scale of a terminal sibling's
two squared outputs. Desired low and high scales L,H shared
across two siblings require gains L/zⱼ and H/(wⱼ zⱼ), up to
signs and common normalization. The cross-ratio of the four
gains is w₀/w₁, a fourth root of order four because the sibling
roots square to opposite values. At q = 1,103,626,241, none
of the 104,976 ordered quadruples from the enlarged signed
menu including units and inverses has such a quotient. At
least one gain in each quartet costs a general multiplier in
that model. The one-root construction below changes the
output ordering.

## From one root to a signed rotation

In a terminal set Y = X¹⁶, with local value t = w². The two
children square A±wB modulo X⁸∓w. Their sum and their difference
divided by w give twice the low and high parts of the square,
with the [common Montgomery factor](gfn_discovery_terminal_bridge.md)
1/R. Use w on the difference instead. This multiplies exactly
the upper eight coefficients of each 16-word stripe by t.
Across all frequencies it multiplies that stripe polynomial
by Y. A rotation in a negacyclic polynomial changes sign on wrap.

The final split is now always ordinary. Previously when the
selector had bit 1 set, B±A/w gave a square scaled by 1/t.
Its d16 parent then used a swapped inverse. With that scale
gone, d16 produces the plain sum on the even part in Y and
the weighted difference on the odd part in Y for *both*
siblings. This creates identical input types at d15. Reversing
the d16 forward split scales its two squared children by
the same t⁻² and cannot interchange those types.

[Direct FLINT products](gfn_family_gauge.py) agreed for 768
short negacyclic squares and 92,160 coefficients. Omitting the
rotation and keeping a positive wrap each broke all 768.
This proves insufficient to establish safe signed narrowing.

### Where the original one-root inverse fails

Use R = 2³², L = R/2, K = R/4. For a centered weight v, let
u = nearest(Rv/q) and e = |Rv−qu|. On input magnitude M,
the floor product V has interval [−p,q+p] with p = ceil(Me/R).
The rounded product D has magnitude at most floor((qL + Me)/R).
The fold U = x−q floor(x/K) uses p = max(q−K,2(K−q)).
When M ≤ q+K, intersecting the four shift bins with the
input interval improves this to |q−K|. This tighter bound
removes the spurious small-field failures of the plain pairs.

The [terminal bound](gfn_discovery_terminal_bridge.md#exactness-on-the-last-split)
covers the joined low and high finishes. For two biased
inputs with pads p and p′, the difference and sum less q have
magnitude at most q+p+p′. Propagate the two d17 stripes
separately to d16, then both like-type pairs to d15. At d14
use the larger of the two possible plain-plus-rounded magnitudes
on the two siblings. The original orientation at d15 gives
the following bounds on inputs to d14.

| d16 output types | Stripe | Largest bound | Groups reaching L |
| --- | --- | ---: | ---: |
| Plain and plain | Both | 1,868,577,051 | 0 |
| Weighted and weighted | Low | 2,118,516,513 | 0 |
| Weighted and weighted | High | 2,179,524,030 | 44 |

Four mandatory fields have failures. Reversing the d15 roles
where helpful leaves three failing groups in the high stripe.
The first check above uses a conservative pad on the terminal
plain arm. The repair also checks the smaller exact bin bound.

At q = 1,103,626,241 and d14 selector 11,648 an actual
[constructed input](gfn_family_gauge_witness.py) gives the
two d15 words **1,455,742,480 and 701,920,847**. Their sum
2,157,663,327 exceeds L by 10,179,679. Subtracting R
changes the field residue. This is a counterexample at the
centered-input interface to the last split, independent of
the loose upper bound. The construction concerns a single
field and local block. It makes no assumption that a given
primality-test trajectory visits those words.

To construct it, use row seven of the two octets. There are no
wrap products there. For each desired finish s choose the even
Montgomery correction c as −L for positive s and L−2 for
negative s. Write |Rs+qc|/2 as six copies of h², one product
ha and a remainder times one, h = floor(q/2). Assign the eight
products with signs to the two row-seven dots. Inverting the
last linear split gives centered input values, and the exact
two-limb encoder recovers both octets. The [C++ replay](gfn_family_gauge_range.cpp)
reconstructs these inputs from the eight s values and verifies
the overflow with independent reduction and root generation.

## A correction with one common shift

At d16 the local root t has square Z = Y². Using t^(2a−1)
in place of t⁻¹ multiplies the odd part in Y by Z^a. An odd
power permutes the primitive root classes up to sign. At any
d14 parent the sign choice of its root exchanges its d15
children. Negate the corresponding inverse root too, and
move the descendants with their child. This changes which
child receives the ordinary versus reversed d16 forward
split, so the d15 weighted errors can differ. The sum and
compensated difference are the same in the field. All choices
are made when building tables.

The [rotation search](gfn_family_gauge_repair.py) checked 40
shifts. **Only a = −2 passed all fields.** This uses t⁻⁵
at d16. Switch d14 parents only when their bound would
otherwise reach the signed boundary. For the reflected
layout also switch the mirror of each of these parents.

| Variant | Changed groups across 64 fields | Failures | Peak d14 through d0 | Final bound |
| --- | ---: | ---: | ---: | ---: |
| Minimal changes | 49 | 0 | 2,147,347,088 | 800,587,775 |
| Mirrored changes | 98 | 0 | 2,147,347,088 | 800,587,775 |

The margin to L is **136,560**. The scalar C++ enumeration
generated odd powers in bit-reversed order and directly
propagated the exchanged children. It agreed with the Python
array calculation on the two global schedules and checked
the original per-field carry limits. It verified 2,516,608
negative signs when mapping t⁻⁵ into the canonical root list.
The [forward certificate](gfn_skip_layers.md#signed-range-certificate)
uses the maximum root residual at every node. It therefore
also covers the reshuffled forward roots before the exact
terminal decoder. Every selector at that decoder accepts
arbitrary signed inputs.

For an output position k write b and e for bits 3 and 4.
Restore its coefficient at k + 64e − 16b with negacyclic
sign. Undoing the second shift first preserves b. The 576
corrected short tests compared 172,032 coefficients to
direct squares. An old shift, missing sign and damaged
coefficient each failed all 576 tests.

## Restoring order inside the middle kernel

The [local replay](gfn_family_gauge_tile.py) uses the mirrored
schedule. Each d13 block works modulo X²⁵⁶−C, C = t² where t
now denotes its d13 root. In k = 16j + 8b + i a row moves to
j + 4(j mod 2) − b. Only j = 13,15 crosses above row 15.
Row 0 crosses below zero when b = 1. Apply C or C⁻¹ respectively.

In the ordinary join the low and high arms are P and D with
weight t⁻¹. In the swapped join they are D with weight t and P.
Here P is the sum less q. For the two upward crossings use
t on the weighted arm in either orientation and multiply P by
C only if swapped. For the downward crossing use t⁻¹ in either
orientation and apply C⁻¹ to P only if ordinary. Both extra
plain corrections therefore use the square of the original
inverse weight. At d13 a rounded product of P lies inside its
original cap. Taking the larger residual of t and t⁻¹ on the
weighted arm covers the alternate choices. The Python replay
propagates this bound separately through the remaining joins.

Dense tests covered 482 local blocks, including every changed
d14 subtree, and 123,392 coefficients in all 64 fields. Each
used the actual signed inverse from the terminal to d13 and a
direct polynomial square modulo X²⁵⁶−C. Suppressing the plain
corrections failed all 482. The stride-256 reader can use
source row (j+b−4((j+b) mod 2)) mod 16 for destination j.
All 4,096 positions agree with the stride-16 producer.
Each of 128 scalar warp reads visits 32 distinct shared banks.

### Storage and cost

The [B middle](gfn_discovery_middle_reuse.md#results--december-22-2026)
reads 42 root sectors per warp. For each of the 8,192 starts
at d13 the following packing uses twelve 16-byte pairs.

| Level | Pairs stored per start | 32-byte sectors per warp |
| --- | ---: | ---: |
| 13 | 2 including the plain correction | 2 with reuse |
| 14 | 2 with the parent signs | 2 |
| 15 | 2 with mirror reads | 4 |
| 16 | 2 forward with mirror reads, 4 inverse | 8 |

The d14 exchange set is mirror symmetric. At d15, d16 and d17
it changes logical selector bits 0, 1 and 2 respectively.
Thus reflection still takes the ordinary root to its negative
reciprocal. The forward d16 and both d15 oriented tables can
use mirrored pairs, absorbing a sign in the corresponding
split or difference. The d16 inverse stores the exact signed
t⁻⁵ weights. All changes enter at initialization, including
the sign choices, the new powers, the additional d13 correction
and the ordinary low limbs on formerly reversed deep selectors.

The d13–16 allocation grows by 524,288 bytes per field.
Removing the deep reciprocal plane saves exactly that amount.
The bank stays at 2,831,232 bytes. The packed levels need
16 sectors instead of 14, and the two deep planes need eight
instead of twelve. The resulting estimate is **40 sectors**
if the forward d13 record retains the correction until the
inverse, **41** with one reread. These counts assume the
specified aligned vector loads. At 45,056 warps per square
that is 2.75 or 1.375 MiB fewer requested sectors before
caches. Logical bytes consumed by each lane can increase.

The extra plain products average 1.25 per 16-word vector
(half the lanes need two, a quarter need one). Each warp
spans both orientations and both values of b, so a straight
predicated lowering issues three extra product sites, about
nine narrow instructions before selection and address work.
The terminal saves a reciprocal load, a quotient decode and
orientation selection. The first inverse pair also changes
from two mixed joins to a sum and difference of two folds
and a sum and difference of two products. Its native cost
requires compilation. Giving the global rotation a free pass
would miss this arithmetic.

This is a verified algebraic layout and a static traffic
estimate. Integrated sm_75 code, register residency, setup,
end-to-end timing and independent device confirmation remain
open. The next comparison should measure the compiled middle
against B with the same outer kernels and data. Drop the
variant if extra visits, waits or spills overwhelm the small
load reduction before a costly timing run.

## Reproduction and resources

Use the [offline run13 environment](prime_thirteen_survival.md#reproduction)
from the project directory. The modular certificates use only the
standard library. The C++ check below uses Clang with undefined
behavior instrumentation.

~~~sh
trial_dir=$(mktemp -d /tmp/prime-gauge.XXXXXXXX)
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_gauge_check.py
run13 gfn_family_gauge.py
run13 gfn_family_gauge_witness.py
run13 gfn_family_gauge_repair.py
rtk proxy /usr/bin/time -l nice -n 19 clang++ -O2 -fsanitize=undefined -fno-sanitize-recover=all -std=c++20 -Wall -Wextra gfn_family_gauge_range.cpp -o "$trial_dir/checked"
rtk proxy /usr/bin/time -l nice -n 19 "$trial_dir/checked"
run13 gfn_family_gauge_tile.py
~~~

| Low-priority M4 thread | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Modular certificates | 0.19 | 0.23 | 17,989,632 |
| Initial rotation and bounds | 1.21 | 1.47 | 100,630,528 |
| Constructed overflow | 0.81 | 0.84 | 79,249,408 |
| Changed root and short squares | 1.75 | 1.77 | 117,325,824 |
| C++ check | 0.34 | 0.36 | 15,712,256 |
| Local correction and packing | 1.50 | 1.52 | 96,878,592 |

The six checks used 5.80 CPU seconds plus 0.62 for compilation.
Development included a first modular check that needed diagonal
coefficients reduced modulo two, a parity correction in constructing
the witness and a search on the other arm, along with intermediate
range and layout runs. No GPU, Colab, new candidate tests or
reserved outcomes. The conditional estimate remains 93,490.705158
T4-years at .500089126765061 modeled delivery.

