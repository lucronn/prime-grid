# Can alternating root powers remove the extra rotations?

**One correction product remains with alternating powers.
Changing the last dot row removes it as well.** Both designs
passed the integer checks in all 64 fields. In the second
design the two terminal squares reuse weighted operands and
the inverse keeps its original pairings. The straightforward
GPU implementation needs up to 40 new scalar selections for
two fewer memory sectors per warp. No measured time gain.
[Alternating powers](#alternating-powers-remove-two-of-three-correction-sites)
· [Changed dot](#one-changed-dot-row-restores-every-mixed-inverse-join)
· [Cost](#cost-decision)

## Protocol before range checks · December 23, 2026

The [compiled one-root middle](gfn_family_gauge_native.md)
removed a root request but cost 32 instruction visits. Its
uniform −2 shift requires three additional product sites in
the d13 join and a more expensive transpose. Seek a signed,
exact schedule with only the original high stripe to move.

At d16 write Y = X¹⁶ and let the root t satisfy t² = Y²
at the current evaluation. In the inverse use t^(2a−1) on
the difference. For m = 1, 2, 3 let d = 16−m, h the low
bit of the physical selector at depth d, and set
a = 2^(m−1)(2h−1). Reverse the usual choice of inverse
orientation at d on the odd part in Y only. Leave the last
one-root square unchanged. Check whether the resulting local
256-word polynomial needs only j → j−b, where b is bit 3 of
the word position and j is its quotient by 16.

* Over the 64 fields enumerate both signs for each d14 root.
  For m = 1 each sign also fixes the d15 orientation that
  selects the power. For m = 2 or 3 allow a further sign at
  d13 or d12 respectively to choose which siblings see each
  power. Require equal sign choices at mirrored roots. For
  each mirrored pair of possible ancestor signs and their
  descendants first minimize failed d14 bounds, then changes
  at the ancestor, then changes at d14. Count failures
  without changes, with mirrored d14 changes only and with
  the extra sign allowed. A failed bound is inconclusive for
  actual overflow. For every passing family propagate through
  d0 including the updated permutations and carry contract.
* For a passing choice prefer the d13 flip, then d14, then
  d15 to limit root loads. Verify the changed joins against
  direct FLINT squares over all fields with both d13 forward
  and inverse orientations, dense and boundary inputs, and
  actual changes of order. Damage the flip, crossing correction
  and reader separately. Check all 4,096 shared slots and
  all warp reads. Inspect the predicted arithmetic, load
  and layout changes against B. Require a credible improvement
  before a new native trial. Count no projected time gain.
* Use one low-priority CPU thread. Keep reserved candidate
  outcomes sealed. No new primality tests or GPU time.

## Tightening the terminal bound

The first pass left one uncertified m = 3 group at q =
1,099,431,937 and d14 index 11,708. Both other choices
passed. Repeat all three cases using each actual terminal
root's residual in the bound on a wrapped input, retaining
all eight row counts and both dot signs. The two weight
signs have equal absolute residual. The generic terminal
proof allowed the worst possible residual for every wrap.
Check this sharper comparison against direct integer bounds
and require at least as much headroom as the generic test.
Keep the original preference order for validation.

## New alternative before testing a zero-correction layout

Changing the d16 powers leaves one correction product. Test
instead a change of variable at the terminal. Let y = X¹⁶ be
one of the two d16 evaluation points. Use the reciprocal on
the first r inputs of the forward d16 split and the ordinary
root on the rest. This divides just those first r coefficients
by y. At the terminal allow one common forward or reflected
cyclic order of sixteen indices, with variable U satisfying
U¹⁶ = y or 1/y respectively. The terminal uses just one square
root of this new modulus for splitting, both wraps and joining.

* Characterize all such orders that leave the existing d15
  inverse intact without further products or stripes. Allow
  either d16 inverse orientation separately at every output
  position. Enumerate r from 0 to 16 in both directions and
  compare the resulting exponent identities with all input
  monomials. Count the smallest number of like-type joins at
  d15, then the least number of d16 selectors with different
  orientation thresholds. Check whether B's fixed mixed
  pairing is attainable. For h = 0,1, the d15 selector bit,
  favor two different children when that restores B's pairing.
* For a best case, verify at each physical d15 orientation
  that there is a vectorized, bank-safe permutation in both
  directions, test exact squares on all fields, and damage
  the reflected order and a changed orientation. Propagate
  the bounds at exceptional rows and elsewhere, including
  final carry, using the existing signed conventions. Count
  the dynamic operand and root selections needed for the
  most direct lowering. Price against B before any native
  work. If B's mixed joins are impossible, check whether
  a narrower change within the same model can avoid special
  treatment of the two boundary positions.

## Follow-up before testing a common input order

The best pair of pivots leaves two exceptional positions at
d15. Its d14 bounds pass. Its forward selection can require
different swaps on the two children of the same d15 pair.
Test every legal common threshold r across the whole tile,
which could allow the exchange of the two input rows to move
before d13. Give up the mixed pairing and check all allowed
r = 5 through 12. Compare counts of uncertified d14 groups
and worst incoming magnitude. Test all fields where the
generic worst bound may fail. Use an envelope on the rest.
If an order clears d14, also propagate the carry. Check
whether the pattern of d16 orientations can be expressed
by a single common swap on all positions. Derive a bound
for any permutation of the input using a choice of unit or
reciprocal scale at each site, with the original monomial
products and arbitrary output ordering.

## Follow-up before changing one dot row

A common threshold did not clear the signed bounds. Try a
different change that keeps all of B's mixed inverse pairings.
Use r = 4 and 12 for both d15 directions. In the reflected
case this leaves one displaced scale at original i = 15
on each sibling. The displaced coefficient is at output
index 7, a sum of four products with one upper and one lower
input in each term. For this row only, use the four existing
weighted copies of the upper inputs in place of the unweighted
ones in **both** reflected octets. This moves the missing
factor inside the dot, potentially eliminating the exception
without an extra product.

* Keep d17 sums, differences and normalization intact. Use
  exact integer dots and check all rows of direct squares in
  the same 64 fields, including malformed order and old row 7.
  Repeat the full inverse bounds with the new dot endpoints.
  Require all carry bounds, fixed mixed d16 orientations, and
  both transposes to hold. Confirm the exceptional scale by
  independent coefficient identities on each elementary pair.
* Within the one-root scalar-dot model, allow a choice of
  either copy on each upper operand with four weighted copies
  per octet. Count how many products must use an adjusted copy
  with the natural and reflected weights under fixed d16
  orientations. Account for input scales, legal permutations
  and signs. Price the extra choices separately from products,
  including d16 input and root ordering, before judging
  whether a GPU implementation is competitive.

## Alternating powers remove two of three correction sites

Let e be the parity of the row in Y, after the original
one-root shift on the upper eight coefficients. At d16
the modified inverse contributes (Y²)^(ae). Write V =
Y^(2^m). The forward reversal one level below d contributes
V^(−h) after squaring. The combined multiplier is

    V^(−h+(2h−1)e) = V^(−(h xor e)).

The two inputs to the d join are the evaluations at opposite
values of V. For an ordinary join the plain sum P goes low
and the difference divided by the root goes high. With the
extra inverse factor the plain sum goes high and the difference
times the root goes low. Change the multiplier and exchange
the destinations only for odd rows. Doing this at d14 uses
powers t⁻⁵ and t³ at d16. An ancestor sign change exchanges
subtrees, so h must be computed in the new slot order.

The [range search](gfn_family_gauge_alternate.py) evaluates
the two d14 orientations on each group, adding the failure
counts of its mirror before choosing the orientation. For
each possible ancestor sign, these decisions are independent.
Sum the best counts over each set of descendants and take
the smaller ancestor cost, retaining the original sign on
ties. The hierarchy gives the minimum number of failed bounds
within these sign choices. It also gives each d14 entry in
the order required to propagate the remaining inverse bounds.

For h₀ = floor(q/2), R = 2³², L = R/2 and terminal residual
E = |Rw − q nearest(Rw/q)|, each wrapped input has magnitude at
most W = floor((qL + h₀E)/R). The largest ordinary octet dot
is bounded by h₀(h₀ + 7W). Using the actual E in both this
expression and the final weighted output replaces the worst
residual bound. The implementation checks containment in
the original interval at every selector. Earlier forward
splits use the existing [sign-independent bounds](gfn_skip_layers.md#signed-range-certificate).

| Bound | Flipped depth | Failed groups initially | After d14 changes | After all changes | d14 changes | Ancestor changes | Peak through d0 for passing fields |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Generic | 15 | 48 | 0 | 0 | 96 | 0 | 2,147,377,016 |
| Generic | 14 | 49 | 3 | 0 | 92 | 6 | 2,147,472,787 |
| Generic | 13 | 49 | 10 | 1 | 80 | 18 | 2,147,472,382 |
| Actual E | 15 | 42 | 0 | 0 | 84 | 0 | 2,147,114,994 |
| Actual E | 14 | 44 | 3 | 0 | 82 | 6 | 2,147,445,816 |
| Actual E | 13 | 41 | 9 | 1 | 66 | 16 | 2,147,303,929 |

The remaining uncertified d13 choice has d14 bound
2,152,408,510 at q = 1,099,431,937 and group 11,708, down
from 2,153,801,017. This is a failure of the bound. The d14
choice clears the signed boundary by 37,832 and the carry
bound peaks at 800,587,775.

After the d14 flip, moving from raw word 16j + 8b + i back
to row j−b leaves a single crossing at j = 0 and b = 1.
For the d13 root s put C = s². In the swapped d13 join,
use 1/s in place of s on that weighted row, implementing
division by C. In the ordinary join the crossing is on the
plain output, which requires one additional product by 1/C.
The inverse reader uses (x + 2(x & 8)) mod 256 for logical
lane x. The [physical replay](gfn_family_gauge_alternate_check.py)
checked 4,096 distinct slots and all 128 warp reads without
bank conflicts. For 472 d13 nodes including every changed
subtree it tested one dense and one boundary input each.
All **241,664 coefficients** agreed with FLINT. Omitting the
odd-row output exchange, the crossing correction or the reader
change broke all 944 respective tests.

At d14 both ordinary and reciprocal weights are needed on
each child. An inverse plane can store (w₀,1/w₀) at the local
index and obtain (−1/w₁,−w₁) from its mirror, reversing the
associated differences for the signs. This keeps the earlier
twelve-plane footprint and adds one inverse read. The packed
estimate is 41 sectors with the unit in one load and the d13
record retained, 42 if the unit splits as in the previous
binary. Eliminating two of the three correction products
removes six of the 32 excess visits at the previous instruction
cost. This leaves a weak case for compiling this variant.

## Moving the correction before the terminal square

Let y = ±t be a d16 point of order 2¹⁸. The input at this
point is f(X) modulo X¹⁶−y. Dividing its first r coefficients
by y is possible at the split itself, since

    (A + yB)/y = B + A/y.

For the forward order feed U^(−r) f(U) with U¹⁶ = y.
For the reflected order feed U^(r+15) f(1/U) with U¹⁶ = 1/y.
The two required position maps are j = i−r and j = r−1−i
modulo 16. The one-root join multiplies high results by
U¹⁶. Thus relative to coefficient i of f² the exponents of y
at output are respectively

    floor((i−2r+8)/16),       −floor((2r+38−i)/16).

At a d15 node with low selector bit h, d16 needs exponent
−2h for an ordinary inverse or −2h−1 for a swapped inverse.
In both cases the reconstructed polynomial carries the
expected (y²)^(−h). The [enumerator](gfn_family_gauge_pivot.py)
checked every unordered input monomial for both orders and
all 17 pivots. It gives exactly these possibilities.

| h | Order | Legal r | Number of leading swapped outputs |
| ---: | --- | --- | ---: |
| 0 | Forward | 4 through 12 | 2r−8 |
| 1 | Reflected | 5 through 12 | 2r−9 |

A pair of prefix lengths u,v gives |u−v| rows with opposite
types. For h = 0, r = 4 and 12 attain all 16. For h = 1
the two best thresholds are 5 and 12, leaving rows 0 and 15
with like types. Each optimal pair is unique up to exchange.

### Why an arbitrary permutation cannot avoid both exceptions

Assume an ordinary one-root square modulo U¹⁶−v followed
by the high-half multiplication by v. Allow arbitrary output
permutation and scale, arbitrary signs on inputs, and send
coefficient i to position jᵢ with input factor y^(−fᵢ),
fᵢ either zero or one. Require the original monomials to
reach their correct output row up to that common permutation.

Raise their required coefficient identities to the 16th power,
cancelling the input signs and including the wrap y for an
original index sum ≥ 16. With

    Tᵢ = v^(jᵢ) y^(−16fᵢ−i),

the product Tᵢ Tₖ depends only on i+k modulo 16. Comparing
with index zero shows Tᵢ/T₀ is a character of the cyclic
group of order 16. In the field group modulo 16th roots of
unity, y has order 2¹⁴. Hence if i(j) is the inverse
permutation and bⱼ = i(j) + 16f_{i(j)}, then

    v = y^(b_{j+1}−b_j)   in this quotient.

The differences are in [−31,31], so they agree as integers.
The spread of a 16-term progression is at most 31 and the
residues modulo 16 are distinct. Its step ε must be +1 or −1.
The sixteen consecutive values in [0,31] give exactly the
two input maps above and force a prefix of divided inputs.

For j+k = l < 16 compare the original monomials at (j,k)
and (0,l) in the permuted coordinates. Affinity of b gives
equal powers of y, and neither pair wraps in U. The input
signs therefore satisfy sⱼsₖ = s₀sₗ, whence sⱼ = s₀δ^j
with δ = ±1. The pairs (1,15) and (0,0) now have equal
signs. Their b sums differ by 16ε, so the U wrap gives
v = y^ε exactly. This limits the ordinary dot layout.
Changing how a row uses its weighted operands changes the
coefficient identities and allows the construction below.

### Range and lane layout

Use the actual terminal direction and dot degree j in the
bound h₀((j+1)h₀ + (7−j)W). Select the appropriate d16
residual and plain or weighted pad on each branch. Combine
both d15 siblings before propagating to d0. The best ordinary
pivot pair has peak 2,031,600,356 on interior rows and
2,142,176,508 on exceptional rows at d14. It clears the
signed bound by 5,307,140 and the final carry bound is
800,587,775. With a common threshold across all selectors
the counts of uncertified d14 groups for r = 5,…,12 are
41, 40, 39, 39, 39, 39, 40, 26. Each peaks at 2,174,144,724.
Nine fields needed selector-level checks and the other 55
cleared a common upper bound.

For d17 selector 8b+4h+2a+s use lane 8h+4a+2b+s inside
each group of 16, permuting the two stored root planes at
setup. Each vector of four then has constant h and a, with
a the low d16 selector bit. Its address at local column i
is 68 times the subblock plus 17(2h+a) plus the desired
column permutation of i. The scalar path uses B's zero-mask
order. This permutes only lane bits 1 to 3, preserving an
aligned deep load. Each of the two transposes touched exactly
4,096 distinct scratch words with 128 conflict-free vector
bank groups and 128 conflict-free scalar bank groups.
For 768 FLINT squares, 49,152 coefficients matched. A stale
reflected order or the old fixed orientation failed in all
454 reflected cases.

## One changed dot row restores every mixed inverse join

Use r = 4 + 8a in both orders. For the reflected order this
gives the required exponent −2h−a at every i except 15,
where the exponent is one higher. Let z² = 1/y be the
reflected terminal root. In row 7 of each octet replace

    2(x₀x₇ + x₁x₆ + x₂x₅ + x₃x₄)

by the same expression with x₄,…,x₇ taken from the already
computed copies weighted by z on one child and −z on the other.
For the two raw dots P,N this sends the joined pair

    (P+N, z(P−N))  →  (z(P−N), (P+N)/y).

Exchange the two destinations in the transpose. The old plain
answer at i = 15 gets exactly its missing factor. The old
weighted answer at i = 7 is restored unchanged in the field.
Both d16 inverse orientations are now fixed by a alone. No
extra modular multiplication is required. The proof uses
field equality, since the actual integer representatives can
differ after reduction.

The integer checker counted all eight ordered terms in the
modified row as wrapped, for bound 8h₀W. The two dots and
Montgomery correction stay inside signed 64 bits. It propagated
each row through the next inverse pair, then the envelope
through d0. The changed rows reach 2,032,399,484 at d14 and
the remaining rows 2,031,999,920. The overall maximum is
**2,119,224,899**, leaving 28,258,749 units of signed headroom.
The final bound is 800,587,775. All 64 fields pass without
root sign changes. The two transposes passed the same bank
checks. An independent monomial calculation agreed on all
544 terms. A separate 768 direct squares agreed on all 49,152
coefficients. Reverting row 7 or its reflected ordering broke
all 454 respective reflected cases.

### Why the same four products change in each octet

In this scalar model pair the original low and high octets
as Aᵢ + zBᵢ for z² = y, allowing either order at each split
and an arbitrary permutation of the eight pairs. Each arm
can first acquire y⁻¹ at d16. Write σ = ±1 for the exponent
of the single root z^σ used at d17. Compared with Aᵢ + zBᵢ,
the available common powers of z are 0, −1, −2 for σ = +1
and −1, −2, −3 for σ = −1. For example exchanging inputs
gives Bᵢ + z Aᵢ/y = z⁻¹(Aᵢ + zBᵢ). Signs of the second
child follow by replacing z by −z.

Assume each original octet monomial goes into its original
degree up to permutation, its factor of two for distinct
indices is preserved, and the two outputs must have the same
fixed scale y^E, E = −2h−a. The d17 join consists of a sum
and a difference weighted by z^σ. For σ = +1 a common
scale requires the sum to supply the high output and the
weighted difference the low output. This gives common
octet exponent λ = 2E−1. For σ = −1 the sum supplies the
low output and λ = 2E. A term from (i,j) thus needs power

    λ + floor((i+j)/8).

With four extra copies available, each with an additional
z^σ factor, the four odd diagonal powers force the locations
of all four copies. Each such diagonal uses its base and
its adjusted operand. The other four use two base operands.
This determines the base exponents uniquely. Inspecting
each remaining term gives the following counts among 36
unordered products per octet.

| h | a | σ | Base exponents on indices 0–3 / 4–7 | Products using an adjusted operand |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | +1 | −1 / 0 | 16 |
| 0 | 1 | +1 | −2 / −1 | 16 |
| 1 | 0 | −1 | −2 / −1 | 20 |
| 1 | 1 | −1 | −3 / −2 | 20 |

Thus the two layouts must differ on at least four products
even after relabeling, and row 7 attains this difference.
These restrictions apply to scalar copies and monomial
assignments. They do not give an instruction lower bound
for other decompositions.

## Cost decision

The changed row attains zero additional correction products
and keeps B's fused mixed inverse pairings. The remaining
cost is choosing the forward operands. Both d17 directions
require division by y on the first four inputs for a = 0
and the first twelve for a = 1. At d16 every half-warp
contains all 16 positions. For the direct implementation
each of eight splits selects two inputs and the two limbs
of its root, or **32 scalar selects**. Both octets also
select four row-7 operands apiece. Staging an exchange before
d13 can absorb an input order common to all eight splits,
but on positions 4 through 11 the two d16 children of
each d15 node require opposite choices. One common exchange
cannot perform both. A variable-index load would change
the memory accounting.

With B's packing each warp uses six distinct d16 twin reads.
The straightforward new packing needs both directions for
eight roots or eight twin reads, assuming reuse for the inverse.
Removing one deep plane saves four sectors. The optimistic
net is therefore **40 versus 42** requested root sectors,
before any reloads or splitting. It also removes a deep
root decode and a selection. The estimated 40 new selection
sites and additional index work give no credible issue saving
against B. These are source counts for the direct implementation.
There is no new binary or device timing. Retire this lowering.
A future variant needs to remove the lane-dependent choices or
save arithmetic elsewhere, with the cost of extra loads included.

## Reproduction

Use the pinned [run13 environment](prime_thirteen_survival.md#reproduction)
with assertions enabled in the project directory.

~~~sh
run13 gfn_family_gauge_alternate.py
run13 gfn_family_gauge_alternate_check.py
run13 gfn_family_gauge_pivot.py
~~~

| Final one-thread M4 runs | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Alternating powers, both bounds | 1.61 | 1.84 | 99,696,640 |
| d14 physical checks | 2.63 | 2.84 | 100,827,136 |
| Both pivot constructions, common thresholds and dot correction | 5.16 | 5.39 | 102,547,456 |

Earlier versions used 8.87 CPU seconds, including a run that
stopped when moving a loop invariant above its input definition.
The final run includes the corrected order. No GPU, Colab,
new candidate tests or reserved outcomes. No elapsed-time
credit. The conditional estimate is 93,490.705158 T4-years
for .500089126765061 modeled delivery.
