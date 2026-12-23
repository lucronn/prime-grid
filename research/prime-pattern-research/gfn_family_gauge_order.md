# Can signed reordering remove the 4 and 12 pivots?

## Protocol before evaluation · December 23, 2026

Keep the [modified reflected dot row](gfn_family_gauge_alternate.md#one-changed-dot-row-restores-every-mixed-inverse-join)
and the complementary plain and weighted roles at d16 and d15.
Allow the roles to change by coefficient. Allow arbitrary signed
input and output permutations within each terminal polynomial,
and either direction of its root. Keep one copy of each input
with scale 1 or 1/y. Require all quadratic terms to reach the
correct output up to a common factor per row.

* Derive the admissible permutations and all output exponents.
  Verify them on every unordered monomial. Test whether any four
  d16 nodes under one d14 parent can meet the complementary
  roles with a varying exponent. Reject the derivation if the
  fixed-row rule admits a further threshold.
* In one d13 block test a product of row coefficients invariant
  under signed permutations. Verify one complete 16-point fibre
  in each of the 64 fields, including every reversal pattern on
  a forward path. Check that an altered final direction is detected.
* Count scalar choices for direct register selection. Check every
  shared-memory slot and bank group of a proposed common input
  exchange. Retire this implementation if eight root choices
  and at least four operand exchanges remain. Use one low-priority
  CPU thread and offline field arithmetic only.

## Why the thresholds are forced

At a d16 evaluation point y of order 2¹⁸, place input i in slot
jᵢ with sign ± and scale y^(−fᵢ), fᵢ in {0,1}. The terminal modulus
is U¹⁶ = y^ε, with ε = 1−2H for reflection flag H. All products
for row (i+k) mod 16 must land in the same slot before the output
permutation. The modified dot only swaps two outputs and changes
a factor common to one row. Raise each product weight to power
16 and divide out the original wrap. The result implies

    Tᵢ Tₖ depends only on (i+k) mod 16,
    Tᵢ = y^(εjᵢ − i − 16fᵢ).

Thus Tᵢ/T₀ is a character of the cyclic group of order 16.
The exponents lie in [−46,15], whereas a nontrivial 16th root
requires a nonzero multiple of 2¹⁴. The exponents are equal.
Consequently i+16fᵢ runs through 16 consecutive integers in
slot order, increasing or decreasing according to ε. Its minimum
r lies in [0,16]. Exactly i < r have fᵢ = 1.

Following the wrap, the upper output weight and the changed
row 7 gives the exponent relative to the original square

    eᵢ = −2H + floor((i−2r+8)/16).

This is nondecreasing in the **original** coefficient index.
At the two sibling points ±t the exponents must agree to isolate
one channel in the plain sum. Different small powers of t
cannot agree up to sign. If the d15 orientation is h, the plain
low channel needs e = −2h and the plain high needs e = −2h−1,
since the latter already contains y. Complementary d16 roles
give one plain channel of each kind per d15 node. Complementary
d15 roles put each kind through h = 0 and h = 1 once per d14
group, even allowing the two kinds separate orientation choices.
The four e values therefore sum to −6 at every i. Four
nondecreasing functions with constant sum must each be constant.
The only thresholds are **4 and 12**, one per kind.

## Which choices survive a signed permutation?

Fix one d13 block, with Y = X¹⁶ and Y¹⁶ = C. For fixed i its
16 inputs are spaced 16 coefficients apart. At each point y
with y¹⁶ = C the ordinary forward row has weights yᵐ for
0 ≤ m < 16. Take the product of the row entries to power 8192.
This removes all signs. All 16 ordinary rows give the same
value because their products differ by 120th powers of 16th
roots of unity, hence only by a sign.

Reversing a split at depth d multiplies the row by
y^(−2^(16−d)) up to sign. The powered product changes by
C^(−8192·2^(16−d)). Since C has order 2¹⁴ this is +1 at
d13–15 and −1 at d16. Input permutations preserve each
product and output permutations preserve the counts. The
number of negative changes is 16 for i < 4, eight for
4 ≤ i < 12, and zero thereafter. A fixed forward map with
signed permutations cannot produce these three counts.
Even arbitrary common input diagonal scaling multiplies
every row product alike and preserves uniformity versus mixture.

For the direct radix-2 implementation with signs and permutations
only, **every d16 split must change root direction** between
the outer quarters. The two children of each d15 node draw
their unweighted and weighted operands from the same two
disjoint supports. The outer quarters require equal assignments
in the two children and the middle requires opposite assignments.
A common signed input permutation cannot change this equality.
At least one of the two children in each of four pairs needs
an operand exchange.

## Check and cost decision

The [checker](gfn_family_gauge_order.py) verified 4,624 monomials
and found one solution among 2,880 assignments after labeling
the four nodes by their initial exponents. It verified 16,384
path products over 64 fields and detected all 64 altered directions.
The proof covers every fibre. The numerical check uses one per field.

In the stride-256 producer, toggle the low bit of the scratch
cell for i < 4. This exchanges m and m xor 1 before d13,
commutes with d13–15 and keeps the vector addresses intact.
Only the threshold-12 child needs another exchange on 4 ≤ i < 12.
All 4,096 words and both sets of 128 warp or vector bank groups
passed with 32 distinct banks each.

Counting one scalar choice per register, two limbs on eight roots
and two operands on four pairs give 24 choices. The direct row-7
code adds eight, bringing the count to **32**, down from 40
before address setup. Retire this direct implementation. These
counts apply to the specified scalar layout. Indexed loads,
mixing different blocks, additional arithmetic and alternative
square decompositions require separate cost models.

Reproduce with `rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_gauge_order.py`.
The M4 run used 19.64 ms of CPU inside the checker, 0.06 s
elapsed including startup and 19,578,880 bytes peak resident.
