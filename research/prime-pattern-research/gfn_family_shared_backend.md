# Twelve-field verification for the four-span proposal

## Protocol before the backend experiments · December 23, 2026

The [four-span scheduler](gfn_family_shared.md) tested formal powers.
Its prices came from a [six-field square](gfn_product.md) at another
radix. Use the actual ordinary field order of the [current family](gfn_discovery_ordinary.md)
at N = 2^21, C = dS and M = C^N + 1. Keep the original device
drivers, control paths, masks, public ranks and recovery conditions.
Test two competing implementations.

* Use the independent twist, radix-two butterflies and exact carry
  as a reference. Charge 45 transform passes per square plus two
  carry passes. Check its cost against the historical square quote
  and the margin for substituting it just in the shared final scan.
  Price any matched replacement of both checkers separately.
* Reuse the column and middle layout of the earlier dither square
  on all twelve fields, with no compact parity shortcut. Add unequal
  products, absorb the transform normalization into the CRT lift and
  try one combined carry with two preceding coefficients per tile.
  Replace the two variable divisions per field with fixed modular
  multiplications only after proving range and exactness. Count
  launches, scratch, image traffic and additional halo work. Require
  a lower logical traffic bill and an arithmetic match at every site.
* With a fixed seed, compare dense length-2^21 squares and unequal
  products on all twelve primes to a separate transform or an
  equivalent independent convolution. Include zeros, large residues,
  wrap and alias controls. Time both transform paths on CPU, excluding
  setup and copies. Use paired orderings. Check host and device syntax
  and inspect generated SM75 instructions. These are hardware trial
  prerequisites. They cannot establish a T4 price.
* Verify the new carry at the coefficient extremes of the full ring,
  including both multipliers and negative wrap. Prove the range across
  the full strip. Use a reduced ring with all twelve fields for
  [the fixed scheduler](gfn_family_shared_rows.h) and full correction
  widths. Check direct GMP powers, input immutability, destination
  aliases, noncanonical or inconsistent residues, out-of-bound digits,
  wrap-equivalent encodings, interrupted and restarted submissions and
  a wrong final endpoint. Keep independent local, linkage and nonzero
  tests as caller requirements. Include the actual d = 484 prefix,
  saturated and zero controls, d = 538, all six public shifts, and
  the low and high edge of the selected geometry.
* Use one low-priority M4 thread. No reserved labels or Colab. Reject
  the proposed backend for a missed arithmetic or memory control.
  Retain 93,490.705158 conditional T4-years until matched device
  prices, protected traffic, delivery and end-to-end costs qualify.

## Full-length connected control before the trial

After the transform-only test and the first short replay, check the
interface at the true length on the d = 484 control. Set each input
to a dense constant polynomial with one exceptional coefficient.
Give the two operands opposite signs near the allowed digit limits.
Choose exceptions so their cross term wraps to position zero on a
product and to N−2 on a square. Use the tripled square and the
ordinary unequal product. Predict each raw coefficient by counting
positive and negative pairs in the convolution. Check all N sites
against this prediction, the exact signed split and the final
ordinary images. Use the two preceding signed digits on each tile
and both negative wrap positions. Never materialize a giant integer
power. Process one operation at a time. The packed transform runs
as the existing CPU block emulator. Reject any mismatching site.

## What the implementation changes

The [packed verifier](gfn_family_shared_backend.cuh) uses four explicit
CUDA kernels for a square, five for a product. The ordinary square
uses 47. In the [recorded submission](gfn_family_shared_launch.md),
the four-span public comparison used **14,526 arithmetic launches**
for 3,534 squares and 78 unequal products. Applying the corresponding
47 and 69 counts of the reference design would require 171,480.
The [matched pricing test](gfn_family_shared_sensitivity.md) puts
the required square rate near **10.14 ms** if the product takes
1.5 times as long and both the local and weighted checks use this
engine. Device timing remains open.

| Per operation | Ordinary square | Packed square | Ordinary product | Packed product |
| --- | ---: | ---: | ---: | ---: |
| Transform image transfers | 90 | 6 | 135 | 9 |
| Carry traffic in MiB | 608 | 192.75 | 608 | 192.75 |
| Total in MiB | 9,248 | 768.75 | 13,568 | 1,056.75 |

A plane has N = 2²¹ words and an image has twelve planes, or
96 MiB. The packed forward column pass reads one image and writes
one for each input. The middle reads the transformed inputs and
writes one. Inverse columns take two more image transfers. The
carry reads one image, two extra positions per block of 256 and
writes one image. Instead of two passes over a global 208 MiB
array, each block uses 13 × 258 signed 64-bit words of shared memory
(26,832 bytes). A halo costs 0.78125% extra splits. The image
traffic of the arithmetic alone is 2,799,189 MiB per public group
versus 33,740,736. At a hypothetical 320 GB/s with no cache reuse
these bytes require 9.1724 and 110.5616 seconds. Include copies
and initialization to get 2,801,205 versus 33,742,752 MiB, plus
48 host bytes on each side. This accounting omits root and constant
loads, spills, setup, synchronization, comparator transfers,
checkpoint protection and recovery. The 12.05 ratio measures logical
bytes. All in-device timing, resident allocations and sustained
throughput still need measurement.

The [workspace](gfn_family_shared_launch.cuh) uses 15 images and
three more equal allocations for two transform buffers and the
roots, or 1,728 MiB before the primary engine and protected storage.
An ordinary implementation with the same 15 images, two transform
buffers, 192 MiB plus 384 bytes for roots and a 208 MiB carry array
would require 2,032 MiB plus 384 bytes. The wrapper requires
declared disjoint extents. The low-level multiply assumes them.

## Why the arithmetic works

Use the original ordinary order of twelve primes q < 2³⁰,
q ≡ 1 modulo 2²². R = 2³². The [generator](gfn_family_shared_backend.py)
substitutes this table and removes the two wide-field offsets in
a temporary copy of the [transform](gfn_dither_transform.cuh).
Every operation uses the narrow path. It leaves the inputs intact
until the final carry. The unnormalized forward and inverse layers
have nine outer stages and eleven middle stages each.

* In a conjugate pair with X² = w, the product of a+bX and c+dX
  has components ac+bdw and ad+bc. The paired parent gives w
  with alternating sign. Reduce the four entries into [0,2q) and
  form dw in [0,2q) by Shoup multiplication. Both sums are less
  than 8q² < 2qR < 2⁶³. The Montgomery finish uses the inverse
  2−q modulo R and leaves a representative below 2q.
* The inverse layers supply N/2, so the private scale after the fold
  is (N/2)/R = 1/4096. The final columns give canonical residues.
  For factor f = 1 or 3, multiplying one by f still fits 32 bits.
  Let Q be the product of the twelve primes and Wⱼ = Q/qⱼ.
  Shoup multiplication by 4096 Wⱼ⁻¹ modulo qⱼ and one conditional
  subtraction therefore give the ordinary CRT term. The scaled
  workspace never serves as an ordinary checkpoint.
* As in the [ordinary carry proof](gfn_discovery_ordinary.md),
  the first twelve centered CRT terms tⱼ satisfy |tⱼ| ≤ ⌊qⱼ/2⌋.
  At |digit| ≤ 3C/2, even 3N(3C/2)² is smaller than Q by a factor
  of at least 13,071.825 across the strip. Reciprocal rounding error
  is below .0025. The final term is the exact negative quotient
  with absolute value at most six.
* Write B = 6 + Σ⌊qⱼ/2⌋. The high part is bounded by
  Σ⌊qⱼ/2⌋⌊Wⱼ/C²⌋ + 6⌊Q/C²⌋ + B + 1. This is decreasing in C and
  at the strip minimum is 4,303,361,748,501 < 2⁴². The previous
  common-cofactor estimate was too large there. The refined guard in
  [the generator](gfn_discovery_ordinary.py) preserves both earlier
  header digests. It changes the range proof only.
* The two rounded residuals together contribute at most
  C(1 + B/2⁴⁰) + B + 1. Adding 2⁴² leaves the next digit within
  3C/2. Each exact three-part split Aᵢ + C Bᵢ + C² Eᵢ contributes
  Aᵢ at i, Bᵢ one place later and Eᵢ two places later, with a minus
  sign at every wrap because Cᴺ ≡ −1. The halo supplies exactly
  these two predecessors. Signed limb work fits since
  5B·2²⁷ + 2⁴² < 2⁶³. The signed top limb fits in magnitude below
  2²⁷ because 2C < 2¹⁶¹.
* Join evaluates the six limbs using 2^(27k+32) modulo q.
  Adding q·2³⁰ is neutral modulo q and puts the sum strictly
  between zero and qR since 6·2²⁷ < 2³⁰. Montgomery reduction and
  one final subtraction produce exactly the ordinary digit residue.

The [equality check](gfn_family_shared_compare.h) reconstructs each
bounded digit from the first six primes and verifies all twelve
residues. With Dᵢ the difference of the two digits, equality means
Dᵢ + uᵢ₋₁ = C uᵢ with u₋₁ = −uₙ₋₁. Summing with radix weights
telescopes. Conversely the quotient of the weighted difference by
Cⁿ+1 supplies uₙ₋₁ and the remaining carries by successive division.
The largest magnitude obeys (C−1) max|uᵢ| ≤ 3C, hence max|uᵢ| ≤ 3.
The first remainder uniquely determines the small incoming carry.
Even after a mismatch the check continues validating all digits,
so malformed images throw separately from a false comparison.

## Validation and remaining tests

The [full-length test](gfn_family_shared_physical.cpp) used Clang
with undefined-behavior checks and an independent radix-two
twisted transform. For both operations on every field it checked
that multiplying the private result by 4,096 reproduced the
reference at all N sites. All **50,331,648** words agreed.
The host emulation treats each transpose as a block barrier.
The first development run needed the CUDA constant attribute
declared in the host stub. The coefficient-edge test initially
passed an unreduced R to a power helper that squares before
reduction. Using R modulo q corrected the oracle.

| CPU transform only | Reference seconds | Packed seconds | Field wins |
| --- | ---: | ---: | ---: |
| Square, reference first | 0.919530 | 0.438786 | 6/6 |
| Square, packed first | 0.937529 | 0.429060 | 6/6 |
| Product, reference first | 1.553664 | 0.621895 | 6/6 |
| Product, packed first | 1.534604 | 0.631297 | 6/6 |

The totals give 2.140× and 2.464× for these host transform loops.
Each order uses six different fields, alternating which starts.
An earlier run gave 2.107× and 2.377×. Setup, input copies and
carry are outside the timed loops. Clang's SM75 virtual assembly
has five packed entries. Forward, square middle, product middle,
inverse and carry have 1,374, 2,960, 4,166, 1,409 and 1,111
virtual instructions, with 4, 8, 12, 4 and 1 barriers. There are
no division, remainder, call or local storage instructions in this
assembly. The final hardware compiler can still spill registers.

**Connected full length.** The additional dense control checked
both stages on a tripled square and an unequal product at d = 484.
For constant inputs a and b the raw coefficient at i is
(2(i+1)−N)ab. Add the two single-exception terms with negative
sign whenever the coefficient precedes that exception. Subtract
the product of the two changes at the wrapped index. This direct
formula matched the raw transform and every exact reconstructed
A + CB + C²E. GMP independently evaluated all twelve output
residues of each signed digit. All 4,194,304 coefficients and
**100,663,296 raw and joined words** passed, counting each position
once. This covers two full operations.

**Connected scheduler.** The [eight-digit replay](gfn_family_shared_replay.py)
sampled the two public plans d = 484 and d = 538, the minimum and
maximum C among 5,801,814 distinct public bases and representatives
of all six shifts 1, 2, 3, 4, 5, 9. The geometry was rebuilt without
screening. The [engine](gfn_family_shared_replay.cpp) uses short
twisted transforms, restores the packed scale and runs the same
split and join code as the full-length control. It checks every
result against GMP and each carry against the ordinary two-pass
implementation. For the public 484 case four actual 1,048,576-bit
blocks produced the records with local checks. One direct GMP power
using the full 4,194,305-bit prefix reproduced the final endpoint.
Other cases used deterministic random accumulators and independently
powered endpoints, including on the second public radix. All eight
plans used the same three correction schedules.

* All 24 complete schedules passed. Eight altered endpoints were
  rejected. Eight interruptions at assignment 1,700 were recovered
  with poisoned temporary storage and intact frozen images. Tests
  covered aliasing either operand and equality of alternate digit
  expansions including the negative wrap. The 26 malformed digit
  tests per plan included errors after a valid unequal prefix.
* Three 256-position tiles per plan tested both multipliers on
  inputs up to ±N(3C/2)², near both half ties and at zero. Each
  changed halo and each omitted scale was detected. Together with
  the short schedules, **1,018,816 coefficient checks** passed.
* The [CUDA host trace](gfn_family_shared_launch.md) rejected
  467 bad declarations or operations and recovered 93 interruptions.
  It simulates the terminal callback. The exact comparator runs on
  host images. Real device ownership, transfers, synchronization,
  local and nonzero checks, record linkage, primary storage,
  independent recovery and device fault tests remain necessary.

Use the [offline environment](gfn_discovery_prefix42.md#reproduction).
Run each command on one low-priority thread.

~~~sh
python -B gfn_family_shared_backend.py
python -B gfn_family_shared_replay.py
python -B gfn_family_shared_launch.py
python -B gfn_family_shared_sensitivity.py
~~~

| Final M4 run | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Full transforms and connected controls | 18.70 | 20.45 | 235,536,384 |
| Short schedules and extremes | 23.13 | 27.41 | 171,048,960 |
| Host launch interception | 4.71 | 5.76 | 121,552,896 |
| Matched price replay | 1.50 | 1.82 | 86,802,432 |

Development probes are additional. No GPU or Colab allocation.
Keep **93,490.705158 conditional T4-years** for 50.00891% modeled
delivery. The first device test needs physical canonical operands
on the two public controls, independently verified roots and
each of the three arithmetic cases. Require hardware agreement
and protected recovery before alternating sustained timing blocks.
The matched cost crossing near 10.14 ms is conditional on the
1.5 product ratio. Use the actual measured pair and the full
staging bill for the next comparison.
