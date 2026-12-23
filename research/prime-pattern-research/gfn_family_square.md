# Partial alignment in a square or twice a square

## Protocol after the geometry pilot · December 23, 2026

Test C = xy with x = k(hpq)², y = l d² and k,l ∈ {1,2}.
Here p and q are distinct variable transform primes. Use the
three largest remaining variable primes and the existing fixed
six. Keep the [parity grid](gfn_discovery_parity_grid.md) strip
and product lower bound, C even and coprime to three. The target
integer is Cᴺ + 1 at N = 2²¹. Two variable primes divide C,
leaving three for the [rotated carry](gfn_fourth_link.md).
Every prime divisor of the target has C of order 2²² and
therefore makes two a quadratic residue. Thus C itself is a
square modulo that divisor, forcing it to be 1 modulo 2²³.
Look for any remaining losses from sign, valuation and proof.

Freeze the 2,675 by 3,000 pilot with right d free of primes over
2,017 and y ≥ 50,500², before testing the first prime divisor.
Pilot count 5,925,542 distinct bases. Recount ownership by exact
products within each (p,q). Screen only this new family through
32 bits, both by forward powers and a reverse join. Check the
omitted progression, zero residues, ordinary and twice-square
subpopulations, controls on direct powers, masked duplicates,
and trial digit bounds. The older grid's outcomes stay sealed.

Resolve the powered sign of two for twice squares, then test
the conditional survival needed for the existing 50% discovery
and proof quota. Charge repeated cofactors and mixed signs.
Use the matched published rate and two screen reserves as a
sensitivity. Quantify the slowdowns that can cancel the extra
bit at the incumbent comparison depth. Screen cost per window,
proof cost, exposure, inventory after deep cuts, recovery, timing
and yield must all be supported for any eventual budget change.
Use small offline calculations on one low-priority thread.

## Deep test fixed before the sign sample

Use the 32-bit live cells in this new geometry only. At
r = 1 + 2²³t, write C = 2ˢA² with A odd. The compatible sign
is (A/r) times (2^((r−1)/4) mod r)ˢ = (−1)ᵗ. Check this on
every observed strike class and use dropping the second factor
as a negative control. Count square and twice-square masks
separately, and test for zero keys and duplicate hits.

Use 2²⁰ proposals for each of two samplers, seeds 20261223671
and 20261223672. Uniformly pick a band i from 9 through 60, then
a uniform integer t in [2ⁱ, 2ⁱ⁺¹). Retain with probability 2ⁱ/t.
Count a hit on a probable progression prime with a compatible
sign on one uniformly sampled live cell, with replacement.
One implementation selects by rejection on the rectangle,
the other by cumulative live ranks. Cover both cutoffs
442,688,211,600 × 2⁴⁴ and twice this value plus the full
2⁸⁴ endpoint. Test the sampled sign by arithmetic in the
field on a subset. Use the lower of the two resulting mean
floors for each cutoff and pay for all six comparisons.

For H hits use the first integer U greater than H with
U − H − H log(U/H) ≥ 27. The conditional model uses
independent uniform higher coordinates of all odd primes
at each remaining progression prime given their signs,
holding the contribution of two fixed. A compatible strike
has chance 1/t. Jensen and the log bound give a mean floor
of the live count times exp(−52U/2²⁰ × 512/511). Test for
adequate supply through 1,670,000 jobs with expected shortage
at most 500, using a covariance bound for pairs sharing the
same two large factors and telescoping for later gates. Keep
this exercise conditional on the prescribed law for higher
coordinates, terminal yield and recovery. Confirm that any
sensitivity uses the actual proof and screening terms.

## Arithmetic tests after the census

Both sampler floors clear 1.88 million at 84 bits. Test the
combination of two aligned fields with three corrected ones.
Use the same six fixed fields as the earlier signed carry.
Keep the three corrected fields first in the five-variable
matrix, followed by the two aligned ones. Select the three
by equality in the emitted root and octet dispatch. A single
cutoff by field magnitude fails on the largest live C. Test
all possible field lists for scale, determinant and table
conditions. Use the old C = 344S control only where legal.
Check the carry on the observed extremes plus a covering set
for rotation choices, field sizes and power-of-two valuations.
Include a direct short-ring chain, exact checkpoint restoration
and damaged roots. Test dense host transforms for the smallest
and largest live bases, one ordinary square and one twice a
square, with the production layout and independent coefficients.
Check both unsigned and signed charges before using any modeled
timing. No GPU timing credit from host tests.

## Observed supply and arithmetic · December 23, 2026

The two implementations agree on every live bit. A square or
twice a square lets the screen skip 52 of 96 possible prime
divisors below 2³². Checking the full rectangle confirmed zero
hits on those 52. The 44 others left these counts.

| Base class | Distinct | Live through 32 bits | Removed |
| --- | ---: | ---: | ---: |
| Square | 2,865,321 | 2,497,506 | 367,815 |
| Twice a square | 3,060,221 | 2,667,347 | 392,874 |
| Both | 5,925,542 | 5,164,853 | 760,689 |

[Geometry](gfn_family_square_supply.py) selected 2,675 rows
and 3,000 columns. Among 6,203,798 usable positions, 278,256
repeat a base. Distinct p,q identify separate groups since all
other prime divisors of C are at most 2,017. Each p,q occurs
to exponent two, so these bases cannot be the earlier five
single-power bases or fourth powers. In group order the largest
live group has 6,081 entries, with sum of squared sizes
20,130,866,397 over 1,549 groups. The live candidates span
100,000,000 to 100,300,481 digits. The minimum ST/C² is
about 5450.000068134067. The exact interval test uses the
bounds Cᴺ and (C+1)ᴺ at the extremes.

The [forward screen](gfn_family_square_screen.py) counted
810,747 strikes with repeats on distinct bases and 38,227
additional strikes on repeated presentations. In the allowed
class there were 279 zero row keys and zero zero-valued column
keys, all excluded from inverse operations. Of 2,675 direct
controls 324 failed. The [reverse join](gfn_family_square_check.py)
rederived the geometry, checked every allowed and skipped
position in the divisor progression and rejected 352 of its
own 2,675 controls plus 123 of 963 duplicate controls. Both
ordered fingerprints are pinned in the checker.

* Geometry SHA-256, including the raw and owned masks,
  474bca7e1adb7f12ec8ac6c56072d01899a90097f2ecea6ad5ba638908111943.
* Live SHA-256, rows of 375 little-endian bytes,
  372190d01443e4f484b12233bcd80289a75b0395d59fc2c52fa0eae2b0c33566.

## Why the sign and inventory bounds work

For a divisor r, Cᴺ = −1, so C has order 2N. Because 2N
is divisible by eight, two is a square. Thus C is a square,
which forces 4N to divide r−1. Raising the required equality
to t = (r−1)/(4N) gives the sign in the protocol. Dropping
the power of two misses **222,227 actual strikes** in the
first census. The independent later sample found 4,999
missed compatible cases and 4,976 false positives from
the same omission.

In the proposed random model, at each new prime choose a
generator g and write each odd prime input as g to an exponent
whose parity is fixed by its sign. The remaining part after
subtracting that parity and halving is uniform modulo t.
For a base 2ˢA² the exponent of C has these variables with
coefficients four times the corresponding valuations in A.
The requirement Cᴺ = −1 is a congruence modulo 4t. Reduction
modulo four is exactly the sign condition. Once it passes,
division by four gives an affine equation modulo t with unit
coefficient on each large prime. Thus conditional strike
probability is 1/t. Actual powers of two are held fixed.
The model assumes these remaining variables are independent
over odd input primes and over different r.

With different large prime pairs there is a private prime in
each equation, giving independent strikes for that pair of
cells. Within a common group write A = pqu, u odd and coprime
to three. The height ratio below two ensures u identifies C,
because two bases sharing u could differ only by a power of
two. Here u ≤ 883,322, hence every exponent of u is at most
eight. For distinct bases subtract the two equations and put
g₀ = gcd(t, all differences of small odd valuations). At least
one difference is nonzero, so g₀ ≤ 8. The difference equation
has probability at most g₀/t, and the private common large
coordinate in the first equation costs another 1/t. Thus a
pair's excess joint survival over independent survival at
this gate is at most (g₀−1)/t². Telescoping the products gives
the sum of these bounds over gates.

Expand g₀−1 as the sum of φ(e) over divisors e > 1 of g₀.
Fix u. Each such e requires the same e-free part in the other
odd root. Counting multipliers v coprime to six with vᵉ ≤ 883,322,
then subtracting the original, leaves at most 312, 31, 9, 4,
2, 2 and 1 alternatives for e from two through eight. The
[stock script](gfn_family_square_stock.py) sums the reciprocal
squares over passing t from 512 to 32,767 divisible by e,
rounding upward, then adds 1/[e(32768−e)] for the tail.
The ordered covariance contribution per cell is below 0.034874.
Adding diagonal variance at most 1/4 gives the conservative
variance bound 0.287 times the live count. This needs no
assumption of independence among triples of bases.

At any given t the sampler proposes and retains that t with
probability 1/(52t). Counting probable primes can only add
terms to the upper bound on compatible mass. Use the fixed
one-sided Chernoff crossings, then log(1−1/t) ≥ −512/(511t)
and Jensen across live cells. The [two samplers](gfn_family_square_sample_check.py)
and [cost table](gfn_family_square_cost.md) give a conditional
mean floor of 1,894,249 at 83.6875 bits and 1,887,484 at 84 bits.
The expected shortfall at 1,670,000 jobs is below two in both
cases. These are bounds in the specified model. Only the
32-bit population was fully enumerated here.

## Arithmetic and pricing checks

The [host driver](gfn_family_square_arithmetic.py) checks all
1,549 field lists. Its 73 fixtures cover the ten rotation
triples, all 58 aligned field choices and shifts 1 through 32.
Dispatching by exact field identity handles aligned and
rotated fields interleaved in size. The generalized carry uses
the active field product in place of the original constant.

* 1,168 short connected squares and 1,314 checkpoint pairs
  exercised 3,504 corrected planes and 9,344 ordinary planes.
  Both classes of injected root error were detected on every
  corrected plane.
* Generated code matched 128 projections, 128 parity bits and
  1,408 field words. Eight connected generated squares passed
  and eight parity or wrap corruptions failed.
* The full smallest and largest live cases matched 46,137,344
  signed coefficients under undefined-behavior checks with
  10,528 bytes of staging space left. Each damaged-root
  control changed the output. The legacy carry, emit and
  recovery entry points passed, including the previous output
  digest and byte comparisons with the three staged variants.

The [pricing sensitivity](gfn_family_square_cost.md) gives
92,574.928450 conditional T4-years at 83.6875 bits if all
the relevant timings transfer. A 1% relative yield penalty
on this new family erases the projected 0.979538% advantage.
Keep 93,490.705158 as the reference. The [shared-power design](gfn_family_square_dag.md)
still needs matched device timing on the new screen and
connected arithmetic. The [subsequent census](gfn_family_square_census.md)
verifies 4,179,360 survivors at 40 bits. See the
[depth replay](gfn_family_square_cost.md#depth-sensitivity-after-the-40-bit-census)
and [bounds on the sign correction](gfn_family_square_sign.md).

## Reproduction

Use Python 3.12, gmpy2 2.3.2, python-flint 0.9.0 and numpy
2.5.5, assertions enabled. Run the supply, screen, check,
stock and cost scripts with default geometry and pass
`--shortage 2` to cost. Run the arithmetic script with
`--dense`. The stock script reruns the independent sampler.
The legacy controls are gfn_discovery_rotated_carry.py,
gfn_discovery_rotated_emit.py and gfn_discovery_rotated_recover.py.

| Apple M4, one low-priority thread | CPU seconds | Wall seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| Geometry and ownership | 1.44 | 1.54 | 78,610,432 |
| Forward census | 1.53 | 1.63 | 81,395,712 |
| Reverse census | 2.81 | 2.79 | — |
| Combined two-sample replay | 9.29 | 11.50 | 99,844,096 |
| Arithmetic including dense endpoints | 12.67 | 14.00 | 181,092,352 |
| Legacy controls and staged comparison | 2.68 | 3.28 | 84,312,064 |

Pricing timings are in the linked table. Development, pilots
and repeats were additional. No GPU, Colab or reserved outcomes.
