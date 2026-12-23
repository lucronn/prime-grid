# How close could the 35 prime positions repeat?

[Change the row spacing](prime_thirteen_repeats.html#spacing)
· [All-step proof](prime_thirteen_steps.md)
· [Test as a prize-prime predictor](prime_thirteen_predict.md)

**Five of the 22 neighbors force two copies of the 13-prime
line to stay apart.** Keep the whole center line and those five
prime positions. Wherever two distinct copies occur at row step
30,030, their 13 × 13 squares cannot have even one integer in
common. This includes the blank cells. Each copy can flip in
either axis, independently of the other.

[Remove a neighbor and see the overlaps](prime_thirteen_repeats.html)
· [Original square](prime_squares.md)
· [Earlier result about the L](prime_thirteen_positions.md)

## The five primes

Start at 14,933,623. Moving down one row adds 30,030. Moving right
one column adds one. The center of row 7 is 15,113,803. A is the smaller
twin of the first center. B, C and D form a vertical triplet.
D and E are another twin pair.

| Mark | Row | Column | Prime | Overlaps allowed if removed |
| --- | ---: | ---: | ---: | ---: |
| A | 1 | −2 | 14,933,621 | 12 |
| B | 7 | +4 | 15,113,807 | 20 |
| C | 8 | +4 | 15,143,837 | 8 |
| D | 9 | +4 | 15,173,867 | 5 |
| E | 9 | +6 | 15,173,869 | 8 |

Among all **26,334** choices of five side primes in the saved
square, this is the only set that rules out every overlap by
divisibility. No smaller choice among the 22 achieves it.

Try removing D in the viewer. Put the second center **one row
below** the first and flip the second square top to bottom.
The two frames then share **156 cells**, including twelve of
the thirteen centers. The joint list of required primes misses
a residue modulo every prime. This makes it possible to avoid
any finite list of prime divisors by translating both frames
together. The calculation leaves simultaneous primality open.

The table counts frame placements up to translation. Order the
two centers by increasing value, count the two orientations and
the difference of centers, and use unordered distinct orientations
when the centers agree. The viewer counts orientations even when
the selected subset has a symmetry. The 13 center primes always
stay selected. Unmarked cells can contain any positive integer.

## Why the five suffice

Write the first center as a and use **zero-based** rows r = 0…12
in this proof. With row step s = 30,030, a mark at column x has
value a + rs + x. For a prime p coprime to s this agrees modulo p
with the center at row r + x/s. The inverse of s is −2 modulo 17
and +2 modulo 19.

| Mark | r | x | Row mod 17 | Row mod 19 | Row mod 17 after a left–right flip |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 0 | −2 | 4 | 15 | 13 |
| B | 6 | +4 | 15 | 14 | 14 |
| C | 7 | +4 | 16 | 15 | 15 |
| D | 8 | +4 | 0 | 16 | 16 |
| E | 8 | +6 | 13 | 1 | 3 |

**A single-axis flip is impossible.** The last column plus the
thirteen centers covers all seventeen remainders. A top–bottom
flip is the negative of a left–right flip about the middle, so
it also covers every remainder. Only the original orientation
and the half-turn survive.

In the original orientation only row **14** can be divisible by
17. This also explains the missing prime immediately above B,
at row 6 in the picture. It corresponds to 5 − 2 × 4 ≡ 14.
Its actual value, **15,083,777**, is divisible by 17² and 19.
At 19 the possible zero rows are 13, 17 and 18.

Let c = a + 6s be the middle prime. In the original orientation
the columns −2, 0, 4, 6 force c ≡ 13 modulo 30 by avoiding
2, 3 and 5. The zero rows just computed imply c ≡ 4 modulo 17
and c ∈ {4, 6, 13} modulo 19. A half-turn negates each set
of allowed remainders.

If the frames share any integer, their signed center difference
has the form h = us + v with |u|, |v| ≤ 12.

* **Same orientation.** Both centers have the same remainder
  modulo 30 and modulo 17. Thus v = 0, then u = 0. This would
  be one placement counted twice.
* **Opposite orientations.** Subtract the original center from
  the turned one. Then h ≡ 4 modulo 30 and h ≡ 9 modulo 17.
  This forces v = 4, then u = 7 or −10. But 7s + 4 and −10s + 4
  are 17 and 18 modulo 19. Neither is a possible negative sum
  of two members of {4, 6, 13}. The allowed sums with the minus
  sign are 0, 2, 7, 9, 11 and 12.

A screening divisor could equal the prime on its own site only
for a small start. Direct division and a sieve exclude all thirteen
centers being prime with a first center from 2 through 461. This
covers any required site at or below 455 in this study.

## How unusual is this in the grid?

Use each of the [596 centered windows](prime_thirteen.csv) at its
own row step. Hold every prime mark fixed within its frame and
let the whole frame move to other positive integers. **44** windows
rule out all overlapping translations with the orientation fixed.
Just **three** still do so with arbitrary flips. For these three,
we also minimized the number of necessary side marks by exhaustive
local tests. Small first centers through 76 fail at all three steps.

| First center | Row step | Side primes | Fewest needed | Choices at that size |
| ---: | ---: | ---: | ---: | ---: |
| 14,933,623 | 30,030 | 22 | **5** | 1 |
| 53,796,233 | 27,297,270 | 11 | 9 | 1 |
| 12,982,427 | 12,702,690 | 13 | 11 | 2 |

With the original orientation fixed, the saved square has three
shortest solutions. Each uses row 10, column −2. Take either
(5, −6) and (11, +6), or (8, +4) and (11, +6), or (7, +4)
and (12, +6). In this paragraph rows start at one.

If the surviving marks are chosen by someone else, any **20**
of the 22 suffice for the fixed orientation and any **21** suffice
when flips are allowed. In the latter test exactly three sets of
20 still permit a collision. All three lose D and one of (4, +4),
(5, −6) or (12, +6).

### Could four suffice on another line at the same step?

Yes at the level of admissible layouts. Take any four of the
78 even-offset positions beside a full line at step 30,030.
Of the 526,004 locally admissible quartets, exactly six rule out
all frame overlaps with flips. They form three pairs under a
half-turn. Each entry below gives one member of a pair, using
the row numbers in the picture.

* Column +4 on rows 6, 7, 8 and 9.
* Column +4 on rows 6, 7 and 8, together with (5, +6).
* (3, +6), (4, −2), (6, +4) and (8, +4).

All six forbid a single flip modulo 17. The first two examples
require the composite 15,083,777 in the saved square. No quartet
from the six occurs among the 22 actual neighbors. Of the 41,600
locally admissible triples, 184 suffice for translations alone
and zero suffice with flips. No pair suffices in either test.

## How near can the full pattern come?

For all 35 marks, the table lists **all** center gaps passing the local
checks up to 360,372, the difference between the last and first
integers in one square. The last column gives the first gap
beyond that span. Both copies can move. These are lower bounds
on the distance between actual occurrences.

| Earlier orientation | Later orientation | Allowed positive gaps through 360,372 | First beyond |
| --- | --- | --- | ---: |
| Original | Original | 118,320 · 128,010 · 339,150 | 457,470 |
| Half-turn | Half-turn | 118,320 · 128,010 · 339,150 | 457,470 |
| Original | Half-turn | 59,254 · 70,984 | 410,134 |
| Half-turn | Original | **47,336** | 576,206 |

The intervals from the first integer to the last can interleave
even though the 169 integer positions in each frame are disjoint.
If every blank must be composite, choose a different auxiliary
prime for each blank, larger than the entire span of the union.
Force that blank to be a multiple by a congruence on the first
center. None of the required sites is hit. The Chinese remainder
theorem combines these conditions with any finite prime screen.
Taking a sufficiently large translate makes every forced multiple
composite.

### Three pairs pass separately and fail together

At most two full copies can have all their centers within a span
of 360,372. The pair table admits just one possible triple up to
reversing the whole picture. Place the original at 0, a half-turn
at 70,984 and another original at 118,320. The last gap is 47,336.
Modulo 11 each placement permits these first-center remainders.

| Placement | Allowed remainders for the same first center |
| --- | --- |
| Original at 0 | 1, 3, 4, 8, 9, 10 |
| Turned at 70,984 | 0, 1, 2, 6, 7, 9 |
| Original at 118,320 | 0, 4, 5, 6, 8, 10 |

Every two rows intersect, but no remainder is in all three.
Divisors 31 and 37 also exclude this triple.

## Equally spaced copies

The table gives the **minimum locally admissible positive step**
between centers, always in the original orientation. The middle
case adds to the 13 centers the six primes at +4 on rows 2, 3, 4,
7, 8 and 9. All sites at all reported minima are distinct.
The full pattern requires a gap beyond the first square's span
for k ≥ 3.

| Copies | 13 centers | Centers and two triplets | All 35 marks |
| ---: | ---: | ---: | ---: |
| 2 | 8 | 102 | 118,320 |
| 3 | 246 | 151,164 | 361,940,880 |
| 4 | 21,888 | 7,131,840 | 335,609,680,980 |
| 5 | 3,389,970 | 937,836,960 | 478,715,449,605,750 |
| 6 | 3,389,970 | 26,828,867,730 | 15,884,267,396,455,920 |
| 7 | 100,825,157,370 | 1,680,518,027,370 | 237,919,446,574,588,839,060 |
| 8 | 102,344,685,030 | 189,624,736,617,540 | 895,316,960,835,269,989,096,080 |
| 9 | 4,216,856,186,130 | 7,108,430,976,808,770 | 279,723,663,320,041,423,161,088,410 |
| 10 | 412,364,731,759,680 | 64,739,855,385,348,990 | 8,352,987,171,824,403,581,536,042,980 |
| 11 | 368,835,164,783,013,390 | 199,276,937,444,284,449,750 | 18,489,135,264,367,481,451,421,218,454,920 |
| 12 | 1,773,033,116,720,811,330 | 2,454,711,170,574,782,489,370 | 1,963,880,618,220,827,973,482,064,742,302,810 |
| 13 | 619,119,587,526,342,242,340 | 1,296,006,170,054,126,360,659,830 | 1,688,994,124,767,851,460,784,491,985,558,009,170 |

For example, with three full copies the step must be a multiple
of 2 × 3 × 5 × 7 × 17 × 19 × 23 × 29 = 45,242,610. These primes
admit no nonzero spacing among their possible center residues
for three copies. Of the first seven multiples, 31 rules out
all except the fourth. The fourth fails at 41. The eighth passes
all tests.

## Verification

For offsets S and prime p, write H for the allowed center residues,
the complement of −S modulo p. Two copies with respective sets H
and J pass at gap d precisely when d belongs to J − H. For k
equally spaced copies, H must contain a, a + d, …, a + (k−1)d
for some a. Only p ≤ k|S| need be checked, since fewer than p sites
cannot cover all residues. The Chinese remainder theorem joins
the independent choices for any finite set of primes.

* The [spacing calculation](prime_thirteen_repeats.py) intersects
  rotated bit masks of H. It factors out every forced divisor of d,
  splits the most restrictive remaining congruences into two lists
  of partial Chinese remainder sums and searches consecutive periods.
  Within a period each left entry visits the sorted right list
  cyclically from the lower bound. It stops at the current best.
  Every smaller possibility therefore gets checked. The estimated
  density sets a list size only. The program constructs a witness
  by combining the smallest allowed center residues, then checks
  every required site against the product of the screening primes.
* The [independent check](prime_thirteen_repeats_check.py) scales
  offsets by the inverse of each nonzero spacing modulo p. Each
  required offset now starts a block of k residues. A hole exists
  exactly when a circular gap between consecutive starts exceeds k.
  A separate search enumerates full congruence classes and checks
  2,048 lifts at once. Both methods agree on every minimum, the
  forced factor in all 36 cases and both orders of every orientation pair.
* The [side-mark enumeration](prime_thirteen_repeats_sides.py)
  keeps the largest compatible subsets under inclusion for each
  colliding placement and prime. Intersecting them gives all
  possible failures. A sufficient set contains a mark outside each
  maximal failure. The independent check evaluates all subsets at
  the extreme sizes and their adjacent levels using one bit per
  subset. Failure persists under every deletion.
* The [comparison](prime_thirteen_repeats_general.py) and the
  [independent C++ program](prime_thirteen_repeats_general_check.cpp)
  use FLINT and trial division respectively. The first compares
  allowed center differences, the second rotates occupied residues.
  They agree on all 44 windows, all six quartets and both counts
  of shortest choices in the other two surviving windows.

Run the four Python scripts with assertions enabled in the
[offline environment](prime_thirteen_radial.md#reproduction).
Compile the C++ check with clang++ -std=c++17 -O3 and run it
beside the census CSV. The five final runs used 6.13 M4 CPU
seconds on a single low-priority thread, at most 46,202,880
resident bytes. Compilation, pilot runs and browser checks are
additional. Chromium matched 3,470 placements across 39 choices
including all 32 subsets of A–E and checked widths 320–1,350 px.

The separation rule concerns the positions of ordinary primes.
The prize search receives no timing or yield credit from it.

## Protocol before the calculation · December 23, 2026

Use the prime cells in the 13 by 13 square centered at 15,113,803,
with row step D = 30,030. Use the offsets rD + x, with both r and x
from −6 to 6. For a copy require all marked sites to be prime and
leave the other sites free. Separately check when two copies could
have exactly the original blanks. Keep the usual positive integers,
without folding. Use the [saved square](prime_squares.md) and verify
all 169 labels independently.

* For two copies allow each axis of the second to reverse, keeping
  rows parallel. Find the smallest strictly positive distance between
  centers in each case that passes every local prime-divisor test.
  Include both orders of the two centers. Check coincident centers
  separately. Test every displacement at which the copies share a
  prime site. Report the largest possible intersection, its locations
  and which orientations allow it. If there are no common marks,
  check whether any parts of the two 169-site frames can coincide.
* For two through thirteen copies in a constant-step sequence with
  the original orientation, determine the least positive spacing
  passing every local test. Compare the thirteen centers alone,
  the centers plus the two neighboring triplets, and all 35 primes.
  Allow repeated sites in the union. Also report the least gap
  giving disjoint integer ranges for the full pattern. Identify
  divisors every spacing must have, then check the surviving
  multipliers in increasing order. Prove minimality and give
  witnesses. Check that small positive primes cannot invalidate
  any bound. Use a second, independent implementation.
* Local admissibility means that the union of required offsets
  misses a class modulo each prime. This is a necessary test for
  large prime translates. Passing gives translations that avoid
  any specified finite list of prime divisors. Actual occurrences
  would require separate primality checks. No prime-tuple prediction,
  hardware saving or campaign claim is inferred. This is a finite
  study of a pattern chosen after seeing the grid. Use one offline,
  low-priority CPU thread. Leave the GPU and Colab idle.

### Follow-up after the pair restrictions

The first allowed gaps below the breadth of the square include the
identity 47,336 + 70,984 = 118,320. Allow unequal spacings and either
half-turn at each copy. Count all configurations having their centers
in an interval of width 360,372, modulo translation. Require joint
admissibility, then check the largest configurations directly. Compare
the answer with the fixed orientation. Test how much of the original
pattern is needed for the disjointness conclusion. Keep the thirteen
centers and find the fewest **original side marks** that guarantee
no shared integer anywhere in the two frames for distinct copies.
Compare translations alone with allowing reversals of either or both
axes. Treat a changed orientation at a coincident center as a second
placement. Check both minima independently, including failure at one
fewer mark.

For the axis test let **both** placements use any of the four axis
choices. Include two reversed copies even if neither is in the original
orientation. Alongside the smallest sufficient sets, find the largest
insufficient sets. The latter give the number needed for a guarantee
under arbitrary erasures. Check the pair and triple placements by a
second calculation using direct union of integer offsets. Restrict
these tests to divisibility, without assuming an actual prime copy.

### Comparison after finding the five-mark rule

The minimum in the observed square when both axes can reverse
is the earlier [four-prime L](prime_thirteen_positions.md) plus
the first center's left twin. Give a small direct proof and a
counterexample after dropping each of the five marks. Try to
falsify its uniqueness outside this square. For all 596 centered
windows in the saved census use each window's own step and all
its positive prime marks. Test for disjointness of the frames,
first in fixed orientation, then with independent axis reversals
at both copies. Count windows, including overlapping ones. Test
all 625 relative displacements with an integer in common or use
an equivalent proof. Verify the counts independently.

At step 30,030, use *any* choice of even side offsets in ±1…6
over the thirteen rows with the whole center line. Find the
smallest size able to certify disjointness in the two tests
subject to the marks being locally admissible in the original
orientation. Count all minima, with grid positions distinguished,
and check by a second method. Keep actual prime data, necessary
conditions and geometry separate. No new large scans.

### Follow-up on the three qualifying windows

In each of the other two windows determine the fewest neighboring
prime marks required to force the same disjointness rule, allowing all
four axis choices for both copies. Count ties and check the small
first centers at these steps by direct prime tests. Compare the six
admissible quartets found at D = 30,030 by shape and by the divisor
which prohibits a single-axis flip.
