# How a 15-row pair would have to sit on the grid

## Protocol before enumeration · December 23, 2026

Use the fixed row step D = 30,030 and two columns at even distance
g from 2 to 12. A start a gives h rows with endpoints a + iD and
a + iD + g for 0 ≤ i < h. The [earlier limits](prime_thirteen_parallel.md#shorter-prime-rectangles-in-the-original-grid)
for these gaps are 12, 8, 11, 15, 13 and 9. Reproduce them by
finding the longest circular gap between the two rows forbidden by
each odd prime outside D. Independently count admissible starts
directly. Rule out exceptions when an endpoint equals a small
prime. Evaluate the common factors of the **center** of each
shape, recording which primes leave only a single residue at the
ceiling. In particular, check whether 17, 19 and 29 force the
center, the two flanking rows and the intervening sites four rows
above and below the center of a 15-row pair at gap eight.

Count gap-eight starts by their ability to certify that every
intermediate number is composite using just the primes of D.
Compare a direct wheel with a count by inclusion and exclusion.
Classify the [two record starts](prime_thirteen_records.md#why-the-pairs-repeat)
by the smallest sufficient prime cutoff and explain the shared
remainder modulo 2,730 after accounting for the two orientations
of the 5, 3, 7 pattern. This is a retrospective residue count.

For gap eight at heights 7, 9, 13 and 15, find the smallest cutoff
that can certify all intervening composites when the primes of D
alone cannot. Require each endpoint to avoid every prime through
that cutoff. Bound the number of rows one extra prime can cover,
tighten for any forced collisions and seek matching examples
by assigning distinct primes to the rows of one uncovered column.
Check both the lower bound and a constructive upper bound. Verify
certificates as concrete integer translations with direct division.
Allow the other interior sites to be covered by D. These examples
test local divisibility only. A pair of prime endpoints can be
consecutive even when the chosen cutoff does not certify it.

Use a single low-priority CPU thread and exact integer calculations.
No additional large-range scans or prize data. A local pattern is
useful for the ordinary grid only unless a separate test shows a
gain for selecting or verifying individual prize candidates.

## Refinement after the first matching failed

The count treating every prime with several available residues as a
potential interior divisor was too generous at height 13. In the
matching graph for that shape, 59 has no edges. Since D ≡ −1 modulo
59, a factor 59 anywhere between the columns would also hit one
endpoint when h ≥ 8. Repeat the matching with a capacity of zero for
a prime which cannot cover any row of the uncovered column. Test the
reflection for the other column. For the four fixed heights enumerate
all primes above 13 barred from column +2 by factoring differences
from its first site to the endpoints and checking every possible
row. Cross-check the list by factoring differences from the last site
and testing containment of whole translated columns. Verify the
implications for 59 on the previous seven- and nine-row records.
Keep the distinction between prime endpoints and endpoints passing
a finite test.

## Generalization after the four checks

The lists for heights 7, 9, 13 and 15 suggest that for each
k ≤ h/4, the new excluded primes divide kD − 2 or kD + 2.
Prove or disprove this equivalence for all heights 2 to 15 for
column +2 and hence its reflection +6. Test both lists for all
fourteen heights, including the small-start exceptions. For
all such factors also test exclusion at +4, and for the factors
of D ± 1 check every site in the entire nine-column rectangle.

## A restriction visible in the nine pairs

**All 81 cells in the [nine-row example](https://lucronn.github.io/prime-grid/milestones/#nine-pairs)
avoid divisibility by 59, 509 and 30,029.** The two prime columns
eight apart force this across the seven columns in between. Already
at height eight, D ≡ −1 modulo 59 and 509, and D ≡ 1 modulo 30,029.
For example, a multiple of 59 at offset x in row i would have a
multiple of 59 at the left end of row i − x or the right end of
row i + 8 − x. At least one row exists. The seven-row record
also avoids 59, although its height alone allows a multiple.

The same reasoning identifies every prime above 13 that a local
test forbids throughout column +2, and hence +6, for gap eight.
For **2 ≤ h ≤ 15** these are exactly the prime divisors above 13
of kD ± 2 with 1 ≤ k ≤ ⌊h/4⌋.

| Rows | Additional primes excluded starting at this height |
| ---: | --- |
| 4 | 1,877 and 7,507 |
| 8 | 59, 509 and 30,029 |
| 12 | 101, 223 and 11,261 |

For sufficiency, take kD ≡ 2 modulo p. An interior site at
offset 2j, for j from 1 through 3, coincides modulo p with the
left endpoint jk rows later and the right endpoint (4 − j)k
rows earlier. These row indices differ by 4k, so at least one
is in range. Reverse time for kD ≡ −2.

For necessity, multiply offsets by the inverse of D modulo p
and put I = {0, …, h − 1}. Let d represent 2/D with least
absolute value. Reversing all rows allows d > 0. The forbidden
condition is I + d ⊆ I ∪ (I + 4d) modulo p. For p > 3h,
I + d does not wrap. If d ≥ h the two intervals I and I + d
are disjoint. Containment would require I + d = I + 4d,
which cannot occur. Thus d < h. The interval starting at
4d modulo p must cover h through d + h − 1, so its starting
residue lies from d through h. A wrap would give 4d − p < d.
Hence 4d ≤ h and k = d works. Direct containment tests handle
the primes up to 3h. For a prime outside this list there is
a translation modulo that prime with a multiple in column +2
and none in either endpoint column. This is a local statement.

The [enumeration](prime_thirteen_ceiling.py) verified both
directions for all fourteen heights. It used differences from
the first site of column +2 and, independently, from the last.
Each excluded prime must divide one such difference at both
ends. Trial division ruled out every exception in which an
endpoint equaled an excluded prime.

## Where a taller pair could fit

For the [six gaps](prime_thirteen_parallel.md#shorter-prime-rectangles-in-the-original-grid)
the same local height limits apply when every pair must be
consecutive. In the last two columns count starts modulo 30,030.
Eligible starts avoid the primes dividing D at both endpoints.
Certified starts also cover each intervening site by those primes.

| Gap | Height limit | Primes blocking the next row | Forced center divisor at limit | Eligible | Certified |
| ---: | ---: | --- | ---: | ---: | ---: |
| 2 | 12 | 17 | 51 | 1,485 | 1,485 |
| 4 | 8 | 17 | 102 | 1,485 | 1,485 |
| 6 | 11 | 17, 19 | 646 | 2,970 | 1,690 |
| 8 | **15** | 17, 19, 29 | **28,101** | 1,485 | 394 |
| 10 | 13 | 17 | 102 | 1,980 | 438 |
| 12 | 9 | 17 | 17 | 2,970 | 188 |

At p outside the wheel the two forbidden row indices are
g/D apart modulo p. If that separation is r in 1 through p − 1,
the longest interval missing both is max(r, p − r) − 1.
Testing through 31 suffices because a pattern with 2h sites
cannot cover more than 2h residues. Trial division excluded
every start through 31 at each stated height, handling the
possibility that a multiple is the prime itself. The code
combines one certified class with allowed starts at every
remaining prime through 31 by the Chinese remainder theorem.
The resulting progressions force all intervening sites to be
composite and have no fixed prime divisor across the endpoints.
Actual occurrence at each height limit remains open here.

The geometric center is t = a + (h − 1)D/2 + g/2. Reflection
in t preserves the shape. If an odd prime allows just one
translation, the corresponding center residue equals its own
negative, so that prime divides t. A factor of two follows
when t is even.

At gap eight and height 15 the center is **a + 210,214**.
The forced residues of a modulo 17, 19 and 29 are 8, 2 and 7.
The center is also divisible by three. It is an odd multiple
of 28,101, at least 252,909. In the table, row zero denotes
the central pair, so the observed rows of such a shape would
run from −7 to +7.

| Relative row | Position on left | Divisor | Position on right | Divisor |
| ---: | --- | ---: | --- | ---: |
| −8 | t − 8D − 4 | 17 | t − 8D + 4 | 551 |
| −4 | t − 4D − 2 | 17 | t − 4D + 2 | 551 |
| +4 | t + 4D − 2 | 551 | t + 4D + 2 | 17 |
| +8 | t + 8D − 4 | 551 | t + 8D + 4 | 17 |

Here 551 = 19 × 29. **Both columns must stop at both ends.**
At rows −4 and +4 these divisors sit inside the gap. Modulo 23
there are seven choices for a. Of the 6,469,693,230 starts in
one full period through 29, exactly 10,395 avoid all those primes
on the thirty endpoints. Exactly 2,758 also certify all 105
intervening sites as composite by those same primes. The direct
period count and the independent products 1,485 × 7 and 394 × 7
agree.

## Which repetitions carry extra information?

At gap eight, offset +4 always has divisor three. Among the 1,485
eligible classes, offsets +2 and +6 both remain uncovered in 189.
Exactly one remains uncovered in 902, split evenly. For each of
the two offsets individually, 640 survive. Inclusion and exclusion
thus give 1,485 − 2 × 640 + 189 = 394 certified classes.

Of those 394, **198** need divisors only through seven, another
110 need eleven and the remaining 86 need thirteen. The first
198 split evenly into the two mirror patterns 5, 3, 7 and 7, 3, 5.
The [seven- and nine-row starts](prime_thirteen_records.md#why-the-pairs-repeat)
both choose 5, 3, 7, equivalent to a ≡ 113 modulo 210 among
eligible starts. After fixing this orientation, just **one more
residue**, modulo 13, explains the match at 1,583 modulo 2,730.
It selects nine of the 99 classes with this orientation. The
records were selected for height, so these fractions describe
residue classes rather than a significance test.

## When the wheel leaves an opening

Suppose every row holds consecutive primes, yet the primes of D
leave an interior column uncovered. At least one intervening
composite must then have a least prime divisor **at least** the
cutoff below. Each bound is sharp for the finite divisibility
test that keeps the endpoints free of every prime through that
cutoff. The examples are start residues modulo the product of
all primes through the cutoff. Adding that product makes every
intervening factor proper.

| Rows | Cutoff | Example residue |
| ---: | ---: | ---: |
| 7 | 41 | 207430771097579 |
| 9 | 47 | 437812235993632529 |
| 13 | 71 | 173181689261946854106858269 |
| 15 | 83 | 170881452876665617768205410706849 |

By reflection take +2 as the open column. Each prime above 13
covers at most one row there. For seven or nine rows the seventh
or ninth such prime suffices. For thirteen rows 59 is unusable,
so the fourteenth is needed. At fifteen rows 59 remains unusable
and both 19 and 29 cover the very same row, forcing a seventeenth
prime. The code assigns distinct divisors to rows, combines the
residues, then checks every integer in the resulting rectangle
by direct division. It excludes starts up to each cutoff by trial
division for the prime-endpoint claim.

The calculations used one low-priority M4 thread and Python's
standard library. The final check took 0.45 CPU and 0.53 elapsed
seconds with 17,547,264 resident bytes at peak. Including the initial
failed matching and reruns, four executions took 1.60 CPU and
1.89 elapsed seconds. The earlier nine-row record stands. These
conditions constrain ordinary prime constellations. They supply
no measured saving in the prize search.
