# Four moves on the thirteen prime rows

**No single finite additive cube of distinct primes contains
these thirteen numbers, however large the cube.** Three four-move
patterns within the original rows can cover them. Requiring
48 different primes forces an exact split of the original line
at the closest solution. One pattern takes the first four primes,
one takes only the fifth, and one takes the last eight.

[Try all 674 disjoint solutions](prime_thirteen_cubes.html#split)
· [Compare all 14 closest covers](prime_thirteen_cubes.html#close)
· [Find the nearest patterns](prime_thirteen_cubes.html#single)

## A proof beyond the original grid

A proper additive cube starts at an integer b. For each of d
fixed integers choose independently whether to add it. All
\(2^d\) results must be distinct. Here every result must also
be a positive prime. There is no restriction on the number of
moves or the digits of the primes in this statement.

Suppose a cube contains the thirteen originals
\(P_i=14,933,623+30,030i\), for \(0\le i\le12\).
Reverse any negative move by changing the starting point and
swapping take with skip for that move. Now b is the smallest
prime. Delete every move unused in the thirteen representations,
keeping just the face in which those moves are skipped.
All the originals remain. Each remaining positive increment
\(u_j\) occurs at least once in their representations. The largest
prime in this reduced cube is therefore at most

\[
 b+\sum_j u_j
 \le b+\sum_{i=0}^{12}(P_i-b)
 =196,479,439-12b
 \le \boxed{196,479,415}.
\]

The [independent column sieve](prime_thirteen_cube_proof.py)
finds exactly **one** thirteen-prime progression of step 30,030
ending at or below 536,838,145. It starts at 14,933,623.
The [earlier all-step census](prime_thirteen.md) agrees.

Flip every take to skip and every skip to take. A prime p then
goes to \(S-p\), where \(S=2b+\sum_j u_j\) is independent of p.
The thirteen opposites in reverse order form a prime progression
with the same step. By uniqueness they must be precisely the
original thirteen. This forces \(S=30,227,606\), pairing
**15,113,803 with itself**. Complementary choices are different
in positive dimension and cannot give the same number in a
proper cube. This is a contradiction.

The proof works for any odd-length prime progression unique at
its step through the analogous sum bound. Distinct results are
essential. If repetitions are allowed, add any subset of 1, 2,
3 and 6 times 30,030 to the first prime. These 16 choices give
all thirteen primes with repeats at positions 4, 7 and 10.

## The closest partition into 48 distinct primes

The rest of the study has **finite geometric constraints**.
Use the thirteen rows and allow offsets from −15,014 to +15,014
columns. Each move changes row and horizontal offset by a fixed
amount. Each of the three patterns must visit every row, with
sixteen distinct prime sites per pattern. Its radius is the largest
absolute offset. Minimize the largest radius of the three. The
viewer and the following tables use one-based row numbers.

Start each pattern at its first number. Add any subset of the
four listed increments. The 48 answers are different primes.

| Pattern | Start | Add 1 | Add 2 | Add 3 | Add 4 | Original rows |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| A | 14,933,623 | 30,030 | 60,060 | 86,454 | 178,380 | 1–4 |
| B | 14,933,483 | 30,470 | 59,400 | 89,790 | 180,936 | 5 |
| C | 14,931,703 | 30,030 | 60,060 | 120,120 | 152,070 | 6–13 |

For example, starting B at **14,933,483** and taking its first
and third moves gives **15,053,743**, the prime on row 5. Taking
the other two instead gives **15,173,819**. This is 44 less than
the ninth original prime. Every opposite pair in B adds to
30,227,562. Click **Flip all** to see these pairs.

**A and C are forced.** The smallest possible radius with
48 distinct primes is 5,436. Exactly **674** choices for B work.
The example uses the closest B at radius 1,100. If only the
thirteen originals must occur once, 703 choices work at the same
radius. The extra 29 each repeat one prime away from the line.

Row 5 is also the sole switch in the earlier
[three-distance comparison](prime_thirteen_core.md#the-switch-on-row-5).
The two roles have different explanations. There, two side primes
compete for a row. Here the other twelve originals are already
assigned to A and C. A [separate proof](prime_thirteen_locks.md)
explains why every nine-match selection at the earlier distances
can reach every other one by changing one cell at a time.

## How close can a single pattern get?

The original 13×13 square of 35 primes contains **127** distinct
eight-vertex cubes. Of these, 44 lie entirely on the line,
56 contain four of the originals and 27 contain two. No 16-vertex
cube fits inside the square even without requiring all rows.
The three closest 16-prime patterns spanning all rows use
the following horizontal steps. Start on row 1.

| Radius | Starting offset | Row increases | Horizontal changes | Original rows |
| ---: | ---: | --- | --- | --- |
| 238 | +196 | 1, 2, 3, 6 | +42, −60, 0, −198 | None |
| 376 | +196 | 1, 2, 4, 5 | −70, +42, +138, 0 | None |
| 384 | −324 | 1, 2, 4, 5 | 0, +34, +384, −60 | 10, 11 |

These are all the solutions through radius 400. For the nearest,
start at 14,933,819 and add any subset of **30,072, 60,000,
90,090 and 179,982**. The sixteen results include a prime on
every original row. No result is an original prime.

## Why two four-move patterns are insufficient

Orient the four moves to have nonnegative row increases. To
reach all rows the increases must sum to 12. In sorted order
each must be at most one plus the previous sum, or a row is
skipped. A zero leaves only eight possible row sums. The only
surviving lists are (1,2,3,6) and (1,2,4,5).

Some horizontal change is necessary because sixteen distinct
vertices cannot fit on thirteen center sites. Pair vertices across
any one nonzero horizontal move. At most one endpoint of each of
the eight pairs can be on the center. Thus **eight is the maximum**.

For the complete classification, let t be the number of nonzero
horizontal changes. Reversing their signs as needed for this
count makes the weights positive. The subsets producing the
center offset all have the same sum. None strictly contains
another. Each has \(2^{4-t}\) choices for the other moves.

* With one or two nonzero changes, reaching five centers requires
  eight. With two, their magnitudes must coincide.
* With three, reaching five requires three equal subset sums,
  doubled by the free move. Three mutually incomparable subsets of
  three elements are all singletons or all pairs. The magnitudes
  are equal.
* With four, an incomparable family containing a singleton has
  at most four members, by considering the remaining three elements.
  Complementing handles triples. Five or more therefore use pairs.
  Five equal pair sums force all four magnitudes equal and give
  all six pairs.

Hence five and seven are impossible. For six or eight there
is one common magnitude h, necessarily even. After removing
collisions there are 100 normalized six-center patterns and 40
eight-center patterns. Six centers require radius 2h and eight
require h. Testing 375,300 and 300,280 placements respectively
gives **zero six-center cubes and four eight-center cubes**.

| Radius | Original rows | Offset of the other eight |
| ---: | --- | ---: |
| 1,920 | 6–13 | −1,920 |
| 6,176 | 2, 4, 5, 7, 8, 10, 11, 13 | −6,176 |
| 6,618 | 1, 2, 3, 4, 7, 8, 9, 10 | +6,618 |
| 13,080 | 6–13 | +13,080 |

Among these four, the best pairs both miss row 5. The six-center case has
one near miss with 15 primes. Start at offset −3,660 and
pair the row rises (1,2,3,6) with (3,660,3,660,3,660,0).
Row 7 at offset +7,320 gives **15,121,123 = 37 × 408,679**.

## Why the closest covers are forced

Below radius 6,176, C at radius 1,920 is the only way to keep
more than four originals. Three patterns keeping at most four
each would miss at least one. With C fixed, the other two
must cover rows 1–5. At least one must supply three or more
of those five. These are **all** such possibilities through 5,436.

| Radius | Original rows | Repeats with C |
| ---: | --- | --- |
| 4,488 | 1, 3, 4, 6 | 6 |
| 4,900 | 1, 3, 5, 7 | 7 |
| 5,346 | 3, 4, 5, 6 | 6 |
| 5,436 | 1, 2, 3, 4 | None |

Allowing overlaps, the first row of the table achieves the
lower bound of 4,488. Exactly 14 patterns B then supply both
rows 2 and 5. They produce 45 or 47 distinct primes in total.
For a partition, only the last row avoids a repeated original.
This proves the 5,436 lower bound and explains why every remaining
choice must cover exactly the fifth original.

## Reproduction and checks

The [global replay](prime_thirteen_cube_proof.py) handles all
starts through 719 directly. Above this limit any possible start
is coprime to 30,030. For each of 5,760 residue columns it strikes
out multiples of primes through 719 using row indices, intersects
thirteen shifted copies and tests all 284 surviving starts by
trial division. Exactly one survives. The alternate dimension
bound in the protocol also passed.

The [face growth search](prime_thirteen_cubes.py) adds a translated
copy at each move and rejects overlaps. The [cover search](prime_thirteen_cube_cover.py)
anchors two or three original primes, solves linear equations
for the horizontal moves, and tests the remaining free coordinates.
For one anchor it intersects integer bitsets of allowed positions
after each translation. The [second implementation](prime_thirteen_cubes_check.py)
uses a fixed sum of opposite offsets and joins two parallel faces
before reflecting. Seven SHA-256 comparisons agree, including the
actual 14, 703 and 674 sets of companion vertices. Trial division
or FLINT checks the displayed primes.

Run in the [offline Python environment](gfn_fourth_partial.md#reproduction).
The last line also emits the two lists embedded in the local viewer.

~~~sh
nice -n 19 python -B prime_thirteen_cube_proof.py
nice -n 19 python -B prime_thirteen_cubes.py
nice -n 19 python -B prime_thirteen_cubes_check.py
nice -n 19 python -B prime_thirteen_cube_cover.py --viewer
~~~

The four main runs used about 5.15 M4 CPU
seconds, with peak resident memory about 61 MB. Development,
data export, pilots and browser checks are additional. Headless
Chromium checked the controls at twelve widths from 320 to 1,190
pixels. All 688 embedded covers were reconstructed in the browser
and their numbers independently checked by trial division.
No GPU or Colab use. This study establishes an obstruction for
ordinary prime patterns. It provides no measured saving for a
100-million-digit search.

## Questions set after the pilot · December 23, 2026

Keep the [original line](prime_line_13.md) and write cell (r,x)
for 14,933,623 + 30,030r + x. Use rows 0 through 12 and
|x| ≤ 15,014 so that a number belongs to only one cell.
A proper four-dimensional cube has a starting cell and four
moves, taken once or skipped independently. All 16 positions
must differ and be prime. Require every row to be represented.
Measure radius by the largest |x|. Count sets of sites once.

A trial-division pilot retained eight original primes by
starting at (0,−1920) and using moves (1,0), (2,0), (4,0),
(5,1920). It found 127 proper three-dimensional cubes and no
four-dimensional one inside the 35-prime square, dropping
the all-rows requirement. Check both observations.

* Find the nearest all-row cube even if it keeps fewer original
  primes, and count all ties. Use two independent searches, one
  growing faces from individual prime sites, the other intersecting
  possible translations. Require a fresh primality check of hits.
* Prove the maximum number of original primes in a single
  all-row cube and enumerate all such cubes throughout the strip.
  Can two of these cover the original thirteen? If so, report
  the minimum radius, ties and overlap. If two cannot, find the
  minimum number or exhibit an uncovered row. Check the closest
  example using independent enumeration.
* Can one proper cube contain all thirteen original numbers
  in a higher dimension? Seek a geometric obstruction independent
  of primality and state the dimensions it covers. Keep exact
  finite counts distinct from general bounds.

Use inexpensive offline checks of ordinary primes. This is
exploratory geometry, with no prime-prediction claim.

## Extending the cover test after the independent pilot

The reflected-face pilot found four eight-center solutions,
at radii 1,920, 6,176, 6,618 and 13,080. Before searching for
smaller intersections, include **every** possible pair covering
all thirteen, even with unequal center counts. Use the subset
antichain bound to classify any additional shapes necessary for
a pair. Check the counts independently by grouping equal subset
sums and by testing small signed patterns. If no pair works,
test for a minimum cover by three, reporting the precise scope
of the search.

## Minimum radius for three cubes

The first sweep confirmed all four eight-center hits, zero
six-center hits and two triples of eight-center cubes covering
all thirteen. A triple improving on radius 6,176 needs the
1,920 cube because 4+4+4 < 13. It covers rows 5 through 12.
Enumerate every cube through radius 1,920 touching at least
one of rows 0 through 4 on the center line. If a pair among
those covers the missing five, that proves a globally optimal
triple. Otherwise extend only as needed through radius 6,618.
Look for a second enumeration with a different anchoring rule.
Also test whether a single cube can **extend** the original
line across all thirteen rows, via its opposite vertices.

## Distinct primes after the cover search

The first four viable cubes containing at least three of the
first five centers had radii 4,488, 4,900, 5,346 and 5,436.
Only the fourth avoids the compulsory eight. A reflected-face
pilot found 703 partners at this radius partitioning the center
line and 674 avoiding all other collisions too. Verify the
counts and closest companion independently. Check every final
vertex by trial division or FLINT. Determine the exact
relationship between the exceptional fifth row and the earlier
three-distance selection. Extend the opposite-vertex test to
all proper integer subset-sum cubes in the entire grid.

## Global claim to test before the independent line replay

There should be **no finite proper additive cube of positive primes
of any dimension or magnitude** containing these thirteen integers.
Orient increments positively, remove all directions unused by the
thirteen vertices, and bound the new maximum by d times the last
prime, with d the number of remaining moves. Counting distinct
integers forces d at most 28. This puts the reduced cube within
the 536,838,145-number census. Independently search the grid at
step 30,030 by a fresh residue-column sieve, treating small values
separately. Confirm that complementing the vertices forces a fixed
point and check that the distinctness hypothesis is essential.
