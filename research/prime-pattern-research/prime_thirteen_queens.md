# Two mirrored paths through the line of thirteen primes

**Two paths of 13 primes have the same sum, sum of squares
and sum of cubes. Their row-by-row averages give the original
13 primes.** With the diagonal and reflection rules below,
the nearest pair is unique. It reaches 20,436 on either
side of the center column.

[Explore the closest pair and its spacing](prime_thirteen_queens.html#closest-cubes)

The four outer primes in rows 2 and 12 also supply half the
inputs to the closest set of eight primes whose pairwise
averages give the original thirteen.
[Explore the four-by-four table](prime_thirteen_averages.html#eight)
· [Why eight are necessary](prime_thirteen_slopes.md)

**Further results.** On a wider board, one set of 24 outer
primes supports two different matching pairs. The first
appears at radius 910,860. The closest pair with separate
rotation centers appears at 125,880. [Swap six rows](prime_thirteen_queens.html#double)
· [Exact bounds and independent checks](prime_thirteen_asymmetric.md)

## The first match through cubes

The first row has 14,933,473 and 14,933,773. They are
exactly 150 to either side of the original 14,933,623.
The middle row uses 15,113,803 on both paths. Together
the paths and original line cover 37 distinct primes.
Read each row across, without sorting the two outer lists.

| Path A | Original | Path B | A minus original |
| ---: | ---: | ---: | ---: |
| 14,933,473 | 14,933,623 | 14,933,773 | −150 |
| 14,958,043 | 14,963,653 | 14,969,263 | −5,610 |
| 15,012,667 | 14,993,683 | 14,974,699 | +18,984 |
| 15,003,277 | 15,023,713 | 15,044,149 | −20,436 |
| 15,062,227 | 15,053,743 | 15,045,259 | +8,484 |
| 15,081,127 | 15,083,773 | 15,086,419 | −2,646 |
| **15,113,803** | **15,113,803** | **15,113,803** | **0** |
| 15,146,479 | 15,143,833 | 15,141,187 | +2,646 |
| 15,165,379 | 15,173,863 | 15,182,347 | −8,484 |
| 15,224,329 | 15,203,893 | 15,183,457 | +20,436 |
| 15,214,939 | 15,233,923 | 15,252,907 | −18,984 |
| 15,269,563 | 15,263,953 | 15,258,343 | +5,610 |
| 15,294,133 | 15,293,983 | 15,293,833 | +150 |

| Power | Sum on either path |
| ---: | ---: |
| 1 | 196,479,439 |
| 2 | 2,969,717,439,353,365 |
| 3 | 44,888,739,247,674,733,142,983 |

The fourth powers differ in total by 1,261,130,924,467,814,400.
The original line shares the ordinary sum. Its squared sum
is 2,969,715,662,360,317.

Number the rows from −6 to 6. The signed moves reverse
under a half-turn, so on each path opposite entries sum
to twice the center. The weighted moves on the bottom
six rows cancel exactly.

    6×150 + 2,646 + 5×5,610 − 2×8,484 − 4×18,984 + 3×20,436 = 0

This gives equal squared sums by expansion. The symmetry
gives equal cubed sums once the squared sums agree.
Two distances, 18,984 and 20,436, exceed half the original
row spacing of 30,030. The widened array keeps each offset
attached to its original row. All 169 values are distinct.
The viewer's **True gaps** mode shows the physical offsets.

## Inside the original strip

Keep all offsets below 15,015. There is one equal-square
pair among 23,868 mirrored pairs. Remove the middle prime
they share and mix the other 24. They split into two equal
sums in 282 ways. The squared sums alone recover the two
paths uniquely, up to swapping their names. Select **Equal
squares** to see this example.

Each original prime sits halfway between the entries on the
left and right in its row. The labels A and B follow the paths
as they switch sides. For example, the first row places two
primes at a distance of 8,730 from 14,933,623.

| Path A | Original | Path B | A minus original |
| ---: | ---: | ---: | ---: |
| 14,942,353 | 14,933,623 | 14,924,893 | +8,730 |
| 14,957,353 | 14,963,653 | 14,969,953 | −6,300 |
| 14,994,079 | 14,993,683 | 14,993,287 | +396 |
| 15,015,223 | 15,023,713 | 15,032,203 | −8,490 |
| 15,062,233 | 15,053,743 | 15,045,253 | +8,490 |
| 15,075,043 | 15,083,773 | 15,092,503 | −8,730 |
| **15,113,803** | **15,113,803** | **15,113,803** | **0** |
| 15,149,527 | 15,143,833 | 15,138,139 | +5,694 |
| 15,183,457 | 15,173,863 | 15,164,269 | +9,594 |
| 15,198,199 | 15,203,893 | 15,209,587 | −5,694 |
| 15,224,329 | 15,233,923 | 15,243,517 | −9,594 |
| 15,263,557 | 15,263,953 | 15,264,349 | −396 |
| 15,300,283 | 15,293,983 | 15,287,683 | +6,300 |

Each column sums to **196,479,439**. The sums of squares
on A and B are both **2,969,716,287,572,893**, each exactly
625,212,576 above the original. Their sums of cubes differ
by 909,859,392,842,400. The closest any individual path came
to matching the original square sum was a gap of 32,328.

Number the rows i from −6 through 6. Put pᵢ = c + iD with
c = 15,113,803 and D = 30,030. Write the paths as pᵢ ± xᵢ.
Each of the six positive distances h occurs once with each
sign on A, so Σxᵢ = 0. Let S = Σh² over the six distances and
T = Σi xᵢ over the thirteen rows. Expanding the squares gives

    Σ(pᵢ + xᵢ)² − Σpᵢ² = 2S + 2DT
    Σ(pᵢ − xᵢ)² − Σpᵢ² = 2S − 2DT

The paths balance precisely when T = 0. For this pair,

    −9×396 − 2×5,694 + 11×6,300 + 8,490 − 5×8,730 − 2×9,594 = 0.

Each coefficient is the difference between the row using +h
and the row using −h on A. The value 2S explains the excess
over the original. Since S is strictly positive, both mirrored
paths can never match the original squared sum at once.
When T = 0 the cube difference reduces to 6D² Σi²xᵢ.
A half-turn taking each (i,xᵢ) to (−i,−xᵢ) cancels this
last sum automatically.

## What the grid requires

For the original strip select six positive integer offsets
h₁ < … < h₆ < 15,015. The first widened search allows h₆ ≤ 90,089.
Use them, their negatives and zero in increasing order as
the thirteen columns. In the original strip all selected
cells represent distinct integers because adjacent centers
are at least 30,030 apart. In the wider search check
distinctness directly. Both paths go through the middle. A path uses each
row, each selected column and each diagonal in both directions
exactly once, wrapping around the edges. The other path is
its left-right reflection. Every position on both must be
prime. This is the toroidal thirteen-queens condition.

The diagonal test uses **column ranks** j between −6 and +6.
For the equal-square example, the ranks on A from the top are

    5, −3, 1, −4, 4, −5, 0, 2, 6, −2, −6, −1, 3.

Each of j, j−i and j+i visits every residue modulo 13.
The viewer's diagonal buttons display the latter two as
columns. Choose **True gaps** to see the physical spacing.

Uniformly spaced columns cannot work in this strip on the
original line. If their common spacing were h, then for each
prime q dividing 30,030, a spacing coprime to q would place
one entire column on multiples of q. The thirteen consecutive
indices cover all residues modulo q and all the numbers here
exceed 13. Thus h would have to be divisible by 30,030.

## How close can the paths stay inside the original strip?

There are **21,454** choices of columns on the saved line.
Of these, 19,040 give one pair of paths and 2,414 give two.
The densest qualifying board has **93 primes** on selected
columns at distances 3,660, 5,520, 7,770, 10,854, 12,774 and
13,824. The [original 35-prime picture](prime_thirteen.md#why-five-columns-stand-out)
uses consecutive columns, so it answers a different question.

| Conditions on the two paths | Boards | Pairs | Smallest radius | Boards at that radius | Most primes |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mirror pair through the center | 21,454 | 23,868 | 1,824 | 4 | 93 |
| Also symmetric under a half-turn | 747 | 1,287 | 13,236 | 274 | 82 |
| Use ±6 on the first row | 805 | 1,075 | 5,100 | 2 | 89 |
| Use ±6 on the last row | 160 | 320 | 13,236 | 80 | 78 |

The four narrowest boards all use one signed path, up to
reflection. Its ranks are −3, 3, 6, 4, −4, −2, 0, 2, −6, 5,
−5, 1, −1. Choose 150 or 564, then 654, 834, then 1,254 or
1,326, then 1,344 and 1,824. These four choices have 70 to
73 primes. Distance 1,823 admits none.

For a half-turn the opposite rows at distance i must have
all four primes c ± iD ± h. At i = 1 through 6 there are
11, 5, 2, 11, 5 and 7 choices of h. None is shared between
two row pairs. This gives 42,350 assignments before the
diagonal condition. The only options at i = 3 are **13,236
and 14,346**. This forces the larger minimum.

### Why the bottom two corners force the top two

A distance used on two rows must be a multiple of six. On
at least one of those rows both endpoints exceed three, so
odd distances and nonmultiples of three fail. The offset
six therefore occupies ranks ±1 whenever present. Only
rows 1, 11 and 13 on the original line have primes on both
sides at distance six. If rows 11 and 13 took opposite
ranks ±1, the row and column differences would both have
absolute value two, repeating a diagonal. Row 13 therefore
forces row 1. Row 1 can instead be paired with row 11.

Of 174 possible rank patterns through the middle, five
fit these four corners before testing the other primes.
For each rank in turn choose the smallest permissible
distance larger than the previous one. Greedy success gives
a minimum by induction. Greedy failure rules out the pattern
because no other prefix can end at a smaller distance.

| Smallest successive distances | Outcome |
| --- | --- |
| 6, 570, 3,324, 3,804, 6,384 | Next rank has maximum 3,756 |
| 6, 13,236, 13,590, 14,190 | Next rank has maximum 13,944 |
| 6, 5,760, 7,344, 7,554 | Next rank has maximum 3,756 |
| 6, 654, 4,584, 6,300, 6,384, 13,236 | Two patterns fit |

Both survivors have half-turn symmetry. On rows i = 1 to 6
their ranks are (2,4,6,−5,−3,−1) and (2,−4,6,−5,3,1).
The first uses j = 2i modulo 13, so the three permutations
are multiplication by 2, 1 and 3. The viewer shows the
76-prime winner among the 80 smallest corner boards.

## How often does the equality recur in the original strip?

The [596 progressions](prime_thirteen.csv) include overlapping
windows. Each keeps its own D and uses the same offset bound.
Counts include all positive primes in the selected positions,
including any positions outside the original display. The two
paths in a pair are interchangeable.

| Starting line | Pairs | Same sum and squares | Also cubes | Also fourth powers |
| --- | ---: | ---: | ---: | ---: |
| 14,933,623 with step 30,030 | 23,868 | 1 | 0 | 0 |
| 4,943 with step 60,060 | 13,314,536 | 412 | 30 | 0 |
| All 596 windows | 16,005,035 | 505 | 43 | 0 |
| Windows with a match | 596 | 44 | 10 | 0 |

Every one of the 43 cube matches has half-turn symmetry.
All 462 pairs that stop at squares lack this symmetry.
No individual path among the 32,010,070 occurrences matched
its own center line's square sum. The viewer's **Equal cubes**
example has common sums of 4,748,939, 2,391,747,435,493
and 1,353,681,036,108,196,835. These are finite counts,
heavily influenced by one window.

Requiring a half-turn from the start leaves 444 windows with
1,484,729 assignments and 2,086,881 path pairs. Of these
assignments, 709,648 in 364 windows allow a linear path
j = ai modulo 13. The saved line ranks 25th by assignments.
Only the saved line and the one starting at 193,152,983
with step 15,825,810 allow the four original corner positions
under the half-turn requirement. They have 160 and six
assignments, 320 and nine pairs, respectively.

## One exception among the 505 recoveries

Delete the center and mix the remaining 24 numbers for
each equal-square pair. All 505 resulting sets are distinct.
For **504** of them, requiring two equal squared sums alone
recovers the partition uniquely. The other one gives two
answers even with the ordinary sum supplied.

In the viewer choose **Two solutions** and switch to split 2.
This exchanges the following four primes on each path.

| A | B |
| ---: | ---: |
| 7,883 | 2,003 |
| 120,863 | 129,263 |
| 549,683 | 541,283 |
| 602,603 | 608,483 |

Each side sums to 1,281,032 and has squared sum 679,951,782,556.
The exchange keeps every row and column represented but drops
the number of diagonals covered from 13 to 10 in each direction.
For example, on the new A path, rank −1 on row 1 and rank +5 on
row 8 have the same row-plus-column index modulo 13,
since 1−1 = 0 and 8+5 = 13.

## The wider search and why 636 splits appear

All 174 patterns were eligible in the wider search on the
original line. Each rank j has a row a for +hⱼ and a row b
for −hⱼ. Match triples on two integer totals at once, with
weights a−b and a²−b². For both totals to vanish, the first
three distances must cancel the last three. Require the
third distance below the fourth. These tests implement
T = 0 and Σi²xᵢ = 0 exactly. Check the survivors by raising
the actual primes to powers one through four.

Through 90,089 there are 692 arithmetic matches. In 154
a prime repeats among the 24 outer entries or coincides
with an original. In four more only off-path cells cause
duplicates. The **534** remaining boards all have distinct
sets of widths. Every one has half-turn symmetry, even
though the search allowed asymmetric paths. None of the
692 matches extends to fourth powers.

| Match through cubes on the original | Smallest radius | Boards through 90,089 | Primes on the first board |
| --- | ---: | ---: | ---: |
| All 169 values distinct | 20,436 | 534 | 69 |
| Constant step in column rank | 24,984 | 209 | 77 |
| Includes all four original corners | 46,470 | 30 | 79 |

Each minimum is unique. The first solution also minimizes
the radius when only the paths and center line need 37
distinct primes. The other two examples advance by six
and two selected columns per row respectively. The only
three qualifying radii below 30,030 are 20,436, 24,984
and 29,730.

For any half-turn pair, remove the shared center. The
24 remaining primes form six rectangles c ± iD ± h, one
for each i = 1,…,6. Choose 12 to sum to 12c. Inside each
rectangle, taking both signs of h equally often cancels
that distance. One can take nothing, take all four, take
either diagonal or take either horizontal pair. Count
selected pairs with z and the signed sum of their row
indices divided by two with t. The coefficient of z⁶t⁰ in

    ∏ᵢ₌₁⁶ [1 + (2 + tⁱ + t⁻ⁱ)z + z²]

is 1,272. Complementary choices give **636 unordered
partitions**. Additional cancellations across rectangles
are possible. For each of the first three solutions there
are exactly 636 equal-sum partitions. Equating the squared
sums alone, or the cubed sums alone, recovers the unique
partition for each of the three. On the first board with
the four original corners, the viewer instead finds 700
equal-sum partitions.

## Exhaustion and independent checks

The [row search](prime_thirteen_queens.py) fixes the center
and one orientation, rotates masks of forbidden diagonals and
enumerates every remaining placement. Each of 174 patterns
specifies two rows for each absolute rank j. Intersect the
sets of distances giving prime pairs on those two rows, then
take strictly increasing distances across the six ranks.
For the original, 112 patterns can be filled. For opposite
rows the 18 geometric paths up to reflection use 13 absolute
orders. Count increasing selections by adding prefix counts
ending at smaller distances.

The [power check](prime_thirteen_queens_sums.py) splits the
six ranks into two triples. For path-to-path equality match
opposite partial T. To match the original, first require S
divisible by 30,030, since every D is a multiple of 30,030.
Check the full integer condition S = D|T| and compute exact
ordinary powers on the surviving paths. For partitions fix
one prime in one group, then match subset sizes and totals
among the remaining 23. This covers all 1,352,078 unordered
partitions for each 24-prime set.

The [second local search](prime_thirteen_queens_check.py)
sieves the entire interval in units of one and checks all
6,669 possible board values by trial division. It directly
compares ordinary powers and counts possible exchanges of
same-size subsets. The [second panel search](prime_thirteen_queens_panel_check.cpp)
assigns rows in signed column order, tries every distance
and directly tests the moments. It checks both endpoints
of every usable pair by trial division. The two SHA-256
digests below cover the respective 596 output lines, in
the order of the commands with standard input.

~~~sh
python3 -B prime_thirteen_queens.py --panel
python3 -B prime_thirteen_queens_sums.py
python3 -B prime_thirteen_queens_check.py
python3 -B prime_thirteen_queens_radius.py
python3 -B prime_thirteen_queens_radius_check.py
clang++ -O3 -std=c++17 -Wall -Wextra -Werror prime_thirteen_queens_panel_check.cpp -o "$work/panel"
"$work/panel" < prime_thirteen.csv
"$work/panel" --moments < prime_thirteen.csv
~~~

~~~text
8efa2e849b1ebfdc5a45fd794c544bf5a02d676bbbc13a1c4e22cc44c03d3409
dcfed7a8ae9217978b0ff317c86be926dc4a8b64a2f4b61b64c472e839d7941a
~~~

Use Python 3.12 and C++17 with assertions, setting work
to a temporary directory. The viewer runs offline. Its original nine
examples recompute primality, splits and power sums on load
or selection. Browser checks covered all 4,744 splits, both
diagonal views, true distances, and row and cell inspection.

The [wider search](prime_thirteen_queens_radius.py) sieves
each row at multiples of six. Its [independent check](prime_thirteen_queens_radius_check.py)
sieves the whole interval with unit steps and verifies 4,539
distinct board values by trial division.

| One low-priority Apple M4 thread | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Saved line and half-turn panel | 2.85 | 2.95 | 43,401,216 |
| Panel, moment joins and partitions | 4.44 | 4.47 | 27,262,976 |
| Independent saved-line verification | 0.57 | 0.58 | 30,130,176 |
| Independent half-turn panel | 2.07 | 2.09 | 1,589,248 |
| Independent full panel and partitions | 9.26 | 9.41 | 1,982,464 |
| Wider search and partitions | 1.36 | 1.40 | 34,570,240 |
| Independent wider search | 1.01 | 1.03 | 31,866,880 |

Compilation, exploratory runs, repeats and browser checks were
additional. The search used local CPU time only. These identities
come from known primes. A gain in the prize search would require
an independent prediction test on unseen numbers.

## Scope after inspecting the original rectangles · December 23, 2026

For the [saved line](prime_thirteen_positions.md) a pilot
found 42,350 choices of six rectangles centered at 15,113,803.
A choice uses all twelve other rows, two per rectangle,
symmetric about the center. Its widths give six distinct
positive offsets less than 15,015. All four corners of each
rectangle must be prime. Keep the thirteen rows in order.
Read just the selected columns, in increasing order, together
with their negatives and zero. Test whether one can take
one corner in every outer row, plus the center, visiting
each selected column and each diagonal in both directions
exactly once when the indices wrap modulo 13. Reflect that
path horizontally for the second path. The pilot found 747
choices admitting at least one pair of paths.

Two follow-up questions use the same offset limit. First,
test all [596 windows](prime_thirteen.csv) at their own steps,
including the other window with four prime corners at ±6.
Count choices, path pairs, linear choices and minimum radius.
Repeat the counts requiring that the outermost rows use ±6.
Count a pair once regardless of which path is named first.
An offset can be assigned to more than one pair of rows
in principle, so count assignments, requiring distinct offsets
within each one. Count windows with multiplicity as before.

Second, on the saved line, drop the requirement that the two
rows in a rectangle be opposite. Still require a reflected
pair through the center on selected columns, visiting all 13
rows, columns and both families of wrapped diagonals. Count
the pairs and find the smallest radius, also when requiring
the four corners of the original crop. Check the results
independently, including primality and minimality. Show the
selected column indices and the actual offsets so the rank
geometry is explicit. These searches describe known prime
lines. They do not test a prediction of prime yield.

### After the pilot with 23,868 pairs

The sum on each path agrees with the original since it
uses each row and each selected column once. Check the
second and third power sums of both paths against one
another and against the original. If there are no matches
in a comparison, find the smallest absolute discrepancy
in squared sums. For the preceding searches also check
what changes when requiring only the first or only the
last original row to use ±6.

### After finding a single equal-square pair

Among the 23,868 pairs on the original line exactly one
agrees in sums of squares. Its cubes differ. Count mirror
pairs through the center on all 596 windows in the same
radius, including all ways to pair rows. Compare the two
paths through powers two, three, four and five. Compare
each path with the center line through powers two and three.
Check exact equalities by an independent enumeration. These
are counts on a previously explored sample. The earliest
window already contributed most of the half-turn cases, so
report it separately.

### Recovery after seeing 505 square matches

For the equal-square pair on the saved line, deleting
the shared center leaves a set of 24 primes. Its 282
equal-sum partitions into two groups of 12 include a
single equal-square partition. On all 505 matching pairs
test how often the squared sums alone recover a unique
partition, and how often both totals are needed. Count
different placements of a path on the same board separately.
Check repeated multisets. Use a second implementation on
all 505 if affordable.

### Widening the original strip

No pair agrees through cubes on the original line through
radius 15,014. Keep the selected column ranks, the same
thirteen row centers and all the path rules. Allow larger
arithmetic offsets, so a value can now cross into another
original display row. Find the smallest possible maximum
offset for a match through cubes, testing all 174 patterns.
Check any pair with the 24 chosen primes distinct from
one another and the center line, and separately require
all 169 board values distinct. Check half-turn symmetry,
multiplicities at the first solution and fourth powers.
Stop at 90,089 if necessary. This is an arithmetic array
on selected offsets beyond the original display strip.

### After finding the pair at 20,436

Continue the two checks to 90,089. Count pairs passing
the cubic equalities, the distinct-prime test and the
full-board test, including any equalities through power
four. Verify the first linear example and the first keeping
the original corners on both paths together. Test whether
the 636 equal-sum partitions of the three matches below
30,030 are forced by half-turn symmetry alone.
