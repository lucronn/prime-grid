# Four paths through the same primes

**Six rows can swap sides without changing the sum, sum of
squares or sum of cubes.** On the original line of thirteen
primes, this gives four paths with the same three totals.
They form two different mirror pairs on the same columns.
Two is the exact maximum for this line under the rules below.

[Open the board and swap six rows](prime_thirteen_queens.html#double)
· [Inspect the separate rotation centers](prime_thirteen_queens.html#pivots)
· [Change the spacing of the original square match](prime_thirteen_queens.html#narrow)

## Which primes switch?

Read the table down. For the second solution, swap A and B
on the six bold rows. Each original prime is the average of
its two neighbors. Only the center prime belongs to both paths
in either solution.

| Row | A | Original | B | Distance |
| ---: | ---: | ---: | ---: | ---: |
| **1** | 14,969,263 | 14,933,623 | 14,897,983 | 35,640 |
| **2** | 15,187,717 | 14,963,653 | 14,739,589 | 224,064 |
| 3 | 15,697,963 | 14,993,683 | 14,289,403 | 704,280 |
| 4 | 14,112,853 | 15,023,713 | 15,934,573 | 910,860 |
| **5** | 14,386,663 | 15,053,743 | 15,720,823 | 667,080 |
| 6 | 14,999,233 | 15,083,773 | 15,168,313 | 84,540 |
| 7 | 15,113,803 | 15,113,803 | 15,113,803 | 0 |
| 8 | 15,228,373 | 15,143,833 | 15,059,293 | 84,540 |
| **9** | 15,840,943 | 15,173,863 | 14,506,783 | 667,080 |
| 10 | 16,114,753 | 15,203,893 | 14,293,033 | 910,860 |
| 11 | 14,529,643 | 15,233,923 | 15,938,203 | 704,280 |
| **12** | 15,039,889 | 15,263,953 | 15,488,017 | 224,064 |
| **13** | 15,258,343 | 15,293,983 | 15,329,623 | 35,640 |

| Entries summed on each side | Sum | Sum of squares | Sum of cubes |
| --- | ---: | ---: | ---: |
| Six bold rows | 90,682,818 | 1,371,672,422,078,046 | 20,764,744,710,624,905,215,290 |
| Other six outer rows | 90,682,818 | 1,373,274,786,922,854 | 20,837,398,190,420,566,269,762 |
| All 13 including the center | 196,479,439 | 2,973,374,250,123,709 | 45,054,544,200,448,505,517,679 |

The two groups of six rows balance independently. The fourth
power sums are all different. Remove the shared center and
mix the remaining 24 primes. Of the 1,352,078 unordered ways
to split them into two groups of 12, **636** balance the sum,
**four** balance both sum and squares, and **two** also balance
the cubes. Those last two recover the two mirror pairs.

## What the maximum covers

Use the original row centers pᵢ = 15,113,803 + 30,030i,
for −6 ≤ i ≤ 6. Pick six increasing positive integer
distances h₁ through h₆. Take their negatives, zero and the
six distances in sorted order as the columns, ranked from
−6 to 6. A row keeps its center even if its offsets cross
other rows of the original pixel grid. The radius is h₆.

A path uses one prime per row, visits each column once and
passes through the middle. Its two wrapped diagonal indices
j−i and j+i each cover every residue modulo 13 once. Here
j is the column rank. The other path is the reflection across
the middle column and must also consist entirely of primes.
The two paths must agree in sums through cubes. Count a pair
once, whichever path is named first. These are the
[original selected-column rules](prime_thirteen_queens.md#what-the-grid-requires).

For this line, **no six distances support three matching
pairs**, even allowing repeated values. With all 169 values
distinct, the first board with two pairs is unique at
radius **910,860**. It contains 72 primes. The two paths and
their reflections together use the same 24 outer primes and
one center. Adding the original line gives 37 distinct primes.

Write the two primes in row i as pᵢ ± xᵢ. Each h occurs in
the signed moves x exactly once with each sign. Therefore
Σxᵢ = Σxᵢ³ = 0. Expanding the powers shows that agreement
through cubes amounts to two equations.

    Σ i xᵢ = 0                 Σ i² xᵢ = 0

For a centered half-turn x₋ᵢ = −xᵢ, the second equation
holds automatically. In the table the first equation
splits into two identities on disjoint sets of rows.

    6 × 35,640 + 5 × 224,064 = 2 × 667,080
    84,540 + 3 × 910,860 = 4 × 704,280

Swapping the bold rows reverses the sign of the first
identity. The column ranks on the two paths named A are

     1   3   5  −6  −4  −2   0   2   4   6  −5  −3  −1
    −1  −3   5  −6   4  −2   0   2  −4   6  −5   3   1

Both still cover all columns and all diagonals. In the first
arrangement A advances two ranks per row modulo 13.

## How the all-distance check works

There are 174 possible rank patterns through the center up to
reflection. For the two rows a and b using +h and −h, the
coefficients of h in the equations are a−b and a²−b².
Use gaps g₁ = h₁, gⱼ = hⱼ−hⱼ₋₁. All six must be strictly
positive. Taking suffix sums of each equation's coefficients
converts it into an equation on gaps.

The [first implementation](prime_thirteen_spacing.py) begins
with the nonnegative orthant and intersects it with these
equations. At each cut keep rays on the plane and take the
zero-producing combination of each positive and negative
pair. These generate the intersection because the positive
and negative contributions can be matched in pieces. Keep
minimal nonzero supports. If a smaller support exists, one can
subtract its ray until another coordinate vanishes, decomposing
the larger ray. A strictly positive solution exists exactly
when the remaining rays together cover all six coordinates.
Their sum supplies one. Imposing more patterns in turn and
merging identical intersections gives all feasible combinations.

Of 174 patterns, 52 admit at least one choice of strictly
increasing positive widths. Of these, 12 have
centered half-turn symmetry and 40 do not. There are 227
compatible pairs and 330 compatible triples. The triples
need 182 different assignments of rows to absolute widths.

For every used h, both signs must give primes in two different
rows. Odd h makes both endpoints even. A distance indivisible
by 3 forces one sign to give a multiple of 3 in both rows.
The two affected values are different, so at most one can
equal 3. Thus 6 divides h, and positivity gives the full
range h ≤ 15,293,983 − 2.

The [prime search](prime_thirteen_simultaneous.py) sieves each
row across this entire interval. Intersect the lists of allowed
distances over the required rows for each rank. Eliminate
variables with large lists first using integer row operations.
Enumerate the remaining distances, solving each dependent
one as soon as possible. Reject fractions, missing primes
and out-of-order assignments. **Zero of the 330 triples
survive.** Any larger family would contain a triple.

For pairs, search up to the known witness at 910,860.
Reject a distance or twice a distance equal to one through
twelve row steps, since that repeats a board value. Check
all remaining cells for distinctness at the end. Seven of
the 227 pairs share both rows at each rank. Six of these
force at least one of h₅ = 5h₁, 2h₃ = 3h₂ or 2h₆ = 3h₄.
No such choice survives the radius and distinctness checks.
The seventh gives the two identities above.

Even over the full positive range, the three proportionalities
cannot all hold at once with prime positions on those rows.
They individually give eight choices of h₁, two of h₂ and
five of h₄. At h₂ = 60,060 the only smaller h₁ gives
h₅ = 150,150, below the minimum h₄ of 1,412,904. At
h₂ = 5,928,864 the required h₃ of 8,893,296 exceeds even
the largest h₄ of 8,138,616.

The [independent implementation](prime_thirteen_spacing_check.py)
generates the rank patterns using sets, eliminates inequalities
by Fourier–Motzkin and tests every clique in the pairwise
compatibility graph. Of 566 triangles, 330 have a joint
positive solution. A single sieve of numbers 1 modulo 6
and bit shifts supply the prime lists. This check reproduces
the unique minimum and the full triple exclusion.

## The first pair with separate rotation centers

All 692 earlier matches through radius 90,089 had a half-turn
about the middle. Three pairs without that symmetry occur
through 177,906. Each board has 169 distinct values. Even
after pooling the 24 outer primes, no two add to twice the
center. Each pool has only one partition that balances the
squares, and only one that balances the cubes.

| Radius | Prime cells | Equal-sum splits | Rotation centers on the grid |
| ---: | ---: | ---: | --- |
| 125,880 | 77 | 280 | Row 4, columns 9 and 5 |
| 169,644 | 79 | 378 | Row 11, columns 4 and 10 |
| 177,906 | 68 | 385 | Row 4, columns 5 and 9 |

The first uses h = (20,364, 55,986, 80,370, 93,846,
120,246, 125,880). Its two spacing identities simplify to

    15h₁ + 7(h₅−h₂) = 6h₆
    3h₁ + 2h₂ + 3h₃ + 2h₅ + 3h₆ = 11h₄

Its two centered cube sums Σ(n−15,113,803)³ both equal
−2,620,168,787,396,160. A list symmetric about the center
would give zero. Select **Separate rotation centers** and
pick a row to inspect its partners in the wrapped rank grid.

Every one of the 156 patterns without a centered half-turn
has exactly one off-center pivot on that grid. A pivot
(r, jᵣ) obeys j₂ᵣ₋ᵢ + jᵢ ≡ 2jᵣ modulo 13 for every i.
Two different pivots would compose to a nonzero translation.
Its orbit of 13 points would be the whole path, forcing a
straight line modulo 13. The exhaustive count gives 5 such
lines with 13 pivots each and 169 other patterns with one
pivot each. Reflected paths with an off-center pivot have
different pivots. These rotations use column ranks.

The [search](prime_thirteen_asymmetric.py) counts 75,606,155,388
asymmetric prime assignments before the two power tests and
before checking repeated numbers. The gap test leaves
22,006,762,324. Eliminating h₆ allows a join of two widths
against three. The independent check instead joins two
triples on both equations simultaneously.

## The original equal-square ordering is the most constrained

Use **Equal squares · narrow** and **Widen gaps** in the
viewer. The shape stays fixed. For this ordering and its
row reversal, solving the two equations gives

    g₃ = 48g₁ + 3g₂ + 54g₄ + 65g₅
    g₆ = 117g₁ + 9g₂ + 132g₄ + 159g₅
    h₆ = 166g₁ + 13g₂ + 187g₄ + 225g₅

Thus h₆ ≥ **591** for integer gaps, attained algebraically
at widths (1, 2, 172, 173, 174, 591). All other feasible
orderings admit smaller integer witnesses. On the saved
line, each of the two orderings has 24 solutions over the
full range. For each, 22 have all 169 values distinct.

| Ordering | Smallest distances giving a valid board |
| --- | --- |
| Original | 10,854 · 142,986 · 1,274,154 · 1,277,304 · 1,277,976 · **4,259,730** |
| Reversed | 10,434 · 120,894 · 2,021,940 · 2,036,136 · 2,040,786 · **6,868,926** |

Writing the six widths as a through f, the first search
joins 45a + 4b against c − 54(d−c) − 65(e−d) and recovers
f from the last gap equation. The second uses 55c + 11d − 65e
modulo 4 to enumerate a, then solves for b and f. Both use
13c < 4f, which follows directly from the gap formulas.

## If the starting prime and step can change

On one set of six distances the largest possible count of
matching patterns is ten. Equality forces the ratio
1 : 2 : 3 : 4 : 5 : 6. The largest count with unequal spacing
is six, attained only in the ratio 14 : 15 : 16 : 30 : 31 : 58.
These are the only two intersections forcing at least six
patterns. The independent check counts 386 compatible subsets
of size six or more in the first case and one in the second.
For the saved row centers, sieving the allowed integer scales
through divisors 157 and 37 respectively eliminates every
individual matching pattern at those ratios.

Both geometric maxima are attainable on other prime lines.
In fact, a single line can support all 52 possible patterns
if the columns can change between boards. For each pattern
use an integer witness with maximum distance at most 591.
Set the row step to 1,183. The indices 1,183i ± h and the
center column all fit between −7,689 and 7,689. The rows
are disjoint. Take a prime arithmetic progression of length
15,379 and replace each index by its corresponding prime.
This affine map preserves the rankings and all equalities
through cubes. Every cell is prime. Arbitrarily long prime
progressions exist by the Green–Tao theorem. This is an
existence proof. The 591 bound concerns integer index
distances in this construction. [Green and Tao](https://arxiv.org/abs/math/0404188)

## Reproduction

Run in this directory with Python 3.12 and assertions enabled.

~~~sh
python3 -B prime_thirteen_spacing.py
python3 -B prime_thirteen_simultaneous.py
python3 -B prime_thirteen_asymmetric.py
python3 -B prime_thirteen_spacing_check.py
~~~

| One low-priority Apple M4 thread | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Geometry and scales | 0.53 | 0.55 | 34,701,312 |
| Simultaneous matches | 1.94 | 1.96 | 94,453,760 |
| Off-center and fixed-order matches | 0.66 | 0.68 | 84,705,280 |
| Independent checks | 3.89 | 4.01 | 92,045,312 |

Development, repeat runs and browser checks took additional
local time. The offline viewer checked 6,943 partitions across
15 examples at widths of 375 and 1,360 pixels, including
the six-row swap, both diagonal views, rotation centers and
spacing controls. These identities use known small primes.
No improvement to the prize-search estimate has been measured.

## Scope · December 23, 2026

The [first search](prime_thirteen_queens.md) on the saved line
ended with 692 formal matches at radii through 90,089. All had
half-turn symmetry. A pilot using positive gaps and a join
of triples now gives three asymmetric examples through
177,906, the first at 125,880.

Independently check every asymmetric rank pattern through
177,906, including paths with repeated numbers. Check
distinctness on the three paths and on all 169 cells, actual
primality, the first four powers, equal-sum partitions, and
whether either list is secretly symmetric after sorting.
Look for a simple spacing rule for the earliest example.
Check how many rank patterns can work at any scale,
including sharpness when the starting prime and row step
may change. Test whether the same small collection of
column widths can work for multiple patterns. Require
all six widths strictly increasing and keep the wrapped
diagonal rules. For the variable-line question, fit every
width inside half the row spacing.

These are questions about existing prime patterns and
finite integer equations. They use no prize-search labels.

### Shared widths after observing ten matches for even spacing

For h = (1, 2, 3, 4, 5, 6), ten rank patterns fit both
equations. Enumerate the possible combinations for arbitrary
strictly increasing real widths, both with and without equal
spacing. Find the maximum in each case and characterize any
unique maximizing ratios. Check the equally spaced case on
the original line over the entire range where both paths
could be prime, including tiny prime endpoints. If the
unequal maximum forces finitely many ratios, check these too.

### How many pairs can the saved line support at once?

Both maximizing ratios failed on the saved line. Four of
the centered patterns share the same choices of rows for each
width. All four work algebraically if h₅ = 5h₁, 2h₃ = 3h₂
and 2h₆ = 3h₄. Search all positive scales of each relation,
counting exact prime matches. Test all sets of at least five
patterns on the same six widths up to the limit imposed by
positivity. For the four-way search, check the nearest match,
number of distinct boards and individual prime totals if
available. Require all 169 entries distinct for the main
count, and track any exceptions. Check smaller multiplicities
as needed to establish a sharp maximum.

### After the four shared patterns failed

The three proportionality conditions above each have prime
solutions in isolation. Their solutions do not interleave
in increasing order. Test every compatible triple of the
174 rank patterns for possible simultaneous primality at
all radii. If the maximum drops to two, seek a concrete
board with two pairs. Then find the closest such board,
requiring 169 distinct entries. Check whether two different
partitions of the same 24 primes result. An independent
check should cover the upper bound as well as any witness.

### Varying the line

With integer distances and an adjustable row step, find
the smallest common cap on h₆ that lets all 52 feasible
patterns occur, one set of six widths per pattern. This
asks how long a single prime arithmetic progression would
suffice to realize all of them on one center line with
possibly different columns. Give an explicit construction
if the cap is small.

### Returning to the one square match on the original strip

Its ranks (5, −3, 1, −4, 4, −5, 0, 2, 6, −2, −6, −1, 3)
force a sharp lower bound of 591 for h₆ in integer units
if the two sides are to agree through cubes. Can this
same rank pattern, or its row reversal, ever work on the
original prime line? Check all positive widths permitted
by primality for these two patterns. Count matches before
and after requiring all 169 entries to differ.
