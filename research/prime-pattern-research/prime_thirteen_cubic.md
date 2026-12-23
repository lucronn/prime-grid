# 178 prime magic squares with the original thirteen on the diagonal

**All thirteen rows, thirteen columns and both long diagonals
sum to 196,479,439.** Every row and both diagonals also have
identical sums of squares and cubes. The thirteen original primes
appear in order on the main diagonal. All 169 entries are distinct
primes between 14,933,623 and 15,293,983 inclusive.

[Explore every square](prime_thirteen_cubic.html)
· [First square as a spreadsheet](prime_thirteen_cubic.csv)

The second diagonal and the twelve outer row sets stay fixed.
The **178 choices for the middle row** give 192 distinct sets of
thirteen primes across all rows and both diagonals. Every set has
its own fourth-power sum. The collection uses 619 primes.

| Sum over one line | Original diagonal | Matching lines per board |
| --- | ---: | ---: |
| Primes | 196,479,439 | 28 |
| Squares | 2,969,715,662,360,317 | 15 |
| Cubes | 44,888,658,676,306,153,618,351 | 15 |
| Fourth powers | 678,550,821,526,548,913,068,213,241,453 | 1 |

Each of the 191 alternatives shares **exactly one prime** with
the original progression. Once that prime is removed, the two
sides have twelve primes each. **Every one of these 191 exchanges
requires all twelve primes on each side to match through cubes.**
There is no smaller nonempty exchange within any one of the
given pairs of sets preserving all three equalities.

## Row eight has no opposite pair

In the viewer, compare **Row 8** with **Original 13**. The
original spacing is 30,030 throughout. Row eight has sorted gaps
from 7,020 to 50,310. Its only common prime with the original is
15,143,833. The original has six pairs adding to twice the center,
30,227,606. Row eight has zero. The sorted primes below let you
check the equality directly.

~~~text
14,933,773   14,983,933   14,993,323   15,012,013   15,038,143
15,078,703   15,103,273   15,143,833   15,194,143   15,221,803
15,244,063   15,251,083   15,281,353
~~~

A smaller exchange can preserve the first sum. For example,

\[
14\,983\,933+15\,103\,273+15\,194\,143
=45\,281\,349
=14\,933\,623+15\,053\,743+15\,293\,983 .
\]

After deleting the shared prime, there are 292 ways to split the
two sides of row eight into two such equalities, counting a split
and its complement once. Zero survive the sum of squares. Across
the collection all 191 examples split at the first sum, in
196,431 ways altogether. Only the middle rows of squares **10,
57, 61 and 104** split through squares, in 5, 2, 4 and 3 ways.
All fourteen fail at cubes.

For the exhaustive check, form all 4,094 nonempty proper subsets
of each twelve-prime side. Index by size and by sums of centered
offsets through the desired power. For equal sizes the binomial
theorem makes these tests equivalent to the ordinary sums. Any
match has a complementary match. Even allowing different sizes
adds nothing here, since eleven times the upper endpoint is less
than twelve times the lower endpoint, and the same separation
holds at every smaller size. A separate enumeration stopped at
size six and halved only the six-against-six count. It agreed
on all three totals. These finite statements concern the 191
constructed alternatives. The [completed four-power search](prime_thirteen_single.md)
identifies the original even if all thirteen entries are hidden.

## How the construction works

Let \(c=15\,113\,803\) and \(D=30\,030\). Subtract c from every
prime. To match the three sums, it suffices for these offsets to
sum to zero, have square sum \(182D^2\), and have cube sum zero.
Opposite pairs cancel in the two odd sums. For most rows start
with seven offsets formed by a triple and a group of four, each
of sum zero. The triple's cube sum is three times its product.
The cube sum of \(u,v,w,-u-v-w\) is
\(-3(u+v)(v+w)(w+u)\). Equating the triple product to that product
of pair sums cancels the cubes. Finish the square sum with three
opposite pairs. Row nine uses a five-entry group and four pairs.

The original arrangement of row eight reused two primes required
by the opposite diagonal. Moving the last two pairs to a new
midpoint, **15,107,563**, resolved the collision. The pair distances
from that midpoint are 114,240 and 173,790. The remaining nine
primes are c plus 390 times the following integers.

~~~text
−333   −261   −194   −90   −27   77   206   334   352
~~~

For the middle row, use c and six opposite pairs \(c\pm6d_i\).
The only numerical condition left is
\(\sum d_i^2=91\cdot5005^2\). The [constructor](prime_thirteen_cubic.cpp)
stores the twelve selected rows and a list of 269 candidate
distances from the search. Joining two triples gives 348 solutions
on that list. Removing conflicts with any of the twelve rows
leaves 178. For example, square 1 uses 21, 654, 18,019, 22,434,
24,555 and 29,124. The 178 are a constructed family within the
specified list. Other choices of distances or outer rows are possible.

With the diagonals fixed, permute each row's remaining entries.
Work inward from the outer columns. For the first eight, sample
choices for seven rows and match the required sum among four
other rows. For the next two, join all combinations of the free
rows in two groups. For the last three columns, enumerate the
remaining permutations within each row. Split the rows into two
groups and match the first two column sums simultaneously. The
last column then has the correct sum by subtraction from the
grand total. This procedure found a placement for every middle
row in 480 trials, at most 20 per square, with 72,280 visits to
the last three columns.

## Independent checks and reproduction

The [independent verifier](prime_thirteen_cubic_check.py) sieves
all 360,361 integers in the interval, finding 21,792 primes. It
checks the identities with exact integers on each of the 178 boards
embedded in the viewer. The 2,314 column occurrences give 2,277
different column sets. All pass the linear sum. None match the
second, third or fourth sum of the original. Seven damaged examples
fail, including a swap preserving the fifteen row and diagonal
tests while breaking two column sums.

~~~sh
rtk proxy nice -n 19 python3 -B prime_thirteen_cubic_check.py prime_thirteen_cubic.csv --boards prime_thirteen_cubic.html
rtk proxy nice -n 19 clang++ -O3 -std=c++17 -Wall -Wextra -Werror prime_thirteen_cubic.cpp -o /tmp/cubic13
rtk proxy nice -n 19 /tmp/cubic13 > /tmp/cubic13.json
~~~

The solver starts from the stored row sets and distance list.
The earlier exploratory counts below describe how those inputs
were found. The solver writes the boards as JSON. The seed is
20,261,223, reset at each middle row. Different standard-library
implementations of shuffle and sort can give different placements.
The archived HTML contains all exact witnesses and works offline.

The single-thread build on the Apple M4 used 0.72 CPU seconds.
The column and center search used 16.36 CPU seconds, 16.50 elapsed
and 63,242,240 peak resident bytes. The shift sweep used another
9.67 CPU seconds. The verifier used 0.35 CPU seconds and
46,841,856 peak resident bytes. Independent subset checks used
1.04 CPU seconds. Exploratory joins and compiler checks were
additional. Headless Chromium used 1.38 CPU seconds in the final
pass and 210,976,768 peak resident bytes. It checked
all 178 board selections and the 28 line controls, seven viewport
widths from 320 to 1,280 pixels, keyboard navigation and CSV
export. These are identities among ordinary primes. They give
no measured acceleration of the 100-million-digit search.

## Question before constructing a square · December 23, 2026

Keep the original thirteen primes in order on the main diagonal
of a 13 × 13 board. Require 169 distinct primes within the original
endpoints. Each of the thirteen rows and the other long diagonal
must match the sums of the primes, their squares and their cubes
on the main diagonal. Check whether all fifteen fourth sums differ.
The [earlier examples](prime_thirteen_pairs.md) fixed two entries
and worked on eleven rows. The [equal-sum board](prime_thirteen_plane.md)
constrains columns too, using just the first power.

Write c = 15,113,803 and D = 30,030. Work in offsets from c.
The target sums are 0, 182D² and 0. For each noncentral row,
try a five-entry group containing the original offset a plus
four new entries x, y, z, w with zero sum and zero cube sum.
The other eight entries form four opposite pairs about c.
With t = z+w = −a−x−y, the product zw must satisfy
tzw = −(x+y)(a+x)(a+y). Test for distinct integral roots and
prime entries. Fill the remaining square budget with two sums
of two squares. For the center try six opposite pairs.
Check whether the twelve noncentral rows can supply six opposite
pairs to the second diagonal, avoiding reused primes. If this
fails, try seven-entry groups and three pairs. A witness suffices.
Independently sieve the interval and verify ordinary integer powers,
positions, disjointness and the contribution of the opposite pairs.
One low-priority thread. No device or prize labels.

## Seven-entry test before searching it

The five-entry approach gave just 15 admissible groups altogether
and none for rows at indices −6, −5, −3, 1 or 6 in units of D.
Next set a+x+y=0 in a seven-entry group and require the remaining
four offsets to sum to zero. Their pair sums r, s, t must satisfy
rst=axy, as follows by expanding the cubes. Enumerate factorizations,
then use three opposite pairs to meet the square total. Look for
a choice with one opposite pair crossing any two rows, giving six
pairs on the opposite diagonal. If the available matches are too
sparse, vary the split or the form of the second diagonal.

## Moving the fixed prime into the group of four

With the fixed prime in the triple, the search produced 631 rows.
There were 176 possible distances with opposite entries in distinct
rows. Of 36 choices of six distances summing in squares to the
target, none covered all twelve noncentral rows. Try allowing the
fixed offset in the group of four as well. Match products of
zero-sum triples to the three pair sums of each four-entry group.
Continue to require the original interval, a symmetric second
diagonal, disjointness and fifteen distinct fourth sums.

## Isolating a single row

The two seven-entry cases give 907 distinct rows in total.
Including the five-entry choices raised the number of opposite
diagonal candidates to 348. Two covered all the required row
indices, but both had collisions between rows. In one of these,
row +1 was the only required row that used the forbidden pair
±25,120 in units of six. Its two prescribed values have offsets
77 and −333 in units of 390. Try seven other primes spaced in
units of 390 with the required first and third sums. Complete
the row with two pairs at the original resolution of six, checking
the remaining square sum. If insufficient, try more free entries.
The target is an explicit square, with no optimality claim.

## Letting the last two pairs move

The centered attempt had 452 groups at the first and third sums
and no completion. Shift the center of the last two pairs by m
units of 390. For the other nine entries use coordinates relative
to that same center. Their required first and third sums become
−13m and −3m × 182 × 77² − 13m³. The square total in shifted
coordinates is 182 × 77² + 13m². Alternate small shifts of either
sign, then try larger ones if needed. Stop after obtaining a
disjoint board with the required power sums.

## Test the columns after finding all fifteen lines

A sweep of shifts through 30 in both directions yielded a board.
The selected row uses m = −16. Of the 348 six-distance patterns,
178 also work in the middle row with these twelve noncentral rows,
and all 178 give different fourth sums. Freeze the first of those,
the twelve selected rows and every diagonal cell. Try permuting
the other entries in their own rows to get the original sum
196,479,439 in every column too. Fill columns in order of decreasing
distance from the middle, leaving the final few for exact joins.
Verify any solution by the independent sieve and integer check. A
successful construction needs no assertion about the total count.

## Replicate with the other centers

The second placement attempt matched all thirteen column sums.
Try the same finite search for each of the 178 middle rows in
lexicographic distance order, resetting the seed at every row.
Use up to 40 trials first and inspect any misses before making
a further attempt. Check every successful placement independently
and count distinct line sets, fourth sums and prime entries across
the collection. The twelve outer row sets and two diagonal sequences
are fixed, while positions away from the diagonals may change.

## Can a row be built out of shorter equalities?

The 178 boards yield 192 row and diagonal sets. For each of
the 191 alternatives, remove its one common prime with the
original. Compare proper nonempty subsets of the same size
on each side. Count how many of the twelve-for-twelve
replacements can be split into smaller exchanges preserving the
first two powers, then all three. For row eight, which has no
opposite pair about the center, check even the first power alone.
Verify the results independently by complementary subsets.
