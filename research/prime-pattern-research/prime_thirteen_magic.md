# A prime magic square centered on the eighth prime

The original line has a second path with **12 primes in 13 rows**.
Read the rows in order of increasing integer. Select the number
444 to the left of the center, then the center, then 444 to the
right, and repeat. Only **row 3** fails. Its value is
14,994,127 = 73 × 205,399. The other ten rows after that break
are all prime. Extending once more hits 15,324,013, divisible by 19.

Among all [596 known windows](prime_thirteen.md#where-the-saved-line-ranks)
there is **one complete path** of this type through distance 444.
It starts at 118,091,917. Advance the center by 34,864,830 per
row and use offsets 0, −180, +180 in a repeating cycle. Five
selected primes coincide with the center line. The two paths
together visit 21 different primes.

![The original path and the complete path with their magic squares](prime_thirteen_magic_plot.png)

## Why the eighth prime is the center

Rows 4 through 12 of the original path give the following square.
All three rows, three columns and two main diagonals sum to
**45,431,499**. The middle is the same prime at which the
[three long progressions meet](prime_thirteen_radial.md).

| | | |
| ---: | ---: | ---: |
| 15,174,307 | 15,023,269 | 15,233,923 |
| 15,203,449 | **15,143,833** | 15,084,217 |
| 15,053,743 | 15,264,397 | 15,113,359 |

Write c = 15,143,833, D = 30,030 and h = 444. The three vertical
triples sit at the left on rows 4, 7, 10, in the middle on 5, 8,
11 and at the right on 6, 9, 12. Choose a = D + h and b = 3D.
The nine values are c plus these offsets.

| | | |
| ---: | ---: | ---: |
| a | −a−b | b |
| b−a | 0 | a−b |
| −b | a+b | −a |

Each sum of offsets is zero. This explains the equal sums from
the geometry alone. Primality of each entry was checked separately.

On the complete 13-row path, every pair of rows equally far from
row 7 sums to **654,561,794**. Let c = 327,280,897, D = 34,864,830
and h = 180. With b = 3D the same construction gives **two**
magic squares summing to **981,842,691**. For a = D − h use
rows 3 through 11. For a = 2D + h exchange rows 3 and 11 for
rows 2 and 12, then rearrange the nine entries by the table.
The two squares share seven primes. These equations hold for
any 13 rows with the repeating offsets 0, −h, +h and D > 2h.

## How narrow can the square be?

Keep all nine values within the original 13 rows. Measure radius
by the largest absolute column offset from the original line.
Exclude nine points on one straight line. Otherwise nine consecutive
terms of the original progression already produce an equal-sum
square at radius zero. With the center restricted to an original
prime, exactly three arrangements fit through radius 720, counting
rotations and reflections once.

| Radius | Center row | Center offset | a | b |
| ---: | ---: | ---: | ---: | ---: |
| **444** | 8 | 0 | 30,474 | 90,090 |
| 636 | 10 | 0 | 29,400 | 30,024 |
| 720 | 7 | 0 | 30,750 | 150,150 |

Allowing the center to move gives a minimum radius of **150**,
at row 9, column −72, with a = 30,030 and b = 90,168.
The three horizontal positions are −150, −72 and +6.

For completeness, let the common sum be S. Adding the four
lines through the center counts every number once and the center
three extra times, so 4S = 3S + 3c. Thus S = 3c and every opposite
pair sums to 2c. The corners are two such pairs. Rotate or reflect
to put the two positive corner offsets a < b on top. The remaining
four offsets follow by the line sums. The four positive distances
are a, b, b−a and a+b. Exclude b = 2a to keep all nine distinct.

The [first enumeration](prime_thirteen_magic.py) chooses the two
edge-midpoint distances and recovers a and b by halving the
difference and sum. All opposite distances are multiples of
six. An odd distance would land on even numbers. A distance
nonzero modulo three puts one end on a multiple of three. All
numbers here exceed three. As D is divisible by six this also
restricts horizontal offsets to multiples of six for a center
on the original line.

A second enumeration sieves every integer across the original
span, selects corner vectors directly and checks that their sum
and difference also give opposite pairs. A nonzero determinant
ensures two dimensions. The largest strip tested has 4 × 720 < D,
so equality of these integer sums uniquely fixes the row and
column sums. Both enumerations give the same three solutions.
The integer sieve checks every possible displaced center through
radius 150 as well.

## How often the pattern occurs

At radius 444 the 596 windows contain 838 such squares with a
center on the line. Overlapping windows account for some repeats,
leaving **739 distinct sets** of nine primes. Of the 838, 117
occupy nine consecutive rows and 57 use three offsets in repeating
order. A separate trial-division search starting with corner
vectors gave the same 838 and the same totals for each center row.

Of the 596 windows, 362 have a smaller minimum radius, two tie at
444 and 232 have no square through 444. The other tie begins at
201,410,707 with step 12,942,930. The original is unusual for its
[35 primes in the narrow crop](prime_thirteen.md#where-the-saved-line-ranks).
Its magic square is fairly common at this wider scale.

For a full repeating path, both side columns must avoid divisors
2 and 3, forcing h to be divisible by six. The same is true for
any path missing only one prime. There are 74 such positive
distances through 444, six possible orders per distance and 596
windows, giving **264,624** paths after that filter. One reached
13 primes and 35 reached 12. Row 3 failed twice among those 35.
Row 12 failed most often, six times. The complete path ends at
536,469,877, the largest last term in the archived census.

On the original line alone, widening to every h below half a
row step gives 15,012 paths after that filter. No path reached
13. Exactly three reached 12.

| Repeated offsets | Missing row | Composite |
| --- | ---: | ---: |
| −444, 0, +444 | 3 | 14,994,127 = 73 × 205,399 |
| 0, −1,404, +1,404 | 3 | 14,995,087 = 107 × 140,141 |
| 0, +9,330, −9,330 | 8 | 15,153,163 = 131 × 115,673 |

For h = 444, all six orders combined individually with the center
line miss a residue at every prime. Testing through the number
of distinct positions suffices by cardinality. This leaves room
for other starts to avoid any finite list of divisors. It offers
no guarantee of simultaneous primality.

## Does the path predict another prime?

Hide one selected side value and require all other selected
values to be prime. There are 43 such questions about 40 distinct
numbers. All eight successes come from the same complete path.
Count the other side values with their natural multiplicity.
Each signed row offset occurs in two of the six orders.

| Information already checked | Prime fraction, all side choices | Prime fraction, other selected values prime |
| --- | ---: | ---: |
| Offsets divisible by 6 | 359,902 / 2,293,408 = 15.69% | 8 / 43 = 18.60% |
| Divisors through 13 | 359,902 / 1,311,258 = 27.45% | 8 / 43 = 18.60% |
| Divisors through 719 | 359,902 / 580,456 = 62.00% | 8 / 15 = 53.33% |

The initial advantage disappears after testing just the primes
through 13. Each side column has other known primes and the step
is a multiple of 30,030, so the other values in the same column
already guarantee this much. Removing the complete window leaves
35 questions about 32 distinct values, seven surviving through
719 and zero prime. The comparisons are retrospective and share
values. The pattern supplies no demonstrated prize-search saving.

## Reproduction

Use [the pinned environment](prime_thirteen_radial.md#reproduction)
with Python 3.12, python-flint 0.9.0, gmpy2 2.3.2 and numpy 2.5.5.
Run [the search](prime_thirteen_magic.py) and then
[the figure](prime_thirteen_magic_plot.py) with Matplotlib 3.11.2.
The search checks paths by walking FLINT prime sets and independently
intersecting GMP sets for each of three row classes. It also checks
the reported squares and every high-scoring path by trial division.
The two final runs used 2.25 CPU / 2.39 wall seconds on a single
low-priority M4 thread, peak resident memory 137,658,368 bytes.
Pilots and the independent trial-division census were additional.

## Protocol after spotting the square · December 23, 2026

An initial search by symmetric pair distances found a square of
nine primes at horizontal radius 444 centered on 15,143,833. A
wider search found two further centers by radius 720. The first
square touches nine consecutive rows. Four comparison windows have
a square within six columns. These observations motivated the
following checks.

* Independently enumerate prime pairs in grid coordinates. Use the
  original 13 rows and allow a center at any of their 13 middle
  primes. Require nine distinct primes which form a 3 × 3 magic
  square in some order and span two dimensions in the source grid.
  Count a square once up to rotation and reflection. Verify every
  sum and all nine primes. Find every solution through radius 720,
  check the minimum separately by an integer sieve, and test what
  changes when the center can move off the line.
* Repeat the on-line search through 444 columns in each direction
  on all 596 observed 13-term windows. Report the distribution of
  minimum radii relative to 444 and how many arrangements use nine
  consecutive rows, with the same three offsets repeating in order.
  Count overlapping windows separately and deduplicate by the set
  of nine integers as a check.
* In the original square, extend the repeating horizontal offsets
  both ways and find the first composite on each side. Test those
  same offsets on all 13 rows of each window, in all three phases
  and both directions. Check whether any such 13-row pattern is
  possible at this spacing using just the small prime divisors.
  Count how often any of the radii through 444 produces a full
  13-row sequence of this form on the 596 lines. These are
  descriptive comparisons on previously selected windows.

Use one low-priority thread offline, with FLINT and independent
trial checks. Leave the prize estimate unchanged for these counts.

## Follow-up after finding the 13-row path

The original pattern misses just row 3. Exactly one window gave
all 13 at offsets through 444. Verify the count by independently
intersecting allowed offsets of the row classes instead of testing
each path, and check what the complete path forces around its
middle. Count patterns achieving 12 of 13 too. Widen the original
search to every offset strictly below half the original step,
so each number still belongs to a unique row. Check all six
orientations and independently verify the maxima. Test whether
row 3 is unusual among near misses.

## Leave one neighboring prime hidden

The one complete path contributes eight ways to hide one of its
side primes. Each of 35 near misses contributes its one missing
side value. Count distinct hidden numbers and survival after
trial divisors through 13 and through the previous cutoff of 719.
Exclude the other 13 center values from the prediction targets.
Use every side value with its actual multiplicity in the 264,624
paths as the descriptive comparison. Repeat after removing the
single complete window. No inference from the eight correlated
hits as independent successes.
