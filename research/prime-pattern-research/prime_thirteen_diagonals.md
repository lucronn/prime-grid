# Reading the 13-prime square from diagonal counts

**Two lists of 25 small numbers identify all 35 primes, their
location, the step of 30,030 and even the orientation of the
square.** Erase every cell, including the line of thirteen. Save
only how many primes each diagonal contains. The two lists may
be exchanged and each read backward. Within the original range,
exactly one placement of 13 disjoint rows of 13 consecutive
integers has those counts.

[Try the three moves and inspect the last rivals](prime_thirteen_diagonals.html)

## What you can see without the numbers

In the viewer, move both ends of the line into the left and
right edges of the middle row. Both sets of diagonal counts stay
exactly the same. Two other moves can hide the center primes in
rows 4 and 11. Try all three at once. The center column drops
from 13 marks to **nine**, yet every one of the 50 counts agrees.

Here are the complete inputs in the original orientation. The
first list counts rising sums of the coordinates, the second
counts their differences. Use zero-based row r and horizontal x
from −6 to 6. The index in each list runs from −6 through 18.

~~~text
r + x    1 0 0 0 2 0 2 2 1 1 3 3 4 3 1 1 2 2 2 0 1 1 1 1 1
r − x    1 0 0 1 1 1 1 1 4 2 4 2 3 2 2 2 2 2 1 1 0 0 1 0 1
~~~

A mark denotes a prime. The two lists each sum to 35. The extreme
counts force all four corners. With the orientation fixed and no
arithmetic imposed, **23,020,065,866,688** different binary images
have those counts. Of these, 825,371,960,712 have an entirely
empty middle column and 297,648 have a full one.

The following counts concern binary pictures with the two original
lists. Each image counts once. In the last column we also reveal
the original horizontal row totals.

| Rules | Pictures | Possible middle counts | Pictures with row totals |
| --- | ---: | ---: | ---: |
| Geometry alone | 23,020,065,866,688 | 0–13 | 127,782,789 |
| Parity | 228,000 | 0–13 | 52 |
| Divisibility by 2 and 3 | 8 | 9–13 | 1 |
| All local tests at step 30,030 | 6 | 9–13 | 1 |

## How two small primes reveal the three moves

Write the value at a cell as **a + rD + x**, where a is the first
middle value. The four corners rule out starts 7, 8 and 9 because
one corner would be 1, 14 or 15. All values now exceed three.

An odd step would make every mark lie on the same parity of
r + x. The first list has 21 marks on even diagonals and 14 on
odd ones. A step congruent to 1 or −1 modulo three would make
one residue class of the first or second list a multiple of
three throughout. Both lists occupy all three classes. Thus
**D is divisible by six**, even when its value is hidden.

The corners leave a equal to 1 or 5 modulo six. If it is 5, the
available columns are −6, −4, 0, 2 and 6. On r − x = 2, only
x = 0, 2 and 6 are in bounds. The second list demands four marks
there. So a is 1 modulo six and the five available columns are
**−6, −2, 0, 4 and 6**.

Start with those 65 cells. Whenever a diagonal already has all
its marks, remove its other cells. Whenever the marks needed
equal the available cells, fill them. In simultaneous rounds the
numbers of undecided cells fall from 65 to 36, 24, 17 and **12**.
At that point 29 marks are fixed, nine on the center line.

The remaining twelve cells form three groups of four. Each group
uses two diagonals of each direction, with one remaining mark
needed on each of the four diagonals. Pair the two directions in
either of the two possible ways. The groups have no diagonal in
common within a direction. Thus there are exactly 2³ choices.

Here and in the viewer **rows start at 1**. A coordinate is
(row, offset). Each move exchanges the listed pairs in the
original picture.

| Move | Remove | Add | r + x indices | r − x indices |
| --- | --- | --- | --- | --- |
| A | (1, 0), (13, 0) | (7, −6), (7, +6) | 0, 12 | 0, 12 |
| B | (3, +4), (11, 0) | (5, +6), (9, −2) | 6, 10 | −2, 10 |
| C | (4, 0), (12, +4) | (6, −2), (10, +6) | 3, 15 | 3, 7 |

**A single side count restores the entire picture.** The right
edge contains five marks. Every move adds exactly one there.
Consequently even the yes/no observation “at most five marks on
the right edge” selects the original. This is the only single
side column whose count distinguishes the picture among all eight.

## The two moves that interact modulo 19

For a given step, a pattern passes a local prime test at p when
the 35 offsets rD + x omit at least one residue. Choose the negative
of such a residue for a modulo p. This avoids multiples of p at
every mark. For values above 35 it suffices to check primes up to
31 for this obstruction. A larger prime always has an omitted
residue, and the Chinese remainder theorem combines choices for
any finite collection of primes. Actual primality requires further
testing.

At D = 30,030, the original offsets omit 9 and 16 modulo 19.
A fills both, B opens a new gap at 5 by removing its two
representatives, and C leaves the missing set unchanged.
Therefore A requires B. Exactly the pictures A and A+C are
blocked. The other primes through 31 eliminate none of the six
survivors. With A, B and C all active the only allowed first
remainder is −5, or 14 modulo 19.

With only 2 and 3, an identifying set of horizontal row counts
must observe at least one row affected by each move. The sets
are disjoint, giving 3 × 4 × 4 = **48 minimum triples**. After
the test at 19, B and C can each still occur alone. One clue
from rows {3, 5, 9, 11} and one from {4, 6, 10, 12} suffice.
These **16 pairs** are all the minimum solutions. For example
row 3 has three marks and row 4 has two. They recover the
whole image even with the middle column completely hidden.

Across the [596 complete center lines](prime_thirteen.csv), every
pair of diagonal lists admitted an alternative with a broken
center after local tests at its own step. For 339 windows even
an empty center was possible. Only 15 windows, including this
one, required at least nine center marks. The highest guaranteed
count was 11, in two windows. The 95,498 locally admissible
pictures count once per window. Windows from longer runs overlap.

## Locating the square without a start or spacing

Use the full interval from 1 through **536,838,145**, one
increasing arithmetic grid at a time. Each row contains 13
consecutive integers and all rows are disjoint. This permits
every D from 13 through 44,736,511 and every a from 7 through
536,838,145 − 12D − 6. Summing the number of starts at each D
gives **12,008,125,832,979,511** pairs (a, D). The definition
includes arithmetic row wraps. We impose no center-column count.

If list names and reading directions are lost, the eight
orientations of the square exhaust the possibilities. Four
exchange the horizontal and vertical axes. For a simple transpose,
the second list reverses and the first stays in place. The new
r − x = 8 diagonal needs four marks. For a equal to 1 modulo six,
only the intersections with nonempty r + x diagonals 4, 8 and 16
are possible. For a equal to 5 they are 0, 8 and 12. Both have
only three slots. Reflecting the rows or columns preserves this
impossibility, so all four transposes fail. The other four
orientations each give eight pictures.

For each picture, keep a proposed placement until a **marked**
value has a proper prime divisor at or below the cutoff. A blank
is unconstrained during this search. The table counts combinations
of picture and placement. Different pictures can share an (a, D)
pair. The last column also allows swapping or reversing the lists.

| Through prime | Fixed D and orientation | Unknown D, fixed orientation | Unknown D and orientation |
| ---: | ---: | ---: | ---: |
| 23 | 9,238 | 20,821,105 | 82,530,469 |
| 31 | 353 | 1,480,622 | 5,775,961 |
| 61 | 2 | 4,641 | 18,190 |
| 67 | 1 | 2,625 | 10,303 |
| 151 | 1 | 7 | 20 |
| 181 | 1 | 2 | 4 |
| 197 | 1 | 1 | 3 |
| 199 | 1 | 1 | 2 |
| 353 | 1 | 1 | 2 |
| 359 | 1 | 1 | **1** |

With orientation given, all spacings below 30,030 are eliminated
by 47. With orientation hidden it takes 61. At fixed D = 30,030
with orientation hidden the first unique cutoff is 71.

### The last rivals

* With D and orientation supplied, a = 128,804,233 survives
  through 61. In row 9 at +6, **129,044,479 = 67 × 1,926,037**.
* With just the orientation, a = 54,625,723, D = 10,489,710 uses
  all three moves. In row 5 at +6, **96,584,569 = 197 × 490,277**.
* Without the orientation, a = 258,598,427, D = 6,718,530 uses
  move C followed by a half-turn. Both lists read backward.
  In row 3 at −6, **272,035,481 = 359 × 757,759**. Only 21 of the
  35 proposed marks are actually prime.

Each rival survives every smaller prime in the marked-cell test.
These are exact cutoff results for that procedure. Checking the
survivor by trial division through the square roots verifies all
35 primes and all 134 composites. It recovers **a = 14,933,623,
D = 30,030** in the original orientation. The center terms are
a + rD for r = 0 through 12, ending at **15,293,983**.

## How to reproduce the counts

The [image solver](prime_thirteen_diagonals.py) uses diagonal
intersections. A cell belongs to diagonals u and v if its
coordinates are ((u+v)/2, (u−v)/2). The two indices must have
the same parity. Counting each parity separately gives
17,548,564 × 1,311,792 unrestricted pictures. The independent
[row checker](prime_thirteen_diagonals_check.py) merges partial
images with equal remaining counts and uses cell-by-cell
propagation for the arithmetic tests. Both agree on the full
center histograms, the six surviving images and the 596
window summaries. The [row-total join](prime_thirteen_diagonals_rows.cpp)
and [row-by-row count](prime_thirteen_diagonals_rows_check.cpp)
agree on every entry of the three additional histograms.

The exported images are decoded from the two lists. For each,
the [location search](prime_thirteen_diagonals_location.cpp)
enumerates allowed pairs of residues (a, D) at each prime through
19. Combine them modulo 9,699,690 and visit each representative
within the triangular range of starts and steps. Precomputed
tables check larger divisors. For the small-start boundary,
rows 2 through 13 have values at least 14. These rows alone
force D divisible by 210 and a equal to 103 or 193 modulo 210,
or 17 or 107 after horizontal reflection. In the exceptional
case a = 17, a later row has a proper multiple of 11 for every
D modulo 11. All remaining marks are at least 97. Larger divisor
checks allow a marked value to equal the prime itself.

The [independent location checker](prime_thirteen_diagonals_location_check.cpp)
tests all 36 pairs of remainders modulo six in every orientation.
It then iterates actual steps by 210, expands possible starts at
11, 13, 17 and 23, and applies 19 separately. It divides the
surviving values directly from 61 onward. Both enumerations
agree at every reported common cutoff, including the three
final witnesses. The primary search uses the original numbers
only for the final verification and for comparisons with the
known step.

From this directory, set `work` to a fresh temporary directory.
Use Python 3.12 and a C++17 compiler with assertions enabled.

~~~sh
nice -n 19 python3 -B prime_thirteen_diagonals.py
nice -n 19 python3 -B prime_thirteen_diagonals.py --census
nice -n 19 python3 -B prime_thirteen_diagonals_check.py
nice -n 19 python3 -B prime_thirteen_diagonals.py --export "$work/patterns"
clang++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=undefined prime_thirteen_diagonals_rows.cpp -o "$work/rows"
clang++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=undefined prime_thirteen_diagonals_rows_check.cpp -o "$work/rowverify"
clang++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=undefined prime_thirteen_diagonals_location.cpp -o "$work/loc"
clang++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=undefined prime_thirteen_diagonals_location_check.cpp -o "$work/check"
nice -n 19 "$work/rows"
nice -n 19 "$work/rowverify"
nice -n 19 "$work/loc" "$work/patterns"
nice -n 19 "$work/check"
~~~

The eight final computations took 10.75 CPU seconds on a single
low-priority Apple M4 thread. Peak resident memory was 79,839,232
bytes. Compilation, pilots, development and browser checks were
additional. Chromium checks covered all eight switch combinations
and four locations at 320, 375, 850 and 1,360 pixels, plus the
diagonals through all 169 cells. No GPU or cloud compute was used.

The input counts depend on knowing which small integers are
prime. They reconstruct this observed square within the tested
range. A predictive advantage for larger prime searches remains
unverified.

## Plan before computation · December 23, 2026

Hide every cell of the original 13 × 13 square, even the middle
column. Keep only the two sets of 25 counts along the diagonals
of slopes +1 and −1. A mark at row r (0 through 12), horizontal
offset x (−6 through 6), contributes once at r + x and once at
r − x. Preserve orientation. Count *binary pictures*, counting an
image once however many placements it admits. Do not require a
middle mark, a line, a prescribed number of nonempty columns or a
particular start. Count all possibilities, then impose necessary
conditions for a prime picture at the given step, without the
starting number. Compare the number of surviving images, how many
middle marks could be missing, and which cells are forced.

For local admissibility take the numbers on all marks to exceed
the number of marks. At each prime p up to the number of marks
the offsets rD + x must miss a residue modulo p. No larger p can
block all translations. Require the same row step D but allow the
unknown translation to vary. Blank cells carry no arithmetic
constraints. Check parity and divisibility by three separately.
For comparison, release all arithmetic constraints, and also test
whether giving the 13 horizontal row counts in addition to both
diagonals would suffice. If there are competing pictures, seek
the fewest additional row counts forcing the line and the entire
image after the local test. Find explicit alternatives where
possible. Distinguish actual prime occurrences from local tests.

Use all [596 windows](prime_thirteen.csv) with their own D as
descriptive comparisons if affordable. Count windows inside long
runs separately. Check results by an independent algorithm and
separate primality checks. Use a single low-priority CPU thread
for each run, sequentially, with no GPU, Colab or prize data.
This is a reconstruction experiment on ordinary prime positions.

## Follow-up after the eight pictures

The two sets of diagonal counts permit eight images after the
tests at 2 and 3. They differ by three independent exchanges of
two marks each. At D = 30,030, six remain after the test at 19.
Check the residue explanation for each exchange. Verify the fewest
additional row counts before and after the mod 19 test. Examine
whether one side column count suffices.

Now hide **both** the first number and the row spacing. Consider
every increasing placement n(r,x) = a + rD + x with D ≥ 13,
a ≥ 7, a + 12D + 6 ≤ 536,838,145. The rows must be disjoint.
Do not assume a central line, a wheel spacing, the 35 actual sites,
or the primality of any unmarked cell. Include the cases where a
mark equals a small divisor. Count placements giving the exact
pair of observed diagonal count vectors, and report what local
tests alone can force, including any possible smaller spacings.
Try to locate the square using only small divisors. Confirm every
survivor with independent arithmetic. If full enumeration proves
expensive, bound a subset explicitly and state its limits. Compare
with the known-step case. These are retrospective uniqueness tests
on a fixed finite range.

## Orientation test before rotating the diagonal data

Remove the names of the two lists and the direction in which each
was read. Keep the order inside each list up to reversal. There
are eight choices, including interchanging the lists. Classify
them via the symmetries of the square. Reconstruct every permitted
image at 2 and 3 in each orientation before using the higher tests.
Try to recover the orientation along with the start and spacing.
Keep the same positive steps, interval, and treatment of small
primes, and determine the first consecutive prime cutoff that
leaves just one candidate when screening the 35 proposed marks.
