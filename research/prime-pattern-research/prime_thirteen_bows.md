# Nested curves around the thirteen primes

**There are 123,283 ways to keep the original thirteen in the
middle of a 13 by 13 table of distinct primes, keep the mirrored
gap rules below, and give all 28 lines a prime average at the
minimum radius of 7,020.** Across every one of them, the column
just left of center averages **15,110,437** and the one just
right averages **15,117,169**.

[Explore all 123,283 tables](prime_thirteen_bows.html)
· [First table as CSV](prime_thirteen_bows_means.csv)
· [Closest without the average condition](prime_thirteen_bows.csv)
· [Original line](prime_thirteen.md)

![Tables 1 and 9,139 have two different sets of thirteen primes in column six. Both sets sum to 196,435,681.](prime_thirteen_bows.png)

Choose **Compare tables → Same averages** in the viewer.
Switch between tables 1 and 9,139. **All thirteen numbers change
in each of columns 6 and 8**. The left columns each sum to
196,435,681. The right columns each sum to 196,523,197.
In both tables, the 169 entries plus the line averages give
**183 different primes**. The comparison uses the actual entries
of each column in row order.

## How the spacing works

Start with \(p_i=14\,933\,623+30\,030i\), for \(0\le i\le12\).
Keep each \(p_i\) in column 7. Select six increasing distances
on each row and place primes at those distances on both sides
of the original. Horizontal spacing can vary with the row.
Each of the 13 rows consists of 13 selected primes. For each
pair of columns, its distances from center, denoted by \(d_i\),
must satisfy

\[
2d_i>d_{i-1}+d_{i+1}.
\]

This makes the gaps between successive primes down a left
column strictly increase and those down its mirror strictly
decrease. The gaps of the two columns at each step add to
60,060. For example, read columns 1 and 13 of table 1 downwards.

~~~text
Left   27,882  29,130  29,514  29,526  29,694  29,850  30,060  30,084  30,582  30,654  31,254  32,280
Right  32,178  30,930  30,546  30,534  30,366  30,210  30,000  29,976  29,478  29,406  28,806  27,780
~~~

The radius is the largest distance on either side. With the gap
rule alone, **5,856** is necessary and sufficient for the six
pairs. The row averages are the original primes by symmetry.
Requiring all column averages to be prime increases the minimum
to **7,020**. Requiring both long diagonal averages to be prime
costs zero additional width. These minima apply to this ordered,
mirrored construction. The original [35-prime square](prime_thirteen.md#where-the-saved-line-ranks)
uses consecutive integers within six places of the center.

## The fourteen additional primes

Let \(c=p_6=15\,113\,803\). In table 1, the six mirrored
column averages are \(c\pm k\) for k equal to 3,366, 3,924,
4,200, 4,710, 5,046 and 5,520. The two long diagonal sums
are 196,479,751 and 196,479,127. Dividing by thirteen gives
**15,113,827 and 15,113,779**, exactly 24 to either side of c.
All fourteen are primes outside the table.

The center column and the middle row both average to c.
Every row average is already a table entry. Thus 27 distinct
averages and 14 additional primes are the largest possible
numbers. Of the 123,283 tables, 114,848 attain 27 different
prime averages. **18,895** also reach 183 distinct primes overall.

| Prime averages outside the 169 cells | 6 | 8 | 10 | 12 | 14 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tables | 219 | 3,829 | 38,706 | 61,634 | 18,895 |

A full [independent replay](prime_thirteen_bows_means_check.cpp)
inspected all 51,246,084 tables satisfying the row and column
conditions. The following counts use the signed offset from c
of the average on the diagonal from upper left to lower right.
The opposite diagonal has the opposite offset.

| Offset | −360 | −300 | −126 | −24 | 0 | +24 | +126 | +300 | +360 | +720 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Tables | 7 | 120 | 2,440 | 5,302 | 8,435 | 7,083 | 47,332 | 4,635 | 5,818 | 42,111 |

## Twenty-three fixed cells, at least twenty-five matches

All 123,283 minimum tables draw from 465 distinct entry primes.
The 13 originals and these **ten other entries** occupy the
same cells in every table. Rows and columns here count from one.

| Row | Columns | Distance | Left prime | Right prime |
| ---: | --- | ---: | ---: | ---: |
| 7 | 1 and 13 | 7,020 | 15,106,783 | 15,120,823 |
| 7 | 2 and 12 | 6,954 | 15,106,849 | 15,120,757 |
| 8 | 1 and 13 | 6,990 | 15,136,843 | 15,150,823 |
| 8 | 2 and 12 | 6,714 | 15,137,119 | 15,150,547 |
| 8 | 3 and 11 | 6,366 | 15,137,467 | 15,150,199 |

There is another constraint on *pairs* of tables. Inspect
three distances that can each vary. The [complete enumeration](prime_thirteen_bows_compare.py)
gives only four possible triples.

| Row 7, columns 4/10 | Row 5, columns 1/13 | Row 9, columns 1/13 | Tables |
| ---: | ---: | ---: | ---: |
| 5,856 | 6,504 | 6,936 | 62,241 |
| 5,916 | 6,504 | 6,936 | 53,075 |
| 5,856 | 6,300 | 6,936 | 7,959 |
| 5,856 | 6,504 | 6,570 | 8 |

Every table has at least two distances from the first triple
in their listed positions. Any two subsets of size two out
of three intersect. Therefore **every two tables match on at
least one further mirror pair**, making at least 25 cells in
total. Tables **36,643 and 40,656** attain the bound. Only the
outside pair on row 9 is shared beyond the 23 fixed cells.
In the viewer choose **144 cells change** to compare them.

Restricting both tables to 183 distinct primes raises the
minimum to **27 matching cells**. Exactly 635 unordered pairs
achieve it, including **36,561 and 55,639**. For each table
keep three sets of earlier tables that agree on at most zero,
one or two variable distances so far. At a position with
equal-value set E, replace set j by its difference with E
union the old set j−1, treating set −1 as empty. Process all
73 variable distances. The three totals are 0, 0 and 635.
The displayed examples were independently compared cell by cell.

Of the 18,895 tables with 14 extra primes, 847 replace both
adjacent columns of table 1 completely. At most 132 cells
change in such a switch. Three achieve it, the first being
9,139. In the full collection there are 14,619 choices,
with a unique maximum of 138 changes at table 9,120.

## Why the column averages are fixed

Write \(d_{i,j}\) for the positive distance in pair j from the
inside out. The column condition is exactly
\(\sum_i d_{i,j}=13k_j\) with \(c\pm k_j\) both prime.
Each k is therefore one of the available distances on the
middle row. The gap rule forces \(k_j<d_{6,j}\), by adding
the six strict midpoint inequalities about row 7. The k values
strictly increase with j.

The smallest possible first curve has distance sum 31,518,
or mean 2,424.46 to two decimals. The next available middle-row
distance at or above that is 3,366. Searching all six nested
pairs with the average rules leaves the following possibilities
for the column averages and middle-row distances.

| Pair | Possible k | Possible distance on row 7 |
| ---: | --- | --- |
| 1 | **3,366** | 4,710, 4,914, 5,046, 5,286, 5,520 |
| 2 | 3,720, 3,924, 4,134, 4,140, 4,200 | 4,914, 5,046, 5,286, 5,520, 5,646, 5,856 |
| 3 | 4,134, 4,140, 4,200, 4,374, 4,470 | 5,856, 5,916 |
| 4 | 4,374, 4,470, 4,710, 4,914 | 6,096, 6,114, 6,156, 6,486 |
| 5 | 4,914, 5,046, 5,286, 5,520 | 6,954 |
| 6 | 5,286, 5,520, 5,646, 5,856, 5,916 | 7,020 |

This proves the fixed averages by a finite exhaustion. The two
adjacent averages always lie in the open gap between the original
center and the closest noncentral entries on that row.

### How the exhaustive count works

For the saved line every distance is divisible by six. An odd
distance gives even numbers. If a distance is nonzero mod three,
one side is a multiple of three larger than three. Test every
multiple of six by trial division. The [first enumeration](prime_thirteen_bows_means.cpp)
works down from the first row. For each distance v the least
admissible next distance w with a valid continuation sets the
upper bound \(2v-w-1\) on the preceding distance. At radius
7,020 this traversal visits 91,299,765 complete paths.
Exactly 236,713 give a prime mean on both sides.

Test strict containment of entire paths by intersecting bit
masks, one per row. A curve can serve as the j-th layer if it
contains a curve that can serve as layer j−1. A reverse pass
requires room for all remaining outer curves. During an
existence query a smaller supported curve can stand in for a
larger one. Retain all supported curves for the counting step.
The six supported set sizes are 533, 324, 904, 108, 542 and
3,149. Every supported outer curve reaches 7,020, proving the
radius bound. The diagonal sum differs from \(13c\) by

\[
B=\sum_{j=1}^6(d_{6+j,j}-d_{6-j,j}).
\]

Accumulate counts by ending curve and partial B, starting
inside. Retain totals with \(13\mid B\) and \(c\pm B/13\) prime.
A nonzero diagonal displacement cannot match a k because
\(|B|/13\le 3240<3366\). A second pass uses these counts to
reconstruct the passing tables. The [independent enumeration](prime_thirteen_bows_means_check.cpp)
grows half paths out from row 7, joins by sum and middle gap,
uses bounding boxes for containment, and combines partial sums
at layer four. Both the counts and all fixed positions agree.

The viewer stores 988 groups. Each group has a common fourth
curve and common diagonal contribution from the first three
curves. Every listed triple of inner curves in the group works
with every listed pair of outer curves. The [packing check](prime_thirteen_bows_view.py)
tested every recombination against the distinct passing tables,
checked 491 different entry and mean primes by trial division,
and placed the exported example first. The viewer orders the
other choices by insertion into these groups.

## How narrowly the original line can be surrounded

For each row make a sorted list of distances giving two primes.
Start with the first distance on each row. If the two neighbors
of a row have sum S, raise that row's distance to at least
\(\lfloor S/2\rfloor+1\), taking the first available choice.
Each step is necessary since no feasible solution can lie below
the current bounds, by induction. Lists are finite, so iteration
either exhausts a row or gives the pointwise least solution.
Repeat using only distances strictly outside the previous curve.
Because any alternative inner curve is at least as large at
every position, choosing the least never blocks an otherwise
feasible next curve. This proves both the minimum radii and the
maximum number of nested pairs.

| Rule on the saved line | Minimum radius for six pairs | Maximum pairs through radius 15,014 |
| --- | ---: | ---: |
| Mirrored pairs, any gaps | 1,590 | 60 |
| Strictly changing gaps | 5,856 | 28 |
| Widest at row 7, ties allowed | 6,954 | 25 |
| Uniquely widest at row 7 | 6,954 | 23 |
| Top-to-bottom reflection, any gaps | Beyond cap | 2 |
| Top-to-bottom reflection, strict gaps | Beyond cap | 0 |

The ordinary 28 pairs give **741 distinct primes in 57 columns**.
The [closure calculation](prime_thirteen_bows.py) prints the
minimum radius for each successive pair. The first six are
3,720, 4,554, 4,710, 4,914, 5,046 and 5,856. The second pair
is widest at row 6. Forcing top-to-bottom reflection intersects
the lists for rows i and 12−i. Strict concavity then requires
the distances to increase through row 7. Row 4 needs at least
13,236, so row 5 needs 13,944. Row 6 has maximum 13,824,
which proves failure within the cap even with fixed endpoints.

### Sharing both endpoints

Allow just one mirror pair and set the first and last distances
to zero. The least vector on the saved line is

~~~text
0  1254  2316  3300  3570  3654  3720  3696  3276  2790  2286  1644  0
~~~

There are **1,170** ways to reach this minimum radius. They
each give 35 different primes counting the original column.
Even before primality testing, the largest distance has to reach
126. The 12 increments in units of six are strictly decreasing
integers of sum zero. If the sixth is positive, the first six
sum to at least 21. Otherwise the last six sum to at most −21.

### Comparison across the 596 straight lines

Use a common cap of 15,014 and stay within the original
numerical range. The [independent suffix calculation](prime_thirteen_bows_check.cpp)
sieved whole row intervals, bounded predecessors from the
last row back, reconstructed the least solutions and counted
ties by summing over consecutive pairs. The [forward check](prime_thirteen_bows.py)
used a stride-six sieve, checked the possible left prime three
separately and used monotone closure. They agreed.

| Requirement | Feasible windows | Best radius | First prime | Step | Tied windows |
| --- | ---: | ---: | ---: | ---: | ---: |
| Shared endpoints | 596 | 1,194 | 47,994,823 | 37,267,230 | 1 |
| Shared endpoints and top-to-bottom reflection | 18 | 6,744 | 68,496,203 | 15,975,960 | 1 |
| Six full pairs with the gap rule | 596 | 2,970 | 4,943 | 60,060 | 1 |

The two shared-endpoint winners have two minimizing paths each.
At 3,720 the saved window ties three others with 221 narrower.
With six full pairs it comes **seventh** alone. Just ten windows
fit more than its 28 pairs, and one other ties. The line starting
at 4,943 fits 63. These rankings use the gap rule. The exhaustive
prime-average search was on the saved line alone.

## Reproduction

Use the [offline environment](gfn_discovery_prefix42.md#reproduction)
with Python 3.12, matplotlib 3.11.2 and clang++. Set the shell
variable work to a fresh temporary directory. Run with assertions
enabled. The listing in that directory is temporary. Rebuilding
the viewer replaces just its embedded dataset.

~~~sh
python -B prime_thirteen_bows.py
clang++ -std=c++17 -O3 -Wall -Wextra prime_thirteen_bows_check.cpp -o "$work/check"
"$work/check"
clang++ -std=c++17 -O3 -Wall -Wextra prime_thirteen_bows_means.cpp -o "$work/means"
"$work/means" 7020 prime_thirteen_bows_means.csv "$work/all.txt"
clang++ -std=c++17 -O3 -Wall -Wextra prime_thirteen_bows_means_check.cpp -o "$work/means_check"
"$work/means_check" 7020
"$work/means_check" --csv prime_thirteen_bows_means.csv
python -B prime_thirteen_bows_view.py "$work/all.txt"
python -B prime_thirteen_bows_compare.py
python -B prime_thirteen_bows_plot.py
~~~

The two all-window checks took 2.99 and 0.36 CPU seconds on
a low-priority M4 thread. The two prime-average runs took 0.77
and 0.19 CPU seconds. The viewer build, pair comparisons and
plot took 0.33, 1.68 and 1.01 CPU seconds. Peak reported
resident sizes were 51,871,744 bytes for the final arithmetic
checks, 71,188,480 for packing and 141,017,088 for plotting.
Compilations, development runs, pilots and headless browser tests
were additional. The largest exploratory comparison used about
170 MB. No GPU or Colab computation. This is a result about
ordinary primes. No change to the prize-search cost estimate.

## Study log

## Protocol before inspecting the permitted distances · December 23, 2026

Use the [saved line](prime_thirteen.md) with \(p_i=14\,933\,623+
30\,030i\) for i = 0 through 12. Work first within horizontal
radius 15,014, so every row has its usual place and is disjoint
from the next. Work with actual integer offsets. A pair of curves
marks \(p_i-d_i\) and \(p_i+d_i\) on every row, both prime. Require

\[
  2d_i>d_{i-1}+d_{i+1}\qquad (1\le i\le11).
\]

This makes the twelve gaps on the left strictly increasing and
those on the right strictly decreasing. No condition of a constant
change in those gaps. The straight line stays in place.

1. Fasten both ends to the original endpoints (zero there,
   positive everywhere else). Minimize the largest distance,
   count all minimizers and exhibit the pointwise least solution
   if it exists. This pattern would contain 35 distinct primes,
   as many as the original 13 by 13 crop. Also ask for reflection
   from top to bottom, \(d_i=d_{12-i}\). Test the two minima
   over all 596 windows in [the census](prime_thirteen.csv)
   using the same radius cap and staying inside 1…536,838,145.
   Check for every tie. Count windows separately.
2. Free both ends, requiring positive distances on every row.
   Fit as many nested pairs as possible on the saved line.
   Require strict ordering of distances on every row. Give
   the minimum radius for each number of pairs, in particular
   six, which gives a 13 by 13 array of 169 distinct primes.
   Compare with the same constraint without the gap rule and
   with additional top-to-bottom reflection. If six pairs fit,
   check whether the gap rule actually requires the peak to
   be on the middle row and test a peak there explicitly.
   Compare feasibility and the minimum for six pairs on all
   596 windows with the same cap, including ties and the saved
   line's rank. Where a search fails give a lower bound.
3. Prove optimality with a monotone construction and check
   the key extrema independently by a different method. Verify
   every prime in the displayed examples by trial division.
   Show the arrangement with true horizontal displacements and
   make the 13-row numerical examples inspectable. Distinguish
   space taken in integers from the number of prime columns.

Use one low-priority CPU thread at a time. This is a finite
geometric question about public integers. No GPU, Colab, prize
labels or forecast of yield. Limit the larger comparisons to a
few tens of CPU seconds and use partial results if necessary.

## Follow-up fixed after the first suffix calculation

The first result at six pairs is 5,856, with all 596 windows
feasible. On the saved line the least six layers need at most
5,856 and the best fixed-end pair reaches 3,720. Reproduce
independently. Two further questions follow from these findings.

* Rank the maximum number of full nested pairs among the 596
  windows at the fixed cap, including ties. Compare with the
  saved line's 28. Check the all-window results independently.
* Each row has prime average automatically. Can **all 28**
  rows, columns and long diagonals have prime averages in the
  same ordered array? Keep both strict gap and mirror rules,
  use six pairs, allow the full radius 15,014 and try the lower
  bound of 5,856 as well. Seek an explicit witness, then
  distinguish how many means are distinct and how many are new
  primes. Try to make all 28 different. Do not interpret failure
  to construct an example as impossibility. Check any claimed
  table independently from the numbers alone. If affordable,
  try to certify a minimum by exhaustive enumeration at small
  radii. No search for large prize candidates is involved.

The original center column and middle row necessarily share
the mean 15,113,803. Therefore 27 is the largest possible
number of distinct means. A first column-only enumeration finds
radius **7,020** necessary. At this radius every diagonal mean
offset is at most \(6\cdot7020/13=3240\) in absolute value,
below the minimum possible column offset of 3,366. Count all
tables at that radius, then all with both diagonal means prime
and all with 27 distinct prime means. Also try for a witness
where the fourteen further means are all **outside the table**.
If cheaper, certify the 7,020 bound by testing 7,014 separately.
All positive legal distances here are multiples of six.

## After both 7,020 counts agreed

The 123,283 layouts include 114,848 with 27 distinct prime
means. Enumerate the valid tables to count how many attain
183 distinct primes including their means. Which cells are
forced at minimum radius across all 123,283 tables? Check the
answers by a separate traversal. If compact enough include
every minimum example in a local interactive viewer.

## Follow-up on the two fixed averages

Across the 123,283 arrangements, columns 6 and 8 always
average to the same two primes. No individual entry in those
columns is fixed. Can a single switch between two layouts
change all thirteen values in each column simultaneously?
Require all 14 additional means fresh in both tables first,
then consider the entire set if necessary. Check both equal
sums and disjointness on any witness. Among the allowed
switches from the exported example, maximize the number of
changed cells across the array and resolve ties in viewer
order. Record any even stronger invariant that keeps these
numbers fixed. This follow-up concerns the observed family.

The first table has 847 partners with 14 fresh averages that
change both adjacent columns completely. Dropping the first
table restriction, find the maximum Hamming distance between
**any two** arrangements at the minimum radius, both in all
tables and in those attaining 183 primes. The fixed cells
put an upper bound of 146. Use bit masks to bound the score
from the six mirror pairs. Verify witnesses independently.
