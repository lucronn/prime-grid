# Looking through the thirteen primes in every direction

**Table 1,831 is the only one of 123,283 with 13 additional
lines whose averages are prime.** It also wins on the number
of different primes. Its 169 entries and 25 new averages give
**194 distinct primes**. The same thirteen primes run down the
middle of every table.

[Trace the thirteen new lines](prime_thirteen_wrap.html)
· [Try five sums and one bit](prime_thirteen_wrap.html#six)
· [How the 123,283 tables were constructed](prime_thirteen_bows.md)

## Two tables that give exactly the same readings through the center

In the viewer choose **Five sums + one bit**. Switch between tables
15,183 and 15,223. Eight cells change by 210 each. Every row,
every column and **every straight line through the center** has
the same sum as before. Select **+ bit** and look at the bottom
left corner. This shifted diagonal goes through exactly one of
the eight changed cells. Its value is 15,289,327 in the first
table and 15,289,117 in the second. The sum drops by 210.

| Reading | Table 15,183 | Table 15,223 |
| --- | ---: | ---: |
| Right 2 through center | 196,479,307 | 196,479,307 |
| Right 3 through center | 196,480,495 | 196,480,495 |
| Right 4 through center | 196,476,919 | 196,476,919 |
| Right 5 through center | 196,477,651 | 196,477,651 |
| Right 6 through center | 196,476,817 | 196,476,817 |
| Right 1 starting in column 2 | 196,493,527 | 196,493,317 |
| Bit from that last sum | 1 | 0 |

These five sums and **one bit of information** from the sixth
line identify any of the 123,283 arrangements. Even with all 28
original averages given for free, every fixed choice of five
extra lines fails for at least one pair. The result concerns
fixed lines of this grid, with order and orientation known.

## Which lines count

The original primes are \(p_r=c+30,030r\) with
\(c=15,113,803\) and \(-6\le r\le6\). Place six pairs of
primes at equal distances to either side of each \(p_r\).
Use the [strict gap and mirror rules](prime_thirteen_bows.md)
at their minimum radius 7,020 for prime line averages.
The coordinates measure positions in this ordered table.
Actual horizontal gaps between integers vary.

Number the columns \(x=-6,\ldots,6\) from left to right.
Start at the top and move a fixed number of columns at
each new row, wrapping at the side edges. The lines are
\(x=sr+b\bmod 13\). Each of the 13 choices for s has 13
choices for b. Include 13 horizontal rows to get 182 lines.
Remove the 13 rows, 13 columns and two long diagonals and
154 extra lines remain. The mirror of \((s,b)\) is
\((-s,-b)\). Their sums add to \(26c\), so the extra lines
carry at most 77 separate readings. A reflected prime
average can be composite.

## All thirteen extra prime averages on table 1,831

Start columns and rows in this table count from one. “Crossing”
is the row where the path meets the original thirteen.

| Step per row | Start column | Crossing | Prime average |
| --- | ---: | ---: | ---: |
| Right 1 | 9 | 12 | 15,112,369 |
| Left 1 | 5 | 12 | 15,115,237 |
| Left 1 | 9 | 3 | 15,112,753 |
| Right 2 | 6 | 8 | 15,114,103 |
| Left 2 | 8 | 8 | 15,113,503 |
| Right 3 | 10 | 13 | 15,113,503 |
| Left 3 | 4 | 13 | 15,114,103 |
| Right 4 | 8 | 4 | 15,113,431 |
| Left 4 | 4 | 10 | 15,113,389 |
| Right 4 | 11 | 13 | 15,113,869 |
| Left 4 | 1 | 6 | 15,114,349 |
| Right 6 | 11 | 9 | 15,113,779 |
| Left 6 | 3 | 9 | 15,113,827 |

The paths with steps two and three exchange two averages.
Their displacements from c are +300 and −300. Thus the thirteen
new lines contribute eleven different primes. The original
28 lines contribute fourteen primes outside the cells, at
distances 720, 3,366, 3,720, 4,200, 4,470, 5,046 and 5,646
on both sides of c. The complete total is \(169+14+11=194\).

Of the 182 lines on table 1,831, 56 have integral averages and
41 have prime averages. Table 88,693 alone achieves the highest
integral count of 66, with 33 prime averages. Six tables reach
40 prime lines. Just three tables have 24 distinct additional
primes. Table 1,831 is the sole winner for both 41 and 25.

## How the five sums and the bit identify a table

Measure the sums at \(s=2,3,4,5,6\) with \(b=0\). For the
sixth let S be the sum on \(x=r+1\), one column to the right
of the main diagonal. Use
\[
 B(S)=\left(\left\lfloor S/30\right\rfloor+
             \left\lfloor(S-210)/792\right\rfloor\right)\bmod2.
\]
The rule was fitted to this finite collection after examining
the ties. The bit compresses the recorded result. Computing
it here still uses the sixth line.

| Cumulative measurements | Distinct readings on their own | With the 28 original averages |
| --- | ---: | ---: |
| None | 1 | 303 |
| First sum | 856 | 13,934 |
| First two | 43,974 | 60,315 |
| First three | 101,763 | 104,109 |
| First four | 120,555 | 122,470 |
| First five | 122,835 | 123,241 |
| First five and the bit | 123,283 | 123,283 |

After five measurements there are 448 pairs and no group of
three or more. Of the 72 shifted lines up to reflection, only
\((1,1)\) distinguishes all 448 pairs. Let S denote the lower of
the two sums in a tied pair and D their difference. The table
shows the exact ranges and increments of the two floor terms.

| D | Pairs | Max S mod 30 | Range of (S−210) mod 792 | First increment | Second increment |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 36 | 8 | 19 | 1–637 | 1 | 0 |
| 90 | 7 | 25 | 19–169 | 3 | 0 |
| 150 | 2 | 13 | 367 | 5 | 0 |
| 210 | 25 | 25 | 97–577 | 7 | 0 |
| 780 | 406 | 25 | 13–781 | 26 | 1 |

For D = 36 the remainder on division by 30 is too small to
cross a second boundary. All the other D are multiples of 30.
For the first four rows the last remainder plus D stays below
792. In the last row it crosses 792 exactly once. The increments
therefore add to an odd number for every pair. The bit flips.

When the original averages are given, the 406 last-row pairs
are already distinguished. The parity of \(\lfloor S/30\rfloor\)
alone resolves all 42 remaining pairs. Across these pairs
there are five changes up to reversing the switch, occurring
22, 8, 7, 3 and 2 times. The changes affect eight cells in 33
pairs, ten in seven pairs and fourteen in two. Three shifts
resolve all 42 by their sums, namely \((1,1),(1,2),(5,-1)\)
and their mirror equivalents.

## Why no five fixed line sums suffice

We can grant all 28 original averages at the start. For each
pair of tables agreeing on them, list the extra lines on which
their sums **differ**. Any successful choice must touch that
list for every pair. A solution with fewer than five can be
enlarged to five.

The [first calculation](prime_thirteen_wrap_six.py) uses simple
switches in a single mirror pair of columns, changing just two
rows. A wrapped line visits the positive and negative columns
in two distinct rows. Up to reflection each unordered pair of
rows arises once. The change is visible whenever the sampled
pair meets either changed row, giving
\(\binom{13}{2}-\binom{11}{2}=23\) choices. The already known
main diagonal sees no change. These switches supply 89 distinct
constraints. Only 52 choices of five meet them all. Sorting all
tables by the original averages and each such choice gives a
repeated key in all 52 cases.

The resulting certificate contains 118 pairs of viewer numbers.
The [second calculation](prime_thirteen_wrap_check.cpp) reconstructs
every pair, checks the original sums, then makes one list of
missed pairs per line. Every one of the \(\binom{77}{5}=19,757,815\)
five-way intersections is nonempty. This also rules out using
five fixed sums alone, as the original averages could simply be
ignored. The six specified lines attain the minimum.

## What gets lost when only averages are saved

* The original 28 ordered averages give just 303 different
  records. Ten identify a single table. The largest class holds
  14,919 tables, starting with 38,521. Its six positive column
  displacements are 3,366, 3,924, 4,470, 4,914, 5,286 and
  5,916. Its main diagonal averages to \(c+126\).
* Among the 268,370,046 unordered pairs matching all 28
  averages, 519,813 change every entry of columns 6 and 8.
  The first is 37,801 with 86,935. The maximum number of
  changed cells anywhere is 110, reached by 33 pairs, first
  47,078 with 115,049.
* Even knowing which of the 182 lines have prime averages and
  the value of each prime average leaves 4,786,727 tied pairs.
  There are 57,760 different records, with 39,624 singletons.
  The biggest tie contains 1,621 tables, starting with 38,554.

The small number of measurements exploits the finite set of
available arrangements. For arbitrary real mirrored entries,
subtract the original prime from each cell in its row to get
H. There are 78 free entries, since left and right negate each
other. The six column totals and one diagonal total give seven
independent linear conditions, leaving 71 dimensions. If
\(L(s,b)=\sum_i H(i,si+b)\), then
\[
 13H(r,x)=\sum_{s=0}^{12} L(s,x-sr).
\]
Every off-row cell appears once and sums to zero with its row.
The queried cell appears thirteen times. Each slope's thirteen
line sums add to zero, and reflection supplies the negative
slopes. Thus twelve sums on each of six nonzero representative
slopes, one already known, supply 71 additional measurements,
which is also the linear dimension lower bound.

## Verification and replay

The [Python census](prime_thirteen_wrap.py) takes signed differences
of mirror distances in units of six. The [C++ replay](prime_thirteen_wrap_check.py)
reconstructs the actual primes, sieves the enclosing interval
and adds entries on every line. For centered values of total
zero both check the identity
\(\sum_\ell(\sum_{u\in\ell}H_u)^2=13\sum_u H_u^2\).
Each cell occurs on fourteen lines and every distinct pair on
one. The two implementations agreed on all five distributions,
the extrema, switches, tie counts and both bit codes.

Use Python 3.12 with NumPy 2.5.5, the existing viewer data and
clang++ with C++17. Enable assertions. Supply a scratch path
for the certificate.

~~~sh
python -B prime_thirteen_wrap.py
python -B prime_thirteen_wrap_six.py --pairs pairs.txt
python -B prime_thirteen_wrap_check.py --pairs pairs.txt 1,1 2,0 3,0 4,0 5,0 6,0
~~~

Final single-thread low-priority M4 runs took 4.48, 3.19 and
3.34 CPU seconds, with wall times of 4.59, 3.21 and 3.64
seconds. Peak resident sizes were 326,139,904, 204,685,312
and 172,457,984 bytes. Pilots, earlier versions and browser
checks were extra. The offline viewer also returned 123,283
different five-sum and bit records in Chromium. All thirteen
paths, both example tables, the six reveal steps and narrow
screens were checked. These are finite identification results
for ordinary primes. They supply no measured change in the cost
of searching for a 100-million-digit prime.

## Plan before counting · December 23, 2026

Use all 123,283 minimum-radius [mirrored tables](prime_thirteen_bows.md)
in the [existing viewer](prime_thirteen_bows.html), numbered from one.
Every table includes the same 13 original primes in order and has
a prime average along every row, column and both long diagonals.

1. Keep only those 28 averages in order. Count the sets of
   indistinguishable tables, their size distribution and the largest
   group. Among all pairs of different tables with identical averages
   find the greatest number of changed cells and the number of ties.
   Break ties by the lexicographically first pair of viewer numbers.
   Check whether all of columns 6 and 8 can change simultaneously.
2. Wrap the edges and take all 182 lines of the affine plane of
   order 13. Number both coordinates from −6 to 6, downward and right.
   For each nonhorizontal line use x = s r + b modulo 13. Record
   the number of integral and prime averages and the number of
   different prime averages outside the table. Count a nonintegral
   average as a failure. Maximize total prime lines, then distinct
   external primes, then prefer the first table. Also report the
   separate maximum for each count and ties. Check the line-sum
   second moment and verify the results by independent computation.
3. How many additional fixed line sums, even if their averages are
   fractional, suffice to distinguish all the tables given the 28
   averages? Try to certify the minimum. Use the 77 choices remaining
   after removing axes, long diagonals and mirror duplicates. Check
   injectivity with exact values. Report bounds if necessary.
   Compare with what is possible for arbitrary real mirrored entries.
   As a control see if *all* the prime averages with their locations,
   discarding all other sums, identify a table.

This is a finite question about ordinary prime spacing. All claims of
extrema are confined to this family. Keep to a few tens of CPU seconds
per census with one low-priority thread. No additional GPU or Colab
resources, screened prize outcomes or reserved holdouts are needed.

## Follow-up after finding six sums

Tables 15,183 and 15,223 match the 28 original averages and the
five remaining directions through the center. They differ at
eight positions by 210 each. The centered directions left a
deficit of 42 distinct keys across the whole collection. Check
whether every remaining ambiguity comes from this same switch.
Determine the exact number of groups, their sizes, changed cells
and differences, and why one extra shifted line can see them.
Verify directly using the actual prime entries and all original
lines and rays through the center.

## Follow-up on the last reading

With the 28 averages and the five central sums the 42 remaining
classes of size two have absolute sixth differences of 36, 90,
150 or 210. Can one replace the final sum with one binary answer
about that line alone? Test both with and without the 28 averages.
Keep the first five sums fixed. For each shifted line form the
graph on its possible sums, joining two when the first readings
coincide. An edge from a vertex to itself rules out that line.
Test bipartiteness or find the smallest feasible color count for
the demonstrated sixth line. Seek a short arithmetic rule such
as a single residue, a bit of an integer quotient with a fixed
offset, or parity of membership in a short list of remainders.
Check every proposed code on all 123,283 tables.
