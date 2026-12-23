# Does the three-left, three-right pattern travel to other prime lines?

For the repeating pattern **LLLRRR** on the same thirteen rows,
require that the 39 sites at each distance be distinct. Two
different paths can share as many as twelve selected numbers.
Any overlap above nine
requires the two distances to **differ by or add up to
exactly three row steps**. This is a finite identity about
the pattern, independent of whether the numbers are prime.

[Follow a prime as it changes rows](prime_thirteen_neighbors.html#12456708)
· [See the second distance](prime_thirteen_neighbors.html#13988238)
· [Original line](prime_thirteen_neighbors.html#1223634)

Dropping the six-letter rule gives five possible jumps. The
original line uses only jumps of three even with unrestricted
choices. [All 316 patterns](prime_thirteen_swaps.md) ·
[See the four required row swaps](prime_thirteen_swaps.html#original-2)

## A second line where the sides are forced

Start at **276,728,119** and add **510,510** twelve times.
All thirteen centers are prime. Take a distance of **12,456,708**
on either side of each center. Exactly one side is prime on
every row. Increase the distance to **13,988,238**. The prime
side reverses in every row, and the other side is composite
again. Both paths repeat three left and three right, starting
at different points in the cycle.

~~~text
Row         1   2 3 4   5 6 7   8 9 10   11 12 13
12,456,708  R   L L L   R R R   L L L     R  R  R
13,988,238  L   R R R   L L L   R R R     L  L  L
~~~

In the viewer, select **264,781,921** on row 2, then switch
distances. The same prime appears on row 5. The prime on row
5 moves back to row 2. Five more pairs do the same thing.
Only row 1 changes which numbers belong to the set of primes.
The 13 centers and the 14 different side primes give **27
distinct primes**. The side primes form seven pairs separated
by exactly **26,444,946**, the sum of the two distances.

The last two columns give the least prime factors of the
unchosen numbers at each distance. Row numbers start at 1.

| Row | Center | At 12,456,708 | At 13,988,238 | First factor | Second factor |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 276,728,119 | 289,184,827 | 262,739,881 | 163 | 31 |
| 2 | 277,238,629 | 264,781,921 | 291,226,867 | 19 | 1,039 |
| 3 | 277,749,139 | 265,292,431 | 291,737,377 | 613 | 37 |
| 4 | 278,259,649 | 265,802,941 | 292,247,887 | 31 | 163 |
| 5 | 278,770,159 | 291,226,867 | 264,781,921 | 1,951 | 73 |
| 6 | 279,280,669 | 291,737,377 | 265,292,431 | 5,503 | 61 |
| 7 | 279,791,179 | 292,247,887 | 265,802,941 | 107 | 401 |
| 8 | 280,301,689 | 267,844,981 | 294,289,927 | 73 | 1,951 |
| 9 | 280,812,199 | 268,355,491 | 294,800,437 | 61 | 5,503 |
| 10 | 281,322,709 | 268,866,001 | 295,310,947 | 401 | 107 |
| 11 | 281,833,219 | 294,289,927 | 267,844,981 | 167 | 59 |
| 12 | 282,343,729 | 294,800,437 | 268,355,491 | 29 | 4,133 |
| 13 | 282,854,239 | 295,310,947 | 268,866,001 | 19 | 1,021 |

The full range for this second line inside the saved grid is
1 through **253,983,906** before excluding collisions. Only
nine distances have any of the six rotations. Only the first
two force the side on every row. The seven others permit at
least one optional prime. One more pair shares twelve selected
primes, at 195,599,892 and 197,131,422.

| First six choices | All distances on this line |
| --- | --- |
| LLLRRR | [195,599,892](prime_thirteen_neighbors.html#195599892) |
| LLRRRL | [57,784,062](prime_thirteen_neighbors.html#57784062), [89,856,300](prime_thirteen_neighbors.html#89856300) |
| LRRRLL | [13,988,238](prime_thirteen_neighbors.html#13988238), [46,193,580](prime_thirteen_neighbors.html#46193580), [56,700,882](prime_thirteen_neighbors.html#56700882) |
| RRRLLL | [197,131,422](prime_thirteen_neighbors.html#197131422) |
| RRLLLR | [218,042,952](prime_thirteen_neighbors.html#218042952) |
| RLLLRR | [12,456,708](prime_thirteen_neighbors.html#12456708) |

## Why the displacement is forced

Index rows from zero for the proof. Let \(p_i=a+iD\).
A path chooses \(p_i+s_i d\) with \(s_i\) equal to −1 on the
left or +1 on the right. Within each distance all 39 sites
must be distinct. If two paths at positive distances d and e
share a value, then \(|e-d|\) or \(e+d\) is a multiple of D
of size at most 12D. Both alignments at once are impossible.
Subtracting them would give \(2\min(d,e)=kD\) for k between
1 and 12, a forbidden collision within one distance.

If the sum aligns, replace one distance by its negative and
reverse all its signs. This preserves each number and shifts
the starting phase by three. Order the signed distances so the
second is now \(d+tD\) with \(0\le t\le12\). Every shared
number has the same sign in both adjusted words. Row i can
match only row \(i-s_i t\), which must be in range and have
sign \(s_i\). Conversely those conditions suffice.

Count this indicator for 13 rows and 36 ordered pairs of phases
at each t. Remove the six identical paths at t = 0. The result
is a complete 462-case enumeration. Direct set intersections
on integer paths reproduced every entry.

| t | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Maximum shared | 9 | 8 | 8 | **12** | 8 | 6 | 7 | 4 | 4 | 6 | 4 | 2 | 1 |

Exactly two ordered phase changes reach twelve, LLLRRR to
RRRLLL and RLLLRR to LRRRLL, after the sign convention above.
The [original shift](prime_thirteen_neighbors.md#how-twelve-primes-reappear)
uses the first. The two forced distances on the second line
use the other. For a three-step outward shift and complementary
signs every selected prime stays on its own side and moves
three rows if it still fits. Subtract the right choices in the
first three rows and the left choices in the last three rows
from 13. In rotation order this gives 12, 10, 8, 8, 10, 12.
For the second line's forced pair, only the first row exits.
Within each of the two complete six-row blocks the first three
and last three rows trade places.

## How far the pattern predicted new hits

We used the first 13 centers of each of 493 other maximal runs.
One line was too close to the boundary for the chosen distance
range. The comparison used distances beyond 15,014, capped at
14,933,622 and clipped to the original number grid. The extended
search above is excluded from these scores.

* Of 329,865,190 line and distance pairs surviving the small
  wheel, 44,528 rotation and distance trials survived through
  719. Exactly **96 paths** worked on 78 lines at 95 line and
  distance pairs. One distance on one line permitted two
  rotations. Only the two paths in the table of primes above
  forced a unique side on every row.
* Of 4,560 unordered pairs of paths, 4,549 shared no selected
  prime. Seven shared twelve, three shared eight and one shared
  nine. Five of the seven shared twelve because the distances
  differed by 3D, two because they summed to 3D. All overlaps
  were within a line. Across 1,248 appearances, 1,062 primes
  appeared once, 69 twice and 16 three times.
* The model chose the correct pair of opposite phases in
  **38 of 96** trials. Always choosing a full block gave 31.
  A uniform random choice has expectation 32. The model lost
  1.363 natural-log units against uniform when scoring all
  its probabilities. It failed the predeclared joint test.
  Equal weighting of each positive line gave 41.88% correct
  versus 33.12% for a full block, with a mean log difference
  of −0.00978. Overlapping paths make independent-trial
  confidence calculations inappropriate here.

| Runs in file order | Positive runs | Paths | Model first choice | Full block first | Log gain vs uniform |
| --- | ---: | ---: | ---: | ---: | ---: |
| First 246 | 51 | 62 | 22 | 21 | −2.730 |
| Last 247 | 27 | 34 | 16 | 10 | +1.367 |

For prime q the forbidden distance residues for a phase are
\(-s_i p_i\bmod q\), except for the small values equal to q
itself in the actual search. Every phase uses both signs, so
primes dividing D give equal counts. For other primes, q is
above 13. Equal signs never repeat a residue. Opposite signs
repeat one precisely at divisors of the sums \(2a+(i+j)D\).
The score multiplies allowed counts for these primes and
normalizes across the three pairs of complementary phases.
This is exact for relative local proportions on complete
residue systems. Finite-interval prime hits are a separate test.

On the original line 17 favors the full-block pair with 10
allowed residues versus 6 and 6. On the second line 17 divides
the step and that advantage vanishes. The largest single
contrast comes from 19 with counts 8, 8 and 12. The combined
weights are 24.21%, 40.24% and 35.56%. The forced pair was in
the third group, which the combined model ranked second.

## Reproduction

Use the [offline Python environment](gfn_fourth_partial.md#reproduction)
with NumPy 2.5.5 and python-flint 0.9.0. Run from the research
directory with assertions enabled and fresh scratch filenames.

~~~sh
clang++ -std=c++17 -O3 -Wall -Wextra -Werror prime_thirteen_phases_check.cpp -o /tmp/phases
/tmp/phases > /tmp/phase-hits.txt
python -B prime_thirteen_phases.py /tmp/phase-hits.txt
/tmp/phases --extend > /tmp/phase-extension.txt
python -B prime_thirteen_phases.py --extend /tmp/phase-extension.txt
~~~

The [Python search](prime_thirteen_phases.py) uses a six-bit
mask for each distance, preserving small primes themselves
and excluding 1, then tests survivors with FLINT. The
[C++ replay](prime_thirteen_phases_check.cpp) sieves all odd
integers in the original grid and looks up each required site.
Both use the 30,030 wheel. A prime dividing a starting value
and 30,030 would divide its entire side, which requires at
least six distinct primes. Trial division in the viewer checks
each displayed integer. The sorted comparison list of four
integers per line has SHA-256
<code>c7bb32abfa9e0124377f63ce0cab91f971adeb2a4f949e1a1671156dc9f51a46</code>.

The final comparison used 4.54 C++ and 10.18 Python CPU seconds
on one low-priority M4 thread, with peak resident sizes of
35,323,904 and 157,646,848 bytes. The extension used another
0.93 and 0.59 CPU seconds. Compilation, earlier runs and browser
checks were extra. Chromium checked all 159 original distances
and all nine new rotations, including tracking a prime across
the switch. The [prize-grid calculation](gfn_family_key_reflection.md)
tested the related idea of reusing comparisons at large sizes.
No GPU or Colab computation was used.

## Protocol before testing additional lines · December 23, 2026

Take only the **first** thirteen rows of each maximal run in the
[census](prime_thirteen.csv). Exclude the [original line](prime_thirteen_neighbors.md)
that suggested the pattern. For each of the other 493 runs with
centers \(p_i=a+iD\), test
\[
15{,}015\le d\le \min(14{,}933{,}622,\ a-1,\ 536{,}838{,}145-p_{12}).
\]
This skips the previously checked local crop and uses the original
line's maximum possible distance as a uniform cap. Require all 39
sites to be distinct. Use all six rotations of LLLRRR, and count
a rotation if all thirteen selected values are prime. Optional primes
on the other side are allowed. Check the stricter one-prime-per-row
case too. Report distinct distances per run, runs hit, every shared
prime between the resulting paths and how often the phase can be
determined from the signs alone. This tests a new pattern on an
already enumerated grid.

On each line group the rotations in pairs with opposite signs
everywhere, indexed by 0, 1, 2. Predict their relative shares
before looking at matches by multiplying the number of allowed
distance residues at each prime q where the six counts can differ.
For q above 13 not dividing D, all differences come from divisors
of the 23 sums \(2a+mD\) with \(1\le m\le23\). Other factors cancel.
Compute scores exactly and use the smaller pair index for ties.
Compare the model's log score to uniform and compare its best
pair with always starting on a full block (pair 0) and with one
third of all hits. Count one trial per (run, distance, rotation).
Repeat giving equal weight to each run with any hits. Use the
first and second halves of the ordered 493-entry list as diagnostics.
Count the phase rule as transferring if it beats uniform on both
log score and top-pair hits, and exceeds the fixed full-block hit
count overall. Check robustness to weighting hits by run. Do not
assume the events are independent or that exact local proportions
are hit probabilities on a finite interval.

Check every hit and the complete list by an independent sieve.
Give at least one different run as an example if possible. On
that example and on the original line check which prime supplies
the largest ratio of best to worst residue counts. Use one
low-priority CPU thread at a time, no accelerator. These are
ordinary-prime checks and confer no large-candidate speed credit.

## Extension after two forced hits on one other line

The only forced hits in the comparison were on the line
a = 276,728,119 and D = 510,510. With these centers vary d
from 1 to the largest distance that keeps all 39 sites inside
the original grid, allowing only distinct sites. Check all six
phases for hits, for rows with extra primes and for forced
hits. Check this larger range with both algorithms. Do not add
it to the predictive scores. For the pair at 12,456,708 and
13,988,238 verify the six row swaps, the exceptional endpoint,
the constant difference within a row, and the least prime
factors on all unchosen sides. Determine when a three-step
change and reversed signs can preserve twelve chosen numbers
for a 13-row cyclic word of this form. Check the explanation
against every overlap among the 96 comparison hits.

## Can any different displacement keep twelve?

The seven observed pairs of paths sharing twelve values all have
a difference or sum of distances equal to three row steps. Check
this for every possible pair of rotations. If the sum aligns,
replace one distance by its negative and reverse all its signs.
Enumerate all two-word choices for a shift of t rows, t = 0 to
12. Exclude only the identical word at zero displacement. Give
the maximum overlap for each t and all maximizing cases that
reach twelve. Compare a symbolic row mapping with actual sets of
integers on a synthetic collision-free example. This is a finite
identity for the words. It uses no assumption of primality.
