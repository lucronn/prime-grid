# Thirteen matching lines from the thirteen original primes

**Set aside any two of the thirteen primes.** Put the other eleven
in order on the main diagonal of an 11 × 11 square. You can fill
the square with **121 distinct primes** between the original
endpoints so that every row and both diagonals have the same sum,
sum of squares and sum of cubes. The fourth-power sums are all
different. This works for **all 78 pairs**.

[Explore the 78 squares](prime_thirteen_pairs.html)

For any different set sharing the original four totals, each
shift modulo 13 must occur exactly twelve times among ordered
pairs of different entries. Three primes together in any one
remainder class already identify the original under those four
conditions. [See the spacing test](prime_thirteen_columns.md)

The [full 13 × 13 construction](prime_thirteen_cubic.md) keeps
every original prime on the diagonal. It gives 178 examples with
all thirteen column sums equal too.

Add the set-aside pair back to each line. The green diagonal
restores the original thirteen primes, starting at 14,933,623
and ending at 15,293,983 in steps of 30,030. Each of the other
twelve lines gives a different set of thirteen primes with the
same first three sums. Across the collection the original and
**936 distinct alternatives** all have these totals.

| Power | Sum of thirteen primes raised to that power |
| ---: | ---: |
| 1 | 196,479,439 |
| 2 | 2,969,715,662,360,317 |
| 3 | 44,888,658,676,306,153,618,351 |

Each of those 937 sets gives a different fourth sum. For the
original it is 678,550,821,526,548,913,068,213,241,453.
**Any two original entries plus the four exact sums uniquely
determine the full original set** among all sets of thirteen
distinct primes. That conclusion uses a separate exhaustive
search over all possible replacements.

## Try the two endpoints

The viewer opens with 14,933,623 and 15,293,983 set aside.
Compare row six and both diagonals. All three share 15,113,803
and have no other primes in common. Read each diagonal from
the top of the square.

| Original diagonal ↘ | Row 6 | Other diagonal ↙ |
| ---: | ---: | ---: |
| 14,963,653 | 14,940,763 | 15,099,943 |
| 14,993,683 | 15,035,473 | 15,072,433 |
| 15,023,713 | 15,041,773 | 15,126,823 |
| 15,053,743 | 15,046,813 | 15,109,603 |
| 15,083,773 | 15,066,553 | 15,276,763 |
| **15,113,803** | **15,113,803** | **15,113,803** |
| 15,143,833 | 15,125,983 | 14,992,633 |
| 15,173,863 | 15,155,383 | 14,935,093 |
| 15,203,893 | 15,233,293 | 15,163,573 |
| 15,233,923 | 15,238,753 | 15,259,753 |
| 15,263,953 | 15,253,243 | 15,101,413 |

Each line has sum **166,251,833**, square sum
**2,512,796,650,449,899** and cube sum
**37,980,912,075,012,155,849,897**. Removing the common
center leaves three disjoint ten-prime sets that still agree
through cubes. Under **Add both primes back**, the three
thirteen-prime sets have the totals in the first table.

The 78 boards cover exactly the 467 primes congruent to 15,113,803
modulo 210 between the two endpoints. Each of the 1,014
eleven-prime lines has a different set of entries.

## Building the squares

Start with lists of thirteen primes matching the first three power
sums of the original. Keep exactly three original entries in each
list. Write each candidate as 15,113,803 + uy, using a spacing u
that divides 30,030. All results in this table stay between the
two original endpoints. The 390 calculation also has an extended
version with one more step allowed on either side.

| u | Step in units of u | Available primes | Alternatives found | Original triples covered |
| ---: | ---: | ---: | ---: | ---: |
| 390 | 7 × 11 | 240 | 4,267 | 286 |
| 330 | 7 × 13 | 273 | 4,610 | 286 |
| 210 | 11 × 13 | 467 | 130,423 | 286 |

The [generator](prime_thirteen_triples.py) uses the two factors
of the step to restrict the residue counts of y. If the centered
powers agree, the ten inserted entries have square and cube sums
divisible by the scaled step squared and cubed, respectively.
For each possible joint multiset of residues the [C++ search](prime_thirteen_four.cpp)
joins two groups on those conditions. It checks all three totals
exactly against the ten entries removed. The counts in the table
describe the search. All published squares can be checked directly
without assuming completeness of any list.

To make a square, select two original primes to remove from
every list. Each remaining row of eleven contains exactly one
other original. That prime determines its place on the green
diagonal, in increasing order. Any reuse of a number by two rows
violates distinctness, so eleven disjoint rows is the most possible.

For the other diagonal first choose a list containing the sixth
of the eleven remaining originals. The middle row already supplies
that entry and must avoid the other ten. Every other row must
contain exactly one of the ten. Disjointness then uses all ten.
Place each shared entry at the crossing of its row with the other
diagonal. The [selection code](prime_thirteen_pairs.py) stores a
bit for each available row and branches on the original with the
fewest options remaining. Before moving to the next pair it rules
out the fourth totals already used for alternatives.

### Why the spacing matters

With only the earlier [390-grid examples](prime_thirteen_triples.html)
even the eleven disjoint rows fail for all pairs inside the endpoints.
With one more step allowed on both sides, **59 of 78** pairs succeed.
The first success occurs for positions 4 and 11 at radius
478 × 390 = 186,420. An [independent search](prime_thirteen_pairs_check.py)
joined disjoint sets by edges and looked for groups of eleven mutually
adjacent vertices in a fixed order. Both methods found zero pairs at
477, only (4,11) at 478 and the same 59 at 539.

Combining 330 and 390 inside the original endpoints gave all 78
squares with the eleven rows. For the other diagonal the initial
construction succeeded for (1,12), (1,13), (2,13) and (7,12).
Allowing 210 alone gave all 78 with both diagonals. The first
selection reused some alternatives across squares, giving 893
different sets including the original after adding the two primes
back. The final selection avoids that reuse.

The columns are unrestricted. The thirteen equalities describe
rows and diagonals. The independent verifier sieves all 360,361
integers in the interval, checks the entries and their order,
and takes exact powers of the primes themselves. The construction
uses known ordinary primes. It gives no measured saving in finding
a 100-million-digit prime.

## Why two original entries and four sums suffice

The original thirteen are \(c+Di\) for \(c=15,113,803\),
\(D=30,030\) and \(i=-6,\ldots,6\). Suppose thirteen distinct
primes anywhere have the same first four sums of powers. Subtract
\(c\) from each to get integer offsets \(x\). The binomial theorem
gives the four centered sums

\[
0,\quad 182D^2,\quad 0,\quad 4550D^4.
\]

The square sum alone puts every prime above 13. For \(t=x/D\),
the three columns \(1,t,t^2-14\) are orthogonal, with squared
lengths \(13,182,2002\). Projecting a coordinate vector onto
these columns gives

\[
\frac1{13}+\frac{t^2}{182}+\frac{(t^2-14)^2}{2002}\le1.
\]

The [small-prime argument below](#why-every-offset-is-a-multiple-of-210)
forces \(x=210y\). Substituting \(t=y/143\) bounds \(|y|\)
by 1,011. The left side exceeds one at 1,012 and increases
beyond it. Of the 2,023 possible positions, **543 are prime**.
Exactly the thirteen originals have \(y\) divisible by 143.
Both possible extensions at \(i=\pm7\) are composite.

The [previous search](prime_thirteen_four.md) settled the cases
with at least three originals. We repeated those and included
exactly two. For a proposed set, remove its originals from both
sides. Each missing original has \(y\) a multiple of 143. Thus
the new entries must have sums of powers \(k\) divisible by
\(143^k\) for \(1\le k\le4\). Two independent computations
use different parts of these conditions.

| With exactly two originals | First search | Independent search |
| --- | ---: | ---: |
| Entries to insert | 11 | 11 |
| Partial selections visited | 26,467,341,799 | 11,255,211,797 |
| Combinations passing the respective modular joins | 803 | 15,866,458 |
| Sets matching all four totals | **0** | **0** |

* The [first search](prime_thirteen_four.py) combines allowed
  multisets of residues modulo 11 and 13. Of 7,229,644 joint
  multisets, 5,856,455 can be filled by distinct primes.
  The [join](prime_thirteen_four.cpp) splits whole residue groups
  into two parts of similar cost and matches the cubes modulo
  \(143^3\) and fourth powers modulo \(143^4\). It then compares
  all four integer sums with every possible set of removed entries.
* The [independent search](prime_thirteen_four_check.cpp)
  builds residue counts directly. It splits the eleven positions
  into five and six in order of residue modulo 11 and tries every
  compatible division of the counts modulo 13. If the split cuts
  a residue class, the last value in its left part must be below
  the first value in its right part. Each pair of histograms fixes
  the low base-143 digit of each sum. Matching the next digit of
  powers two, three and four against the negated other half gives
  exact divisibility by \(143^2\). The final comparison retains
  every possible subset of removed originals with matching totals.

Both find only the original over all cases with two or more
retained primes. Both recover a second answer when deliberately
allowing two composites, 15,118,423 and 15,275,503, into the
[known six-entry exchange](prime_thirteen_powers.md#a-swap-you-can-check-by-hand).
Both are divisible by 17.

Any different solution to the four equalities would therefore
have to replace **at least twelve** original entries. The
[follow-up](prime_thirteen_single.md) completes the cases with
one or zero shared entries. For a planning
estimate, count the assignments of the two lists of residues,
dividing by factorials of repeated residues on each side. For
the 38 and 109 allowed lists this gives weights 3.90 million,
23.02 million and 153.26 million at two, one and zero retained.
The weights undercount repeated joint cells. The actual search
also pays for larger partial selections as more entries change.
These are workload indicators. [Five powers](prime_thirteen_powers.md)
already suffice without any known entries.

## A shorter test if the interval is given

Keep any two original primes and the exact first three sums. If
all thirteen entries must lie between the original endpoints,
the following **one remainder** of the fourth sum suffices.

\[
 \sum p_i^4\equiv121\,926\,103\pmod{153\,878\,725}.
\]

Set \(B=25\cdot7\cdot143^2=3,578,575\). The independent search
above also recorded every alternative with the first three sums
exact and the fourth sum equal modulo \(B\). The last column
gives the first successful multiplier of this specific base.

| Maximum distance from c | Alternatives at B | With 2, 3, 4 originals respectively | First m giving uniqueness at mB |
| ---: | ---: | ---: | ---: |
| 180,180 | 62 | 58, 2, 2 | **43** |
| 212,310 | 174 | 152, 19, 3 | **71** |

At the wider bound the target remainder is 132,661,828 modulo
254,078,825. Both bounds in this table are explicit assumptions.
The earlier projection inequality used the exact fourth sum.

To check the reduction, the factor \(25\cdot7\) forces
\(x=210y\) by the argument below. Since 210 is coprime to 143,
the fourth-power difference in y units is divisible by \(143^2\).
The other three sums agree exactly. These are precisely the tests
in the independent search before the exact fourth check. Write
the ordinary fourth-power difference as \(210^4\cdot143^2 q\).
For each smaller positive multiplier m in its row, at least one
observed q is divisible by m. At 43 or 71 respectively no q is
divisible by m. These two primes are coprime to 210. Thus the
multipliers are sharp **among multiples of B**.

One witness works for both 42 and 70. In ascending order it is

~~~text
14,933,623   14,978,563   14,987,803   15,015,523   15,077,893
15,078,313   15,083,983   15,114,643   15,202,633   15,233,923
15,248,833   15,259,753   15,263,953
~~~

Here \(q=-9,994,320\). The [replay](prime_thirteen_pairs.py)
checks all 174 examples by trial division and by raising the
primes themselves to powers. We also reran the first search with
its fourth-power join reduced to modulus \(143^2\), keeping the
cube join at \(143^3\). Both algorithms returned exactly the same
174 alternatives and signed fourth-power differences.

## Why every offset is a multiple of 210

The following proof works with the three lower sums exact and
only the fourth sum modulo 175. All proposed primes exceed 13.
All offsets are even. For any prime \(p\mid D\), the class \(-c\)
is unavailable to x modulo p. For \(p=3,5,7\) the available
moments of x vanish modulo p.

If only one nonzero class a occurs, \(F(x)=3ax^2-2x^3\)
has zero derivative at 0 and a. Its value on each class is fixed
modulo \(p^2\). At three it is fixed even modulo 27, by expansion.
Its required sum vanishes at the stated modulus, while its actual
sum is the multiplicity of a times \(a^3\). At three there is at
most one nonzero class, and the only possible multiplicity is zero.
For five or seven, \(p^2>13\) gives the same conclusion in this case.

At five there are at most three available nonzero classes. Their
first three moments imply by the Vandermonde determinant that
each count is divisible by five. If two occur, each occurs five
times. For classes a and b use
\(G(x)=3x^4-4(a+b)x^3+6abx^2\). Its derivative vanishes at
0, a and b. The target sum is zero modulo 25. The observed sum
is \(5(G(a)+G(b))\) modulo 25, with \(G(a)+G(b)\) equal to
4 modulo 5 for \(b=-a\pmod 5\), and 3 otherwise. Both contradict zero.

At seven let \(n_r\) be the multiplicity of the nonzero residue r.
The four moment equations have rank four on the six nonzero
classes. Their null space modulo seven consists of \(n_r=A+Br\),
since each power from one through five sums to zero there.
If B is nonzero, one class is forbidden and the other five counts
have distinct positive remainders summing to at least 15. Only
13 values are available. Thus B vanishes, and the forbidden class
forces A to vanish too. At most one count can now be positive,
already excluded by F. This proves the required divisibility.

## A constraint even if every prime is hidden

The exact four sums fix these counts of y, without using any
original prime as a clue. Read each list from residue zero.

| Modulus | Counts of the thirteen offsets after division by 210 |
| ---: | --- |
| 3 | 5, 4, 4 |
| 4 | 3, 3, 4, 3 |
| 5 | 3, 2, 3, 3, 2 |

At three, \(2y^2-y^4\) is 0 for a multiple of three and 1
otherwise modulo nine. Its total is 8 modulo nine, so there
are eight nonmultiples. The cubes are 0 or ±1 modulo nine
and sum to zero. The eight therefore split evenly.
At five, the powers zero through four determine all five
counts modulo five by the Vandermonde determinant. Their least
nonnegative residues already sum to thirteen.

For four let \(n_j\) count the residues j. Fourth powers
modulo 16 count odd entries, giving \(n_1+n_3=6\). The
total of \(2y^2-y^4\) is 38 modulo 64. Odd terms contribute
1 each, while terms at 2 modulo 4 contribute −8 modulo 32
and the other even terms contribute zero modulo 32. Thus
\(n_2=0\) or 4. The polynomial \(y^2+2y^3\) takes values
\(0,3,4,-1\) modulo 16 on the four classes. Its total is
6 modulo 16, forcing \(n_1=n_3=3\).

If every even entry were \(4v\), the calculation modulo 64
would force an odd sum of the v's, since each contributes
\(32v^2\). But \(3y-y^3\) sums to zero. Modulo eight the
odd contributions are three each of +2 and −2, leaving
\(4\sum v=0\pmod8\). This contradiction gives \(n_2=4\).

## Reproduction

The viewer works offline. Its data are offsets in units of thirty.
Run the independent check with a standard Python 3 interpreter.

~~~sh
python3 -B prime_thirteen_pairs_check.py --boards prime_thirteen_pairs.html
~~~

To repeat the searches, use Python 3.12 with python-flint 0.9.0,
gmpy2 2.3.2 and numpy 2.5.5 and a C++17 compiler with assertions
enabled. Run the commands from this directory with a fresh temporary
directory named by the shell variable work.

~~~sh
clang++ -std=c++17 -O3 prime_thirteen_four.cpp -o "$work/four"
clang++ -std=c++17 -O3 prime_thirteen_four_check.cpp -o "$work/check"
nice -n 19 python -B prime_thirteen_four.py "$work/four" 2
nice -n 19 "$work/check" 2 "$work/less.txt"
nice -n 19 python -B prime_thirteen_pairs.py weaker "$work/less.txt"
nice -n 19 python -B prime_thirteen_four.py "$work/four" 2 "$work/less.txt"
nice -n 19 python -B prime_thirteen_pairs.py original
nice -n 19 python -B prime_thirteen_pairs_check.py --census
nice -n 19 python -B prime_thirteen_pairs.py generate "$work/four" "$work/rows.txt"
nice -n 19 python -B prime_thirteen_pairs.py cross "$work/rows.txt" "$work/boards.txt"
nice -n 19 python -B prime_thirteen_pairs_check.py --boards "$work/boards.txt"
~~~

To reconstruct the intermediate two-grid results, take the first
4,610 lines of rows.txt. Use that file with the **construct** command
in place of **cross** for the eleven rows and original diagonal.
Use **cross** for the four examples with the other diagonal too.

The file format has one line per pair in lexicographic order. Each
line starts with the two one-based indices and continues with the
121 signed offsets in row order. Entries use one space between
integers and a final newline. The SHA-256 is
b2fbfdbbfcdee1006ed5bc8c8608c45bce9d0db969f755d177db8bf0412ef8ac.

| Apple M4, low-priority runs | CPU seconds |
| --- | ---: |
| Exact four-sum search | 135.47 |
| Independent search including the weaker test | 107.52 |
| Independent repeat of the shorter test and direct replay | 150.04 |
| 390-grid placement and independent check | 8.11 |
| Two-grid constructions with and without the other diagonal | 9.68 |
| Generate 330 and 210 candidates | 312.34 |
| First and final selections plus verification of the viewer data | 5.61 |
| Total | **728.77** |

Peak resident use among these numerical runs was 220,856,320 bytes.
Two regressions of the earlier searches used another 11.43 CPU seconds.
Compilation, pilots, development and browser checks were additional.
Headless Chromium tested all 78 pair selections at seven widths from
320 through 1,320 pixels, including every row at both extreme widths,
switching diagonals, adding back the pair, keyboard controls and paging.
The final browser test used 2.50 CPU seconds and peaked at 628,604,928
resident bytes. No Colab, GPU search or reserved outcomes were used.

## Plan fixed before the two-entry search · December 23, 2026

Use the [four sums](prime_thirteen_four.md) of the thirteen primes
14,933,623 + 30,030i for i from 0 to 12. Keep any two of the thirteen.
Can any other set of thirteen distinct primes have the same sums of
powers one through four? No row, step or symmetry condition. Check all
78 pairs. Any example must pass independent prime tests and all four
equalities in the original units. For uniqueness require two independent
enumerations and include a positive control for a different solution.
Combine with the existing 286 three-sum counterexamples when deciding
whether four powers are needed. Try one or zero fixed entries if the
estimated work is small, or identify bounds and remaining cases.

The earlier argument forces each position to be 15,113,803 + 210y with
|y| ≤ 1,011. Modulo 11 and 13, the y lists have only 38 and 109 possible
histograms, respectively. Estimate the cost before scaling. Investigate
ways to avoid repeated work across compatible histograms. Compare the
revised searches with prior counts where they overlap. Use one local
low-priority thread at a time. No cloud or reserved data. This tests
reconstruction of a known pattern of ordinary primes and earns no
prize-search savings.

## Follow-up before the independent search

The first search found only the original, with 803 hits on its two
modular tests for exactly two retained entries. The existing second
search matches powers two through four modulo 143² instead. Before
the exact comparison, also record the following more permissive test.
Keep the same finite bound |y| ≤ 1,011, the first three exact totals
and only the fourth power modulo 143² in y units. For each match
record the fourth-power difference after dividing out 143². Compare
the cases passing the original stronger condition modulo 143⁴ and
determine the smallest additional modulus needed for uniqueness if
that weaker test has alternatives. Independently check any positive
examples. The shorter modulus result assumes the bound, since the
projection bound itself uses the exact fourth total.

## Further question before testing the three-sum alternatives

Pick a pair and use the [10,638 earlier examples](prime_thirteen_triples.html)
with the same first three sums. Each keeps exactly three originals.
Can we pick eleven different sets that share only the chosen two primes
pairwise? Each must have a different third original, so eleven is the
absolute maximum within that collection. Deleting the chosen two
would give an 11 × 11 square of 121 distinct primes, all rows agreeing
on three sums. Its diagonal could be the remaining original primes,
in order. Check all 78 pairs. Try the original interval and also allow
one more step on either side as in the viewer. Seek an exact smallest
common radius if the construction succeeds. Validate witnesses by
direct division, powers of the primes themselves and shared entries.
Use a second search to check any claim of optimality. This is a
question about the specific collection on the 390 grid.

## New spacing after the 390-grid result

The collection yields 59 full boards, all outside the original
interval. For pair (1,13) even all 347 choices are insufficient.
Use additional rows from the 330 grid. In units of 330 the original
step becomes 91 = 7 × 13, so the same three-moment construction
applies with different primes controlling the remainders. Require
all the new values to lie within the original endpoints. Combine
the two grids, testing all 78 pairs within these endpoints, then
the larger interval if needed. Use the common unit 30. Goal is
a verified construction for every pair. Independently check all
121 primes and all twelve lines on each board, including the
diagonal. For the 390 grid verify the count of 59 and the shortest
radius by the second method. Compute cost is local only.

## Trying for thirteen matching lines after all 78 constructions

The two grids worked inside the original interval for every pair.
Ask whether the other diagonal can be made to match too. Try it as
a separate three-sum example retaining the sixth of the eleven
remaining originals. Assign each of its ten new primes to a different
row and require the middle row to avoid them all. Check all 121 cells,
the original order along the main diagonal and the thirteen power
comparisons directly. Record solutions where found. Look for another
way to realize this if these two collections are insufficient. The
thirteen lines here are the eleven rows and both main diagonals.

## Third grid after matching both diagonals in four squares

With the original order, both diagonals work for (1,12), (1,13),
(2,13) and (7,12) in the first construction. Add candidates at
offsets divisible by 210, inside the endpoints. This costs more.
The step becomes 143. There are 467 available primes and 11,534
pairs of patterns compatible with keeping exactly three originals.
Try partial selections if sufficient. Verify every used number
by direct division, every line in ordinary units and the original
ordering. An existence result needs only the used rows. Keep
one low-priority local thread. Test the alternative placements on
the new grid first, then allow them to mix with the earlier two.
Check fourth sums for collisions among the thirteen lines.

## Shortening the fourth total inside the interval

The second enumeration produced 174 unequal fourth sums, with no
normalized residual divisible by 71. For the bound 212,310, test
the reduced raw modulus 25 × 7 × 143² × 71 after using the lower
three sums exactly. Using the same list, repeat within the narrower
original endpoints. In both cases find the smallest multiplier of
25 × 7 × 143² on the raw fourth sum that separates the original from
every rival retaining at least two primes. Count and check the positive
witnesses for all smaller multipliers, including the last one. These
are conditional, finite tests using the second enumeration.

## Confirmation of the shorter test

The smaller interval gave 62 alternatives and multiplier 43.
Run the first algorithm again with the fourth power reduced
modulo 143². Keep the cube modulo 143³ and the final exact
comparison of the first three sums. Check equality of every row
of both lists, including each signed fourth difference. This
single pass at the wider bound also covers the original interval.

## Avoid reuse across all 78 squares

All 78 pairs worked on the 210 grid. There are 1,014 distinct
eleven-prime lines. Adding the pairs back gives only 893 distinct
sets of thirteen. In addition to the repeated original, some
alternatives occur for different pairs. Repeat the construction
in lexicographic pair order, excluding previously used fourth totals
after adding back the pair. Seek 936 different alternatives and
the one original, with all 937 fourth totals different, retaining
the full coverage of 467 primes. Verify the 1,014 lines before
adding back the pair as well. Reuse the generated candidates.
