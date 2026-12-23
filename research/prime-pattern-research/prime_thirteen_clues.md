# How many clues locate the thirteen primes?

**Exactly 18 positive square comparisons identify the line beginning
at 14,933,623 among all 536,477,785 starts on the grid.** Every set
of 17 leaves at least one other start, even if the choice of cells
can depend on the original line.

[Hide a clue to see a rival](prime_thirteen_clues.html)
· [The longest possible range with 18 clues](prime_thirteen_reach.md)
· [The full square table](prime_thirteen_residues.md)
· [The first exact repeat on a larger grid](prime_thirteen_copies.md)

Number the positions from 1 through 13 and set
\(n_i=A+(i-1)\cdot30{,}030\). A clue at row \(i\), column \(j\)
asks for a solution to \(x^2\equiv n_j\pmod{n_i}\). Choose only
from the 87 off-diagonal cells where the original answer is yes.
A rival has to answer yes in the chosen cells. All other cells
are free. Every positive integer start with \(n_{13}\le536{,}838{,}145\)
is in play, including starts with composite terms or repeated factors.

## A shortest list

| Row | Original prime | Columns to check |
| ---: | ---: | :--- |
| 1 | 14,933,623 | 4, 12 |
| 2 | 14,963,653 | 9 |
| 3 | 14,993,683 | 10 |
| 4 | 15,023,713 | 5, 6 |
| 5 | 15,053,743 | 8 |
| 6 | 15,083,773 | 13 |
| 7 | 15,113,803 | 2, 8 |
| 8 | 15,143,833 | 9 |
| 9 | 15,173,863 | 12 |
| 10 | 15,203,893 | 4, 5 |
| 11 | 15,233,923 | 12 |
| 12 | 15,263,953 | 13 |
| 13 | 15,293,983 | 5, 6 |

For example, hide the very first clue, row 1 and column 4.
The line starting at **18,066,247** gives all 17 other answers.
On the original line \(71{,}466^2\) and 15,023,713 both leave
remainder 90,090 modulo 14,933,623. On the rival, 23 divides
the first term. The fourth term leaves remainder **22**
modulo 23, which has no square root. This one comparison
distinguishes the two starts.

Each of the 18 clues has its own rival. There is a stronger
reason to keep **row 2, column 9**. The line beginning at
139,300,327 agrees on every one of the other 86 positives.
Every identifying list must include this cell.

## What if you can only select whole bands?

| Allowed layout | Smallest set of positions | Minimum clues inside it | Shortest lists inside it |
| :--- | :--- | ---: | ---: |
| Columns | 7, 9, 11, 12 | 24 | 16 |
| Crosshairs | 2, 5, 12 | 22 | 166 |

Each set of positions is unique at its size. A crosshair at
position 5, for instance, makes every positive cell in row 5
**or** column 5 available. These are rows and columns of the
square-comparison table, distinct from the [prime pixel grid](prime_thirteen.md).

Two other triples briefly survive the search, (4, 6, 9)
and (4, 9, 11). The line beginning at **15,724,183** defeats both.
It passes every positive clue those triples can use. It belongs
to the second group of starts below, where two comparisons
eleven steps apart have the opposite Jacobi sign.

## Why 18 suffice

Write \(D=30{,}030=2\cdot3\cdot5\cdot7\cdot11\cdot13\).

1. **Starts sharing a factor with the step.** If \(q\mid\gcd(A,D)\),
   exactly one row class modulo \(q\) gives \(q^2\mid n_i\), since
   \(D/q\) is invertible modulo \(q\). In that class a column with
   \(q\nmid(j-i)\) has exactly one factor of \(q\). Its value
   cannot be a square modulo \(q^2\). The list includes such a
   comparison for every row class and every prime dividing \(D\).
2. **All other starts.** The column reduces to \((j-i)D\) modulo
   the row. It is a unit because every prime dividing the gap
   divides \(D\). Removing square factors from the signed gap
   merges the 87 cells into 66 distinct tests on these starts.
   A root requires Jacobi sign +1. Quadratic reciprocity makes the
   signs periodic in \(A\) with period \(4D=120{,}120\). This is
   a multiple of 8 and of every odd prime in any gap or the step.
   Of 23,040 unit classes, exactly 180 survive the 18 clues.
   They are exactly the classes surviving all 87 Jacobi tests.
3. **Actual roots.** There are 803,912 starts in these classes,
   including the original. A root exists precisely when the
   column is a square at every prime divisor of the row.
   All divisors are odd and the gap is a unit, so each local
   root lifts through prime powers and the Chinese remainder
   theorem joins them. The sieve tests every prime through the
   square root of the grid limit. Any larger divisor occurs once
   and is the only such divisor. When all the small divisors
   pass, the positive Jacobi sign forces its sign positive too.
   Exactly one start passes all 18 tests. The independent check
   strips prime powers and checks the remaining prime explicitly.

The same three checks cover every one of the 16 and 166 concrete
lists in the band table.

## Why every 17 fail

For a lower bound we can restrict the opponents to the 803,911
other starts in those 180 classes. For each rival record the set
of tests it fails. An identifying list must intersect every recorded
set. Repetition of a test cannot help on these starts. The three
smallest failure sets are particularly informative.

| Rival start | All failed tests, after merging square multiples |
| ---: | :--- |
| 139,300,327 | (2,9) |
| 1,216,543 | (13,12) or (13,6) |
| 23,148,823 | (13,11) or (13,6) |

Here (13,12) also stands for columns 9 and 4, and (13,11) for
column 5. Thus after choosing (2,9), either choose (13,6) or
omit it and choose both of the other row-13 tests. This leaves
64 or 62 free test types.

The [first search](prime_thirteen_clues.cpp) enumerates the
subsets of rows used. A subset is impossible if any rival has
all its failures outside those rows. Reserve one clue for each
chosen row, plus a second for row 13 when required. Assign
every possible selection in each successive row within the
remaining budget. A rival becomes due at the **last** chosen
row in which it has a failed test. If earlier choices have
missed it, keep only subsets of the current row that hit it.
A row has at most seven free tests, so 128 bits represent
all its choices. This exhausts every admissible list in the
two branches.

| Case | 10 rows | 11 rows | 12 rows | 13 rows | Search nodes | Lists of size ≤17 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| With (13,6) | 35 | 44 | 11 | 1 | 93,900,622 | 0 |
| Without (13,6) | 16 | 41 | 11 | 1 | 8,014,845 | 0 |

The row columns count sets of rows left after the initial
exclusions. No smaller set of rows survives. The two cases
exhaust all lists, including those that omit entire rows.

The [second search](prime_thirteen_clues_verify.cpp) first
chooses one of eight subsets for row 13. It derives compulsory
tests from the remaining singletons and makes binary decisions
on the other tests. When a test is skipped, it checks every
rival for which that was the last opportunity. A synthetic
constraint requires each designated row to appear. A positive
control recovers the displayed 18-cell solution.

## Checking the band counts

Take the 803,911 rivals and add the 803,908 unit starts on which
just the two distance-eleven positives, (1,12) and (12,1), have
negative Jacobi signs. A negative sign already certifies failure.
The same factor sieve decides the others.

For each rival, mark the columns on which it loses at least
one clue. For the crosshair count, mark both ends of each lost
clue. A selection must meet each set of marks. The first group
leaves one four-column choice and three crosshair triples. The
second group eliminates two triples. Within the winning layouts
the 28 and 40 available cells give 25 and 35 distinct tests.
The [first program](prime_thirteen_clues.py) branches on a
rival with the fewest remaining choices. The [independent check](prime_thirteen_clues_check.py)
marks every invalid deletion and every superset of it after
fixing compulsory clues. Both expand all minimum solutions into
concrete cells and check that no other classes or nonunit
starts can pass.

The result concerns finding this particular progression on a
bounded grid. Extending the grid admits a [line with a composite
ninth term](prime_thirteen_copies.md) that passes all 87 clues.
No change to the projected cost of finding a 100-million-digit
prime follows from this identification result.

## How far does each list keep working?

Keep the starting point, the step and the clues fixed. Expand the
upper limit from 536,838,145 to one billion. The displayed list
of 18 first admits a rival at **670,239,727**. Only positions
1, 2, 7 and 13 on this rival are prime. The line fails 31 of
the other positive comparisons.

| Displayed clues | First rival start | Last term of that rival | Composite terms |
| :--- | ---: | ---: | ---: |
| 18 anywhere | 670,239,727 | 670,600,087 | 9 |
| 24 in four columns | 790,206,583 | 790,566,943 | 6 |
| 22 on three crosshairs | 938,027,047 | 938,387,407 | 3 |

The viewer uses a longest-lasting minimum list in each of the
two restricted layouts. For the four columns, eight minimum
lists first repeat at 575,463,607. The other eight last exactly
as far as all 28 positive cells in those columns. For the three
crosshairs, **21 of the 166 shortest lists last as far as all
40 cells**. The first rival to those 21 has composite terms in
positions 1, 4 and 12. The other 145 lists repeat earlier.
The 18-cell example is one particular minimum.
[Changing five cells](prime_thirteen_reach.md) moves its first
rival to **935,483,407**, the upper limit for 18 positive clues.
That is 2,543,640 starts short of the best 22 on three crosshairs.

The [range replay](prime_thirteen_clues_range.py) checks every
extended match of all 183 lists, plus both full band selections.
The same nonunit exclusions and 180 allowed residue classes
leave 694,051 additional starts. One method extends the factor
sieve. A second uses a [packed screen](prime_thirteen_copies.cpp)
on only the shared clues of each family, then factors every term
of all 130, 88 and 1,219 survivors respectively. The complete
lists of starts agree through the new limit. The examples in
the viewer were chosen after this comparison.

## Reproducing the result

Use Python 3.12, numpy 2.5.5, python-flint 0.9.0, gmpy2 2.3.2,
one numerical thread and Clang C++17. Keep assertions enabled.
Run the following from this directory, using an empty temporary
directory for the two replay files. Substitute its path for TMP.

~~~sh
nice -n 19 python -B prime_thirteen_clues.py
nice -n 19 python -B prime_thirteen_clues_check.py --export TMP/rivals
nice -n 19 clang++ -std=c++17 -O3 -Wall -Wextra -Werror prime_thirteen_clues_verify.cpp -o TMP/verify
nice -n 19 TMP/verify TMP/rivals
nice -n 19 python -B prime_thirteen_clues_range.py
~~~

The first command builds the row search in a temporary directory.
Use `--quick` to skip that search or `--viewer` to print the
64 interactive examples. Both arithmetic passes produced identical
803,911 records ordered by start. Each record contains the start
and two failure masks covering the first 63 and last 3 tests in
order of first appearance. The SHA-256 of the little-endian
64-bit triples was
`68ddcbc3cb51353cbcab14747e9181df9a53a8eeb181a87b867ac7c91f8e6da0`.

The second optimization accepted the displayed 18-clue control.
It ruled out all lists of at most 17 in 1,408,812,433 binary
decisions. The numerical runs used one low-priority
Apple M4 core at a time.

| Run | CPU seconds | Elapsed seconds | Peak resident bytes |
| :--- | ---: | ---: | ---: |
| Main arithmetic, compilation and row search | 21.01 | 21.42 | 225,394,688 |
| Independent factor and subset replay | 2.56 | 3.12 | 209,256,448 |
| Independent binary search over clues | 66.17 | 67.41 | 59,064,320 |
| Extension to one billion | 2.23 | 2.31 | 246,611,968 |
| Witness trial division and Chromium | 3.24 | 4.65 | 291,962,880 |

The browser replay checked the 64 single-deletion examples,
the three extended matches, keyboard selection, restoration,
both incoming viewer links and three
layouts at nine widths from 320 to 1,280 pixels. Development,
pilots, repeat runs and separate checker compilation were extra.
No GPU, Colab or prize label data were used.

## Plan · December 23, 2026

Start with the [87 positive square comparisons](prime_thirteen_copies.md)
of the progression beginning at 14,933,623. Hold the step at 30,030.
Consider every positive integer start whose thirteenth term lies at or
below 536,838,145. A selected cell requires that the column entry be a
square modulo the row entry. Include repeated factors and nonunits.

First seek an identifying set, with a different start after any
one clue is removed. To prove minimality, seek a family of rival
starts whose sets of failed cells rule out every shorter choice.
Use the 803,912 starts with matching Jacobi signs for a lower bound,
and check any proposed solution against the entire domain. Record
a gap if the exact optimization is too expensive. Test the result
with independent arithmetic. This is an exhaustive finite question.
It carries no credit toward the cost of discovering a prize prime.
