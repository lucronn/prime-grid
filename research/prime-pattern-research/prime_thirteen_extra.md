# Which square tests identify the 13 primes for the longest time?

**31 comparisons single out the original 13 primes through start
90,900,316,782.** One step farther, the line at **90,900,316,783**
matches even the full 53 compatible cells. Ten of its numbers are
prime. Three are products of two primes. A product test on row 9
extends the range by another **1,105,803,960** starts.

[Full-resolution grid](prime_thirteen_limit_plot.png)
· [All 24 minimum test sets](prime_thirteen_limit.csv)
· [Complete calculation](prime_thirteen_limit.py)
· [Independent trial division](prime_thirteen_limit_check.cpp)

![31 highlighted cells and the two product columns beside the three progressions](prime_thirteen_limit_plot.png)

## What was maximized

Take \(n_i=A+(i-1)D\), with \(D=30,030\), \(1\le i\le13\).
At \(A=14,933,623\) all thirteen are prime. A clue at row i,
column j asks whether \(n_j\) is a square modulo \(n_i\). Use only
off-diagonal cells that answer yes on the original line. There
are 87 of them. The **first repeat** is the smallest other positive
start passing every selected clue. All positive starts count,
including lines with composite terms or shared divisors.

Keep the [same compatibility rule](prime_thirteen_signs.md). Each
chosen difference \(D(j-i)\) must have positive Jacobi sign on
the corresponding generalized Fermat row \(F_i=B_i^{2^{21}}+1\)
of one complete 13-base window. Use the 112 windows that survived
the published 42-bit cut and both directions. This gives 224
orientations and 194 distinct patterns of allowed cells. The
quantity being maximized is how long the ordinary 13-prime line
stays unique. The compatible signs alone give no evidence of
increased prime yield. An unrestricted comparison using all
[87 original cells](prime_thirteen_copies.md) has a different limit.

## Why the record stops at 90,900,316,783

Only one window supports this range. It uses product rank 756,748
in the existing grid, multipliers \(472,478,\ldots,544\) in that
order and common product power 21,121 modulo 30,030. There are
53 compatible cells. At starts coprime to D these merge to 38
distinct tests because two signed gaps differing by a square
factor give equivalent tests in the same row.

For each of the other 193 patterns, a positive start at or below
36,724,526,887 passes *every* cell in that pattern. The calculation
uses 43 such starts and checks all their prime divisors. A subset
of a pattern always admits its full pattern's witness. This rules
out all the other windows at once, at any list length.

The first repeat on the winning window passes **82 of all 87**
positive comparisons. Its three composite rows are as follows.

| Row | Term | Factorization | Original positive columns missed |
| ---: | ---: | :--- | :--- |
| 5 | 90,900,436,903 | 47 × 1,934,051,849 | 8, 11 |
| 9 | 90,900,557,023 | 31 × 2,932,276,033 | None |
| 12 | 90,900,647,113 | 17 × 5,347,096,889 | 1, 6, 9 |

All five missed cells lie outside the winning pattern. Row 9
passes every original positive check, including the extra column
that the compatibility rule leaves out.

### Why 31 is the minimum

Each of 19 independently checked rival lines passes all 38
tests except one. They force 19 different tests. For example,
the start 139,300,327 requires row 2, column 9. These 19 already
force all coprime rivals into 180 classes modulo 120,120. Nonunits
are excluded as described below.

Among other starts through 90,900,316,782 exactly 2,289 pass those
19. For each, list the remaining tests it fails. To identify the
original, a selection must contain at least one test in each list.
Deleting duplicate lists and supersets leaves 31 pairs, 16 triples
and seven quadruples. Exhausting the \(2^{19}=524,288\) subsets of
the remaining tests gives 2,905 successful selections. The minimum
is **12 more**, making **31**. A second search branching on the
shortest unmet list gives the same 24 minima. All 24 include
row 9, column 2 alongside the 19 forced tests.

The 24 sets have a visible structure. There are six ways to
choose all rows except row 4. On row 4 take any three of columns
2, 3, 5 and 6. Their four signed gaps are \(-2,-1,1,2\).
The product of the four differences is \(4D^4\), a unit square
on every remaining line. If three are squares, the fourth follows
by division. The four tests have 1, 1, 3 and 2 equivalent column
choices, giving \(3+2+6+6=17\) distinct triples after accounting
for the choices. The six selections on the other rows contribute
192, 192, 576, 576, 576 and 576 concrete choices. The total is
\(17(2\cdot192+4\cdot576)=45,696\) unordered lists.

## One product exposes the ninth row

Columns 4 and 10 on row 9 have remainders \(-5D\) and \(D\).
Both are nonsquares on the original row. Their product is
\(-5D^2\), a square, because
\[
  5,913,571^2\equiv-5\pmod{15,173,863}.
\]
At the first repeat 31 divides the row and
\((-5)^{15}\equiv-1\pmod{31}\), so the product fails. On the
compatible prize window the ninth base is \(520S\). Its Fermat
row is 1 modulo 4 and 1 modulo 5, giving a positive Jacobi sign
for \(-5\). The product is eligible under the same sign rule.

For every one of the 45,696 minimum lists, adding this test makes
**92,006,120,743** the first repeat. It has eight primes. Even
starting with all 53 compatible cells, no single test that
multiplies columns within one row can do better **on this window**.

* The two repeats pass all 53 single cells.
* The first has composite rows 5, 9 and 12. The second has
  composite rows 1, 4, 7, 11 and 13. The two sets are disjoint.
* In each row at least one repeat has a prime modulus and agrees
  with all twelve original signs. The code checks every sign
  directly. By multiplicativity it also agrees on every product
  in that row. A single extra product always leaves one repeat.

The same argument works with repeated factors since all terms
are units in other rows. A second independent product, or a
different window after allowing products, is a separate question.

## What happens when only a few clues are added?

The [previous best 20](prime_thirteen_signs.md) allow two windows
with lower multiplier 476. Their 47 allowed cells give 37 tests.
Holding the 20 fixed leaves 17 optional tests. Two calculations
give the first repeat for every one of the 131,072 extensions.
The table shows a sequence attaining the best range at *each* size.
Pairs are (row, column), numbered from one.

| Clues | Add this cell | First repeat | Optimal sets of added tests |
| ---: | :--- | ---: | ---: |
| 20 | Starting list | 1,610,598,727 | 1 |
| 21 | (9, 12) | 1,643,620,663 | 2 |
| 22 | (6, 4) | 2,279,297,023 | 1 |
| 23 | (5, 8) | 2,966,098,903 | 2 |
| 24 | (3, 10) | 3,306,088,327 | 6 |
| 25 | (12, 9) | 4,053,834,823 | 6 |

[Full-resolution grid](prime_thirteen_extra_plot.png)
· [All tied choices and examples](prime_thirteen_extra.csv)
· [Enumeration](prime_thirteen_extra.py)
· [Independent sieve](prime_thirteen_extra_check.py)

![The five new cells in order and the first repeat at each size](prime_thirteen_extra_plot.png)

Row 3, column 10 ties row 9, column 12 as a first addition.
Only **(9, 12) followed by (6, 4)** attains both the 21- and
22-clue optima while retaining the original list. In the ninth
row, \(1,336,655^2\) gives column 12 modulo 15,173,863.
The ninth terms on the first two rival lines have divisors 547
and 2,161 respectively. Neither admits a root of \(3D\).
The third rival at 1,643,620,663 has **eleven primes**. Its
sixth and thirteenth rows are composite. On row 6 the factor
167 excludes column 4 because \((-2D)^{83}\equiv-1\bmod167\).

There are precisely three sequences that attain all five successive
maxima without replacing an earlier test. The fourth step can use
(3, 10), (7, 13) or (11, 3), with (11, 9) equivalent to (11, 3).
The other four steps are fixed.

### A five-line proof that five additions are needed

For each line below, the last column shows *all* remaining eligible
tests that would reject it. Each listed start passes the original
20. Only one representative of each equivalent pair appears.

| Other start | Available tests that fail |
| ---: | :--- |
| 2,183,298,703 | (9, 12) |
| 2,663,280,343 | (5, 8) |
| 1,643,620,663 | (6, 4) or (13, 5) |
| 2,966,098,903 | (3, 10), (7, 13) or (11, 3) |
| 3,306,088,327 | (2, 7), (6, 8) or (12, 9) |

These five rows of choices are disjoint. With five slots, another
start, 3,461,823,847, forces (12, 9) from their union. All six
remaining combinations work. The repeat at 4,053,834,823 passes
all 47 eligible cells, with composite terms at rows 5, 6 and 10.

### Redesigning the list

Releasing the original 20 allows the same windows to reach
4,053,834,823 using only 23 tests. Opening the choice of windows
pushes the 23-test record farther.

| Size | Best on the original two windows | Best across 112 windows | Winning test sets across all windows | Concrete lists |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 1,610,598,727 | 1,610,598,727 | 1 | 54 |
| 21 | 1,643,620,663 | 1,643,620,663 | 5 | 198 |
| 22 | 2,663,280,343 | 2,708,733,823 | 6 | 384 |
| 23 | 4,053,834,823 | 4,668,696,343 | 1 | 96 |

All 198 winning lists at 21 admit exactly the same first rival.
The 22- and 23-clue winners use the same product at grid rank
214,030 with power 26,581. The first uses multipliers 460 through
532 in steps of six. The second shifts to 466 through 538. They
share twelve bases. None of the six winning 22-test sets is
contained in the winning 23-test set.

## How the checks work

1. Test sets merge cells within one row whose signed gaps differ by
   a square factor. For a start coprime to D, every prime divisor of
   a row is odd and coprime to each gap. Roots lift from every such
   prime to all of its powers. Conversely one failed prime divisor
   rules out a root. Thus the checks cover repeated factors as well
   as square-free rows.
2. To account for nonunits, if a prime p divides both start and D,
   a full residue class of rows is divisible by \(p^2\). A selected
   column differing by a gap prime to p would contain exactly one
   factor of p. For the 19 mandatory tests all possible concrete
   choices rule out 2, 3, 5 and 7. For the residual common divisors
   11, 13 and 143 the [reduced-row calculation](prime_thirteen_reach.md#exactly-1723-lists-last-at-least-as-long-as-the-first)
   eliminates all remaining classes.
3. The [wheel sieve](prime_thirteen_copies.cpp) crossed out
   starts using primes through 3,200, then factored the residual
   rows. An independent implementation used the 180 residue
   classes and progression crossing through 1,600, then
   [trial division](prime_thirteen_limit_check.cpp) through the
   square root of the largest possible row. A larger prime occurs
   at most once in a row. A negative sign there would need a
   negative sign at a smaller divisor since all 87 Jacobi signs
   are positive. Both methods agreed on all 2,308 other starts
   passing the 19 mandatory tests through 92,006,120,743 and on
   their entire 66-bit failure masks.
4. For sizes 20 to 23 a subset of rival lines suffices for an
   upper bound. Two arithmetic sieves agreed on the failure masks
   in the original 180 classes and the classes with two gap-11
   signs flipped, through 4,053,834,823. Keep 225,908 records
   with at most 18 failures, plus 11 directly checked starts.
   For each target endpoint use only earlier rivals.
   [Selecting or skipping each clue](prime_thirteen_signs.cpp)
   and [branching on unmet constraints](prime_thirteen_signs_verify.cpp)
   returned identical sets across the sign patterns. Each finalist
   then passed the *full* domain check through its claimed first
   rival, using two sieves. Every finalist uses its entire budget
   in distinct tests, so duplicating an equivalent cell cannot
   improve a tie.
5. For the 17 optional tests the two sieves found 21 rivals through
   4,053,834,823. One calculation scanned this list for each subset.
   The other recorded the earliest rival for each exact failure mask,
   then minimized over all submasks of the omitted tests. They agreed
   on all ranges, including 17,808 subsets reaching the ceiling.

### Reproduction

Use the existing [offline environment](gfn_discovery_prefix42.md#reproduction)
with Clang C++17, assertions enabled and one numerical thread. Add
matplotlib 3.11.2 for the two figures. The first two commands rebuild
the published cuts through 42 bits and check both CSVs. A test-set
mask uses the [same 66-bit order](prime_thirteen_clues.py) as the
earlier work. Each example cell uses row and column starting at one.
Window entries give product rank, lower multiplier, direction and
common product power.

~~~sh
nice -n 19 python -B prime_thirteen_extra.py
nice -n 19 python -B prime_thirteen_limit.py
nice -n 19 python -B prime_thirteen_extra_plot.py
nice -n 19 python -B prime_thirteen_limit_plot.py
~~~

The final joint replay on one low-priority M4 core used 36.72 CPU
seconds, 38.23 elapsed and 364,331,008 peak resident bytes. Both
figures together used another 1.07 CPU seconds. The earlier pilots
and repeated checks add work. No GPU or Colab time was used.
The discovery estimate remains 93,490.705158 conditional T4-years.

## Plan · December 23, 2026

Keep the [two surviving windows](prime_thirteen_signs.md) at lower
multiplier 476, increasing, with common power 21,121. Start from the
longest-lasting 20 comparisons. For each possible extra comparison
measure the first different positive start at step 30,030 passing
the enlarged list. Include composites and shared divisors. Check the
previously suggested row 3, column 10 against all alternatives.

Find the first start matching *every* allowed comparison and, if
affordable, the shortest extension reaching this ceiling. Compare
retaining all 20 with choosing 21 tests freely on the same windows.
Try to extend the optimum to all published 42-bit windows if small
enough. Check each maximum independently with another exact method.
Measure CPU and peak storage on one low-priority core. Use the ordinary
grid and existing published signs only. The scope is identification
by square comparisons, which supplies no prime-yield evidence.

### Follow-up prompted by the scan

The best window changed twice as the comparison budget rose.
Remove the budget and maximize the first different start across
all 112 windows. In the pilot a pattern of 53 cells first repeated
at 90,900,316,783. Check a unit witness below that start for every
competing sign pattern. Try to prove the smallest number of clues
that reaches this endpoint. Check both the earlier rivals and
every minimum by independent arithmetic and subset searches.
