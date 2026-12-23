# Five extra tests identify the 13 primes until the next all-prime match

The line beginning at **14,933,623** and the line beginning at
**11,686,073,023,663** each contain thirteen primes spaced 30,030
apart. They give the same answers to all **156** off-diagonal square
questions. The [earlier census](prime_thirteen_copies.md) found the
second line. The new result is how few product tests it takes to
rule out **every other positive start below it**, including lines
with composites, while fitting one of the published prize-grid windows.

**Five extra tests suffice, and four cannot do it.** All five-test
solutions use rows **2, 9, 9, 10 and 13**. Exactly 144 five-test lists use
just eleven column entries in total. Each needs a triple on row 2.
If each test can multiply only two columns, the minimum rises to six.

[Full-resolution grid](prime_thirteen_products_plot.png) ·
[184 witnesses](prime_thirteen_products.csv) ·
[Reproduce the proof](prime_thirteen_products.py) ·
[Independent check](prime_thirteen_products_check.py)

![The 43 selected cells and the five groups of product columns, aligned with the original 13 primes and their first all-prime match.](prime_thirteen_products_plot.png)

## Reading the grid

Write \(n_i=A+(i-1)D\), where \(D=30,030\). Row i, column j asks
whether \(n_j\) is a square modulo \(n_i\). For example, on row 9,
column 4 has remainder \(-5D\), and column 6 has remainder \(-3D\).
Their product is \(15D^2\). After the single tests exclude common
divisors with D, this asks exactly whether **15** has a square root
modulo the ninth number.

The 43 teal cells alone admit **33** other starts before the second
all-prime line. The five numbered tests reject all 33. Each of the
roots below can be checked by squaring and reducing on its own row.

| Test | Row | Multiply columns | Equivalent value | A root on the original row | Rivals rejected | Rejected by this test alone |
| ---: | ---: | :--- | ---: | ---: | ---: | ---: |
| 1 | 2 | 1 × 4 × 13 | −1,365 | 5,077,200 | 11 | 4 |
| 2 | 9 | 2 × 5 | 7 | 894,264 | 14 | 2 |
| 3 | 9 | 4 × 6 | 15 | 9,070,655 | 16 | 5 |
| 4 | 10 | 1 × 11 | −1 | 6,813,897 | 7 | 4 |
| 5 | 13 | 1 × 8 | 15 | 14,600,257 | 6 | 3 |

The rejection counts overlap. The first rival, **139,300,327**,
fails just test 1. Its second term is \(83\cdot1,678,679\), and
\(-1365\) is a nonsquare modulo 83. Test 3 alone removes the
[earlier match of all 156 single answers](prime_thirteen_copies.md)
at 2,962,129,213,783. Its ninth term is divisible by \(31^2\).

## What the optimum measures

Keep the [earlier compatibility rule](prime_thirteen_signs.md).
Each selected comparison must be a square on the original line.
Its signed gap \(D(j-i)\), or product of such gaps, must have
positive Jacobi sign on the corresponding generalized Fermat row
of one complete 42-bit window. The window is fixed for the entire
list. We checked both directions of all 112 windows, giving 224
orientations and 194 distinct sign patterns. These signs describe
a compatibility constraint. Whether a candidate is prime is a
different question.

Use all available single-column comparisons for free. Adding one
cannot shorten the range. An extra test may multiply any nonempty
subset of the other twelve columns in one row. The same row can
appear again. For each budget maximize the first *different*
positive start passing the tests. This optimizes the number of
extra products with the singles available. It leaves the separate
problem of minimizing the total number of tests open.

| Extra tests | Best first repeat | If restricted to pairs | Winning windows for unrestricted products |
| ---: | ---: | ---: | ---: |
| 0 | 90,900,316,783 | 90,900,316,783 | 1 |
| 1 | 150,427,092,583 | 150,427,092,583 | 1 |
| 2 | 708,405,916,903 | 708,405,916,903 | 1 |
| 3 | 1,593,834,532,447 | 1,593,834,532,447 | 1 |
| 4 | 2,962,129,213,783 | 2,962,129,213,783 | 3 |
| 5 | **11,686,073,023,663** | 7,539,904,668,943 | 1 |
| 6 or more | 11,686,073,023,663 | 11,686,073,023,663 | |

The winning window for two and five uses grid product rank 41,645,
multipliers 470 through 542 in steps of six, in increasing order,
and common power 12,541 modulo D. The three-test winner shifts the
same sequence forward by one position, keeping twelve of its bases.
The one-test winner uses rank 377,547, lower multiplier 478 and
power 14,821. At four tests the two overlapping windows tie with
rank 3,478,820, lower multiplier 472 and power 841. Only the
470 window reaches the four-test record with pairs.

The five-test endpoint is **128.56 times** the [single-column
endpoint](prime_thirteen_extra.md). The second all-prime line
sets an absolute ceiling. At a prime row, the sign of a product
is the product of the individual signs. All 156 individual signs
already agree, so even asking all \(13(2^{12}-1)=53,235\) product
questions fails to separate these two lines.

### The two-test solution

Take **2 on row 9** using columns 7 and 8 and **33 on row 13**
using columns 2 and 10. Of the starts that pass all 43 singles
up to the new record, exactly five come before it.

| Start | Rows where any eligible product can reject the start | One rejecting value and prime divisor |
| ---: | :--- | :--- |
| 139,300,327 | 2, 13 | 33 modulo 1,129 |
| 45,323,070,607 | 9 | 2 modulo 19 |
| 95,154,909,463 | 1, 13 | 33 modulo 47 |
| 123,080,390,863 | 2, 4, 9 | 2 modulo 421 |
| 380,480,138,743 | 9, 12 | 2 modulo 60,101 |
| 708,405,916,903 | 3, 10 | Both selected tests pass |

The second line in the table forces row 9. The first and third
then force row 13. Neither row can reject the sixth line, which
has ten primes and three composites. There are 128 choices on
row 9 and 1,024 on row 13. Restricting each to pairs leaves
\(7\cdot5=35\) choices. Keeping the old 53-cell window instead
gives a best two-test endpoint of 349,171,851,103. Its previous
[one-product result](prime_thirteen_extra.md) was 92,006,120,743.

## Why all the minimum solutions are equivalent

Each of the 33 rivals that passes the 43 singles contributes one
bit to a test's rejection set. Across the 13 rows there are only
**27 distinct nonempty sets** for eligible products, 18 for pairs.
Checking every selection of four of the 27 gives no cover of all
33 rivals. Exactly three selections of five cover them all. Each
uses one test on row 2, two on row 9 and one each on rows 10 and
13. With pairs alone there are 30 covers of size six.

Row 2 explains why a triple saves a test. On columns 1, 4 and 13,
the signs on the original and the window are respectively
\((-,-),(+,-),(-,+)\). Multiplying all three gives two plus signs.
No pair of those three does. The only three-column choices giving
the required rejection set on row 2 are **1, 4, 13** and **1, 10,
13**. Both reduce to the same test because the two interchangeable
gaps are 2 and 8. For the first triple,
\[
(-D)(2D)(11D)=-22D^3=-1365(22D)^2.
\]
The minimum total of eleven column entries needs this triple and
four pairs. Counting all ways gives \(2\cdot2\cdot1\cdot6\cdot6=144\).

The three covers differ only in row 9. Choose any two of the tests
for \(7,15,858\). Their product is \(90,090=3D\), the gap for
column 12, already required to be a square in this row. Division
by two unit squares establishes the third. In particular the two
smallest values work together.

The same reasoning covers long products. Ignore square factors
and encode a signed gap by the parity of its sign and its
exponents of \(2,3,5,7,11,13\). Multiplication adds these seven
bits modulo two. On each row, ratios of products whose vectors
differ by a sum of the required single vectors are unit squares.
For each of the five selected rejection sets the program checks
this condition on every representative. It then compares the
spaces generated on each row after adjoining a cover. All three
give the same spaces, so the equivalence holds for **every positive
start** at this step. Common divisors with D already fail the
singles.

Counting arbitrary subsets of columns, including optional factors
that are already squares, gives 128 choices in each of the first
three selected sets and 512 in each of the last two. All three
covers together give \(3\cdot128^3\cdot512^2=\)
**1,649,267,441,664** unordered selections of five tests. This
counts syntactically different choices with the same mathematical
effect. The 43 single comparisons are fixed throughout.

## Where the pattern admits composites

The first composite imitation of the five tests and 43 singles
starts at **13,318,040,756,047**. It contains seven primes. On row
12, multiplying columns 11 and 13 tests \(-1\). The factor
2,612,791 of that row is 3 modulo 4 and rules out a square root.
This sixth test still fits the winning window.

The very next match, **13,582,899,161,023**, contains nine primes
and passes **every eligible column product on this window**. For
each prime factor in each row, record a bit for each nonsquare
column. The observed vector is always zero, the original vector,
the prize-window vector or their bitwise sum. Any product with
even parity against both reference vectors has even parity
against all four possibilities. Direct testing of every eligible
subset confirms the obstruction.

The table gives every match after the original through the [known
unrestricted product match](prime_thirteen_copies.md). The endpoint
applies to the start.

| Start | Composite rows |
| ---: | :--- |
| 11,686,073,023,663 | None |
| 13,318,040,756,047 | 1, 6, 7, 10, 11, 12 |
| 13,582,899,161,023 | 4, 6, 7, 9 |
| 13,754,621,534,527 | 7, 10, 12, 13 |
| 28,551,202,133,767 | 6, 7, 10, 12 |
| 29,452,148,610,127 | 1, 11 |
| 29,794,365,582,463 | 11, 13 |
| 33,303,840,941,167 | 5, 8, 10, 13 |
| 34,784,342,346,367 | 7, 11 |

These tests were optimized for the original line. Their range
measures identification. The composite matches show why using the
pattern alone cannot certify primality or justify skipping prize
tests. The study supplies no measured gain in prime yield.

## How the bounds were verified

* **Upper bounds.** The [CSV](prime_thirteen_products.csv) contains
  184 ordinary rivals sufficient for every bound and every winning
  window claim. Its failure masks use the [66-test order](prime_thirteen_clues.py).
  The final two fields refer to the displayed 43 singles and five
  numbered tests. For each window take only rivals passing its
  singles. Ask whether a selection of the allowed size can reject
  them all before the threshold and then through it. The first
  solver branches on the rival with fewest remaining choices.
  Independently the second computes the binary span of column
  signatures with one bit per local factor and two compatibility
  bits, enumerates row multisets and tracks all achievable sets of
  unrejected rivals. All 1,792 orientation and budget checks agree.
  The witness file needs only a subset of the rivals to rule out a
  better answer.
* **Attainment.** For each winning window, a prime \(p\) shared
  by the start and D makes a row in one class modulo p divisible by
  \(p^2\). A required column outside that class has valuation one.
  The single comparisons cover every such class for all six possible
  primes. Among units, reciprocity leaves exactly 180 classes modulo
  120,120 for each finalist. On these starts, every signed gap is
  coprime to its row. A root modulo each distinct prime divisor is
  necessary and sufficient, by lifting and the Chinese remainder
  theorem. This includes repeated prime factors.
* **Independent searches.** The [first wheel](prime_thirteen_copies.cpp)
  combines 17, 19 and 23, screens through 3,850 and factors the
  remaining rows with FLINT. The [independent wheel](prime_thirteen_products_check.cpp)
  adds 29, crosses progressions through 2,039 and uses simultaneous
  trial division through the square root of the largest row.
  A larger prime divisor occurs only once. Its sign is determined by
  the Jacobi sign and the smaller factors. The check reconstructs
  every factor and tests actual column values by Euler powers.
  The two searches agreed on all starts, exponents and local sign
  vectors for the five finalist patterns and the longer scan.

### Reproduction

Use the [existing offline environment](gfn_discovery_prefix42.md#reproduction),
Clang C++17 and one numerical thread. Leave assertions enabled.
The [figure](prime_thirteen_products_plot.py) also needs matplotlib
3.11.2. The main program rebuilds the published 42-bit windows.

~~~sh
nice -n 19 python -B prime_thirteen_products.py
nice -n 19 python -B prime_thirteen_products_plot.py
~~~

The final verification on one low-priority M4 core used 16.51 CPU
seconds, 16.79 elapsed and 322,420,736 bytes peak resident memory.
The 4,550 × 2,990 figure and preview used 1.03 additional CPU
seconds. Pilot searches and development checks add work. No GPU
or Colab time was used. Retain the prior estimate of 93,490.705158
conditional T4-years.

## Plan · December 23, 2026

Continue the [single-column comparison](prime_thirteen_extra.md).
Start at 14,933,623 and step by 30,030. A rival is a different
positive start at the same step. Include all composite and nonunit
starts. Retain all original positive square tests compatible with
one complete 42-bit window. Count both directions. Add up to two
tests on distinct rows, allowing any nonempty product of columns
other than the row itself. Require a square on the original row
and a positive Jacobi sign for the product of signed differences
on the corresponding generalized Fermat row. Maximize the first
rival, first with one test and then with two. Compare with using
only pairs of columns. Where possible bound the effect of adding
further products.

For upper bounds, search the 180 original Jacobi classes for
explicit rivals on each window. At a prime divisor in a rival row,
record which column values are nonsquares. For all eligible products
to pass, this bit vector must lie in the binary span of the original
and the prize-window sign vectors. Thus rows outside this condition
are the only places an added test can reject a rival. Check for
one or two rows hitting every earlier rival. For any record include
all starting classes, audit shared divisors and independently verify
the arithmetic. Use the existing 42-bit signs, one offline
low-priority core and ordinary progressions. This study measures
distinguishability. A reduction in prize search costs would need
separate evidence of predictive value.

### Follow-up before testing beyond the first all-prime match

The first scan gave a complete range through five products and
found a list using four pairs and one triple. Keep this list fixed.
Check whether the 144 shortest ways of realizing five products
agree even beyond the first all-prime match. Find the earliest
composite imitation for the displayed list up to the previously
known start 34,784,342,346,367, where every column product agrees.
Record every passing line up to that start and verify all factors
independently. The upper endpoint was already known, so this is
a falsification check on the mechanism.
