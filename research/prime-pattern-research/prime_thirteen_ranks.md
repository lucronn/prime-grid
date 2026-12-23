# The thirteen primes on two scales

**Two different ways to space the 13 primes evenly in the prime
list keep exactly the same middle prime, 15,113,803.** Neither
calculation was told to keep it. In fact, rows **9, 10 and 13**
alone determine both answers, without using the middle row.

The nearest repeat using thirteen other primes needs a
column gap of **4**. Moving row 4 by +4 on both examples
lands on the prime picked by the rank fit. [Try both moves](https://lucronn.github.io/prime-grid/milestones/#rank-crossing)
· [Proof of the minimum](#four-is-the-smallest-spread)

Allow three rows to move independently and the smallest
maximum move falls from 26 to **6**. The same solution
minimizes the sum of all movements at **10**.
[See all thirteen ranks and the proof](prime_thirteen_ranks_moves.md)

Swap any of rows 1, 3 and 8 for its lower twin and both
answers stay fixed. A second column can repeat the crossing
after two shifts of +38. [Five twins](#five-twins-and-seven-ways-to-keep-the-crossing)
· [Second crossing](#the-second-crossing-takes-a-shift-of-38)

[High-resolution diagram](prime_thirteen_ranks_plot.png) ·
[549 exact four-prime runs](prime_thirteen_ranks.csv) ·
[Search and verification](prime_thirteen_ranks.py)

![The original ranks and the changes needed for each of the two best fits. The points coincide on row seven.](prime_thirteen_ranks_plot.png)

## Two ways to measure the move

The original primes start at **14,933,623** and increase by
**30,030**. Number all primes in order, so 2 has rank 1 and 3
has rank 2. The first two primes in the line have ranks 966,704
and 968,516. Their rank difference is 1,812, so there are 1,811
primes strictly between them. Across the whole line the twelve
rank differences are

~~~text
1,812  1,813  1,810  1,829  1,789  1,828
1,802  1,850  1,771  1,819  1,839  1,829
~~~

Replace each original prime by a nearby prime so the new ranks
advance by a fixed positive integer. Allow the first prime and
the step to vary. Minimize the largest change on any row.

* Counting **places in the prime list**, start at rank 966,695
  and advance by **1,815**. The largest move is 22 places.
  Rows 9 and 10 move in opposite directions by exactly 22.
* Counting **ordinary integers**, start at rank 966,701 and
  advance by **1,814**. The largest move is 426, from 15,173,863
  down to 15,173,437 on row 9.

Both lists reach rank **977,585** on row 7. Their starting ranks
differ by six and their steps differ by one, so after six steps the
difference vanishes. At distance \(k\) rows from the middle, their
choices are exactly \(k\) places apart on the prime list.

## Why just three rows settle it

Write \(q_i\) for the new rank on row \(i\), numbered from 1.
The three original ranks on rows 9, 10 and 13 are 981,237,
983,008 and 988,495. Their first gap is just **1,771**. The
last three steps average **1,829**. Any common step \(b\)
must satisfy \(b=q_{10}-q_9=(q_{13}-q_{10})/3\).

If \(L_i\) and \(U_i\) are lower and upper bounds on the new
rank, these three rows alone imply

\[
\left\lceil (L_{13}-U_{10})/3\right\rceil
\ \le b \le\ U_{10}-L_9.
\]

| Maximum move | Lowest rank on 9 | Highest on 10 | Lowest on 13 | Minimum step | Maximum step |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 21 places | 981,216 | 983,029 | 988,474 | 1,815 | 1,813 |
| **22 places** | **981,215** | **983,030** | **988,473** | **1,815** | **1,815** |
| 425 in value | 981,214 | 983,027 | 988,467 | 1,814 | 1,813 |
| **426 in value** | **981,213** | **983,027** | **988,467** | **1,814** | **1,814** |

In the two winning rows of this table, the only possible step
equals the upper bound. This forces \(q_9=L_9\) and
\(q_{10}=U_{10}\), fixing the full list. Substituting the other
ten rows verifies that each fits. The other two bounds contradict
each other. For example, the prime at rank 981,213 is exactly
426 below row 9, and the next one at rank 981,214 is 402 below.
This single transition changes the last upper bound from 1,813
to 1,814.

Among all 377 subsets of one, two or three rows, **only 9, 10
and 13** force the same unique list and minimum error for either
measure. Both tests kept every fitted rank inside the grid,
including ranks on omitted rows.

### What one more place buys

With each rank limit, minimize the largest change in value.
The same three rows force all five unique answers. The first
relaxation moves the middle to its twin prime **15,113,801**.

| Allowed places | Smallest maximum value change | First rank | Rank step | Middle prime |
| ---: | ---: | ---: | ---: | ---: |
| 22 | 498 | 966,695 | 1,815 | 15,113,803 |
| 23 | 456 | 966,694 | 1,815 | 15,113,801 |
| 24 | 444 | 966,693 | 1,815 | 15,113,779 |
| 25 | 434 | 966,692 | 1,815 | 15,113,773 |
| 26 | 426 | 966,701 | 1,814 | 15,113,803 |

There are 34 possible lists within 26 places on all thirteen
rows and 60 if just the three rows matter. Enumerating the
possible endpoint pairs in each case gives the table. A
[local check](prime_thirteen_ranks_plot.py) enumerates choices
on the adjacent rows 9 and 10 and tests row 13 directly. For
the last entry it drops the rank restriction entirely. The
426 bound is already optimal at any larger allowance.

## How unusual is the alignment?

In the [596 windows](prime_thirteen.csv), **242** have a unique
best fit by each measure. Only the saved line has two unique fits
that both keep its middle prime. It wins on both absolute errors.
The runner-up in both starts at 512,781,707 with step 90,090
and requires 42 places or 870 in value.

The saved line also spans the shortest interval. Divide each
error by the corresponding first-to-last span, 21,791 places or
360,360 in value. Its rankings become **123rd** and **144th**.
The same line starting at 498,157,837 with step 2,762,760 wins
on both relative measures.

For a local comparison, take every other prime within half a
row of the original middle, from 15,098,788 inclusive to
15,128,818 exclusive. Build thirteen targets 30,030 apart around
that prime and replace each by its nearest prime, choosing the
smaller one on a tie. This creates nearby examples of the same
size while relaxing the requirement of equal steps in value.

| Result among 1,809 nearby examples | Count |
| :--- | ---: |
| Both fits unique | 676 |
| Both unique and both keep the middle | 7 |
| Rank error at most 22 and value error at most 426 | 425 |
| Strictly smaller errors on both measures | 268 |
| Both unique, keep the middle and meet both limits | 2 |

The comparisons overlap heavily. The midpoint question came
after seeing the result. These counts give context for the
pattern and cannot establish a discovery probability.

## Can the spacing be exact on both scales?

**Four terms is the maximum** anywhere from 1 through 536,838,145
when the step in value must be a positive multiple of 30,030.
There are **549** such four-term progressions, **76** at the
original step. For example, this one fits entirely between the
first and last primes of the original line.

| Prime | Rank |
| ---: | ---: |
| 14,976,191 | 969,266 |
| 15,006,221 | 971,082 |
| 15,036,251 | 972,898 |
| 15,066,281 | 974,714 |

Each jump adds 30,030 to the value and **1,816** to the rank.
The earliest of the 549 starts at 343,309. The largest step is
\(249 \times 30,030=7,477,470\), starting at 506,481,089.
The [CSV](prime_thirteen_ranks.csv) includes first values, both
steps, lengths and first ranks.

Inside the original thirteen, even allowing equally spaced skips
between rows, **no three** are equally spaced in both senses.
Among the 596 windows, six contain an exact triple, all consecutive
rows. Another question is how many original rows an evenly
spaced rank list can keep when the retained rows can be unevenly
spaced. For the saved line the answer is three. Starting at
rank 966,547 and stepping by 1,829 keeps **rows 10, 12 and 13**.
The missing row 11 would need to move up ten ranks. Fourteen
windows keep three and the other 582 keep at most two.

## If the table misses one prime

Keep all thirteen original primes. Hide just one of the **21,779**
other primes strictly between the first and last terms. Renumber
the remaining list, then redo both optimizations. The answer
depends on where that one missing prime was.

| Missing entry | Possibilities | Effect on the middle |
| :--- | ---: | :--- |
| Between rows 1 and 7 | 10,875 | Both fits still uniquely choose **15,113,803** |
| Between rows 7 and 9 | 3,650 | Both fits now uniquely choose its twin **15,113,801** |
| Between rows 9 and 10 | 1,770 | Five lists tie for the smallest maximum rank change |
| Between rows 10 and 13 | 5,484 | Two lists tie for the smallest maximum rank change |

A deletion before row 9 lowers all three determining ranks by
one. The rank fit therefore still takes steps of 1,815 and the
value fit takes steps of 1,814. Both now meet at **977,584** in
the shortened list. If the missing prime was before row 7, the
original center has moved down one place too. If it was after
row 7, that rank still belongs to the previous prime, just two
integers away.

For the last 24 eligible deletions before row 9, starting with
15,173,437, the best value error rises from 426 to 434. In the
shortened list the ninth fitted rank then corresponds to
15,173,429. The rank and step still agree with the other deletions
before row 9. A deletion between rows 9 and 10 shortens the
already shortest gap by one. The best rank error rises to 23.
A deletion beyond row 10 leaves the 22-place optimum tied.

The [deletion check](prime_thirteen_ranks_missing.py) verifies
the two bounds on the slope for each unique crossing. It also
enumerates all 462 eligible pairs of fitted endpoints giving an
integer step, allowing either 23 places or 600 in value at each
endpoint. Every case finds a fit within each respective bound,
so any optimum must be in that enumeration. Within a gap the
original ranks are fixed. A fitted rank refers to a different
prime only when the deletion crosses that rank. Partitioning at
all such changes checks every deletion. The single-core run
took 0.26 CPU seconds and 0.29 elapsed.

## Five twins and seven ways to keep the crossing

Place the column starting at **14,933,621** beside the
original starting at **14,933,623**. The primes on rows
1, 3, 7, 8 and 10 each have a twin two units to the left.

| Row | Lower twin | Original prime | Effect of switching |
| ---: | ---: | ---: | :--- |
| 1 | 14,933,621 | 14,933,623 | Both fits stay fixed |
| 3 | 14,993,681 | 14,993,683 | Both fits stay fixed |
| 7 | 15,113,801 | 15,113,803 | The chosen middle moves away from the intersection |
| 8 | 15,143,831 | 15,143,833 | Both fits stay fixed |
| 10 | 15,203,891 | 15,203,893 | The best rank error rises to 23 and ties appear |

The behavior holds for any combination of the five switches.
The value fit stays fixed on all 32 choices. The rank fit
stays fixed whenever row 10 stays on the right. To retain
the original middle as well, keep row 7 on the right too.
That leaves **three independent choices** on rows 1, 3 and 8,
or eight selections counting the original. All have the same
two fitted lists and errors.

Across the entire grid, these seven alternatives are **all**
the selections using both columns two units apart with a
unique fit for each measure, different steps and the chosen
prime at their common middle. This time any number of rows
could move. The count requires both columns of thirteen
targets to fit inside the grid and one prime selected per
row. It includes every mixture of left and right choices.

[Two-column enumeration and local check](prime_thirteen_ranks_two.py)

The step 30,030 leaves 1,485 residue pairs where both columns
are coprime to it. A noncoprime column can only contribute a
prime through 13. A direct check of starts 1 through 13
found none. The scan included the wrap from residue 30,029
to residue 1 of the next row. Intersecting thirteen shifted
unions and counting backward to the last empty row agreed
on 1,247 pairs of columns admitting mixed choices. One
additional pair covers every row using the original column
alone. The 1,247 pairs give
7,583 selections using both sides. Of these, 3,137 have a
unique optimum in places and 37 retain their middle in that
fit. The second fit leaves seven, all on the same pair.
The other 7,552 mixed selections come from elsewhere on
the grid and give zero successes. These counts describe
overlapping lists and cannot be treated as independent trials.

Run `nice -n 19 python -B prime_thirteen_ranks_two.py` in
the same environment. The final low-priority M4 run took
3.26 CPU seconds, 3.28 elapsed and 238,649,344 bytes peak
resident. A direct FLINT list verified all 32 local choices.

## Four is the smallest spread

**Count by 30,030 from 280,540,567. Add 4 on rows 1, 3,
9 and 11.** The result contains thirteen primes. Row 4
may also move by 4. These are the only two lists of this
minimum spread that repeat the crossing with thirteen
primes outside the original set.

| Row | Selected prime | Rank | Rank fit | Value fit, in ranks |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 280,540,571 | 15,253,937 | 15,253,967 | 15,253,961 |
| 2 | 280,570,597 | 15,255,472 | 15,255,504 | 15,255,499 |
| 3 | 280,600,631 | 15,257,044 | 15,257,041 | 15,257,037 |
| 4 | 280,630,657 or 280,630,661 | 15,258,577 or 15,258,578 | 15,258,578 | 15,258,575 |
| 5 | 280,660,687 | 15,260,146 | 15,260,115 | 15,260,113 |
| 6 | 280,690,717 | 15,261,675 | 15,261,652 | 15,261,651 |
| **7** | **280,720,747** | **15,263,189** | **15,263,189** | **15,263,189** |
| 8 | 280,750,777 | 15,264,732 | 15,264,726 | 15,264,727 |
| 9 | 280,780,811 | 15,266,278 | 15,266,263 | 15,266,265 |
| 10 | 280,810,837 | 15,267,820 | 15,267,800 | 15,267,803 |
| 11 | 280,840,871 | 15,269,369 | 15,269,337 | 15,269,341 |
| 12 | 280,870,897 | 15,270,875 | 15,270,874 | 15,270,879 |
| 13 | 280,900,927 | 15,272,381 | 15,272,411 | 15,272,417 |

The steps in rank are **1,537** and **1,538**. The first
fit starts six ranks above the second and ends six below.
The original column does the reverse. Both sets have the
same opportunity on row 4. The prime immediately after
15,023,713 is 15,023,717, and the prime immediately after
280,630,657 is 280,630,661. Both successors are exactly
where the respective rank fits land. The largest changes
in the two objectives stay at 22 places and 426 in value
on the original, 32 places and 550 in value on the new strip.

At separation four the original and its right neighbor
allow any nonempty subset of rows 2, 3, 4, 8 and 12 to be
switched while keeping the crossing. These 31 choices
and the two new ones exhaust all 33 crossings among
7,226 mixed choices at that separation. Across all
separations tested, the two displayed middle primes are
the only ones with an accepted fourth row one rank and
four integers below its rank fit. We noticed this after
inspecting the examples.

### Why no narrower strip works

Subtract 30,030 times the zero-based row index from each
chosen prime. Define spread as the maximum of these
thirteen numbers minus the minimum. Require unique optimum
fits with different steps meeting at the selected middle
prime. Require all chosen values within 1 through 536,838,145.

For spreads through four, even if any intermediate column
is available, there are at most two usable columns. If
the left edge is at most 3, it is at least −2 because
the first prime is at least 2. Row 3 then lies in
60,058 through 60,067, all composite. At the upper
grid boundary a strip extending past the edge would put
row 1 in 536,477,782 through 536,477,789, all composite.
Every remaining selected prime exceeds 3. Parity forces an
even spread. At spread 4 the three odd positions occupy
all residues modulo 3 on every row since 3 divides 30,030.
Both extremes occur, so the intermediate odd position
is always divisible by 3. This reduces the minimum to
the checked cases 0, 2 and 4. The only exact single
column is the original. All seven mixed successes at 2
use primes from it.

### The four indispensable rows

Write all ranks relative to 15,263,189. On rows **2, 5,
11 and 13** the original offsets are −7,717, −3,043,
6,180 and 9,192. Within 32 places, rows 2 and 11 force
a step of at least (6,148 + 7,685) / 9 = 1,537.
Rows 5 and 13 force at most (9,224 + 3,075) / 8,
below 1,538. Equality on the first pair fixes the
starting rank. A limit of 31 raises the minimum step
to 1,538 while leaving the upper bound below it.

Omit any one of these rows, even retaining the other
twelve. A second list then fits within 32. Writing it
as c + (row − 7)b, the alternatives for omissions 2, 5,
11 and 13 respectively are (c,b) equal to (1,1537),
(−4,1538), (−1,1537) and (1,1538). Each exceeds 32
only on the omitted row.

At a value limit of 550 the upper rank on row 2 is
−7,682, the lower on row 11 is 6,152, and the upper on
row 13 is 9,228. Thus b is at least 13,834 / 9 and at
most 3,076 / 2, forcing 1,538. Equality on rows 11 and
13 fixes the line, and row 13 uses the entire 550.
So the four rows suffice for both results. Row 7 was
free, with the full ordered prime table still available.

### Can one fit always be forced by four rows?

Yes for the interior fits checked here. At the optimal
budget let each row allow an interval of ranks with at
least two entries. Write a fitted rank as a + ib with
zero-based i. For a fixed integer b, intersect the
intervals after subtracting ib. A unique a must be both
a lower and an upper endpoint. A row attaining the actual
maximum error supplies one of these endpoints. Choose it
and a row supplying the other. They are distinct, and
their equality bounds b on one side. The full feasible
slope interval is the intersection of all pairwise slope
bounds because intervals on a line intersect if and only
if they intersect pairwise. Some pair therefore rules out
the neighboring integer step on the other side, giving
at most four rows in all. A tighter budget would remove
the winning list and cannot introduce an alternative.
The new example attains four even for just the rank fit.

All checked fits have slope above one and sufficient
distance from both grid edges. Every rank interval has
at least two entries. Across the 76 mixed selections
using none of the original primes, the smallest joint
witness needs three rows in 51 cases and four in 25.
Among the 25, seventeen admit separate triples, two
need four for ranks only, two need four for values only
and four need four for both. These are observed counts
for two simultaneous fits. The argument above bounds
each individual fit. Every crossing admits a joint
witness omitting row 7.

### Two columns through separation 38

At each separation take both complete columns inside
the grid. Require both to contribute. Count each
selection once. Among the successes using no original
prime, limit the number of rows from the less-used side.

| Limit | Least separation | Left start | Right rows at the minimum |
| ---: | ---: | ---: | :--- |
| 1 | None through 38 | | |
| 2 | 38 | 232,420,049 | 4, 6 |
| 3 | 26 | 137,648,237 | 1, 3, 5 |
| 4 | 4 | 280,540,567 | 1, 3, 9, 11 |
| 5 or 6 | 4 | 280,540,567 | 1, 3, 9, 11 and optionally 4 |

For these two-column moves the overall scan gives
33,911 strips admitting mixed selections. Among 214,938
selections, 95,640 have a unique rank fit and 1,486 retain
the middle in that fit. The second fit leaves 242 crossings,
166 involving the original column. The remaining 76 occupy
22 strips and use 21 different middle primes. The center
9,100,727 repeats at separations 28 and 36. Forty of the
76 have rank step one above the value step, and 36 one
below. Overlapping selections are dependent. The fits
rely on prime ranks and give no demonstrated reduction
in the cost of finding a prize prime.

[Python census](prime_thirteen_ranks_strip.py) ·
[Independent C++ census](prime_thirteen_ranks_strip_check.cpp) ·
[Local row verification](prime_thirteen_ranks_strip_rows.py)

The first census uses the 5,760 residue classes, with a
separate check through start 13 and both pure covers of
the original line. The second uses every odd number,
testing 2 separately. The two searches agree on all
114 summary records and 242 full witnesses including
row masks, starts, slopes and errors. A local sieve
checks every subset of up to four rows using neighboring
lists. For a step change of one, the nearest feasible
intercept moves at most twelve ranks, because each
individual interval shifts by at most twelve. For the
same step only the adjacent intercepts need checking.
Feasible integer steps form an interval since for integer
steps all shifted endpoints are integers.

Run in the Python environment described below, from
the research directory.

~~~sh
nice -n 19 c++ -O3 -std=c++17 prime_thirteen_ranks_strip_check.cpp -o /tmp/check-strip
nice -n 19 /tmp/check-strip 38 > /tmp/strip-replay.txt
nice -n 19 python -B prime_thirteen_ranks_strip.py /tmp/strip-replay.txt
nice -n 19 python -B prime_thirteen_ranks_strip_rows.py /tmp/strip-replay.txt
~~~

On the M4, the final three checks used 3.60, 12.39 and
0.23 CPU seconds. Peak resident memory was 272,482,304
bytes. The Python timings include the offline launcher.

## The second crossing takes a shift of 38

**Start at 232,420,049. Go down by adding 30,030 on each row.
Move rows 4 and 6 to the right by 38.** All thirteen selected
numbers are prime. Two different evenly spaced lists of prime
ranks meet on row 7 at **232,600,229**. The two shifted entries
break the equal spacing in value.

[Full-resolution grid](prime_thirteen_ranks_crossing.png) ·
[Grid search](prime_thirteen_ranks_disjoint.py) ·
[Independent optimizer](prime_thirteen_ranks_disjoint_check.py) ·
[Local proofs and figure](prime_thirteen_ranks_crossing.py)

![The original column at 232,420,049 contains two composites. The gold squares show the two replacements at offset 38. The fitted prime ranks coincide at the middle.](prime_thirteen_ranks_crossing.png)

Number every prime in order, starting with 2 at rank 1. The
first fit minimizes the largest number of **places** any of the
thirteen primes moves. The second minimizes the largest change in
**value**. Both fits may freely choose a starting rank and a
positive integer step. Both answers must be unique. In the
comparison below their steps also have to differ, and the two
fitted primes on row 7 must equal the selected prime there.

| Column | Measure | Starting rank | Step | Worst move | Rows that force the answer |
| :--- | :--- | ---: | ---: | ---: | :--- |
| Original | Places | 966,695 | 1,815 | 22 | 9, 10, 13 |
| Original | Value | 966,701 | 1,814 | 426 | 9, 10, 13 |
| Second | Places | 12,768,260 | 1,557 | 39 | 3, 10, 13 |
| Second | Value | 12,768,254 | 1,558 | 662 | 2, 10, 13 |

Subtract the second fitted rank from the first on each row.
In the original column the differences go from −6 to +6 in
steps of one. In the second column they run **backward** from
+6 to −6. On row 7 the second pair gives

\[
12,768,260 + 6\cdot 1,557
=12,768,254 + 6\cdot 1,558
=12,777,602.
\]

All four rows needed to force the second intersection are
untouched primes. Checking every subset of up to three rows
gave just the one triple in the table for each objective.
Their union forces both fits. No triple forces both here.

### Why 38 is the minimum in this grid

Take all starts for which thirteen positions spaced by 30,030
lie in 1 through 536,838,145. Exclude the one exact all-prime
column, the original. Allow at most two rows to move horizontally,
independently. Minimize the largest absolute move that yields
thirteen primes and meets the crossing conditions above. The
starting column must already have at least eleven primes.

| Original number of primes | Starts | Both fits unique using nearest primes | Both keep the middle |
| ---: | ---: | ---: | ---: |
| 11 | 1,058 | 427 | 1 |
| 12 | 53 | 25 | 0 |
| 13 | 1 | 1 | 1 |

For the first pass, round each composite to the nearest prime,
breaking ties down. Only one extra column keeps the central
prime with both unique fits. Its two changes are −6 and +38.

Next vary **all** shifts of magnitude at most 38. Include
moving one already prime row in a twelve-prime column. Of
30,803 distinct selections counted per start, 14,484 have a
unique fit in places. Of these, 141 retain the central prime
in that fit. Checking the second objective leaves **seven**.
All start at 232,420,049, move row 6 by +38 and move row 4
by one of

\[
-28,\;-16,\;-10,\;-6,\;+14,\;+32,\;+38.
\]

Thus every successful selection attains the same minimum.
The seven choices are the primes within 38 of 232,510,139.
The only prime within 38 of 232,570,199 is **232,570,237**.
The unshifted composites are
\(17\cdot29\cdot41\cdot11,503\) and \(67\cdot331\cdot10,487\).

A separate common-shift search kept all primes fixed and moved
every composite by the same amount. There were 1,329 candidate
lists from eleven-prime starts and 227 from twelve-prime starts.
The **only** success moved both by +38, picking 232,510,177
and 232,570,237. The shifted column is prime on rows 3, 4, 6,
7, 8 and 9. Its four overlaps with the original eleven are
**3, 7, 8 and 9**.

### A rectangle at equal distances left and right

Hold the other eleven rows fixed and require exactly the same
winning lists **and** the same errors as in the table. Among all
possible replacement primes, row 4 has 72 choices and row 6
has 69. Every combination works, giving **4,968** lists.

In detail, write \(P_k\) for prime number k and let \(r_i,s_i\)
be the two fitted ranks on row i. A replacement \(P_k\) must
satisfy \(|k-r_i|\le39\) and \(|P_k-P_{s_i}|\le662\).
The forcing rows already fix the two unique optimal lists and
their lower bounds. So these independent inequalities suffice.
Direct checks of all 4,968 combinations agree.

The allowed shared offsets are −370, −208, −198, −192, −112,
+38, +198, +234, +254, +330 and +390. The only nonzero distance
available with **both signs on both rows** is 198.

| Row | Left by 198 | Original composite | Right by 198 |
| ---: | ---: | ---: | ---: |
| 4 | 232,509,941 | 232,510,139 | 232,510,337 |
| 6 | 232,570,001 | 232,570,199 | 232,570,397 |

Both vertical sides have length **60,060**. Choosing either
diagonal preserves the sum of the two composite targets. The
same two rows of the original 13-prime line admit 45 choices
apiece, or 2,025 combinations, and no such symmetric rectangle
under its own optimality limits.

The two centers have twins on opposite sides. The original has
15,113,801 just below it. The second has 232,600,231 just above.
The [missing-prime effect](#if-the-table-misses-one-prime) is
different. For the +38 pair, omitting any one of 9,319 primes
between rows 1 and 7 preserves the center in the rank fit.
The next 4,629 omissions before row 10 move that fit to
232,600,187, the preceding prime. The last 4,746 make the
rank optimum nonunique. This alone rules out a unique crossing
at the larger twin under a single omission. Every deletion
in one gap has the same effect on all thirteen ranks.

### Controls at the same spacing

Of the [eleven exact windows with starts through a trillion](prime_thirteen_records.md#the-line-of-thirteen),
seven have two unique optima. Only the original keeps its
middle prime in both. Two pairs of windows overlap in 14-term
runs, giving nine distinct runs. The next exact line, starting
at **2,085,471,361**, has smaller errors on both measures,
18 places and 420 in value. Its two fitted centers sit eight
and three places above the original middle of that line.

In the disjoint interval comparison described below, **532
of 1,374** have two unique optima. Two retain their middle.
The other, at 10,429,123, uses the same step of 1,863 in
both fits. Across all 1,374 intervals, 81 meet both original
error limits and 60 improve strictly on both. These are
retrospective comparisons with one fixed grid alignment.
The minimum of 38 covers the stated finite grid and two-move
rule. Neither the fit nor the observed twin pattern establishes
a prime prediction at larger scales.

### Verification of the crossing

* A running total of primes over thirteen rows and a separate
  packed recurrence allowing zero, one or two misses agreed
  on every window. Any starting column sharing a factor with
  30,030 contains at most one prime. The digest of the packed
  grid agreed with the earlier census.
* For each rank budget, the first and last rows bound the
  steps. For a fixed step b, let L and H be the minimum and
  maximum of the original ranks minus \(ib\), indexing rows
  from zero. The best possible error is the maximum of
  \(\lceil(H-L)/2\rceil\), \(1-L\) and \(H+12b-N\),
  with N the size of the prime list. Intersecting the allowed
  starting intervals gives all ties. A separate method tests
  the two starts bracketing where the extreme signed errors
  balance. The two methods agree on all 30,803 rank errors,
  uniqueness flags and center tests. The 141 remaining value
  fits also agree with the earlier interval optimizer.
* The disjoint runs agree on all fitted starts, steps, errors
  and uniqueness flags using separate sieves. For all eleven
  exact windows, direct FLINT primality checks of each local odd
  integer agreed with a segmented sieve. Using local ranks
  translates all starting ranks together and preserves the
  errors. The endpoint bounds check that the local intervals
  include every possible winner.
* Reproduce in the [offline environment](prime_thirteen.md#reproduction)
  with one numerical thread and matplotlib 3.11.2 for the plot.

~~~sh
nice -n 19 python -B prime_thirteen_ranks_disjoint_check.py
nice -n 19 python -B prime_thirteen_ranks_disjoint.py
nice -n 19 python -B prime_thirteen_ranks_crossing.py
~~~

The three final M4 runs took 1.13, 14.51 and 1.06 CPU seconds.
Peak resident usage was 248,938,496 bytes. Pilots and earlier
comparisons add work. All three ran locally with zero GPU or
Colab time.

## Checks and reproduction

* The [original census](prime_thirteen.md) provides 494 maximal
  progressions yielding 596 overlapping windows. The packed
  prime grid matched its saved digest. Restoring the six primes
  through 13 gave 28,191,098 primes. A [separate segmented sieve](prime_thirteen_ranks_sieve.hpp)
  checked every original rank. Its [fixed-step scan](prime_thirteen_ranks_check.cpp)
  tracks successive primes per column and the length of the tail
  with constant rank gap.
* For any displacement allowance convert each row into an interval
  of allowed ranks. For step \(b\), the possible first ranks form
  the intersection of the intervals translated by \(-(i-1)b\).
  Pairwise intersection gives all integer slope bounds. A second
  optimizer minimizes the convex gap between the largest lower
  endpoint and smallest upper endpoint over integer slopes. It
  checks uniqueness using adjacent slopes and checks failure one
  unit below every minimum. Exact span comparisons use fractions.
* The [row search](prime_thirteen_ranks.cpp) covers every multiplier
  from 1 through 5,958. The six small primes cannot begin a run
  since each divides the step. At a prime in column \(x\) of
  a 30,030-wide row, put \(z=20\pi(p)-x\). The choice of 20
  reduces variation within the row. For fixed \(x\) the four
  values must satisfy \(3z_2=2z_1+z_4\) and \(3z_3=z_1+2z_4\).
  Taking row minima and maxima left 591,291 of 53,255,583 row
  quartets to check. The largest surviving multiplier was 338.
  Four-way bit intersections produced 18,884,118 prime quartets
  for exact rank checks.
* The [column search](prime_thirteen_ranks_replay.cpp) uses the
  independent sieve. Bounding a rank just by the counts before
  and after each row shows that above multiplier 615 the outer
  ranks cannot sum to the two inner ranks. It intersects shifted
  column masks at every smaller multiplier including 615. All
  549 results agree. The [plot script](prime_thirteen_ranks_plot.py)
  also checks every odd integer from 1,000 below the first to
  1,000 above the last original prime with FLINT to obtain all
  local rank differences independently.

Run with the [offline Python environment](prime_thirteen.md#reproduction),
Clang C++17, assertions enabled and one numerical thread.
Add matplotlib 3.11.2 for the diagram.

~~~sh
nice -n 19 python -B prime_thirteen_ranks.py --export
nice -n 19 python -B prime_thirteen_ranks_missing.py
nice -n 19 python -B prime_thirteen_ranks_plot.py
~~~

The final M4 verification used 9.16 CPU seconds, 9.28 elapsed
and 233,897,984 bytes peak resident memory. The 4,150 × 2,800
figure and local verification used 0.91 CPU seconds. Development
and pilot checks add work. All work was local with zero GPU or
Colab time. Computing the ranks already requires intervening
prime counts. There is no validated improvement to prize search
costs from this observation.

## Protocol · December 23, 2026

Number the primes starting at 2 with rank 1. For the [saved line](prime_thirteen.md)
and each of the 596 thirteen-term windows in the [grid census](prime_thirteen.csv),
compute the exact ranks of the thirteen primes. Compare successive
rank gaps and count the longest run equally spaced in both value and
rank. Also allow skipping rows to form a shorter progression within
a window. Count overlapping windows, keeping their multiplicity.
Use the grid once in increasing numerical order, 1 through 536,838,145.

Find the least integer radius such that each prime can move that many
places or fewer on the prime list and the resulting ranks form an
arithmetic progression with positive integer step. Keep the new
primes inside the same range. Separately minimize movement measured
in ordinary integers. Report the best fits for the saved line and
their ranks among all windows, with a second calculation, witnesses
and lower bounds. Use both absolute and span-normalized errors.
A fit can change the spacing in value. Shorter lines and those
farther from zero can benefit from the curvature of the prime count.

Next drop the requirement to be inside a length-thirteen run.
Count every maximal run of at least four primes equally spaced in
both value and rank, first at the saved step 30,030, then at all
positive multiples of 30,030 that fit. Count all starts, including
any inside an existing longer value progression. Verify the
fixed-step census with an independent segmented sieve and check the
larger search by another enumeration. Try bounding possible triples
by extrema of rank minus a linear reference on each row to avoid
checking every position. Report the limits of the enumeration.

These comparisons describe ordinary prime spacing on an already
examined grid. Computing ranks uses intervening prime locations.
No new outcome labels, GPU or Colab. Run one low-priority host job
at a time and retain the current prize-search cost estimate unless
a separate test supports a change.

## Follow-up after seeing the fits

Both unique fits leave row seven exactly on 15,113,803. Test
whether rows 9, 10 and 13 alone force both fits. Check each subset
of up to three rows, retaining the grid limits for the entire line.
Ask how often both optima are unique and both retain the central
prime, first among the 596 windows, then for every prime center
in [15,113,803 − 15,015, 15,113,803 + 15,015). For the nearby
comparison keep the integer step at 30,030 and move each target
to the nearest prime, breaking ties downward. Keep the central
prime. Measure both errors against these thirteen primes.
Report how many have equal or smaller errors than the saved line.
Check the counts with another optimizer. These neighborhoods
overlap and the follow-up was motivated by the outcome. Use
descriptive comparisons only.

### Tradeoff after identifying the three rows

One fit permits at most 22 rank positions of movement and moves
one prime by 498 in value. The other moves at most 426 in value
and 26 places in rank. Enumerate all integer rank progressions
within 26 places of the saved ranks. For each budget from 22 to
26, find the smallest achievable maximum displacement in value.
Test which compromises keep the central prime and whether the
same three rows give the exact tradeoff. Finally, instead of
bounding the errors, maximize the number of original rows held
fixed by an equally spaced rank list. Compare the full 596 windows.
A list can hit three rows without their row numbers being equally
spaced.

## Follow-up on one missing prime

In the ordered prime list remove exactly one prime strictly
between the two endpoints, excluding all thirteen original primes.
Renumber what remains and repeat both fits. This simulates a
single missing entry in a table. Require both best fits to be
unique. Predict that a deletion before row 7 keeps its center, a
deletion between rows 7 and 9 moves the intersection to the twin
prime 15,113,801, and later deletions break uniqueness of the
rank fit. Test every one of the 21,779 possibilities and check
how the value bound changes near the ninth row. Verify by rank
inequalities and a separate enumeration of candidate lists.

## Follow-up on disjoint intervals at the same step

Use all [eleven verified starts through a trillion](prime_thirteen_records.md#the-line-of-thirteen)
at exactly 30,030. Do both unique best rank progressions keep
the middle prime? Count different steps separately, compare
the two maximum movements with 22 places and 426 in value,
and report overlapping windows from the same run. Local prime
counts suffice because the entire list of ranks can be translated
together. Check the local prime lists with a separate method.

For a larger comparison in the original grid, take the centers
\(15,113,803 + j\cdot13\cdot30,030\) at all integer j such that
the half-open interval extending 195,195 on either side stays
in the grid. Each interval covers thirteen consecutive rows.
At each of the thirteen targets use its nearest prime, breaking
ties downward. Check that the replacements and fits are inside
the assigned interval. Count both-unique fits retaining the
central prime, then how often these have different steps, steps
one apart and both errors at most the original limits. Check
the counts independently. Matched targets have equal spacing.
Rounding to primes can change the spacing, and any comparisons
are descriptive. No new search for prize candidates.

### Follow-up after the disjoint check

Only the original retained the middle with two different steps
on the disjoint test. To check sensitivity to the choice of
intervals, use every start in the original grid that contains
at least eleven primes in the thirteen positions at step 30,030.
Replace composite positions with their nearest prime, tie lower,
and refit. Count both-unique fits retaining the middle with
different steps. Check whether the actual central position was
prime and whether both original limits were met. Count every start
even when a run overlaps. Verify by two window enumerations and
independent fits. Keep this a finite, retrospective comparison.

### Follow-up on the second intersection

The second intersection has two missing primes, on rows 4
and 6. The nearest choices move by −6 and +38. A quick local
check also found +38 on row 4. Count the full sets of replacements
that preserve the optima, including both errors. Can the two move
as one vertical strip or move oppositely with their sum fixed?
Find the minimum common displacement and compare with the full
line on the same two rows. For each line identify the fewest rows
sufficient to force both outcomes without using the middle.
Use direct enumeration on the small local prime lists for checks.

### How small a common move suffices elsewhere?

For every grid start with exactly eleven or twelve primes at
the original step, keep every prime fixed and give all composite
rows a common nonzero horizontal shift of at most 38 in either
direction. Require thirteen primes after the move. Require two
unique optimal lists with different steps through the resulting
central prime. Count every success, including whether the original
center moved. Check with both optimizers. The limit comes from the
observed example and can establish a minimum for this operation.

### Allow two independent shifts

Repeat the comparison up to 38 with two positions free to move
independently. Exclude the original all-prime column. Cover all
eleven-prime columns and include a possible extra move of an
already prime row in a twelve-prime column. Count distinct
resulting lists per start. Check the minimum largest displacement
and all ties. Require the same unique crossings with different
steps. Compare two rank optimizers before using the value test.

### Follow-up at shift two

For pairs of columns two integers apart at row step 30,030,
require a prime chosen in each row and at least one from each
column. Count the minimum number of choices from the smaller
group at a crossing with unique fits of distinct slopes through
the chosen middle prime. Take every pair inside the grid including
columns containing the original line, reporting that case
separately. Check the first few positive starts directly when a
column can contain only one of the primes dividing 30,030.
Test both orders of the columns via the same selection.
Verify the search using both integer-rank optimizers.

### Smallest separation for a different crossing

Test every integer separation from 1 through 38. In each
strip use both columns, choose one prime per row and keep
the same two unique fits with different steps through the
chosen middle prime. Both columns must lie entirely inside
the grid. Separate out strips containing the original column.
Also check directly whether any chosen prime belongs to the
original thirteen, including a match on a different row.

Find the least separation for a crossing on thirteen new
primes and all ties. For each allowed number of rows on
the less used side (one through six), find the least
separation up to 38. This upper limit includes the known
two-row move. Count distinct starts as well as choices.
For the closest examples, ask which rows can switch and
which rows alone force the two answers. Check the full
census by a second sieve and an independent optimizer.
The comparisons are retrospective and the selections overlap.

### After seeing the width-four strip

Check if intermediate columns can change the minimum or the
two winning selections. Allow every integer shift between
the extremes and test the small prime exceptions directly.
For the two width-four selections, identify all smallest
row sets forcing both lists and both error limits. Check
whether any separate unique fit here can be certified by
at most four rows by a general argument about allowed
rank intervals. Test the bound on the other winning strips
through separation 38. Report the number of rows needed
jointly. Test whether omitting the middle preserves both
optima across the whole set. These checks concern the
existing prime table, including the prime at row 7.

### Comparing row 4

Both unshifted fourth rows appear to sit exactly four
integers below the prime picked by their rank fit. Verify
that it is the next prime in each case. Enumerate all
choices on both strips at separation four, checking which
rows can move simultaneously. For every winning strip
through separation 38, count the distinct fitted pairs
and middle primes with an accepted fourth row that sits
one rank and four integers below its rank fit. This is
a description selected after inspecting the examples.
