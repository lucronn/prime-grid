# Four power sums uniquely identify the thirteen primes

**Among all sets of thirteen distinct primes, the only one
with the four totals below starts at 14,933,623 and continues in
steps of 30,030 to 15,293,983.** No starting point, spacing,
interval or individual prime needs to be supplied. This is a
computer-assisted result for this specific set. Four is the
minimum length of the sequence of successive power sums starting
at power one.

[Explore the paths](https://lucronn.github.io/prime-grid/milestones/#prime-paths)
· [Download the 169 primes](prime_thirteen_disjoint.csv)

**You can change all thirteen primes at once and preserve three
power sums exactly.** You can do so twelve times without reusing
a prime in any of the lists. Each prime stays in the same row as
the original when the grid is 30,030 wide. The biggest move on the
board is 14,610. Half a row would be 15,015.

## Pick one in each row

Column A contains the original thirteen in order. The other
columns B through M also increase from top to bottom. No assumption
about how to choose the column in one row restricts the next.
There are \(13^{13}\) paths through this board.

| Required totals, adding one at a time | Paths | Which ones |
| --- | ---: | --- |
| One prime per row | 302,875,106,592,253 | All |
| Sum 196,479,439 | 30,092,973,427 | |
| Squares 2,969,715,662,360,317 | 79 | 13 columns and 66 mixed |
| Cubes 44,888,658,676,306,153,618,351 | 13 | Every straight column |
| Fourth powers 678,550,821,526,548,913,068,213,241,453 | 1 | A |

For example, read **AKADLCCIKDDCL** from top to bottom. It uses
six columns, the fewest of any mixed path that matches both the
sum and the square sum. Its cubes add to 197,168,420,676,240 more
than the original. The [path search](prime_thirteen_paths.cpp)
joined the first six rows to the other seven by the missing sum
and square sum. A second cut took alternating rows and changed
the origin to the first prime. The two lists of 79 paths agreed
exactly, as did the linear count from the separate histograms.
The [checker](prime_thirteen_disjoint.py) computes powers directly
on the primes for all 79 paths.

**A three-bit check once the first three totals are known.** The
fourth totals in order from A through M leave these remainders
on division by seven.

~~~text
A  B  C  D  E  F  G  H  I  J  K  L  M
5  6  6  3  3  6  6  6  3  6  2  3  6
~~~

No smaller modulus separates A from the other twelve. At six,
B still collides. To go directly from the 79 paths to A with a
fourth-power check, the least modulus is **61**, target **19**.
To get all thirteen straight paths from the 79 by checking
cubes, the least modulus is **31**, target **2**. Every smaller
modulus was tested. Mixed path ABFFIJEBDMFLL still passes at
60 and 30 respectively. Cubes alone cannot separate A from the
other straight paths. An initial attempt to find such a modulus
was stopped and the test restricted to the 66 mixed paths. For
each of these three distinguishing checks, if restricted to the
trailing decimal digits of that sum, six digits are necessary and
sufficient. All the short checks above apply to this board.

## How to change every prime

For column B, add six times each of these offsets to the center
15,113,803 and put the answers in order.

~~~text
−13,426    −9,864    274    9,316    13,700
±4,949     ±21,549   ±24,786         ±30,005
~~~

The five unpaired offsets sum to zero, and so do their cubes.
The four opposite pairs cancel in both odd powers. All their
squares add to \(182\cdot5005^2\), exactly as in the original.
Expanding the three powers after scaling and adding the center
therefore gives the original totals.

To construct the five offsets, take \((-a,-b,-c,d,e)\).
If \(a+b+c=d+e=s\), equality of cubes is equivalent to

\[
sde=(a+b)(a+c)(b+c).
\]

The right side is congruent to \(ab(a+b)\) modulo s. Enumerate
\(1\le a<b<c\le2048\) with \(\gcd(a,b,c)=1\), and require
\(s\mid ab(a+b)\). Find d and e by the discriminant of the
quadratic with their known sum and product. Require distinct
positive integers through 2,048. Scale the five by either sign
of an integer, keeping only new primes strictly between the
original endpoints. Join two pairs of positive distances by the
required remaining sum of squares.

The [constructor](prime_thirteen_disjoint.cpp) found 9,148 base
shapes, 138 scaled prime cores, 1,217 completions and 26 staying
in their original rows. We sorted by maximum displacement and
then by the sorted list of primes. We took the first twelve
compatible with all previous choices, including column A. We
required no shared prime, no repeated fourth total and no
smaller exchange through cubes. The first example moves at
most 9,534. That is an attained distance in this construction.

**All 78 pairs of columns require the full thirteen-for-thirteen
exchange.** Allow any proper nonempty subsets of equal size
from two columns, even if they use different rows. None match
through cubes. The selector compared sizes two through six in
centered units, since complements handle the larger sizes and
the columns are disjoint. An independent replay tabulated
all \(13(2^{13}-2)=106,470\) proper nonempty subsets in ordinary
prime units. They give 106,406 distinct signatures of size and
three powers, with no signature shared across columns. A sieve
verified every entry. Four deliberately damaged cases failed.

## Testing all thirteen-prime sets

The board gives concrete examples. The unrestricted question
allows thirteen distinct primes anywhere, in any order and
with any gaps. Use the existing [divisibility and projection
argument](prime_thirteen_pairs.md#why-two-original-entries-and-four-sums-suffice).
All solutions through the fourth power have the form
\(15,113,803+210y\) with integer \(|y|\le1011\). Of 543 prime
positions the thirteen divisible by 143 in y are the originals.
Two or more shared originals already force the full original set.
The [column census](prime_thirteen_columns.md) leaves only 27
histograms at 11 and 12 at 13 for other solutions. They have
at most four and two entries per class respectively.

If keeping one original, subtract one from the zero class of
each histogram. This leaves 15 choices at 11 and seven at 13.
The twelve new positions must supply sums of powers \(k=1,2,3,4\)
divisible by \(143^k\), since all originals vanish at that
precision. This holds for any choice of the shared prime. With
zero originals apply the same conditions to all thirteen entries.

The [first algorithm](prime_thirteen_single.cpp) partitions
whole classes modulo 11 into groups of six and six or six and
seven, choosing the cheapest cut by counting subsets in each
residue class. Each side splits again into two blocks of at
most four. Only complementary counts modulo 13 can be joined.
The counts use base eight. Each digit in a block is at most two,
so on adding two blocks the first deficit when subtracting from
the target sets the high bit of that digit. Within a join we
match the missing cube and fourth residues first, then check
the square sum. The linear congruence follows from the two
histograms. Every hit is decoded back to signed positions.

The [second algorithm](prime_thirteen_single_check.cpp)
regenerates all positions by trial division. It obtains the
bounded histograms directly from the four modular equations.
It uses whole classes modulo 13. Group each double as a pair.
With one original removed there are either six pairs or five
pairs and two singletons, which form a sixth group. Split into
two triples of pairs. With no original removed, the singleton
joins the second triple. Split the opposite counts modulo 11
in every way and join on all three higher residues at once.
Both programs preserve every hash collision. A bit filter can
skip an empty lookup because equal keys always set the same bit.
The verification code keeps the exact records after a hit.

### One original retained

| Method | Joins | Partial choices | Combinations before higher congruences | All congruences |
| --- | ---: | ---: | ---: | ---: |
| Cut at 11 | 19,395 | 6,973,357,036 | 895,717,133,457,632 | 107 |
| Cut at 13 | 12,803 | 5,989,739,018 | 895,717,133,457,632 | 107 |

The first cut gave 14,875 hits on cubes and fourths together.
The complete lists of 107 sets of twelve agreed. Only 37 can
reach the exact total by adding one original. None of those
match the squares. The [direct replay](prime_thirteen_single.py)
verified all primes, all lifted congruences and all thirteen
choices of shared prime in ordinary units. Both programs recovered
the lexicographically first surviving set with the center added
when given its own exact totals. This exercises the final
comparison on a changed target.

### No original retained

| Method | Joins | Partial choices | Combinations before higher congruences | All congruences |
| --- | ---: | ---: | ---: | ---: |
| Cut at 11 | 86,508 | 78,199,773,872 | 21,865,255,121,868,567 | 2,504 |
| Cut at 13 | 46,020 | 85,034,646,578 | 21,865,255,121,868,567 | 2,504 |

On the first cut, 366,685 selections passed cubes and fourths
together. Both exhaustive searches returned exactly the same
2,504 lists of thirteen. Of these, 57 give the correct sum,
one also gives the correct square sum and zero match through
cubes. A separate replay tested all four totals in ordinary
prime units. The changed-target control again recovered the
first surviving list. A 173,457,661-visit pilot of the second
search gave the same four lists with the bit filter on and off.

Thus **zero** alternatives survive across the disjoint case,
the single shared prime case, and the earlier searches. The
original itself is prime at each of its thirteen positions and
gives all four totals by direct calculation.

### The one disjoint case that matches the sum and square sum

After the divisibility checks this is the single list matching
both exact totals.

~~~text
14,936,563   14,960,293   14,985,283   15,029,383   15,078,313
15,090,073   15,098,263   15,137,533   15,165,043   15,204,523
15,230,353   15,250,933   15,312,883
~~~

Write \(D=30,030\), \(c=15,113,803\). These primes give a
cube sum higher by \(36D^3=974,918,916,972,000\). The difference
in fourth powers centered at c is \(432D^4\). There is exactly
one point z from which their fourth powers of distance sum to
the same value as the originals. The difference there is

\[
432D^4-4(z-c)36D^3=0
\quad\Longleftrightarrow\quad
z=c+3D=15,203,893.
\]

**This is the tenth original prime.** Both totals about this point
are 12,549,181,484,668,939,110,000. A fourth-power measurement
about the tenth prime plus the first two sums would therefore
leave at least two possible sets. Measuring cubes distinguishes
them.

There is an exact explanation of both differences using a second
list with repeated primes. Number the original entries from −6
to 6 about c. Replace indices 0, 4, 5 with 1, 2, 6. Relative
to the tenth prime the change is

\[
\{-3,1,2\}\ \longrightarrow\ \{-2,-1,3\}.
\]

These triples are reflections. Each sums to zero. The even sums
are equal and their cube sums go from −18 to +18. So this
multiset of thirteen, which uses three primes twice, matches
all four ordinary totals of the new disjoint list. Enumerating
all ordered pairs of three-element subsets of the original
found this one replacement. Joining all six and seven elements
with repetitions in sorted order gave the same unique multiset
among the thirteen original values. Its target totals are those of the
disjoint list.

## Measurements and limits

Principal Apple M4 runs used one low-priority CPU thread. Time
includes user and system CPU. The long disjoint runs were
suspended briefly for shorter local checks. Elapsed time from
the timing wrapper on those runs was inconsistent with the
process clock, so we give CPU costs.

| Run | CPU seconds | Peak resident bytes |
| --- | ---: | ---: |
| One retained, cut at 11, final filter | 19.04 | 89,620,480 |
| One retained, cut at 13 | 40.86 | 210,698,240 |
| Disjoint, cut at 11 | 237.79 | 144,474,112 |
| Disjoint, cut at 13 | 371.47 | 396,607,488 |
| Direct replay, one retained | 0.52 | 37,912,576 |
| Direct replay, disjoint | 4.71 | 48,037,888 |
| Three-sum construction at 2,048 | 2.46 | 33,062,912 |
| Board selection and verification | 0.19 | 55,787,520 |
| Path enumeration, both cuts | 5.53 | 135,626,752 |
| Path verification and short checks | 0.06 | 53,739,520 |

The four final enumeration runs used 669.16 CPU seconds. The
original unfiltered one-entry search at 11 used another 61.92
CPU seconds. Its output was identical to the final replay.
The independent filtered and unfiltered disjoint pilots cost
0.69 and 1.39 CPU seconds. Additional exploratory, compilation
and browser checks are separate. The dashboard test exercises
every saved path and compares the exact sums using independent
Python integers. A layout check covered widths 320 through
1,320 pixels. [Interactive code and results](https://github.com/lucronn/prime-grid/commit/7b62cf26b92d09ac340ceab461f32254b21cc757)

No GPU or Colab allocation or new prize-search outcomes.
Recovering known ordinary primes from their totals gives no
measured saving on a 100-million-digit primality test.

## Reproduction

Use C++17 with assertions enabled and the [pinned Python
environment](gfn_discovery_survival.md#reproduction-and-resources).
Run from this directory with an empty temporary directory named
by the shell variable work. Use a low-priority thread throughout.

~~~sh
clang++ -std=c++17 -O3 prime_thirteen_single.cpp -o "$work/single"
clang++ -std=c++17 -O3 prime_thirteen_single_check.cpp -o "$work/check"
nice -n 19 python -B prime_thirteen_single.py "$work/single" 1 "$work/a1"
nice -n 19 "$work/check" > "$work/b1"
nice -n 19 python -B prime_thirteen_single.py check 1 "$work/a1" "$work/b1"
nice -n 19 python -B prime_thirteen_single.py "$work/single" 0 "$work/a0"
nice -n 19 "$work/check" --disjoint > "$work/b0"
nice -n 19 python -B prime_thirteen_single.py check 0 "$work/a0" "$work/b0"
nice -n 19 "$work/check" --disjoint --pilot > "$work/filtered"
nice -n 19 "$work/check" --disjoint --pilot --no-filter > "$work/unfiltered"
cmp "$work/filtered" "$work/unfiltered"
clang++ -std=c++17 -O3 prime_thirteen_disjoint.cpp -o "$work/design"
nice -n 19 "$work/design" 2048 > "$work/lines"
nice -n 19 python3 -B prime_thirteen_disjoint.py "$work/lines" "$work/board.csv"
cmp "$work/board.csv" prime_thirteen_disjoint.csv
clang++ -std=c++17 -O3 prime_thirteen_paths.cpp -o "$work/paths"
nice -n 19 "$work/paths" prime_thirteen_disjoint.csv > "$work/paths.txt"
nice -n 19 python3 -B prime_thirteen_disjoint.py prime_thirteen_disjoint.csv --paths "$work/paths.txt"
~~~

## Protocol · 23 December 2026

Test whether thirteen distinct primes can have exactly the original
four power sums if **exactly one** belongs to the 30,030 progression
starting at 14,933,623. Use the [two-entry proof](prime_thirteen_pairs.md)
and [column test](prime_thirteen_columns.md) as prior results.
All new entries must be among the 530 other prime positions
\(15,113,803+210y,\ |y|\le1011\). The surviving histograms have
height ≤4 modulo 11 and ≤2 modulo 13. A single answer would refute
uniqueness from one entry. An empty exhaustive list would prove that
any one identifies the whole line, assuming the four sums.

Use two independent enumerations. Remove the shared entry at residue
zero on both axes. Try cutting the twelve remaining positions into
two groups of six using whole residue classes, with the other axis
split in all admissible ways. The preliminary capacity estimates
are about seven billion visits for whole 11 classes and six billion
for whole 13 classes. Compare the actual volume before any lifts,
the number satisfying divisibility by \(143^j\) for the jth centered
sum in y units for all j from one to four, and all exact solutions.
Cross-check the full list after the lifts where affordable. Test
recovery of a changed set by using its own totals as targets.
Verify the answer by checking positions and original units directly.
If feasible, also price a disjoint search. A negative one-entry
test by itself will leave the disjoint case open.

Use a single low-priority CPU thread, bounded temporary tables,
and only known ordinary primes. This experiment gives no credit
on the prize search. Record computational costs and any limitations.

## Second protocol · Disjoint sets

The capacity calculation for the 324 pairs of profiles gives
21,865,255,121,868,567 possible disjoint sets before higher
congruences. The 6 + 7 cut at 11 has 78,199,773,872 half selections,
with at most 3,152,786 stored per join. Test all disjoint sets if
a lookup filter makes this affordable. Use a second enumeration at
13 for confirmation. Compare complete survivors of all four
congruences, and check ordinary power sums independently. For
both cases report the number hitting the exact first sum, first
two, first three and all four. A single different answer on any
case disproves uniqueness from four sums. Accept a uniqueness
claim only on exhaustive agreement, including the prior cases.
Test a changed target drawn from the surviving sets as a control,
and check the filter against the original join on the one-entry
case or a fixed prefix. Keep the same local resource constraints.

## Positive three-sum test

Can all thirteen change at once even inside the original interval?
Try a core of five centered offsets \(m(-9,-5,-1,7,8)\), whose
sum and cube sum both vanish, plus four opposite pairs. In units
of six, find primes at each position and two pairs of distances
whose four squares sum to \(91\cdot5005^2-110(m/6)^2\).
Allow either sign of m. Verify using actual prime values and all
four powers. If possible, find twelve such sets with no primes
in common with each other or the original. This would give a
13 × 13 array of distinct primes with the original in one column
and all thirteen columns agreeing through cubes. Check for smaller
exchanges between the displayed columns. The goal is existence,
without requiring any row totals or optimality. Use a second
direct verifier and damaged controls.

The first five-term shape covers all residues modulo five, so the
scale must be divisible by five. If this leaves too few cores,
extend to \((-a,-b,-c,d,e)\) with \(a<b<c\), \(d<e\),
\(s=a+b+c=d+e\), and \(sde=(a+b)(a+c)(b+c)\).
Try primitive shapes with largest magnitude at most 256, 512,
then 1,024, or search in the prime positions themselves by using
the necessary condition \(s\mid ab(a+b)\). Require 13 disjoint
prime sets including the original. Seek examples with no smaller
matching subsets through cubes, even between two new columns.

For each constructed set sort and compare against the original
line in order. Prefer small maximum displacement, in particular
one prime per original row (under 15,015). Report the grid searched.
Any minimum in a constructed family is only an upper bound when
placements are free.

## Mixing the columns

The 256 and 1,024 bounds supplied four and eight new disjoint
columns inside the original rows in the greedy ordering. Extending
the primitive bound to 2,048 gave twelve. Freeze the first board
constructed with that limit. Its largest move is 14,610, below half
a row. Each row contains exactly thirteen choices, including the
original. Can a path mixing columns match the first three powers?
Count all \(13^{13}\) paths with one choice per row, retaining
no restriction on the column choices. Count exact matches through
powers one, two, three and four. Cross-check with a different split,
such as top versus bottom and even versus odd, comparing all
matching paths through squares. Use actual entries to verify every
hit. This is a finite statement about this board alone.

## A short check on this board

The enumeration returned 79 paths through squares, leaving 13
through cubes. On each list find the least modulus ≥2 such that
the next power sum alone, reduced modulo that modulus, singles
out A. Also test the fourth power directly on the 79, and the
least number of trailing decimal digits needed at each step.
Check every smaller modulus and include a collision. These are
finite identification tests, with no extrapolation beyond this
specific array.

## The last disjoint case

The first disjoint enumeration (cut at 13) yielded one set passing
the higher congruences and the exact first two sums. Its two
centered differences in units of \(30,030^k\) are 36 and 432.
Their ratio is 12. Check a fourth-power equality after moving
the origin by three steps, and compare an exchange of the original
indices 0,4,5 for 1,2,6. This operation creates repeats. Enumerate
all triples of distinct original indices per side to see how many
such replacements account for both differences. Also count
arbitrary multiplicity patterns on the original thirteen giving
the new four sums. Verify with independent checks of the actual
primes, and make the restriction on distinctness explicit. The
same single survivor must appear in the cut at 11 before accepting
any uniqueness conclusion.
