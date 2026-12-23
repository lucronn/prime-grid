# What the repeated distances tell us about the 13 primes

**7 twin-prime pairs, 13 pairs six apart and 19 vertical pairs**
identify the original square out of **536,477,773** placements.
The three counts increase by six. Any two of them allow a different
square. [Explore the six examples](prime_thirteen_equal_gaps.html)

The [extended scan](prime_thirteen_order.md) finds one occurrence
through 17,179,508,812 placements. [Compare the 252 row orders
with identical vertical totals](prime_thirteen_order.html).

Start at 14,933,623. Each row adds 30,030. Include the six
integers on both sides of every center. Count each pair once,
even when another pair shares one of its primes.

| First center | Gap 2 | Gap 6 | Gap 30,030 | Prime cells |
| ---: | ---: | ---: | ---: | ---: |
| **14,933,623** | **7** | **13** | **19** | **35** |
| 320,057 | 8 | 13 | 19 | 36 |
| 248,953 | 7 | 8 | 19 | 32 |
| 127,487 | 7 | 13 | 17 | 34 |
| 259,997 | 10 | 14 | 24 | **40** |
| 67,427 | 8 | **16** | 18 | 38 |

The search covers every first center from 7 to 536,477,779.
It permits composite centers and includes every placement
whose 169 entries lie in 1 through 536,838,145. Each horizontal
step adds one even when a row crosses a multiple of 30,030.

## Why six matters

The thirteen pairs at distance six use **23 primes**. On rows
**1, 11 and 13**, the middle prime belongs to two pairs. For
example, 14,933,617, 14,933,623 and 14,933,629 make two of
the pairs in the first row. Ten of the thirteen pairs touch
the center column. The other three, on rows **3, 7 and 8**,
join columns −2 and +4.

Among the [596 thirteen-prime windows](prime_thirteen.md)
at every possible positive step in the grid, the original
alone reaches thirteen pairs at distance six. The maximum
pair counts by horizontal distance are as follows.

| Distance | 2 | 4 | 6 | 8 | 10 | 12 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Maximum among 596 | 9 | 9 | 13 | 3 | 3 | 4 |
| Windows attaining it | 1 | 1 | 1 | 5 | 4 | 2 |

Use each window's own step for its vertical gap. Four other
windows also have counts rising by six, all **0, 6, 12**.
The original is the only one with a positive first count.

### Checking the density claim

The original has the most primes among the 596 squares
centered on thirteen primes. At fixed step 30,030, removing
that center requirement gives **35 squares with more than
35 primes** and 36 with exactly 35. The unique maximum
is 40, with ten prime centers. The unique maximum of
16 pairs at distance six has nine prime centers.

Of the 536,477,773 squares, 39 have more than thirteen
pairs at distance six and 70 have exactly thirteen.
Among these 109, fifty have at least seven twin pairs,
seventeen have at least nineteen vertical pairs, and nine
meet both thresholds. Only the original matches all three
counts exactly. It is also the only one of the 109 with
counts increasing by six. Thirty-four squares have at least
35 primes and at least thirteen pairs six apart. The original
is the last by starting value. The preceding one starts at
9,989,893 and has six prime centers.

## Erase the numbers and keep the matching pairs

There is a second way to use these three distances. Label
the 35 prime positions, then erase their numbers, their order
and the size of every gap. For each of the three groups of
pairs in the original, require only that all pairs in that
group have the same signed difference, reading each pair in
its original direction. This **forces every other equal-gap
relation** among the 35 labels, even for real-valued assignments.
The group sizes alone locate the original in the fixed grid
above. This second question uses which labels form the pairs.

Write A for the first central value and D for the unknown
vertical step. Write h for the new difference on the original
six-apart pairs and u for that on the original twins. A value
in row r equals A + (r−1)D plus a column offset.

| Original column | Marked rows | New offset |
| ---: | --- | ---: |
| −6 | 1, 5, 8, 11, 13 | −h |
| −2 | 1, 3, 7, 8, 10 | −u |
| 0 | all 13 | 0 |
| +4 | 2, 3, 4, 7, 8, 9, 12 | h−u |
| +6 | 1, 9, 11, 12, 13 | h |

The twelve center steps give the middle column. Every outer
mark has a six-apart pair to its center, and every −2 mark
has a twin there. On rows 3, 7 and 8 the +4 mark is h above
the −2 mark. On rows 9 and 12 it is u below the +6 mark.
Vertical neighbors of row 3 give rows 2 and 4. This determines
every label. Conversely, substituting these offsets makes the
differences agree for all pairs sharing any original gap. The
[symbolic check](prime_thirteen_equal_gaps_replay.py)
compares the three integer coefficients for all 1,190 ordered
pairs of distinct labels.

There are 139 positive gap sizes among 595 pairs, of which
103 sizes repeat. The 456 comparison equations have rank 31.
The four independent parameters can be read directly from
the first two centers and two side entries on row 1.
Among the 103 repeated sizes, **only two triples** force
the full rank. They are {2, 6, 30,030} and {6, 30,030,
30,032}. No pair of sizes suffices. A size seen m times
gives at most m−1 independent comparisons. That bound left
six doublets and 2,266 triples for exact elimination.

### Where the cutoff of thirteen comes from

The five most frequent distances are multiples 1 through 5
of 30,030. Their frequencies are **19, 18, 16, 15, 14**.
All are vertical. They fix the spacing within each column,
except for the isolated top-right mark, eight rows above
the next mark in its column. This leaves one common step,
five column origins and one isolated value, seven free
parameters in total. For instance, replace 14,933,629 by
the next prime **14,933,657**. All five groups survive.
One of the former six-apart pairs now has gap 34.

Distance six is the sole group occurring **13** times.
It links the two outer columns to the middle, fixes the
isolated mark and links the two inner side columns to each
other. Three freedoms disappear. The resulting rank 31
already forces every equality. Of these six groups, four
suffice if they include distance six, twice the row step
and any two of the other four vertical sizes.

Only comparisons in which each pair touches the central
column give rank 30. Across the 596 squares, the cutoff
of thirteen recovers all equalities in 51 cases. Raising
the cutoff to fourteen succeeds in 20 of those. Thus the
transition itself is shared by 31 windows. The exact pair
counts and the choice of threshold arose from inspecting
this square. They give a reproducible finite description.

## How much of the square can move?

Allow the four parameters to vary and require **35 distinct
primes** in the grid. The two searches agree on **106,033
labeled assignments**. All of them also preserve the distinction
between unequal signed gaps. Fifty keep the original ordering
of all labels and 45 reverse it. The other 49 increasing
assignments share zero primes with the original.

The original has the **smallest possible span, 360,372**,
even over all distinct positive prime assignments of any size.
Indeed the thirteen central primes have absolute step at least
[30,030](prime_line_13.md). Each outer column includes five
primes with the same residue modulo six, so none can be
divisible by 2 or 3. Both signs of h must work around the
same center. Hence h is a nonzero multiple of six. The four
corners give the bound 12|D| + 2|h| ≥ 360,372. Only the
original attains equality within the grid.

The second-smallest span in the grid is **3,437,410**. Keep
the thirteen centers and ten outer primes. Move all twelve
other primes up in value by **3,107,070** each. For example,
the twin 14,933,621 becomes 18,040,691. All twelve new numbers
are prime. The old gap of +2 from the left twin to its center
becomes −3,107,068 everywhere in that group. All 13 gaps of
six stay six.

Eighty solutions keep all thirteen center labels fixed.
Eight alternatives keep 23 primes, the maximum overlap.
Together with the original they have A = 14,933,623,
D = 30,030 and h = 6. Writing t = −u, their alternative
t values are −14,570,586, −13,990,592, −11,074,140,
3,107,068, 64,291,870, 191,394,288, 481,583,208 and 495,913,900.

Among all 106,033 solutions, eleven of the twelve original
primes at −2 or +4 identify the entire solution just by
being present, even without their label. The exception is
**15,143,831**. It occurs in six other solutions, always on
row 8 at −6. Those six have A = 84,189,137, D = −570,570
and h = 65,051,316. All other original primes recur in at
least nine solutions counting the original.

| Rival criterion | Minimum | A | D | h | t |
| --- | ---: | ---: | ---: | ---: | ---: |
| Largest label movement | 2,795,166 | 15,293,983 | −30,030 | −2,434,800 | 1,656,936 |
| Largest movement keeping the central line | 3,107,070 | 14,933,623 | 30,030 | 6 | 3,107,068 |
| Span in increasing order | 98,482,320 | 363,777,749 | 7,597,590 | 3,655,620 | −2,677,728 |
| Largest movement in increasing order | 104,552,740 | 13,813,439 | 8,768,760 | 808,170 | −203,938 |

## Verification

The [wheel search](prime_thirteen_equal_gaps.cpp) joins
the two five-mark outer columns by their sum. The
[independent search](prime_thirteen_equal_gaps_check.cpp)
intersects the four corners using mirrored bits modulo six.
Both start from the [verified 596 windows](prime_thirteen.csv)
in both directions. For every signed D they generate all
seven-mark +4 columns, then use the required difference h
to check the −2 column. The unmarked intercept can be outside
the grid. They agree on 15,823 placements of the 23 centers
and outer primes, including 15,514 that can be completed,
and every full assignment over 1,123 oriented center lines.
FLINT verified all 1,356,573 distinct prime values used.

The full square scans independently sum the columns first
and the rows first. They agree on every joint count, both
maxima and all 146 starts with at least 35 primes or at
least 13 pairs six apart. Independent checks compare actual
integer gaps with row bit masks and compare trial division,
deterministic primality testing and FLINT on the witnesses.

Run with C++17 and the [offline Python environment](prime_thirteen.md#reproduction).
Use one numerical thread with assertions enabled.

~~~sh
nice -n 19 c++ -std=c++17 -O3 prime_thirteen_equal_gaps.cpp -o /tmp/gaps
nice -n 19 c++ -std=c++17 -O3 prime_thirteen_equal_gaps_check.cpp -o /tmp/gaps-check
nice -n 19 /tmp/gaps-check > /tmp/gaps.txt
nice -n 19 python -B prime_thirteen_equal_gaps.py /tmp/gaps /tmp/gaps.txt
nice -n 19 python -B prime_thirteen_equal_gaps_replay.py /tmp/gaps.txt
nice -n 19 c++ -std=c++17 -O3 prime_thirteen_equal_gaps_all.cpp -o /tmp/gaps-all
nice -n 19 /tmp/gaps-all > /tmp/gaps-all.txt
nice -n 19 python -B prime_thirteen_equal_gaps_all.py /tmp/gaps-all.txt
nice -n 19 python -B prime_thirteen_equal_gaps_threshold.py /tmp/gaps-all.txt
~~~

The six final numerical runs used 14.21, 7.18, 0.61, 2.35,
6.33 and 0.54 M4 CPU seconds. Peak resident memory was
336,297,984 bytes. Development runs and browser checks
add work. This uses known primes and gives no measured
improvement to the large-prime search.

## Question fixed before enumeration

In the original 13 by 13 square mark every prime. Label the 35
marks, then erase every number, the coordinates, the order and
the sizes of the gaps. Retain the equations

    v[b] - v[a] = v[d] - v[c]

for every pair of equal signed differences in the original.
Assign distinct positive primes to the labels. New equalities
are allowed. Is there another solution anywhere in the grid,
1 through 536,838,145? Separately, what is the smallest possible
span (largest minus smallest prime) without a grid boundary?

Check the rank of the equalities and derive all their integer
solutions before imposing primality. Use the certified census
of 596 thirteen-term windows in both directions. If the expected
four parameters suffice, intersect the two outer columns first,
then join the other two at their forced relative spacing. Check
the shape with direct differences and an independent calculation.
Confirm every full solution by independent primality checks and
verify all equalities. Cross-check the exhaustive search with
an independent enumeration. Keep one low-priority thread, with
a bounded pilot before scaling if necessary. Report viable outer
placements, complete placements and any ambiguities due to order.
This is a retrospective reconstruction question about ordinary
primes in a fixed grid.

### Comparisons before the first scan

Check if distinct original signed differences remain distinct and
whether the order of the 35 labels is preserved (or reversed).
Record the number of solutions attaining the minimum diameter
and the smallest rival diameter, the closest rival retaining the
thirteen center values and the closest rival with the labels in
increasing order. Use maximum absolute change from the original
values as the distance for the latter two. Describe the first
rival even if it fails the ordering test.

### After inspecting the first solutions

Many solutions keep exactly 23 labels fixed, but no alternative so
far keeps any of the other twelve original numbers on its label.
For each original prime count every solution that uses it anywhere.
Check whether a single unlabeled prime identifies the original.
Compare the closest competing set by number of original primes
shared, with and without the order constraint. Also test if the
rank of the repeated gaps can be weakened to comparing only gaps
incident to the thirteen original center labels or to repeats
of high multiplicity. Verify counts from both enumerations.

### The threshold of thirteen

The first exact matrix calculation put the rank at 31 using
gaps occurring at least thirteen times and 28 at fourteen.
The only class with thirteen pairs was distance six. Confirm
independently using integer row operations, explain the lost
dimensions, and give a distinct prime assignment that obeys
the stricter frequency cutoff but breaks the missing relation.
Determine the fewest whole classes needed among the six.
Try all smaller class counts across every repeated gap, using
a rank upper bound to skip insufficient total multiplicity.

Compare the 596 original windows using exactly their prime cells
at offsets −6 through +6. Count pairs at distance six, the
maximum, ties and how often the cutoff of thirteen implies every
repeated gap while fourteen does not. Repeat the pair count at
each other horizontal distance through twelve. Use direct
primality checks, an independent pair count, exact rational rank
or matching upper and lower certificates. These comparisons
follow the selection of the example and threshold.

### Removing the center requirement

The saved window alone reached thirteen pairs at distance six in
the set of 596. Count every 13 × 13 square at D = 30,030 with
first center from 7 through 536,838,145 − 12D − 6. Drop the
condition that any center be prime. Count the 169 primes-or-
composites and the pairs six apart within each square. Record
the two maxima, ties, counts strictly above and equal to the
original 35 primes and 13 pairs, and joint counts. Check the
entire joint histogram independently. Verify maximum witnesses
directly. This tests whether centering on a line matters.

### Follow-up on the three shortest lists of comparisons

Only two sets of three gap classes force all equalities. For
the set 2, 6 and 30,030, count how many squares also reach or
exceed the three observed pair totals without using locations.
Test the two subsets including 6 and the three exact counts.
Compare the 34 squares with at least 35 primes and 13 pairs
six apart by position, number of prime centers, and whether
a later start attains both. Reproduce all qualifying starts
by two enumerations, then check directly with primality tests.

### After the three counts matched once

The three totals 7, 13 and 19 themselves advance by six. Check
minimality by finding one competing square for each pair of exact
counts. Among the 109 squares with 13 or more horizontal pairs
six apart, count the ones whose three totals advance by exactly
six, leaving the smallest total free. Report any with a higher
middle count. Count the same progression of totals among the 596
prime-line windows with the vertical gap changed to the window
step. Verify the totals separately by direct gap histograms.
