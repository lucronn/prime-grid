# How many primes can one set of moves reach around the 13-prime line?

**The two triplets beside the line cover all thirteen center
primes in exactly thirteen ways.** Every full cover connects
at least three side primes to a single center. The two
shortest covers put that meeting point on opposite sides of
the middle prime.

[Try the six shifts and their overlaps](prime_thirteen_triplets.html#alignments)
· [The original six pairs](prime_thirteen_order.md)
· [How the pairs recur](prime_thirteen_triplets.md)
· [When can whole squares overlap?](prime_thirteen_repeats.html)

## The two shortest covers

Let D = 30,030. Center row r has value 14,933,623 + (r−1)D.
The six fixed primes are four columns to the right, on rows
**2, 3, 4 and 7, 8, 9**. Each shift s connects all six to
the center, changing each value by sD−4. Only six shifts fit.
Every one gives twelve distinct primes. The original
diagonal with gap 120,116 is the last row of this table.

| Shift | Absolute gap | Center rows |
| ---: | ---: | --- |
| −1 | 30,034 | 1, 2, 3 and 6, 7, 8 |
| 0 | 4 | 2, 3, 4 and 7, 8, 9 |
| +1 | 30,026 | 3, 4, 5 and 8, 9, 10 |
| +2 | 60,056 | 4, 5, 6 and 9, 10, 11 |
| +3 | 90,086 | 5, 6, 7 and 10, 11, 12 |
| +4 | 120,116 | 6, 7, 8 and 11, 12, 13 |

Rows 1 and 13 force shifts −1 and +4. Together they miss
rows **4, 5, 9, 10**. Either +1 or +2 fills all four.
Without those shifts, 0 and +3 are both necessary. The
three ways to cover the centers with no redundant shift are

| Shifts | Most pairs at one center | Center row | Prime |
| --- | ---: | ---: | ---: |
| −1, +1, +4 | 3 | 8 | 15,143,833 |
| −1, +2, +4 | 3 | 6 | 15,083,773 |
| −1, 0, +3, +4 | 4 | 7 | 15,113,803 |

Every full cover contains at least one of these. There
are three nonempty choices from {+1,+2} and four choices
from {0,+3}. Include the single way with neither +1 nor
+2 to get **3 × 4 + 1 = 13**. Among the 64 subsets, the
13 covers use three, four, five or six shifts in 2, 6, 4
or 1 ways respectively. Any two shifts have a common
center because every difference from 1 to 5 occurs
between two of the six side rows. The best two reach
eleven centers.

## Why the number thirteen comes back

Move the second triplet a rows after the first, a ≥ 3.
Take a line of length 2a+3, numbered from zero. A choice of
starts T inside 0…a covers all the sites precisely when

    {0,1,2,a,a+1,a+2} + T = {0,1,…,2a+2}.

The two ends force 0 and a into T. The first triplets
range from 0 to a+2 and the second ones from a to 2a+2.
Both groups already cover their common three sites at
a,a+1,a+2. A gap larger than three between consecutive
starts therefore leaves a hole, and every smaller gap
or gap of three works. Reading the differences in order
is a bijection with ways to write a as an ordered sum
of ones, twos and threes.

The count F(a) obeys the **Tribonacci recurrence**
F(a) = F(a−1)+F(a−2)+F(a−3), with F(0),F(1),F(2) = 1,1,2.

| Separation a | 3 | 4 | **5** | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Line length 2a+3 | 9 | 11 | **13** | 15 | 17 | 19 |
| Covers | 4 | 7 | **13** | 24 | 44 | 81 |

Five is the unique separation in this family where the
count equals the line length. From five on, the increase
F(a+1)−F(a) = F(a−1)+F(a−2) exceeds two. This equality
comes from the **spacing**. Any labels on the same sites
would give the same count. Primality matters in supplying
the nineteen actual prime cells.

## A different winner at length 17,841

Fix six marks in an eight-row span, including both ends.
For each of the fifteen patterns count all subsets of
translations fitting in a length n interval whose union
covers it. At thirteen, the closest alternatives give
ten covers. The two triplets **uniquely maximize this
count for every n from 11 through 17,840**. From 17,841
onward the unique winner is {0,2,3,4,5,7}. This is a
statement about covering intervals. At D = 30,030 a run
of prime centers has length at most [sixteen](prime_thirteen_records.md)
because of divisibility by 17.

| n | 11 | 12 | 13 | 14 | 15 | 16 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Triplets | 4 | 7 | 13 | 24 | 44 | 85 |
| Best other | 3 | 6 | 10 | 20 | 38 | 75 |

### Integer certificate for every length

For a pattern S put M = Σ 2ʲ over j in S. The seven bits
of s record the last seven decisions, with the latest in
bit zero. For k more free decisions let vₖ(s) count valid
completions. After those decisions there are seven final
positions where no shift can begin. Thus v₀(s) is one
exactly when (s shifted left by j) intersects M for each
j from 1 through 7. Otherwise it is zero.

Choosing the next shift covers the next position because
0 belongs to S. Skipping it requires that a prior shift
already covers that position. The two transitions give

    vₖ₊₁(s) = vₖ((2s+1) mod 128)
             + [2s AND M ≠ 0] vₖ(2s mod 128).

The count at length n is vₙ₋₇(0). The [certificate](prime_thirteen_boxes_series.py)
checks all counts through n = 63 and all 128 entries of
v₅₆ and v₅₇ for each pattern. Each v₅₆ entry is positive.
These are outward bounds on the coordinate ratios
v₅₇(s)/v₅₆(s), scaled by 10¹⁰.

| Pattern | Count at 63 | Lower × 10¹⁰ | Upper × 10¹⁰ |
| --- | ---: | ---: | ---: |
| A, triplets | 7,517,010,558,713,095 | 19,787,615,701 | 19,787,615,709 |
| B, missing 1 and 6 | 2,767,505,603,772,760 | 19,788,727,967 | 19,788,727,968 |
| Remaining thirteen | Each below A | 0 | 19,785,217,130 |

Every transition coefficient is nonnegative. Applying the
same transition to a coordinatewise inequality preserves
it, so the ratio bounds hold at every later length. A
stays ahead of the remaining thirteen. B grows strictly
faster than A. Write x and y for the counts at 63.
The following exact integer comparisons bracket the switch.
The powers of 10¹⁰ cancel.

    x · 19787615701¹⁷⁷⁷⁷ > y · 19788727968¹⁷⁷⁷⁷
    x · 19787615709¹⁷⁷⁷⁸ < y · 19788727967¹⁷⁷⁷⁸

The [independent check](prime_thirteen_boxes_series_check.py)
records the next seven **covered positions** instead.
It derives and verifies recurrences of orders 16 and 15
for A and B and computes all fifteen counts to 18,000
using exact integers. Both methods agree on the switch.
At 17,840 the triplets lead by about 0.000320% of the winning
count. At 17,841 the rival leads by about 0.005301%.

## Why twelve is the largest pattern of this kind

A formula starts at one integer and allows each of several
increments to be taken 0 through m−1 times. All combinations
must give **different** primes in the 13 × 13 square.
Require points in at least two directions to exclude a
single straight line. The maximum is **12** in the saved
square and over the [596 centered windows](prime_thirteen.md)
in the original grid. A set of twelve can have several
formulas. Count it once per window.

| Maximum size | None | 4 | 6 | 8 | 9 | 10 | 12 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Windows | 19 | 180 | 98 | 263 | 1 | 12 | 23 |

There are 119 twelve-cell sets in those 23 windows, or
115 distinct sets of prime values after merging repeats.
105 use two columns, 13 use three, and one uses four.
The 167 formulas divide into 24 with two increments and
143 with three. In eight windows three of these sets cover
the center line. Three more windows need four. The other
windows cannot cover the line with such sets.

### A short bound using column intersections

Each increment has a fixed two-dimensional displacement
since D > 24. Reverse any move with negative horizontal
component, adjusting the base. Horizontal components are
even because all marked values are odd. The sum of their
horizontal spans is at most twelve. Count a move of radix
m as m−1 repeated steps. Two steps with horizontal
components nonzero modulo three would make the possible
residues cover all of 0,1,2. This holds for equal as well
as opposite residues. D is divisible by three and all
values exceed three. Thus at most one such step is allowed.
Every other nonzero horizontal step costs at least six
columns. At most two nonvertical steps can occur.

* **One step.** This produces two translated copies of
  one vertical pattern. At least one copy is in a side
  column. Over the census all 1,158 nonempty side columns
  have at most nine primes and none has a seven-term
  progression. A seven-element product would require one
  radix seven. A product of eight or nine admits at least
  four disjoint pairs with equal sums by complementing
  each choice. The largest side-column count of such pairs
  is three. Each copy therefore has at most six cells.
* **Two steps.** One step has width six. If both have
  width six, the extreme columns −6 and +6 contain
  translates of the same vertical pattern. Otherwise one
  of the two width-six pairs avoids the center entirely,
  since two different width-six pairs both touching the
  center would require total span twelve. Any vertical
  product of four or more contains two disjoint pairs
  with a common sum. This follows by taking four successive
  terms of one move or taking one step in each of two moves.
  Across all 115 nonempty extreme pairs and 117 nonempty
  side pairs six apart, every row intersection under shifts
  −12 to 12 has at most **one** such pair for any sum.
  Thus each vertical pattern has at most three cells
  and there are at most four copies.

### Why the original has exactly six largest patterns

With two nonvertical steps reaching twelve would require
four copies of a vertical three-term progression. The only
triple in column −6 uses rows 5,8,11, with spacing three.
Column +6 has no such spacing. The only other occupied
six-apart pair avoiding the center is −2 and +4, and
column −2 has no triple. That leaves one binary step.

Only the center and +4 contain at least six primes.
Column +4 has rows 2,3,4,7,8,9,12 summing to 45. To
select six symmetric rows, the omitted row must be a
multiple of three because the six rows form three pairs
with equal sums. Omitting 3 or 9 fails the opposite-pair
test. Omitting 12 gives precisely the two triplets. Their
only two three-term progressions are the consecutive
triplets, and their separation is five. Hence all maximal
sets are the six shifts in the first table.

The [first enumeration](prime_thirteen_boxes.py) extends
translated copies in increasing order of increment. The
[second enumeration](prime_thirteen_boxes_check.py) tests
every possible reflection sum, then divides the polynomial
of each symmetric subset by finite geometric series. The
smallest positive exponent after translation must be the
smallest increment. The two implementations use FLINT and
trial division and agree on every set and formula of size
at least twelve. On the [sixteen-prime control](prime_thirteen_triplets.md#six-pairs-become-eight)
both recovered two distinct formulas for the full set.

## Did shared primes explain the width-eight result?

In the [width-eight comparison](prime_thirteen_triplets.md#a-prediction-that-failed),
the two triplets led the three doublets 54 to 41 despite
a lower local weight. **All 1,140 prime occurrences in the
95 matches are distinct.** The leads in the two ranges
are 39 to 30 and 15 to 11. At width four, the only shared
primes are the eight in the known overlapping copies.
Discarding both copies still leaves a lead of 56 to 32.

The [intersection audit](prime_thirteen_boxes_overlap.py)
checks all pairs of hits, indexes all prime owners and
separately enumerates every possible common-site shift.
For width eight every starting prime must be 1 modulo 3,
since the other endpoint is 120,112 higher. Small starts
are checked directly. Thus the two columns have different
nonzero residues modulo 3 and cannot overlap across
columns. In particular the aligned centers n−4+rD are
multiples of three. This explains why the wider comparison
cannot reproduce the original full center line. Relative
to 14,933,623 the entire column +8 is divisible by three
and −8 by five. The only occupied columns eight apart
inside the square are −2 and +6, each with five primes.

For the 349,071 and 434,985 starts surviving primes through
719, the independent-site model in the protocol gives
44.63 and 55.52 expected matches. Two masks sharing sites
have joint probability equal to the product of the two
individual probabilities divided by the probability of
their shared sites. The documented model gives these
contributions to the variance of the difference.

| Pairs of starts | Shared-site pairs | Signed variance contribution |
| --- | ---: | ---: |
| Triplet with triplet | 8,271 | +0.12495 |
| Triplet with doublet | 24,104 | −0.34822 |
| Doublet with doublet | 9,830 | +0.13368 |

Accounting for shared sites changes the modeled standard
deviation from 10.0021 to 9.9977. The calculation addresses
reuse of the same integer. Other arithmetic dependencies
can affect the actual counts. The mechanism behind the
covering result supplies no measured increase in the
probability of a prize prime.

## Reproduction

Use the [offline Python environment](prime_thirteen.md#reproduction)
with assertions and clang++ on one low-priority CPU thread.
The overlap script builds the existing wheel in a temporary
directory. The optional --survivors mode stops at divisor 719.

~~~sh
nice -n 19 python -B prime_thirteen_boxes.py
nice -n 19 python -B prime_thirteen_boxes_series.py
nice -n 19 python -B prime_thirteen_boxes_series_check.py
nice -n 19 python -B prime_thirteen_boxes_overlap.py
~~~

Final runs used 1.80, 0.12, 1.79 and 6.87 M4 CPU seconds,
respectively, and at most 121,094,144 resident bytes.
Chromium tested all 64 subsets, cell colors and counts,
the two minimum covers, keyboard and mode changes, seven
viewport widths and all 116 views of the previous scan.
This used 1.71 CPU seconds and 185,483,264 resident bytes.
Probes and previous runs add work. Offline, no GPU or Colab.

## Protocol · December 23, 2026

The [two triplets](prime_thirteen_triplets.md) in column +4
and their partners have twelve distinct values of the form
b + iD + j(5D) + k(4D−4), with i from 0 to 2 and j,k from
0 to 1. Keep all thirteen rows and all columns −6 through
+6 centered on the original prime line. Permit any positive
increments and any finite number of choices 0,…,m−1 for
each increment, m ≥ 2. Require **all** combinations to be
distinct prime cells and to span a noncollinear set of grid
points. This is a proper generalized arithmetic progression
inside the square. Purely vertical, horizontal and sloping
lines are excluded. Count different sets of cells separately
from different formulas. Normalize signs by making every
increment positive, then sort the increments.

Test whether twelve is maximal, whether the known example
is the only maximal set and how many formulas give it.
Repeat at each of the 596 centered prime runs in the original
census with its own D. Count ties, other leaders, limits for
two moves and results by number of moves. These are finite
geometry questions after seeing the square. Enumerate by
extending translated copies, then independently check all
claims of maximality at or above twelve by reflection about
the sum of opposite corners. Check prime labels with two
methods. Include the 16 primes at the overlapping triplets
as a positive control for four moves. If practical give a
short certificate of the upper bound on the original.
Use an offline, single low-priority CPU thread.

## Width-eight control before examining intersections

Compare the two previously tested choices of six pairs,
the original triplets and the alternative doublets. At
width eight count **every common prime site** among hits in
the two old ranges of starts through 2³⁸. Include diagonal
shifts, both templates and the boundary between ranges.
Compare with width four through 2³⁷. Check both direct
intersection and an index of all equalities. Report the
counts after deleting every shared hit and whether one
could reverse either observed lead by thinning only shared
hits. Determine which eight-apart columns are geometrically
possible with the original center prime residues.

Also count coincident sites in the templates that survive
sieving through 719 before primality testing, at width eight.
Use independent random prime labels **per integer**, with
probability one for survivors below 727², otherwise
1/(log x · ∏(1−1/p)) for p ≤ 719, capped at one.
For each template multiply its twelve probabilities and
for each pair use the union of the sites. Compute the
covariance contribution to the variance of the difference
of counts, including negative coefficients for cross-template
pairs. Compare to ignoring the overlap. Report the model
as a sensitivity check on overlap, with no claim about
independence of prime values. Keep 719 and below separate.
No device or campaign data.

### Follow-up after finding six maximal sets

The six formulas share six primes in the original column
+4. Find every minimal choice covering all thirteen centers.
Give a direct divisibility and row-count proof of the
maximum in the original square. Among all 596 windows,
test whether the two bounds observed in the census follow
from simple vertical run and rectangle counts. In each side
column rule out seven or more terms in a proper progression
using the longest run and the largest reflection-symmetric
subset. For any two columns with a horizontal gap of six,
test whether four rows supporting a common sum of two pairs
can be translated from one column to the other. For this
test include sloped translations of the rows. Determine
whether a necessary bound on the overlap closes the proof
for two nonvertical moves. Compare all groups of 12 by
number of columns and by coverage of center primes.

### After identifying the two shortest covers

Classify all 64 subsets of the six shifts, including
the empty subset. Test whether every full cover has a
center used by at least three different pairs and whether
a full cover with no three-shift subcover must connect
four side primes at the middle of the line. Verify the
best achievable count with any two shifts. Show the
multiplicities on the overlay and check every choice
against the column intersections.

### Check prompted by the count of thirteen covers

To interpret the repeated 13, enumerate the fifteen different
six-row choices that span eight rows. Count all subfamilies
of the possible shifts covering the center at lengths 12…16.
Test whether thirteen covers or the peak multiplicity of three
distinguishes the triplets at length thirteen. For the actual
mask derive the count by forcing the two ends, then inspect
how it changes if the separation between triplets varies.
All comparisons are descriptive.

### All lengths after the five finite comparisons

The triplets won the count of covers at each length from
12 through 16. Test whether this is valid for every longer
interval, even for abstract lines unconstrained by primality.
Use a finite transition matrix recording the last seven
shift choices. Compare counts by exact integers. Seek either
a counterexample or a certificate of strict dominance using
positive matrix bounds or coefficient signs of rational
generating functions. Verify against direct enumeration
at small lengths. Separately prove the observed recurrence
when the two triplets are separated by a rows and the
interval length is 2a+3. These are geometry questions.
