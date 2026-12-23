# What does the order of the thirteen rows tell us?

**Three parallel pairs of primes repeat exactly 150,150 higher.**
Start on rows 2, 3 and 4 in column +4. Move four rows down
and four columns left. Repeat from rows 7, 8 and 9. Of all
[596 squares centered on a line of thirteen primes](prime_thirteen.md),
only the original has the two groups of three in any one side
column, even allowing any starting row that fits.

[See the two groups in the grid](prime_thirteen_order.html)
· [Move one mark](prime_thirteen_order.html#swap)
· [The original pair counts](prime_thirteen_equal_gaps.md)

The [search beyond the 596 squares](prime_thirteen_triplets.md)
found 58 copies of the six pairs, including two that overlap.
[Compare the copies](prime_thirteen_triplets.html)

## Twelve prime values from one formula

For each pair the lower number in the grid is 120,116 larger.
Read down a column of the table in steps of 30,030.

| First three starts | Endpoints | Starts five rows later | Endpoints |
| ---: | ---: | ---: | ---: |
| 14,963,657 | 15,083,773 | 15,113,807 | 15,233,923 |
| 14,993,687 | 15,113,803 | 15,143,837 | 15,263,953 |
| 15,023,717 | 15,143,833 | 15,173,867 | 15,293,983 |

All twelve numbers are distinct primes. They have the form

    14,963,657 + i × 30,030 + j × 150,150 + k × 120,116
    i = 0,1,2     j = 0,1     k = 0,1

Six endpoints lie on the known center line. The extra condition
is that a side column has marks on rows s, s+1, s+2, s+5, s+6
and s+7. Checking every s from 1 to 6 and all six possible
nonzero even offsets found just the one case. Odd offsets
give even integers above two. An independent replay formed
the row mask M for each side column, took T = M & (M >> 1)
& (M >> 2) and checked T & (T >> 5). Only column +4 of the
original returned a bit, at row 2. Trial division checked
the twelve tabulated primes. The two remaining pairs at this
diagonal shift go from column −2 to −6, starting on rows 1 and
7. They are 14,933,621 → 15,053,737 and 15,113,801 → 15,233,917.
The eight pairs use sixteen different primes.

For each of the 596 squares use its own step D. Among 1,192
directions four rows down and four columns left or right,
only the original reaches **eight** pairs. Six rows down
and six columns across has a higher maximum of nine at one
placement. At three down and four left the original alone
reaches eight, while three down and four right gives nine at
start 135,566,987 and step 10,570,560. We chose these comparisons
after inspecting the original. They describe the observed
squares and cannot provide a probability of discovering a prime.

## One occurrence in 17,179,508,812 real placements

Now fix D = 30,030 and allow any first center A from 7 through
17,179,508,818. Entry (r,x) is A + (r−1)D + x for row r from
1 to 13 and column x from −6 to 6. Every entry lies in
1 through 2³⁴. Composite center cells are allowed. Two
independent scans agree on all 146 placements with at least
thirteen pairs six apart. Only **A = 14,933,623** has all
three counts of **7 pairs two apart, 13 six apart, 19 one
row apart**. It is also the only one of the 146 with thirteen
prime centers.

| Largest allowed integer | 13 pairs six apart | 14 | 15 | 16 |
| ---: | ---: | ---: | ---: | ---: |
| 536,838,145 | 70 | 32 | 6 | 1 |
| 2,147,483,648 | 80 | 33 | 6 | 1 |
| 4,294,967,296 | 84 | 35 | 6 | 1 |
| 8,589,934,592 | 87 | 37 | 6 | 1 |
| 17,179,869,184 | 100 | 39 | 6 | 1 |

Seven of the 37 additional squares match both horizontal
counts. The square beginning at **2,390,535,613** even has
35 primes, but it has only 14 vertical pairs and seven prime
centers. The two additional squares closest in sum of absolute
differences start at 8,564,884,967 and 8,564,914,997. Both
give 7, 14 and 17. Overlapping placements count separately.

The [column sieve](prime_thirteen_pair_range.cpp) first checks
the first 30,030 block directly. Thereafter each prime must
be coprime to D. A sole available pair of columns six apart
would have to fill all thirteen rows. This fails for every
residue modulo 17, since the two columns forbid two different
rows modulo 17 separated by 5 or 12 steps. Their longest
unbroken stretch is eleven. The code also checks the obstruction
by testing all seventeen starting residues. Only 2,975 starting
residues modulo D have at least two possible pairs of columns.
They give 1,847 distinct sets using 4,026 columns. Sieve the
row index of each column by all remaining possible prime divisors.
Thirteen consecutive starts span 25 rows. Count all the
six-apart pairs in those rows to bound any one square before
checking individual starts. Restore all centers for each set.

The [row sieve](prime_thirteen_pair_range_check.cpp) works
directly on the odd numbers. It adds the 13 horizontal pair
masks and tests three or four consecutive odd starting positions
according to the center's parity. The prime 2 forms no pair
with 8. Both algorithms retain starts at block boundaries.
The [FLINT replay](prime_thirteen_pair_range.py) checks every
entry of all 146 squares and computes diagonal pairs by both
coordinates and actual integer differences.

## Why shuffling can hide a mistake

In a separate experiment keep the actual row patterns but
shuffle them. A shuffled mark can land on a composite. Four
row types each occur twice, giving 13! / 16 = **389,188,800**
distinct arrangements. Every arrangement retains all horizontal
counts. Of these, **80,230,968 (20.615%)** retain 19 vertical
neighbors. Twenty is the most frequent count, with 87,687,840
arrangements. Among the 129 same-column pairs, each has
probability 2/13 of adjacency in a uniform row order. This
gives a mean of 19.846.

| Vertical separation in rows | Original count | Orders matching this separation and every longer one |
| ---: | ---: | ---: |
| 12 | 3 | 39,916,800 |
| 11 | 3 | 15,059,520 |
| 10 | 6 | 3,543,120 |
| 9 | 6 | 1,016,820 |
| 8 | 8 | 331,434 |
| 7 | 10 | 98,400 |
| 6 | 11 | 24,604 |
| 5 | 14 | 5,492 |
| 4 | 15 | 1,360 |
| 3 | 16 | 418 |
| 2 | 18 | 252 |
| 1 | 19 | 252 |

The final count is forced by the sum of 129. Among those
252 orders, compare signed diagonal displacements.

| Down | Left | Numeric difference | Pairs in original | Orders matching |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 6 | 60,054 | 8 | 10 |
| 3 | 4 | 90,086 | 8 | 53 |
| 4 | 4 | 120,116 | 8 | 36 |

The first two together leave only the original. The third
with the first leaves three orders. The third with the second
leaves fifteen. None of the 121 positive diagonal counts
alone suffices. Exactly 34 choices of two suffice. Two choices
work within three rows. The other one pairs 60,054 with
90,088, which occurs five times.

The partial information matters. If we only require at least
thirteen six-apart pairs in real squares at D = 30,030,
**953,503** also matches the first two diagonal counts.
Its horizontal and vertical counts are 8, 14 and 15, with
34 prime marks and ten prime centers.

## A single move invisible on both axes

Even recording the vertical counts separately in each occupied
column leaves four arrangements. These are the original,
the swap of rows 4 and 7, and their reversals. The swap replaces
**15,113,801** with **15,023,711 = 29 × 518,059**. Column −2
changes from rows {1,3,7,8,10} to {1,3,4,8,10}. Reflection
about 5½ takes the first set to the second. The horizontal
counts survive because the two rows trade places. The number
of pairs 60,054 apart rises from eight to nine. The additional
pair is 14,963,657 → 15,023,711.

This is the only move preserving all 24 axis counts out of
**35 × 134 = 4,690** ways to move a mark to any empty cell.
Here is the general reason a one-mark move can be invisible.

1. Moving between columns of sizes m and n changes the total
   number of vertical pairs by n−m+1. The original column
   sizes are 0, 5, 7 and 13, so a move must stay in one column.
2. Within a column move a to b and write P(z) for the sum of
   z to the power r over every stationary row r there. Equality
   of the two distance lists, including both signs, requires
   `(z^b−z^a)P(1/z) + (z^(−b)−z^(−a))P(z) = 0`.
   Cancel the nonzero factor to get `P(z) = z^(a+b) P(1/z)`.
   Thus the remaining rows must be symmetric around (a+b)/2.
   Reflection also suffices for the vertical counts.
3. In a side column, each absolute horizontal distance from
   the moving mark has at most one possible neighbor column.
   Otherwise the three column values avoid divisibility by both
   2 and 3, so their spacing is a multiple of six. Only the
   middle column has room for both neighbors. The step is a
   multiple of six, so the same restrictions hold in every row.
   Matching horizontal counts therefore requires identical other
   marks in the two rows. This makes the move a whole-row swap.

The [single-move check](prime_thirteen_order_moves.py) compared
distance lists and reflection with direct pair multiplicities.
It tested all 596 windows, whose entries exceed three.
It found 1,283 moves in 362 windows. Of the 896 same-column
moves, all swap rows. In 56 windows at least one such move
starts in a column with five or more marks. The most occupied
movable column has eight marks. It belongs to the square at
766,439 with step 510,510, where the move takes row 11 to
row 5 in column −6.

## How many small divisors settle the order?

Require every mark to avoid divisibility by primes through
the cutoff. Among all orders, the first cutoff forcing the
original is **2,971**, even after requiring 19 adjacent
pairs. The last rival swaps rows 5 and 6, replacing 15,053,737
by 15,083,767 = 2,971 × 5,077. With all twelve vertical counts
the first cutoff falls to **43**. The last rival puts a mark
on 15,053,741 = 43 × 350,087.

| Divisors through | Any order | Also 19 adjacent | All twelve counts |
| ---: | ---: | ---: | ---: |
| 13 | 389,188,800 | 80,230,968 | 252 |
| 17 | 43,840,440 | 9,160,614 | 32 |
| 29 | 1,621,260 | 370,173 | 6 |
| 37 | 112,968 | 27,326 | 2 |
| 41 | 96,408 | 23,549 | 2 |
| 43 | 40,950 | 9,336 | 1 |
| 2,269 | 2 | 2 | 1 |
| 2,971 | 1 | 1 | 1 |

These cutoffs use known row patterns. They identify a placement
of the marks. They do not certify the primality of an unknown
integer or provide a measured saving for the prize campaign.

## Reproduction

The [C++ search](prime_thirteen_order.cpp) counts arrangements
by appending one available row type at a time. It separately
splits odd and even rows, matches their six even-distance
totals by addition, then checks odd distances. The [independent
implementation](prime_thirteen_order_check.py) counts labeled
row subsets, divides out repetitions and reconstructs from the
two ends inward. The [comparison](prime_thirteen_order.py)
checks their complete frequency tables before screening and
every one of the 252 orders, then verifies the cutoff witnesses.

Use the [offline Python environment](prime_thirteen.md#reproduction)
with one numerical thread. Keep assertions enabled.

~~~sh
nice -n 19 clang++ -O3 -std=c++17 prime_thirteen_order.cpp -o /tmp/order13
nice -n 19 python -B prime_thirteen_order.py /tmp/order13
nice -n 19 python -B prime_thirteen_order_moves.py
nice -n 19 clang++ -O3 -std=c++17 prime_thirteen_pair_range.cpp -o /tmp/pairs13
nice -n 19 clang++ -O3 -std=c++17 prime_thirteen_pair_range_check.cpp -o /tmp/check13
nice -n 19 /tmp/pairs13 17179869184 > /tmp/pairs13.txt
nice -n 19 /tmp/check13 17179869184 > /tmp/check13.txt
nice -n 19 python -B prime_thirteen_pair_range.py /tmp/pairs13.txt /tmp/check13.txt
~~~

Final Apple M4 CPU seconds were 1.46 for row reconstruction,
0.50 for all single moves, 3.76 and 18.61 for the two range
scans and 0.30 for the arithmetic replay. Peak numerical
resident memory was 54,050,816 bytes. The separate table and
triplet check took 0.15 CPU seconds. Compilation, earlier
checks and shorter pilots add work. Chromium verified 756
combinations of arrangements and diagonal overlays, all
filter combinations, mark inspection, keyboard controls
and layouts at 320, 375, 840 and 1,210 pixels. The final
browser check took 3.07 CPU seconds. No GPU or Colab usage.

## Plan before computing · December 23, 2026

Take all thirteen rows of the [original square](prime_thirteen_equal_gaps.md)
as given, including each row's prime marks. Forget their order. Count
distinct pictures, so swapping identical rows makes no new picture.
The seven twin pairs and thirteen pairs six apart survive every shuffle.
Count the exact distribution of pairs one row apart in a column.
The expected value is 12 + (3 × 5 × 4 + 7 × 6)/13, close to
the observed 19. Compare 19 to the mode. Then match the counts
of pairs at vertical distances of 12 rows, 11 rows and so on,
recording how many orders survive each additional count. Determine
whether even all twelve counts force the original up to reversal.
Use two independent counts and reconstruct the witnesses. Restrict
the longer-gap search to the original order's lag totals.

For an arithmetic check, hold the actual row centers fixed. Permit
a row pattern to move only if each mark it places avoids proper
divisors through a given cutoff. Count the arrangements left by
small-prime screening alone, those also matching 19 vertically,
and those matching all lags. Find the first prime cutoff forcing
the observed order in each case. Verify any last rival and the
factor that eliminates it independently. This test allows additional
primes in unmarked positions. The preserved row patterns come from
known primes. The comparison measures how much information the
pattern carries conditional on those rows, retrospectively.

## Looking beyond the original grid

At the fixed step 30,030, allow any first center and drop the
requirement of a prime center column. Look for a second occurrence
of all three counts (7,13,19) by increasing the upper limit on
the largest integer in the square. Check the original grid first,
then double limits through at least 2³¹ if affordable. Use a
segmented column sieve, remove impossible patterns modulo 30,030
and test possible hits directly. Cross-check a range using an
independent sieve. Count qualifying starts even when shifting
the center gives the same prime set. Report the actual limit
reached and avoid extrapolating uniqueness. One low-priority
CPU thread offline. No campaign data, GPU or Colab.

### After the first enumeration

The independent calculation found 252 orders matching every
vertical lag. One rival interchanges rows 4 and 7. This moves
only one mark, reflecting the −2 column about the midpoint
of rows 1 and 10. Verify the result by splitting even and odd
rows. Among all orders matching every lag, find all alternatives
differing by just one relocated mark. Also require the vertical
counts separately for each labeled column. Find the fewest signed
diagonal counts that force the original among the 252. Check
whether one such count works for the closest alternatives. For
a diagonal the lower mark is x columns to the right of the upper
one and k rows below, where x is signed. Use only positive
observed counts, so each clue involves at least one actual pair.
Find the shortest vertical distance bound permitting a minimum
set, and verify all rival eliminations with direct integer gaps.

### Range scan refinement

Count every square with at least 13 pairs six apart as a check
on the extension, including squares that lack twin pairs.
Beyond the first block, a single pair of columns could reach
thirteen only by filling every site. For starts above 30,030,
a multiple of 17 precludes this at every residue. Retain the
2,975 starting residues with two or more possible pairs of
columns six apart. Require agreement with the original 109
hits and check the full hit list against a second enumeration
through 2³¹. If the scan remains inexpensive, extend through
2³⁴, measuring any further record of six-apart pairs.

### After verifying the one-mark move

Drop the requirement of shuffling whole rows. Remove any one
mark and add it at any empty cell, including empty columns.
Require every horizontal and every vertical total separately
at distances 1 through 12. For the original, the occupied
column sizes are 5, 5, 13, 7 and 5. Different columns would
need sizes differing by one to preserve the sum of vertical
counts. Within one column, predict the remaining marks must
be symmetric about the midpoint of the move. Prove the rule
and check it against literal moves. Determine whether the
row 7 to 4 move is the only one even in this larger search.

Count windows among the 596 admitting any invisible single
relocation, including those admitting one in a column with
at least five marks. Compare the maximum population of a
column admitting a within-column move and the prime density
of the squares attaining it. Include a separate count where
the affected column retains at least four marks and the move
is a row interchange. Verify all reported moves directly.

### Applying the two diagonal counts to other prime squares

Use the first shortest pair of diagonal clues, (2,−6) and
(3,−4), both with target eight. Drop all row patterns and
vertical counts. Compare those two clues in the 596 actual
prime-line squares at their own steps and in the 146 actual
squares found by the extended scan with at least thirteen
horizontal pairs six apart. Count each clue and their
intersection in each population. Independently verify with
direct integer differences and coordinate pairs. The clue
choice and the two groups of examples are retrospective.

### After the (3,−4) count identified one of the 596

Check if eight is the maximum or only a unique exact value.
Include the mirror direction (3,+4) for each center line.
Record both maxima, ties, and squares attaining or exceeding
eight in either direction. For a selection check repeat this
width at each of the other eleven vertical distances. Count
how often each original three-row diagonal could be explained
by an always occupied center endpoint.

### Following the four-row result

The original has the sole eight at height four and width
four across the 596 squares and both lateral directions.
Check the endpoints, the longest chain of consecutive
such pairs and whether they all touch centers. Compare
with both directions at every other 45-degree displacement,
where rise equals absolute column difference. Then apply
the eight-pair constraint to the 252 orders on its own
and with each of the two shorter diagonal clues.

### Six of the eight pairs repeat five rows apart

The upper endpoints in column +4 sit on rows 2, 3, 4 and
7, 8, 9. Check the twelve distinct primes as a three-parameter
sum with increments D, 5D and 4D−4. Among the 596 squares,
count this shape and its reflections or vertical translations.
Try all side columns, requiring two runs of three separated
by a shift of five. Distinguish side patterns alone and those
also fitting the four-row diagonal inside the crop. Compare
how many side marks the latter require beyond the given
center primes. Independently check the listed values.
