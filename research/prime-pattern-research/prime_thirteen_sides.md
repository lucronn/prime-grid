# How much of the pattern recovers the 13 primes?

**Any 21 of the 22 side primes recover the line, the step and
the orientation.** Cover the entire center column, erase any
one side prime and rotate or reflect the square. Among
**12,008,125,832,979,511** possible starts and steps, every
one of the 22 erasures gives the same answer. Start at
**14,933,623** and add **30,030** twelve times. All thirteen
numbers are prime. At 20 clues the guarantee fails.

[Compare the squares](prime_thirteen_sides.html)
· [Hide one mark and search all orientations](prime_thirteen_sides.html#erase)

## One row up, two different errors, the same factor 73

The same picture of 22 dots can come from a line of **13 primes**
or a line of **13 multiples of seven**, even if the only allowed
mistake is to move a single dot up one row. The orientation may
be unknown. As in the erasure experiment, a dot is a positive
claim and an empty position carries no information.

In the viewer the second grid is turned through 180 degrees so
the two sets of dots line up. Its original first center is
24,264,107 and its step is 2,244,690. In displayed coordinates,
row r starts at 1 and x is the horizontal offset from center.

~~~text
Original     14,933,623 + (r−1) ×    30,030 + x
Half-turn    51,200,387 − (r−1) × 2,244,690 − x
~~~

| Displayed cell | Original | Half-turn |
| --- | ---: | ---: |
| Row 6, −2 | **15,083,771 = 73 × 206,627** | 39,976,939 prime |
| Row 7, −2 | 15,113,801 prime | 37,732,249 = 5,737 × 6,577 |
| Row 8, −6 | 15,143,827 prime | **35,487,563 = 73 × 486,131** |
| Row 9, −6 | 15,173,857 = 103 × 147,319 | 33,242,873 prime |

Take the original 22 clues and set aside (7, −2) and (8, −6).
The other **20** are prime on both grids. Add dots at (6, −2)
and (8, −6) to make the report. On the original grid a dot
moved up from row 7 to 6. On the half-turned grid a different
dot moved up from row 9 to 8. In each explanation exactly one
reported value is composite and its least prime factor is **73**.
All 22 reported marks on both grids survive division through 71.

The two possible uncorrupted inputs are the common 20 and
either rows 7 and 8 of the table or rows 6 and 9. The second
grid has three further side primes that can be left unreported.
Both its start and step are divisible by seven. The center
therefore contains no primes. There is a second ambiguous report
if the dot must move **down**. Add (7, −2) and (9, −6) to the
common 20. The two possible errors now have least factors 103
and 5,737, respectively, on the original and half-turned grids.

The independent enumerations found the rival after omitting
one clue. To verify just the construction, substitute the four
rows above and the 20 shared positions from the clue list below
into the two formulas. Trial division through the square root
of each value suffices.

## One moved pixel gives three possible centers

At offset −2, move the dot from row 3 to row 4. The new report
still has 22 marks. Suppose one of them can be wrong and all
unmarked positions are unrestricted. Three squares each agree
with **21 of those same 22 marks**. They disagree about *which*
mark to discard. This happens even in the original orientation.

| First center | Step | Only false report | Value there | Center primes |
| ---: | ---: | --- | --- | ---: |
| 14,933,623 | 30,030 | Row 4, −2 | 15,023,711 = 29 × 518,059 | 13 |
| 40,682,443 | 40,466,580 | Row 13, −6 | 526,281,397 = 173 × 3,042,089 | 3 |
| 102,472,153 | 12,409,320 | Row 12, +6 | 238,974,679 = 83 × 2,879,213 | 0 |

The moved dot lands on 162,082,181 and 139,700,111 in the
alternatives, both prime. The first alternative has primes in
center rows 5, 6 and 13. Every center in the second is divisible
by seven. Both have additional unreported side primes, 30 and 29
in total. Each can supply a different original set of 22 true
marks for the noisy report. For example, replace the wrong mark
with (13, −2) or (11, +4), respectively. Those corrections move
farther than one row. Requiring a one-step vertical error in
*each* explanation rules both of them out for this report.
If the orientation can change, a fourth square also scores
21. It has first center 148,837,685 and step 1,695,750, turned
through 180 degrees. Every center there is divisible by five.

There is a sharp difference between adding a mark and moving one.
Keep **all 22** original marks and append one arbitrary new mark.
Any square matching 22 of those 23 reports must match at least 21
originals. So even with one false positive, the original remains
unique under all eight orientations. A move can lose a true mark
and add a false one at the same time.

## Two red pixels can change the entire center

Hide the bottom-left corner, **15,293,977**. The other 21 side
primes still identify the original. One competing square matches
20 of them. The only failure among those 21 is in row 11 at
offset +6. If you also hide that clue, **15,233,929**, both
squares fit.

| | Original | Alternative |
| --- | ---: | ---: |
| First center | 14,933,623 | 187,091,035 |
| Row step | 30,030 | 9,610,230 |
| Row 13, offset −6 | 15,293,977 | 302,413,789 = 241 × 1,254,829 |
| Row 11, offset +6 | 15,233,929 | 283,193,341 = 9,887 × 28,643 |
| Prime center cells | 13 | **0** |

Every center in the alternative is a multiple of five. Keep
the same bottom-left corner covered but hide the clue in row 3
at −2 instead. Now a square starting at **40,682,443** with step
**40,466,580** matches those 20. Its center primes are
**202,548,763**, **243,015,343** and **526,281,403**, in rows 5,
6 and 13. The two covered sites equal 121,615,601 = 6,301 × 19,301
and 526,281,397 = 173 × 3,042,089.

In the viewer, select either start under **20 matches** and
compare the red crosses. Under **Hide one clue**, choose any
one of the 22 positions to see the last alternative that survives
checks for small prime divisors. Each cross gives a factorization
when selected.

## What the search knows

Locate each clue by (row, horizontal offset) in the original
orientation. Row numbers here start at 1. The four columns give
the complete input. Every other position is unrestricted.

| Offset | Rows with a prime clue |
| ---: | --- |
| −6 | 1, 5, 8, 11, 13 |
| −2 | 1, 3, 7, 8, 10 |
| +4 | 2, 3, 4, 7, 8, 9, 12 |
| +6 | 1, 9, 11, 12, 13 |

A clue in row i at offset x requires a prime at a + (i−1)D + x.
Allow any integer a ≥ 7 and D ≥ 13 with a + 12D + 6 ≤ 536,838,145.
The step keeps the rows disjoint. Each of the 44,736,499 values
of D has 536,838,145 − 12 − 12D possible starts. Summing gives
the count above. The [earlier restricted search](prime_thirteen_frontier.md)
considered 1,489 multiples of 30,030. A full 13-prime column
starting above 13 forces that divisibility. With the column hidden, the
search has to allow all the other steps too.

### Why a small set of remainders suffices to start

Put r = i−1. For each prime p, and each possible step residue d,
exclude the first-center residues −rd−x modulo p at all clues.
If a clue can equal p, check that start separately. With all 22
marks and p through seven, even omitting the top row forces
d = 0. Every cell below that row exceeds 13. In the original
orientation, combining the conditions forces

~~~text
D ≡ 0                                    (mod 210)
a ≡ 25, 103, 133, 145, 175 or 193       (mod 210).
~~~

Of the six classes, four share a divisor of five or seven with
the step. The same side test can therefore leave a fully
composite center. Testing through 11, 13, 17 and 19 permits
15, 29, 75 and 102 pairs of residues at the respective primes
when a ≥ 78. By the Chinese remainder theorem this gives
6 × 15 × 29 × 75 × 102 = **19,966,500** pairs modulo 9,699,690.

Removing one clue can release the step modulo seven. This happens
when removing (4, +4), (11, +6) or (12, +4). Both implementations
rebuild the allowed pairs for every erasure. They treat the small
first rows separately to include equality with a testing prime.

## Exact thresholds for the small-divisor test

Check all clues for proper prime divisors up to a common cutoff.
For example with 22 clues in the original orientation, 3,254,409
placements survive through 71, then 836,684 through 97, 14,186
through 251 and 3,880 through 359. Of the 133 through 997, the
last false match has a = 106,597,495 and D = 9,441,810. In row 3
at +4, **125,481,119 = 3,907 × 32,117**. Every smaller prime
misses all its false clues.

| Orientation of all 22 clues | Through 997 | Last rival a | D | First divisor at that rival |
| --- | ---: | ---: | ---: | ---: |
| Original | 133 | 106,597,495 | 9,441,810 | 3,907 |
| Left and right reversed | 142 | 331,041,377 | 16,464,000 | 8,689 |
| Top and bottom reversed | 179 | 260,511,655 | 18,583,110 | 4,391 |
| Half-turn | 152 | 110,984,975 | 27,126,330 | 5,581 |

The other four symmetries transpose the axes. Both outer columns
have marks of both row parities. After transposition the bottom
row has both an odd and an even marked integer, each greater than
two. That rules out all four at once. Consequently, **all 22 clues
recover the orientation too**. The last reversed picture fails
at **495,681,383 = 8,689 × 57,047**.

With exactly one missing clue and orientation specified, there
are 9,449 surviving (erasure, placement) pairs through 997.
The 133 full survivors appear 22 times each, and 6,523 further
placements appear once each. That gives 6,656 distinct placements.
The last rival for each erasure disappears at a prime between
4,391 and **9,887**. The 187,091,035 example proves that the
upper end is necessary for this test. Dividing through 9,887
suffices for *every* single erasure, and at each erasure the
only survivor verifies exactly.

## When both the missing clue and orientation are unknown

There are 22 × 8 = 176 combinations. The original column at +4
contains marks on four even and three odd row numbers. After any
one erasure both parities remain. Transposition puts this column
in row 3 or 11, with all marked integers at least 27. Two marks
of opposite parity now give one even integer greater than two.
That rules out 88 combinations.

For the remaining 88, the table counts a placement once per choice
of omitted mark. All 22 exact fits are the same original square.

| Orientation | Records through 997 | Distinct starts and steps | Exact fits | Cutoff across erasures |
| --- | ---: | ---: | ---: | ---: |
| Original | 9,449 | 6,656 | 22 | 9,887 |
| Left and right reversed | 9,650 | 6,668 | 0 | 13,883 |
| Top and bottom reversed | 10,478 | 6,719 | 0 | 11,519 |
| Half-turn | 9,766 | 6,574 | 0 | 13,411 |
| Total | 39,343 | 26,617 oriented placements | 22 | **13,883** |

To see why the last cutoff is needed, erase **15,233,917** in
row 11 at −6. Reflect left to right and try first center
331,041,377 with step 16,464,000. The erased mark would have
failed at 8,689. Among the 21 retained marks only two fail.

| Original clue | Reflected position | Value at the rival |
| --- | --- | --- |
| Row 2, +4 | Row 2, −4 | 347,505,373 = 13,883 × 25,031 |
| Row 13, −6 | Row 13, +6 | 528,609,383 = 16,097 × 32,839 |

Every lower cutoff therefore admits a false match. Testing
through 13,883 removes all false matches in every orientation,
including cases with a small first row. This is the sharp
threshold for requiring each retained value to be at least two
and have no proper prime divisor through a common bound.

## Other squares at the maximum possible overlap

The exhaustive searches through score 21 prove that 20 is the
maximum for any other placement in the original orientation.
The table gives seven examples, each with exactly two missed
clues. The order of the two misses does not matter.

| First center a | Step D | Missed (row, offset) | gcd(a,D) | Center primes |
| ---: | ---: | --- | ---: | ---: |
| 17,395 | 17,252,760 | (11, −6), (13, +6) | 35 | 0 |
| 17,025,253 | 24,010,350 | (1, −2), (10, −2) | 7 | 0 |
| 40,682,443 | 40,466,580 | (3, −2), (13, −6) | 1 | 3 |
| 102,472,153 | 12,409,320 | (3, −2), (12, +6) | 7 | 0 |
| 174,353,113 | 29,609,580 | (1, −6), (1, −2) | 11 | 0 |
| 187,091,035 | 9,610,230 | (11, +6), (13, −6) | 5 | 0 |
| 396,973,213 | 9,129,120 | (7, +4), (10, −2) | 1,729 | 0 |

The [two previously known cases](prime_thirteen_frontier.md)
have disjoint pairs of misses. The two new examples sharing
(13, −6) show how one more omission after a common first one
can admit different answers. The count of seven is a lower bound.
We inspected the 6,656 placements above for 20 exact matches.
These include every 20-match case in which at least one of the
two composites has no prime divisor through 997. Exactly six
qualify. We added the two earlier cases, one of which was already
among the six. Other pairs of composites could both fail early.

The three additional orientations contributed 6 left-right
reflections, 10 top-bottom reflections and 9 half-turns with
exactly 20 matches in the same search through 997. Among the
32 examples in the viewer, 24 have empty centers. The most
center primes observed in these examples is six, for
32,614,243 with step 993,720 under top-bottom reflection.
There are 25 ways to move one original mark vertically by one
cell onto an unmarked spot in the square. For 16 of them, one
of the 32 rivals matches 21 of the reported dots. Only the pair
of reports above permits one-step errors on both grids within
this list. Further 20-match rivals could produce more cases.

The inputs use observed prime locations in a finite grid.
These results measure how well a picture identifies its source.
They give no measured reduction in the cost of finding a prize prime.

## Reproduction

The [simultaneous residue search](prime_thirteen_sides.cpp)
lifts residue pairs through 19. Each word then spans every start
in a class at the chosen step. Precomputed masks through 71,
residue tables through 359 and trial division through the square
root finish the check. The [independent step scan](prime_thirteen_sides_check.cpp)
uses a 30,030 wheel, streams 64 starts per word through 53,
then uses separate bitmaps at 997 and full sieve depth. Both
methods check each small start explicitly using the lower rows.
All 606 records agree, including each first divisor. Counts after
each of the 22 erasures agree through 997, as do the final hits.

The [replay](prime_thirteen_sides_replay.py) factors every retained
clue in all 606 full and 39,343 single-erasure records using FLINT,
checks the competing placements by trial division and verifies
the viewer's data. For the three reflected versions with an erasure,
both methods returned identical full lists of survivors through 997
and the first failing divisor on every one.
Use C++17 with assertions and Python 3.12 with python-flint 0.9.0.
Set work to a fresh temporary directory.

~~~sh
clang++ -std=c++17 -O3 prime_thirteen_sides.cpp -o "$work/sides"
clang++ -std=c++17 -O3 prime_thirteen_sides_check.cpp -o "$work/verify"
for op in 0 1 2 3
do
  nice -n 19 "$work/sides" "$op" "$work/main$op.txt"
  nice -n 19 "$work/verify" "$op" "$work/alt$op.txt"
done
nice -n 19 "$work/sides" --erase "$work/erased-main-997.txt" > "$work/erased-main.txt"
nice -n 19 "$work/verify" --erase > "$work/erased-alt.txt"
for op in 1 2 3
do
  nice -n 19 "$work/sides" --erase "$work/erased-main${op}-997.txt" "$op" > "$work/erased-main$op.txt"
  nice -n 19 "$work/verify" --erase 22 "$op" "$work/erased-alt${op}-997.txt" > "$work/erased-alt$op.txt"
done
nice -n 19 python -B prime_thirteen_sides_replay.py "$work" prime_thirteen_sides.html
~~~

The original searches and replay used 126.35 CPU seconds on one
low-priority Apple M4 thread, peak 70,565,888 bytes. Compilation,
instrumented checks, pilots and browser review were additional.
Chromium checks covered 33 comparisons at widths of 320, 375,
780 and 1,260 pixels. No GPU, Colab or prize outcomes were used.

The three additional orientations, both algorithms and the final
combined replay took another 248.44 low-priority M4 CPU seconds,
peak 70,057,984 bytes. A separate regression of both original
22-clue commands took 3.53 CPU seconds. The expanded viewer passed
151 comparisons at each of the four widths, including the two
one-row reports, arrow navigation and hiding both centers.
Compilation, diagnostics and browser tests are additional.

## Protocol before the search · December 23, 2026

Keep the 22 prime positions at nonzero horizontal offset in
the [original square](prime_thirteen_positions.md). Hide all
thirteen central positions. Ignore the remaining cells, allowing
extra primes everywhere. With the orientation fixed, search every
integer a ≥ 7 and D ≥ 13 for which a + 12D + 6 ≤ 536,838,145.
At each clue (r,x) require a prime at a + rD + x. These are
disjoint rows, r from 0 to 12 and x from −6 to 6. Include small
starts where a mark can equal a testing divisor. The [earlier
overlay](prime_thirteen_frontier.md) imposed D divisible by
30,030. Here the row spacing has no such requirement.

Count every placement, inspect the thirteen hidden values at
each match and explain any repeated pattern using local
divisibility. How many positive clues in the center, if any,
are needed to single out the original? If the original is alone,
seek a sharp limit on the amount of small-prime screening needed
to prove this, and test whether giving up the orientation changes
it. If the full test is too costly, record explicit bounds. Use
a small residue pilot before committing to either enumeration.
Check with two independent methods on a single low-priority CPU
thread, sequentially. This is retrospective reconstruction of
ordinary prime positions. There is no prize-search time credit.

## Follow-up after the unique match

Two searches left just the original in its correct orientation.
At 997 there were still 606 placements across four orientations,
including the original. A horizontal reflection survived through
every prime below 8,689. The [earlier restricted overlay](prime_thirteen_frontier.md)
had two 20-match rivals and no 21-match rival in the original
orientation. Test exactly 21 out of 22 in that orientation for
every disjoint row step. Record each missing clue, whether one
erasure can break identification, and how many center primes the
closest alternatives have. Include all small starts and require a
second check. If the full search becomes expensive, prioritize
the original orientation and positive witnesses. Keep every center
hidden for selection, inspecting them only after matching the sides.

## Follow-up during the independent erasure check

The first implementation gave only the original under each of
the 22 single erasures. In the second, record the first proper
prime divisor on any retained clue for each placement surviving
through 997. Verify the last rival and the least uniform cutoff
for each erasure directly. For the two previously known cases
of 20 side matches, determine exactly which clues must disappear
to allow a rival and prove the center failure. Check whether a
single shared erasure would allow both under one more omission.
No exhaustive 20-mark census at unrestricted D is planned.

## Follow-up with both one mark and orientation hidden

Remove any one of the 22 noncentral marks in its original numbering,
then allow all eight square symmetries. Keep the same domain of
disjoint rows and use no information from the center. Check the
four transposed cases by parity on an interior row. Extend both
independent searches to the three reflected cases with an erasure.
Reuse the previous original-orientation records. Compare through
997, the final matches and the last false matches. Check all retained
clues independently. A single new match refutes identification.
If there is one, give its hidden center and the precise erasure.
Otherwise find the sharp common cutoff. Among the records, also
look for explicit examples of twenty exact matches. This latter
list is partial. Use one low-priority CPU thread, no GPU or cloud.

## Further test of a misplaced mark

An erased mark leaves a pattern of 21 positives. Moving a mark
leaves 22 reported positives and the viewer is told one might
be wrong. Check whether two different placements can each satisfy
21 of this same reported set, with the orientation known. Require
all 20 shared marks to be original ones and use an actual extra
prime in the rival. Prefer a move to an adjacent position within
the same side column and an entirely composite rival center.
Check the nearest possible displacement, even if it changes rows.
This tests a different type of observation error.

For a stronger test, insist that each rival can itself explain the
report by moving one true mark vertically by one cell. Other
primes may go unreported, as in the erasure test. Enumerate all
one-step vertical moves to a nonprime position in the original
and compare them with every verified example in the same
orientation, seeking ties of three or more and a rival with zero
center primes. This is an existence test using a partial rival
list, not a search for the greatest multiplicity.
