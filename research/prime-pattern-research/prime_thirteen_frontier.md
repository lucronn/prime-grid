# The three closest matches to the 13-prime square

The original 13 × 13 square contains **35 primes**. Three other
squares reproduce **27 of the same positions**. Collectively they
miss exactly one, the twelfth prime in the middle column. When we
hide that whole column and match only the 22 neighbors, the two
closest alternatives have **zero primes down the middle**.

![The three best overlays, showing which cells changed in all three](prime_thirteen_overlay.png)

## How to read the overlay

Let a be the top left integer and d the row step. Row r, column x
contains a + (r − 1)d + 6 + x. Count rows from 1 to 13 and columns
from −6 to +6. The saved square has a = 14,933,617 and d = 30,030.
A match requires a prime in the same cell of both squares. An
extra prime elsewhere earns zero. Keep the orientation fixed.

| Top left | Row step | Total primes | Middle matches | Side matches | Total matches |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 14,933,617 | 30,030 | 35 | 13 | 22 | 35 |
| 6,320,047 | 1,711,710 | 37 | 10 | 17 | 27 |
| 53,038,957 | 30,450,420 | 32 | 9 | 18 | 27 |
| 124,780,627 | 6,096,090 | 36 | 11 | 16 | 27 |

All three alternatives use entirely different primes from the
original. Eighteen positions are prime in all four squares.
The gold squares show the two positions where **every** alternative
disagrees with the original in the same direction.

| Position | Original | First alternative | Second | Third |
| --- | ---: | ---: | ---: | ---: |
| Row 12, column 0 | 15,263,953 prime | 25,148,863 ÷ 37 | 387,993,583 ÷ 67 | 191,837,623 ÷ 19 |
| Row 6, column −2 | 15,083,771 ÷ 73 | 14,878,601 prime | 205,291,061 prime | 155,261,081 prime |

The divisor shown is the smallest prime factor in each composite
cell. Each of the other 12 middle positions is prime in at least
two of the three alternatives.

### Does the twelfth row keep standing out?

Among the remaining 353 squares scoring 24 through 26 matches,
row 12 was missing **108 times**, ranking eleventh of thirteen
by frequency of absence. Rows 1 and 11 tied for first at 134.

| Score | Squares | Missing at row 12 | Rank by absence, ties share rank |
| ---: | ---: | ---: | ---: |
| 26 | 6 | 2 | 3 |
| 25 | 37 | 6 | 13 |
| 24 | 310 | 100 | 8 |

As a reference, suppose three independent sets of 3, 4 and 2 missing
rows were drawn uniformly from thirteen. The expected number missed
by all three is 3 × 4 × 2 / 13². At most two can be shared. Subtract
the expected number of shared pairs, 3 × 6 / 78², for a **13.91%**
chance of at least one shared omission. The search selected these
three squares for overlap. Small divisors also link their rows.
The selected row supplies no reliable rule for predicting a prime.

## What happens with the line hidden?

![The two best matches outside the original after masking all central cells](prime_thirteen_overlay_hidden.png)

The top left numbers are **174,353,107** and **396,973,207**.
Each matches 20 of the 22 side primes. The first misses row 1 at
−6 and −2. The second misses row 7 at +4 and row 10 at −2.
For each center, every term shares a divisor with its step.

| First middle term | Step | Greatest common divisor | Total primes in square |
| ---: | ---: | ---: | ---: |
| 174,353,113 | 29,609,580 | 11 | 28 |
| 396,973,213 | 9,129,120 | 1,729 = 7 × 13 × 19 | 25 |

**Only the original** had 22 side matches, and zero squares had
21. Across all alternatives scoring at least 18, 508 of 635 had
an empty center. Five hundred and one share a center divisor with
30,030. The multiplier supplies a common divisor for another five.
Only two empty columns have no common divisor, at (a, k) equal to
(405,211,057, 176) and (12,071,197, 1040), where d = 30,030k.

| Side score | Other squares | Empty centers | Most primes down the middle |
| ---: | ---: | ---: | ---: |
| 20 | 2 | 2 | 0 |
| 19 | 48 | 37 | 6 |
| 18 | 585 | 469 | 9 |

The nine-prime center belongs to the second 27-match square above.
The other two fall below the side cutoff. This extends the
[fixed-step comparison](prime_thirteen_positions.md#locating-the-square-with-its-center-covered)
to all 1,489 spacings in the scan.

**Why so many empty centers?** The four side columns carry 5, 5,
7 and 5 original marks. Losing even one column leaves at most 17.
For starts above 13, all four must avoid the primes dividing
30,030. Modulo 2, 3, 5, 7, 11 and 13 the allowed top-left counts
are 1, 1, 2, 3, 7 and 9. Their product gives 378 residue classes.
Requiring the center too gives 1 × 1 × 1 × 2 × 6 × 8 = 96.
So **282 of 378** classes, 74.6%, already block the center before
any other prime tests. The observed 80% empty rate comes from a
selected set with a high baseline.

## Search limits and independent checks

Use all d = 30,030k for k = 1 through 1,489 and every positive
a ≤ 536,838,145 − 12d − 12. That gives **399,602,830,237**
placements. These include arithmetic windows crossing a viewer
seam. The comparison is fixed to this family of row steps.
Every full center line with first prime greater than 13 must use
one of these steps in range. A step missing a prime p ≤ 13
visits every class modulo p in its first p terms.

The [search](prime_thirteen_overlay.cpp) uses whole columns to
exclude starts with too few possible matches. For the 35-position
template, 1,484 residue classes can reach 24, leaving
19,747,274,345 regular placements. For the 22-position template,
378 classes can reach 18, leaving 5,029,956,653. In both searches
we separately test all 19,357 placements with a ≤ 13.

In each eligible column, sieve the sequence a + c + 30,030t
through the square root of the upper limit. Pack 64 consecutive
values of t in each word. For every selected position, the row
index adds (r − 1)k to t. Adding two words and the previous
parity produces one carry for each pair of hits per bit. Repeating
the process three times counts groups of eight. At least three
groups give a score of 24 or higher. For 18 of 22 side hits,
one pass must give at least nine of eleven carries.

An independent program packed distinct start residues across
each row. It returned identical sorted (k, a, score) lists in
both searches. The [replay](prime_thirteen_overlay.py) checks
the recorded digests. FLINT and trial division agreed on all
60,333 and 107,484 cells of the two high-scoring lists, counting
repeated cells each time. Only the original reached 24 matches
at k = 1. Among other spacings, just one hit reused an original
prime. It starts at the same a with k = 1,105 and shares all
four primes in the top row.

## How much room is there to add more primes?

A layout is locally admissible if the selected offsets miss at
least one residue at every prime. The Chinese remainder theorem
then gives translations passing any finite list of prime-divisor
checks. Actual simultaneous primality is a stronger requirement.
The following counts are limits for admissible layouts.

For d = 30,030, fixing a complete 13-term line at each horizontal
offset gives the following sharp bounds. Reflections have the same
counts. Each count is for one signed column.

| Absolute column offset | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Maximum admissible sites | 58 | 48 | 60 | 48 | 58 | 48 | 60 |
| Layouts at that maximum | 8 | 2 | 1 | 5 | 34 | 6 | 1 |

Among the eight centered maxima, exactly **one pair** of the
22 side primes identifies the maximal layout containing all 35.
The primes are **15,113,807** at (7, +4) and **15,263,959** at
(12, +6). No individual mark suffices. This distinguishes eight
possible layouts, with the full line and optimal size given.

* At 59 sites the closest layouts retain 34 original positions.
  Two lose the second center prime and one loses the seventh.
* At 60 sites eight layouts exist, four without a full column.
  Three retain the maximum of 32 original positions. All three
  sacrifice (3, 0) and (8, −6) and one of (7, −2), (7, 0), (7, +4).

### Changing the spacing while keeping all 35 positions

Of the 1,489 multipliers, 911 make even the 35 positions locally
impossible. When the step varies, the earliest openings are

| Sites required | First k | First step | Qualifying k through 1,489 |
| ---: | ---: | ---: | ---: |
| 59 | 7 | 210,210 | 308 |
| 60 | 17 | 510,510 | 148 |
| 61 | 17 | 510,510 | 69 |
| 62 | 17 | 510,510 | 21 |
| 63 | 437 | 13,123,110 | 2 |
| 64 | 4,522 | 135,795,660 | 0 |
| 65 | 42,636 | 1,280,359,080 | 0 |

At k = 437 only (9, −2) and (10, +4) must drop from the five
available columns. At k = 1,003 the omissions are (2, −6) and
(12, −6). Each 63-site solution is unique at its step. The first
64-site solution omits only (2, −6).

The [layout enumeration](prime_thirteen_frontier.py) starts with
the full square. For each prime p, delete one entire residue
class of cells while keeping every required mark. If a class is
already absent, keep the current layout. Every feasible subset
lies inside some retained layout, so pruning earlier layouts
below a trial size preserves every maximum meeting it. After 13,
at most 65 sites remain. Primes above 61 automatically miss a
class. The program constructs a CRT witness for each optimum
reported. A separate minimum-deletion enumeration gave the
same first steps, counts and nearest layouts.

### Which local openings actually fit in the grid?

Requiring all 35 positions to avoid every prime through 61 gave
just **316 placements at 140 steps**. One enumeration extended
residue classes in order of selectivity. Another used independent
periodic bit masks. Every surviving start agreed, with starts
through 61 checked for equality with a divisor. The original
square has 48 survivors and 35 actual primes at this cutoff.

Only three placements had 60 surviving sites. Their actual prime
counts were 26, 25 and 18. The best alternative for overlap in
this filtered pool, a = 46,878,277 and k = 501, had 54 survivors,
36 primes and 24 matches. **All three 27-match squares failed
the filter.** Requiring every coordinate to remain possible
discarded the best partial matches.

## Reproduction

Run the three Python files below using the [pinned environment](prime_thirteen_radial.md#reproduction)
with clang++ and Matplotlib 3.11.2. Final runs used a single
low-priority M4 thread. Independent implementations and development
runs were additional.

| Script | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| [Layout and finite-screen census](prime_thirteen_frontier.py) | 1.38 | 1.44 | 35,831,808 |
| [Two actual prime scans](prime_thirteen_overlay.py) | 6.93 | 7.11 | 118,996,992 |
| [Figures](prime_thirteen_overlay_plot.py) | 1.25 | 1.46 | 176,144,384 |

The exercise concerns ordinary primes in a finite grid. The
observed repetition supplies no measured saving in the search
for a 100-million-digit prime.

## Plan · December 23, 2026

The [original square](prime_squares.md) has 35 primes. Keeping their
positions in a translated copy allows [at most 58](prime_thirteen_radial.md#which-of-the-original-blanks-can-ever-fill)
locally admissible sites, and the unconstrained limit is 60. A
first enumeration suggested that 59 costs one existing prime
position and 60 costs three. Independently count every optimal
layout at each horizontal placement of a full line. Check exactly
which marks must disappear to exceed 58 and how many of the 22
side primes distinguish the saved optimum from the other centered
ones. Use positions in increasing integer order.

A separate enumeration suggests the original 35 positions fit a
63-site admissible layout for just two of the 1,489 possible row
steps divisible by 30,030 in the viewer's numerical range. Rebuild
the minimum steps for each count from 59 through 65. Check for
actual translations inside 1 through 536,838,145. First require
the 35 positions to avoid every prime through 61. Count how many
cells of the square survive that same screen. Compare the best
with the unrestricted local optimum, then count actual prime cells
and matches with the original 35. Include small starts where a
prime could be its own divisor. Verify the finite scan independently
and recheck any reported leaders by trial division. Count each
(start, step) once. No viewer wrapping or grid seam requirement.

This is a retrospective test of an observed pattern. The screening
limit 61 is the largest prime below 65. For sets this size every
larger prime automatically misses at least one residue. Stop at
the given grid bounds, with one low-priority thread and offline
arithmetic only.

## Second question after the 316 placements

Only 316 placements passed at all 35 sites. One placed 36 primes
in the square and 24 at our original coordinates. Search every
placement at each of the 1,489 spacings for at least 24 matches,
including those discarded by the initial filter. Count each
position once, allow shared integers, keep the orientation fixed,
and report the best match outside the original. Also check which
matches use disjoint integers and which come from the original row
spacing. Verify every high score arithmetically and the full scan
by a different enumeration. The threshold comes from the first
search, so the counts describe the grid.

## Follow-up after finding three 27-position matches

All three miss row 12 of the central line. There is one extra
position prime on all three and composite in the original. Hide
the whole line. Repeat the global scan for at least 18 of the 22
side positions, the largest side count among the three. This cutoff
also requires some contribution from all four side columns.
Report high scores, actual center counts and the effect of a
single divisor removing an entire center column. Use trial division
on the leaders, compare two full enumerations, and check how many
of the three are recovered. Quantify agreement between the three
full-pattern leaders descriptively, since the center contributed to
their selection.

## Check after inspecting the shared omission

The twelfth term is missing on all three closest overlays. To
see whether this recurrence persists, remove the original and
the three leaders. Count missing prime positions separately on
each central row among the 24-, 25- and 26-match squares, then
across those three groups. Report the rank of row 12 and whether
it remains the most frequently absent row. For the top three only,
give a reference count under independent uniform choices of
missing rows at the observed totals. Do not use that model as a
significance test for this selected and arithmetically dependent
pattern.
