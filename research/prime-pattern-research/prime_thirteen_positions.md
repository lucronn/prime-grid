# Can the neighbors locate the 13-prime line?

**Ten neighboring primes locate the line even with the entire center
hidden.** The first repeat outside the grid has those same ten neighbors
and an eleventh, yet its entire center column is divisible by five.
Four of those eleven neighbors form an L that gives a different kind
of information. If the center *is* a line of thirteen primes at step
30,030, the L prevents any extension to sixteen.

![Two diagonals and the four-prime L, the ten identifying neighbors and the first repeat with a blank center](prime_thirteen_positions.png)

## Scope · December 23, 2026

The saved first center is 14,933,623. Moving down adds 30,030,
moving right adds one. Count only positive prime marks. Leave
every unmarked site unspecified, including the entire center
column when testing the neighbors. Use arithmetic squares within
1 through 536,838,145, including horizontal wraps. Score each
integer start once per orientation, with no fold at 1.

The initial independent scan found a single ten-mark subset of
the 22 neighboring primes that locates the original square. Check
this against the viewer bitmap using a different counting method.
Repeat with either axis or both reversed, requiring a unique
location **and** orientation. Also check the 13 center marks alone.
For the closest other side matches report how many primes they
actually contain in their center column. All choices use the
observed picture, so these are retrospective counts.

### Test after finding the ten marks

Freeze the ten positions in their original orientation. Starting
just beyond the last complete placement, through first centers
of 100,000,000,000 inclusive, count all translations of those ten
prime marks without screening the center. Include the thin boundary
where the square crosses the old grid limit. Record the earliest
repeat, the center-prime histogram, and how often a divisor of
30,030 removes the whole center. Check the first three grid lengths
against an independent search. The known fixed-step 13-term census
already covers these starts. This test measures how quickly the
identification fails outside the picture. It cannot provide an
independent estimate of the full-line rate.

### Geometry

Use the [saved census](prime_thirteen.csv) of 596 windows at all
row spacings for the four corners and evenly spaced triples. Count
every window in a longer run. Check the direction counts by
integer midpoints and by the geometry of the outer columns. At step
30,030 test which subsets of the original side primes force the
center line to stop short of 16. All these questions are about
ordinary primes in the grid.

## The four-prime L limits the length of any copy

Count rows from one in the picture. Three primes one row apart sit at
offset +4 on rows 7, 8 and 9. The last has a twin at +6.

| Row | Center | Offset +4 | Offset +6 |
| ---: | ---: | ---: | ---: |
| 7 | 15,113,803 | 15,113,807 | |
| 8 | 15,143,833 | 15,143,837 | |
| 9 | 15,173,863 | 15,173,867 | 15,173,869 |

With the L oriented as drawn, the saved square is the only one of the
596 centered windows to contain it anywhere at those offsets. Reflected
versions occur elsewhere. At the saved spacing the following proof
works for every translation to positive prime values.

Let the first center be a and index rows from **zero** for the proof.
A side cell has value a + rD + x, with D = 30,030. Modulo 17 this
cell equals the center term at row r − 2x, since 8 × (−2) ≡ 1.
Modulo 19 the corresponding row is r + 2x.

| Neighbor (r, x) | Equivalent row mod 17 | Equivalent row mod 19 |
| --- | ---: | ---: |
| (6, +4) | 15 | 14 |
| (7, +4) | 16 | 15 |
| (8, +4) | 0 | 16 |
| (8, +6) | 13 | 1 |

The center primes occupy rows 0 through 12. Together with the L they
leave only row **14** modulo 17 available for a multiple of 17. The
center must break at rows −3 and 14. The only remaining way to fit
sixteen primes is −2 through 13. But those indices cover every residue
modulo 19 except 14, 15 and 16. The +4 column covers exactly those
three. A multiple of 19 is unavoidable. The small-start exceptions
are checked below.

Among the 7,315 four-element subsets of the 22 side primes, exactly
two rule out all four placements of a sixteen-term extension by local
divisibility. Both use the +4 triple. The other uses 15,203,891
(row 10, offset −2 in the picture) in place of its twin neighbor.
Every three-element subset admits at least one placement locally.

**The direction of a possible extension is constrained too.** The
additional prime 15,233,917 at (10, −6) covers row 17 modulo 19.
This leaves rows 13 or 18 ≡ −1 for the multiple of 19, so at least
one of the two immediate neighbors must break. Combined with the
forced break at 14, a run of fifteen could only add two terms **before**
the thirteen. All 35 positions plus these two extra terms pass local
admissibility. In the actual square the preceding term 14,903,593
is divisible by 29 and the following term 15,324,013 by 19.

### Exactly which row spacings have this obstruction?

For a step D = 30,030m with positive integer m, the specified four
L positions together with sixteen center primes containing rows 0
through 12 are locally impossible in every placement **if and only if**

**m ≡ 1, 50 or 130 modulo 323.**

There are 20 positions. A prime above 20 has a missing residue by
cardinality. The primes through 13 divide D and admit the original
five-column residue. Only 17 and 19 remain. Write j for the number
of extra terms at the beginning, from 0 through 3. The sixteen
center rows run from −j through 15−j. For p not dividing D, the
four rows r + x/D modulo p have to cover every missing row from
16−j through p−1−j to obstruct that placement. When p divides D,
the three offsets 0, 4 and 6 leave a residue free.

Evaluating that formula for the 17 and 19 possible multiplier
residues gives the table. The table includes every residue that
blocks at least three placements at 17 or at least one at 19.

| Prime | Multiplier residue | Blocked j |
| ---: | ---: | --- |
| 17 | 1 | 0, 1, 3 |
| 17 | 11 | 1, 2, 3 |
| 17 | 16 | 0, 1, 2 |
| 19 | 1 | 2 |
| 19 | 3 | 1 |
| 19 | 12 | 3 |
| 19 | 16 | 0 |

The rows for 19 each eliminate at most one placement. Pairing them
with the three rows for 17 gives (1, 1), (11, 16) and (16, 12),
respectively, in residues modulo (17, 19). Combining these gives
1, 130 and 50 modulo 323. Direct enumeration of the possible first
residues at both primes checks every case independently.

A run starting below 17 fails because its first prime divides the
term that many rows later. In the three excluded classes in the order
1, 50, 130, a start of 17 hits a proper multiple of 19 at zero-based
row 4, 13 or 5, respectively. A start of 19 hits a proper multiple
of 17 in the first fifteen rows in each case. Every other start is
above both divisors. This proves impossibility in the three classes.
In the remaining classes the Chinese remainder theorem allows
avoidance of any finite set of primes. Actual simultaneous primality
remains open. A [known sixteen-term run](prime_thirteen_records.md#the-line-of-thirteen)
at D = 30,030 shows the importance of the four additional marks.

### How does the L compare with the other four-prime patterns?

For each four-element subset of the 22 side primes count multiplier
classes where the 13-term shape is locally admissible but all four
16-term extensions fail. Exclude classes where the 13-term shape
itself covers every residue modulo 17. This comparison measures
local feasibility, with no assumed simultaneous prime occurrence.

| Classes blocked | 0 | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Four-prime subsets | 7,087 | 151 | 55 | 13 | 7 | 2 |

Only nine of the 7,315 subsets block more classes than the L.
All nine contain three consecutive primes down one column.
The two leaders share the +6 primes on picture rows 11, 12
and 13. Adding row 3 at +4 blocks 99, 124, 181, 200 and 268.
Adding row 5 at −6 instead replaces 124 by 132. Neither leader
blocks the original multiplier 1. The alternative at the original
spacing, with row 10 at −2 replacing the twin, blocks 1, 50,
130 and 307.

## Two diagonal triples through 15,113,803

Moving the columns to ±1,824 and allowing endpoints four rows
beyond each end turns eight side primes into thirteen triples.
Each original prime and each rise occurs exactly once.
[Trace the triples](prime_thirteen_averages.html#perfect)
· [Proof and search](prime_thirteen_slopes.md)

The square has **59 axis-aligned rectangles with four prime corners**,
the most among the 596 windows. The runner-up has 50. Only two squares
have all four *outermost* corners prime. The counts with zero through
four prime corners are 352, 173, 59, 10 and 2.

| First center | Row step | Middle prime | Cross-column triples | Directions |
| ---: | ---: | ---: | ---: | ---: |
| 14,933,623 | 30,030 | 15,113,803 | 17 | 11 |
| 193,152,983 | 15,825,810 | 288,107,843 | 20 | 12 |

The saved diagonals give 14,933,617 → 15,113,803 → 15,293,989
and 14,933,629 → 15,113,803 → 15,293,977. Their common differences
are 180,186 and 180,174. At this step the four corners are congruent
to center terms at rows 12, 5, 7 and 0 modulo 17, and 7, 12, 0
and 5 modulo 19, reading across the top then the bottom. Thus
the complete center line already protects all four corners from
both of those divisors.

For any nonvertical three-term progression, the column offsets must
also be in progression because the row step exceeds 24. All primes
in these squares exceed 3, so the common difference is divisible by
six. The step is a multiple of six, leaving only columns −6, 0, +6.
Two prime endpoints in the outer columns with row indices l and r
of equal parity give a prime midpoint in the center. The signed
half-rise k = (r−l)/2 ranges from −6 through 6. In the saved square
each edge has four even and one odd row index, giving 4×4 + 1×1 = 17
triples. Three are horizontal.

The two missing directions are k = −4 and −3. Only one change to
an edge cell would supply both. Row 5, offset +6 would pair with
the left edge on rows 13 and 11, respectively. Its value is
**15,053,749 = 53 × 439 × 647**. The other four-corner square
misses only k = +3. These are the two highest direction counts.

At least eight edge primes are needed to realize all 13 directions,
since seven split between the two edges yield at most 3 × 4 pairs.
The two extreme slopes require all four corners. Exactly four choices
out of the 7,315 ways to add four more edge marks realize all slopes.
At step 30,030 each of the resulting 21-site patterns admits 10,240
starts modulo 9,699,690 avoiding all primes through 19. Larger
primes exceed 21. No square in this census realizes all 13 directions.

## Locating the square with its center covered

There are **536,477,773** placements with first center a from 7 through
536,477,779. Require primes at the chosen marks, allowing additional
primes anywhere. The four corners alone match 277,531 placements.
Requiring primes on a subset of the center column alone needs all
13 marks for uniqueness. Another 53 starts have exactly 12 of 13.

| Marks used | Minimum for uniqueness | Subsets at the minimum | Fewest matches with one fewer mark |
| --- | ---: | ---: | ---: |
| Center only, fixed orientation | 13 | 1 | 3 |
| Neighbors only, fixed orientation | 10 | 1 | 22 |
| Neighbors, identify position and orientation together | 12 | 5,267 | 2 |

In the fixed orientation the unique ten-mark choice is shown in gold
in the middle panel. Use one-based rows and count columns from the center.

| Column offset | Rows |
| ---: | --- |
| −6 | 1 |
| −2 | 8 |
| +4 | 2, 4, 8, 9, 12 |
| +6 | 1, 9, 13 |

The two closest other placements each match 18 of the 22 side primes.
Their first centers, 524,935 and 4,520,605, both end in five, so both
center columns are completely composite. Across all 2,145,911,092
position and orientation pairs, the best six alternatives match 18.
Five have blank centers. The sixth, at 9,929,833 with row order
reversed, has six central primes. The two axes can reverse independently.

## What happens outside the picture?

The first repeat of the ten marks starts at **554,155,705**. It
matches one extra side prime at row 7, offset +4, which completes
the L. Its entire center column is divisible by five. The two
squares have 35 and 20 primes in total.

Through 100 billion first centers, **169 additional placements**
match the ten marks. The best has seven central primes, at
1,422,795,463. Of the 33 also matching the eleventh mark that
completes the L, 27 have a blank center and the best has four.

| Central primes | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8–13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ten marks | 128 | 7 | 14 | 7 | 7 | 2 | 3 | 1 | 0 |
| Ten and the eleventh | 27 | 0 | 3 | 1 | 2 | 0 | 0 | 0 | 0 |

**Why so many blank centers?** All 22 neighboring primes use just
four offsets, −6, −2, +4, +6. Their residues modulo five are 4, 3,
4 and 1. The first center can therefore be either 0 or 3 modulo
five while all the neighbors avoid multiples of five. For any
finite divisibility screen including five, holding the other prime
residues fixed gives exactly these two choices by the Chinese
remainder theorem. Even asking for all 22 marks to pass the screen
preserves the ambiguity.

Exactly 378 residues modulo 30,030 keep the four side columns
coprime to the step. Of these 189 have center residue zero modulo
five, and only 96 keep the center coprime to the whole step.
In the 169 actual repeats, 75 center columns are divisible by five.
The prime divisors of the step together block 126. Two more
columns contain only composites despite being coprime to the step.
The ten positions were chosen for uniqueness in the original grid.
These counts describe that choice and give no evidence for a
reduction in the cost of finding a prize prime.

## Reproduction and checks

The [geometric census](prime_thirteen_directions.py) checks all
100,724 cells by trial division and deterministic Miller–Rabin in
this range. It counts rectangles by row pairs and by column pairs,
and cross-checks the edge rule with every integer midpoint. It
enumerates all placements of the L for each multiplier residue,
both by missing row indices and direct divisibility.

The [location scan](prime_thirteen_identify.py) reconstructs the
original verified bitmap, adds the small primes and makes a 22-bit
word per placement and orientation. It records a histogram of
exact matches. For each bit, add the counts with that bit set to
the corresponding counts with that bit clear. After 22 passes the
count at a subset includes every placement with at least those
marks. This checks all 4,194,304 subsets, including all 646,646
ten-element choices. A separate 13-bit histogram covers the center.
An independent segmented sieve accumulated 13-bit columns and
enumerated the subsets of each occupied mask directly. Both methods
gave the same minima, multiplicities and highest overlaps.

For the larger range the location scan builds admissible classes
modulo 9,699,690, screens through 719, and checks the ten marks
and centers with GMP and FLINT. A separate scan used 378 residues
modulo 30,030 and sieved 64 row indices at once. Of 1,251,988,393
eligible starts, 227,080 survived through 719. After a base-two
Fermat rejection step, trial division through each square root
verified the 169 matches and classified their centers. The two
histograms and the earliest repeat agreed.

Run in the project directory. The first script needs only Python
3.12 or later and the saved CSV. Use the [offline environment](gfn_discovery_prefix42.md#reproduction)
with matplotlib 3.11.2 for the other two scripts.

~~~sh
python -B prime_thirteen_directions.py
python -B prime_thirteen_identify.py
python -B prime_thirteen_positions.py
~~~

| Final run | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Directions and spacing proof | 1.58 | 2.11 | 21,118,976 |
| Placement and repeat scans | 40.63 | 69.08 | 263,929,856 |
| [Figure](prime_thirteen_positions.py) | 2.35 | 4.20 | 133,742,592 |

All runs used low-priority single-threaded processes on the M4.
Independent C++ checks of the fixed orientation, four orientations
and extended range used another 3.18, 10.73 and 1.57 CPU seconds,
respectively. Development runs were additional, including an
87.67 CPU-second first implementation and an interrupted 26.71
CPU-second trial-division run. GPU and Colab usage was zero.
