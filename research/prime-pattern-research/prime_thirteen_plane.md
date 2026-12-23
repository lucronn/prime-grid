# A 13 by 13 magic square on the original line

The original 13 primes run down the gold diagonal in order. The
other 156 are different primes drawn from those same 13 grid rows.
All 13 rows, 13 columns and two long diagonals sum to
**196,479,439**, exactly 13 times the middle prime 15,113,803.
The bottom plot shows where each selected prime actually occurs
before rearrangement. [Numbers as a spreadsheet](prime_thirteen_tight.csv)

![Prime magic square and its thirteen rows of source positions](prime_thirteen_plane_plot.png)

## Why the fourth row sets the width

Every original prime p supplies itself and six pairs p − h, p + h.
The greatest distance in this square is **1,590**. At the fourth
prime, 15,023,713, there are exactly six possible pairs through
that distance. Each pair below sums to **30,047,426**.

| Distance | Left prime | Right prime |
| ---: | ---: | ---: |
| 216 | 15,023,497 | 15,023,929 |
| 414 | 15,023,299 | 15,024,127 |
| 420 | 15,023,293 | 15,024,133 |
| 1,254 | 15,022,459 | 15,024,967 |
| 1,326 | 15,022,387 | 15,025,039 |
| 1,590 | 15,022,123 | 15,025,303 |

Testing every integer distance through 1,590 by trial division
gives the table. A radius of 1,589 leaves just five pairs here.
The last original prime also has exactly six pairs inside the
strip, with the sixth at 1,554. This proves the minimum radius
for **any** arrangement drawing six distinct symmetric pairs per
original prime, even before imposing equal sums.

In the [original 13-column crop](prime_thirteen.md#where-the-saved-line-ranks),
the new square keeps 19 of the 35 primes, the most possible under
this rule. Only distance six can work. An odd distance makes
even endpoints, and if the distance is nonzero modulo three one
endpoint is divisible by three. Both endpoints at distance six
are prime in rows 1, 11 and 13 alone. All three pairs occur here.

## How the sums work

Number the rows and columns from 0 to 12. The original primes are
pₖ = 14,933,623 + 30,030k. Put the prime with index
k = 7(i+j) mod 13 at cell (i,j) temporarily. Each row and column
uses each index once. The diagonal i = j gives index i since
14 ≡ 1 mod 13. The other long diagonal uses index 6 throughout.

Replace each repeated off-diagonal pair by pₖ + h in one cell
and pₖ − h in its reflected cell. Choose the signed offsets to
sum to zero along every row. Reflection automatically gives zero
down every column. The main diagonal stays fixed. The opposite
diagonal consists of six cancelling pairs and the middle prime.

**All 13 original primes can be recovered a second way.** Start
on any cell and walk down and left, wrapping at the borders.
The 13 cells keep i+j fixed modulo 13, so they average exactly
pₖ. The teal cells and the fourth gold cell show one such path.
Moving the starting point one row down and one column right
increases the recovered index by one, cycling through all 13.

The [search](prime_thirteen_tight.py) saves the seven indices with
the most joint pair choices for last. At earlier indices it samples
the first few offsets, balances the last three exactly and favors
small residual sums. For the last seven it exhaustively joins
two partial sums per row and removes used pairs. Each original
prime's displacements stay below half a step, so two different
original primes cannot supply the same value. Taking six indices
for the exhaustive part missed one of the two overlapping windows
even after 4,000 starts. Taking seven solved all four in at most
38 starts. The lower bounds come from counting available pairs.

## Comparing all 596 windows

Only four [archived windows](prime_thirteen.csv) have at least
six pairs for **every** row within 1,590. For all four, a magic
square exists at the exact radius forced by the least flexible
row. Five other windows pass on 12 of 13 rows.

| First term | Step | Minimum radius | Limiting row | Magic sum |
| ---: | ---: | ---: | ---: | ---: |
| 4,943 | 60,060 | 1,026 | 9 | 4,748,939 |
| 12,501,589 | 3,273,270 | 1,422 | 12 | 417,835,717 |
| 15,774,859 | 3,273,270 | 1,422 | 11 | 460,388,227 |
| **14,933,623** | **30,030** | **1,590** | **4** | **196,479,439** |

The middle two windows share 12 primes, including the prime that
sets their common minimum. These four windows represent three of
494 maximal runs and 40 distinct centers. All four start below
16 million, where ordinary primes are denser than near the top
of the range. The comparison uses the radius chosen from the
original line. It measures geometry on known primes. It supplies
no evidence of a faster search for a 100-million-digit prime.

## A different square with 8,192 arrangements

The [first square](prime_thirteen_plane.csv) has a special freedom
to swap cells. Treat an off-diagonal pair as an edge between two
indices. Partition all 78 edges into 13 groups, each consisting
of all six edges on four indices. Require the three offsets at
each vertex inside a group to sum to zero. Reversing all six
signs within any one group then preserves every sum.

For a group a < b < c < d choose x, y, z on ab, ac, bc. The
remaining offsets on ad, bd, cd must be −x−y, x−z, y+z.
Orient x positively until the final sign choice. The [first
enumeration](prime_thirteen_plane.py) considers all 715 groups,
then covers the edges exactly once while excluding repeated
primes. The translates of {0,1,3,9} alone give minimum 6,174.
Allowing all such partitions reduces this to **4,050**.

Each vertex belongs to four groups. A group meets 4 × 3 other
groups in one vertex each. This accounts for all twelve, so
two groups always meet. These are the lines of a projective
plane of order three. For an independent count, take out one
vertex. Its four groups partition the other twelve vertices
into triples in 15,400 ways. The nine remaining groups each
choose one vertex per triple. Index them by their first two
choices. The last two choices must each form a Latin square
and must realize each ordered pair once. An [independent
enumeration](prime_thirteen_plane_check.py) finds 72 such pairs
of Latin squares, giving 1,108,800 possible partitions.

| Radius | Groups with choices | Choices up to reversal | Partitions with a choice per group | Partitions avoiding repeats |
| ---: | ---: | ---: | ---: | ---: |
| 4,044 | 471 | 896 | 3,427 | 0 |
| 4,050 | 479 | 932 | 4,190 | 1 |

Only one assignment works at 4,050 up to the independent sign
choices. Every smaller radius is covered by the 4,044 test
since the distances are multiples of six. The 13 signs give
exactly **2¹³ = 8,192** ordered squares with this extra balance
condition at its minimum. All use the same 169 primes. The
1,590 solution above uses the less restrictive row balances.

## Reproduction

In the [pinned Python 3.12 environment](prime_thirteen_magic.md#reproduction)
run the following in order. The last step uses Matplotlib 3.11.2.

~~~sh
python -B prime_thirteen_plane.py
python -B prime_thirteen_tight.py
python -B prime_thirteen_plane_check.py
python -B prime_thirteen_plane_plot.py
~~~

FLINT and trial division verified the four constructions. The
checker uses only the Python standard library, independently
sieves the 6,524 intervals, and checks both saved squares by
trial division. The four final runs used 5.99 CPU seconds and
6.41 wall seconds combined on one low-priority M4 thread,
peak resident memory 150,798,336 bytes. Pilots were additional.
The [figure source](prime_thirteen_plane_plot.py) renders only
the selected primes.

## Protocol before searching · December 23, 2026

The [nine-prime square](prime_thirteen_magic.md) used one of the
13 primes as its center. Try to place all 13 in increasing order
down the main diagonal of a square of **169 distinct primes**.
Require all 13 rows, all 13 columns and both long diagonals to
have exactly the original sum.

Use indices 0 to 12. Start cell (i,j) at the original prime with
index k = 7(i+j) modulo 13. Choose displacements E with Eᵀ = −E,
row sums zero, and magnitudes strictly below half the spacing
30,030. Then each prime is assigned to a unique original row in
the source grid. Determine the radius forced by needing six
distinct pairs around every original prime.

For the constructive search partition the 78 unordered pairs of
indices into 13 sets of four indices, each covering its six
internal pairs. Require the three displacements at each index
within each set to sum to zero. First try the thirteen translates
of {0,1,3,9} modulo 13. Test every four-index set and seek the
smallest feasible radius over **all** such partitions, excluding
duplicates of the chosen primes even across sets. Check the
answer independently by trial division and a second enumeration.
Any minimum in this search applies to this construction.

Keep the experiment offline and single-threaded at low priority.
This is a construction using known ordinary prime positions.
Test generality separately before drawing predictive conclusions.

## Follow-up after finding a square at radius 4,050

The fourth prime needs radius 1,590 to supply its sixth pair.
Drop the partition into blocks while retaining the same indexing,
opposite displacements and exact sums. Try to attain 1,590, and
check all 169 primes and the lower bound separately. Compare the
availability of pairs alone across the original 596 windows at
the same radius. Report the other qualifying windows, their
starting scales and their overlap. These are retrospective checks
against a census used in designing the experiment.

Four windows passed the radius 1,590 requirement, including two
from the same 14-prime line. For each of these four try to attain
its own sixth-pair lower bound. Check the comparison by sieving
local intervals independently. Count both windows and maximal
runs. Describe whether the fourth prime sets the bound only at
the original step or also in the other windows. Check how many
of the narrower 13 by 13 crop's prime positions survive in the
new square. Report any failure to find a solution separately
from an exclusion by the lower bound.
