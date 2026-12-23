# Thirteen directions through the original line

**Eight other primes suffice to generate the original thirteen
as averages. Seven are impossible.** At the closest solution,
all sixteen entries of a four-by-four table are primes on the
original line. A different set of eight gives a choice of
thirteen triples in which every original prime appears once
as the midpoint and every row rise from −6 to +6 appears once.

[Explore the table](prime_thirteen_averages.html#eight)
· [Trace the thirteen triples](prime_thirteen_averages.html#perfect)
· [Switch one prime](prime_thirteen_averages.html#second)

## Eight primes in two groups of four

Each interior number is the **position** of the average of
the prime above it and the prime to its left. Position 1 is
14,933,623. Each position adds 30,030. Position 13 is 15,293,983.

| | 14,969,263 | 15,089,383 | 15,149,443 | 15,269,563 |
| ---: | ---: | ---: | ---: | ---: |
| **14,897,983** | 1 | 3 | **4** | 6 |
| **14,958,043** | 2 | **4** | 5 | **7** |
| **15,258,343** | **7** | 9 | **10** | 12 |
| **15,318,403** | 8 | **10** | 11 | 13 |

The center has two representations.

    (14,958,043 + 15,269,563) / 2 = 15,113,803
    (15,258,343 + 14,969,263) / 2 = 15,113,803

All four inputs to those equations also lie on the
[closest mirrored paths matching through cubes](prime_thirteen_queens.md).
They are exactly 5,610 to either side of the original primes
in rows 2 and 12. The full set of eight lies on these same
two side columns if we extend the grid by one row at each end.
The first entry is 35,640 below the first original prime,
exactly one row step plus 5,610. This is the unique closest
set of eight, allowing any grouping and any positive primes
outside the thirteen.

### Why these sixteen cells work

Write A = 14,933,623 and D = 30,030. The four left primes
have the form A − 35,640 + 2Dx. The four across the top
are A + 35,640 + 2Dy. Their average is A + D(x+y).

    x in {0, 1, 6, 7} = {0, 1} + {0, 6}
    y in {0, 2, 3, 5} = {0, 2} + {0, 3}

Thus x+y runs over the sixteen subset sums of **1, 2, 3, 6**,
the divisors of six. Group the first two and last two weights.
The sums become 0 through 3 added to one of 0, 3, 6, 9.
The resulting four intervals meet precisely at 3, 6 and 9.
That explains the three repeated positions 4, 7 and 10.

The same spacing argument applies at any A and D. It accounts
for the averages. Each prime input needs its own primality
check. For any full four-by-four table in which each input
list is symmetric, translate the index sets to start at zero.
They then have the form {0,u,v,u+v}. The four weights must
sum to twelve, and each successive weight in increasing order
must be at most one plus the sum so far. Otherwise there is
a gap. These conditions also suffice by induction. Only
(1,2,3,6) and (1,2,4,5) work, each with six ordered choices
for the two weights on the left.

## Thirteen different directions, each used once

Take a prime 1,824 to the left of a row center and a prime
1,824 to the right of another. The signed rise k counts rows
from the midpoint down to the right endpoint. The left endpoint
is k rows above the midpoint. Their common difference, read
left to right, is **1,824 + 30,030k**. The thirteen absolute
gaps are distinct as well.

Use the five primes down the left and the three across the top
in this table. Entries give the midpoint position and signed
rise. Omit the two parenthesized cells. The thirteen remaining
cells give every position and every rise exactly once.

| | 15,055,567 | 15,115,627 | 15,175,687 |
| ---: | ---: | ---: | ---: |
| **14,811,679** | 1 / +4 | 2 / +5 | 3 / +6 |
| **14,991,859** | 4 / +1 | 5 / +2 | 6 / +3 |
| **15,172,039** | 7 / −2 | (8 / −1) | 9 / 0 |
| **15,232,099** | 8 / −3 | (9 / −2) | 10 / −1 |
| **15,412,279** | 11 / −6 | 12 / −5 | 13 / −4 |

Even the two omitted averages belong to the line. Exchange
15,232,099 for **15,292,159**. There is again exactly one
selection that works. Rises −3 and −1 swap positions 8 and 10.
The other eleven triples are identical. The selected endpoints
extend four rows past each end. These are the only two
eight-site solutions using exactly thirteen triples at any
single horizontal distance below half a row on this line,
keeping the specified thirteen midpoint and rise values.

[Switch between the two selections](prime_thirteen_averages.html#perfect)
· [View the complete five-by-three table](prime_thirteen_averages.html#five)

### How far the side columns must extend

The original midpoint rows are numbered 0 through 12 in
calculations. The endpoint rows are m−k and m+k, so including
six extra rows on each end exhausts the possibilities. The
following counts use 1 ≤ h ≤ 15,014. The two columns lie at
−h and +h. A triple requires prime endpoints. The midpoint
is one of the original primes by construction.

| Extra rows per end | Widths covering every row and rise | First h | Widths allowing exactly 13 triples | First h for 13 | Fewest sites for 13 | Eight-site layouts covering both |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 0 | — | 0 | — | — | 0 |
| 1 | 3 | 5,610 | 0 | — | — | 1 |
| 2 | 7 | 2,526 | 1 | 10,524 | 10 | 1 |
| 3 | 12 | 444 | 6 | 444 | 10 | 1 |
| 4 | 28 | 444 | 14 | 444 | 8 | 4 |
| 5 | 43 | 60 | 24 | 444 | 8 | 4 |
| 6 | 54 | 60 | 29 | 444 | 8 | 4 |

With one extra row the three spacings are 5,610, 5,670 and
9,750. Only 5,610 works with eight sites. Each of the sixteen
cells in its table is needed to retain every row and rise.
The other three eight-site layouts all occur at 1,824. Two
are the five-by-three tables above. A four-by-four choice
needs fourteen triples. Its other two averages are 14,903,593,
which is divisible by 29, and 15,203,893 at rise −7.

The [margin search](prime_thirteen_margin.py) sieves one
interval and iterates over midpoints and rises. A second pass
tests endpoints with FLINT and takes their actual averages.
For the geometric limit, any eight sites covering thirteen
midpoints must all have the same row parity. Even one of
opposite parity leaves at most twelve same-parity pairs,
by splitting the sites of each parity as evenly as possible.
Enumerating the two sides directly and independently shifting
the normalized layouts below gives **38** oriented patterns
permitting thirteen triples, all splitting five sites against
three. Four against four can never do this, even before testing
primality. The two searches count minimum triples by maximum
matching and by checking Hall's condition on all row subsets.

## Why seven outside primes can never suffice

Join two new primes if their average is an original prime.
Measure their residues from A modulo 2D. A useful pair has
opposite residues, so we can put its two residue classes on
different sides. For the self-opposite classes 0 and D the
values all lie on the extended progression A + iD. Since
the thirteen original terms are excluded, a useful pair
must take one value below the interval and one above it.
Put these on different sides too. Every useful pair now
goes from one side to the other.

Seven numbers give at most 3 × 4 = 12 pairs. Thirteen distinct
averages therefore require at least eight. The first table
achieves that bound. The argument even allows composite inputs.

### How the minima were checked

For eight inputs only 3 × 5 or 4 × 4 can supply thirteen pairs.
A disconnected graph on eight vertices has at most twelve
edges here, since concentrating seven vertices in one component
and leaving one isolated maximizes the sum of the separate
bipartite bounds. Each feasible configuration is connected.
All values on one side thus lie in one residue class modulo
2D. If using two fixed primes on one side, seven on the other
are necessary, and thirteen of the fourteen possible edges
again force connectivity.

Define the extension R to be the largest distance of an input
from the closed interval of original primes. A representation
of A uses A−h and A+h with 1 ≤ h ≤ R. Enumerate each such
prime pair, then all eligible primes at integer multiples of
2D from these two values. The index sums must cover 0 through
12. A full table requires equality with that set.

| Input counts | Minimum R allowing extra averages | Ties | Minimum R for a full table | Ties |
| --- | ---: | ---: | ---: | ---: |
| 4 and 4 | 35,640 | 1 | 35,640 | 1 |
| 3 and 5 | 116,364 | 1 | 121,944 | 2 |
| 2 and 7 | 182,466 | 1 | 182,466 | 1 |

The [independent enumeration](prime_thirteen_averages_check.py)
starts the smaller list at index zero and fills the first
missing sum recursively. With m ≤ n, at most mn − 13 pairs
can miss the targets, and mn − 13 < m. Any two entries on one side
therefore have a common successful partner, bounding their
distance by 24D. This gives a finite search over integer
patterns before primality. Translation uses intersected prime
bitmaps, followed by trial division. The counts below retain
orientation and order the two lists by size.

| Shape | Normalized patterns | Full patterns | Full prime tables within R ≤ 15,014 across 596 lines | Distinct windows |
| --- | ---: | ---: | ---: | ---: |
| 4 × 4 | 238 | 38 | 66 | 61 |
| 3 × 5 | 49 | 16 | 0 | 0 |
| 2 × 7 | 22 | 12 | 2 | 2 |

The first four-by-four in these strips needs only 510 at
start 34,064,999 and step 21,951,930. For R below half a row
both input lists have span at most 6 in units of 2D. Both must
reach 6 to produce the extremes. A three-by-five list cannot
do this. The three-index side has span 2, 4 or 8 in all
sixteen full patterns. All averages in this narrow interval
that are congruent to A modulo D belong to the thirteen.

## Returning to the original 13 rows

Fix the original rows for all three columns. The
[original crop](prime_thirteen_positions.md#two-diagonal-triples-through-15113803)
at h = 6 has 17 triples. It misses midpoint positions 2 and 4
and rises −4 and −3. Among all choices of two distinct distances
below 15,015, **6 and 654** uniquely minimize the larger
distance while covering all rows and rises. They give 33
triples with 19 different absolute gaps. Here a rise always
means the row difference on one side. The angle also depends
on which pair of columns is used.

[See the five triples sharing one prime](prime_thirteen_averages.html#fan)
· [Seven at 2,526](prime_thirteen_averages.html#run)
· [Fourteen selected triples](prime_thirteen_averages.html#short)

| Left at −654 | Midpoint | Position | Right at +654 | Rise |
| ---: | ---: | ---: | ---: | ---: |
| 14,962,999 | 14,963,653 | 2 | 14,964,307 | 0 |
| 15,023,059 | 14,993,683 | 3 | 14,964,307 | −1 |
| 15,083,119 | 15,023,713 | 4 | 14,964,307 | −2 |
| 15,143,179 | 15,053,743 | 5 | 14,964,307 | −3 |
| 15,203,239 | 15,083,773 | 6 | 14,964,307 | −4 |

Omit the second triple to fill exactly the four missing
conditions with five new primes. This is minimal at 654.
The original [symmetric replacement](prime_thirteen_moments.md)
at the same distance uses 15,083,119 and 15,144,487. Those
two primes themselves average to the center 15,113,803.

Of **495** working pairs of widths, 61 include six. Of
these 61, eleven can fill the gaps with one shared endpoint.
It must lie on the right in position 1, 2 or 3. Position 2
as midpoint requires both endpoints within the first three
rows. A common left endpoint there cannot give rise −4.
A shared right endpoint in zero-based row r requires
midpoints 1, 3, r+3 and r+4, counting each once.

| Position of shared endpoint | Other distances that work with 6 |
| ---: | --- |
| 1 | 3,276, 3,366, 8,016, 8,274, 8,730, 9,600, 11,220, 14,820 |
| 2 | 654, 11,544 |
| 3 | 2,526 |

The eight in the first row need only three new triples
and four primes each. At 2,526 the seven alternating
left rows supply seven consecutive midpoints with a common
right prime. This is the only such seven in the strip.

With endpoints confined to the original rows, at least
fourteen triples are needed. Both extreme rises use midpoint
7 and both end midpoints use rise zero. At equality, after the
four corner triples, take the two signs of each rise in turn
from magnitude five down to one. Only the extreme remaining
midpoints fit. Each step allows two assignments of signs.
The 32 selections use 9, 11 or 13 side sites in 8, 16 and
8 cases respectively for a single width. The two possible
eight-site layouts both require sixteen triples.

Of the 495 width pairs, 56 admit a fourteen-triple selection.
The closest uses 2,244 and 2,436. Keeping six, the other
width must be 8,730 or 14,820. The [second search](prime_thirteen_fan.py)
sieved a continuous interval, recovered the rows from the
actual gaps and checked all successful pairs by subset
dynamic programming.

### One distance with unrestricted arithmetic offsets

All four corners must be prime for either complete projection.
An odd h fails at two even values. If 3 does not divide h,
two corners on the same side are multiples of 3. At least one
is composite. The [single-width scan](prime_thirteen_slopes.py)
tests all remaining h up to 14,933,621, the last possible
positive prime endpoint. It keeps 39 distinct values. The
only repeated four-corner board, at h = 360,360, covers nine
midpoints and ten rises. Crossing an original row preserves
the arithmetic labels.

| Required coverage | Saved line, all distances | First h | 596 lines, h ≤ 15,014 | First h |
| --- | ---: | ---: | ---: | ---: |
| Four prime corners | 7,030 | 6 | 2,635 | 6 |
| All midpoints | 583 | 70,584 | 168 | 60 |
| All rises | 566 | 107,010 | 151 | 60 |
| Both | 298 | 140,706 | 81 | 60 |
| Both with eight sites | 100 | 438,180 | 32 | 858 |
| Both with fourteen selected triples | 90 | 438,180 | 19 | 2,310 |
| Seven alternating rows and both opposite corners | 25 | 566,364 | 2 | 7,710 |

The first joint match on the saved line has 23 triples.
It needs at least eleven side sites and sixteen triples.
The earliest of the 81 joint matches in the comparison
starts at 310,648,963 with step 18,378,360. The 81 matches
occur on 72 distinct windows. The seven four-corner boards
within the original strip on the saved line achieve neither
complete projection. The [independent checker](prime_thirteen_slopes_check.py)
reproduces the two complete record digests and the cost
distributions on all 379 joint boards.

The thirteen gaps |h+kD| on the original line cannot all
become prime by dividing by any common positive integer.
Both h and D are even. Dividing by an odd common factor
leaves them all even. Dividing by an even factor makes the
step odd since 30,030 contains just one factor two. At
least six of the gaps remain even. On a distinct board at
most one can equal two after division.

## How many midpoints can share a single prime?

Fix a prime Q and form 2p−Q at each original p. Use only
new primes, with Q and all partners distinct from the line.
Among every possible positive Q, **21 primes reach eleven**
midpoints. Only **25,071,223** reaches eleven consecutive
positions, 2 through 12. Its partners run from 4,856,083 to
5,456,683 in steps of 60,060. A full set would have to be
a thirteen-term prime progression at that step. Only one
exists in the [original census](prime_thirteen.csv). It
starts at 4,943, forcing Q = 29,862,303, divisible by three.
All positive reflections here are below 31 million.

Across the 596 windows there are 155 ordered choices of
a center line and a partner line at twice the step with
Q inside the grid. Seven give prime Q. Two adjacent windows
use the same partner progression. Every average of one of
the two primes 148,614,541 and 169,455,361 with one of the
thirteen primes 245,956,873 + 20,840,820i for 0 ≤ i ≤ 12
is prime. Together the averages give **fourteen consecutive
terms** from 197,285,707 through 332,751,037 at step 10,420,410.

On the saved line, allowing two fixed primes but requiring
thirteen different partner primes gives a unique closest
solution at R = 61,884. Use 14,991,859 on positions 1–6
and 9, and 15,244,303 on the other six positions. The
[reflection search](prime_thirteen_reflect.py) compares a
reversed odd sieve with a sieve in one residue modulo six,
including the exceptional prime 3. For two fixed primes
each end forces one within R of it because its partner must
also be within bounds. At this R the two ranges are disjoint.
An independent intersection of eligible prime sets verifies
the minimum and the unique assignment.

## Reproduction

Use Python 3.12 with python-flint 0.9.0 and NumPy 2.5.5
in the [project environment](gfn_discovery_prefix42.md#reproduction).
Run each linked file with Python and assertions enabled.
The table gives final measurements on one low-priority M4
thread. Development, checks of earlier versions and browser
verification took additional local time.

| Script | CPU s | Elapsed s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| [Side columns](prime_thirteen_slopes.py) | 3.23 | 3.26 | 55,574,528 |
| [Independent columns](prime_thirteen_slopes_check.py) | 0.84 | 0.86 | 64,978,944 |
| [Two distances](prime_thirteen_fan.py) | 0.86 | 0.89 | 44,335,104 |
| [Reflections](prime_thirteen_reflect.py) | 1.34 | 1.37 | 83,902,464 |
| [Averages](prime_thirteen_averages.py) | 0.92 | 0.93 | 49,971,200 |
| [Independent averages](prime_thirteen_averages_check.py) | 1.98 | 2.00 | 50,429,952 |
| [Additional endpoint rows](prime_thirteen_margin.py) | 0.96 | 0.98 | 50,102,272 |

The [offline viewer](prime_thirteen_averages.html) contains
four tables and ten side-column examples. Browser checks at
320, 375, 850 and 1,360 pixels verified 241 pairs at each
width, including all averages and rises by direct arithmetic
and primality by trial division. No GPU or Colab time was
used. These are exact identities on known ordinary primes.
They give no measured change to large-prime search costs.

## Protocol before varying the side columns · December 23, 2026

Keep the [saved line](prime_thirteen_positions.md#two-diagonal-triples-through-15113803)
with rows pᵢ = 14,933,623 + 30,030i for 0 ≤ i ≤ 12.
At distance h on each side, a prime on the left in row m−k
and a prime on the right in row m+k make a three-term prime
progression through pₘ. The two row numbers must lie in 0…12.
Keep the sign of k, so there are thirteen directions from −6
to 6. At h = 6 the known example has 17 triples in 11 directions.

Try every positive integer h with positive prime corners.
Require all 39 positions to have distinct values, also recording
what happens if this condition is dropped. When columns cross
original grid rows, preserve their labels as arithmetic offsets.
Test three questions independently.

* Can all thirteen directions occur at one distance?
* Can all thirteen original primes occur as midpoints?
* Can both happen at the **same** distance?

Count all matches and find the first distance for each condition.
Check the number of triples and endpoints, the minimum number
of distinct side primes sufficient to retain the two properties,
and the minimum number of triples needed. Compare with any
possible selection of positions, ignoring primality for the
lower bounds. Seek proofs explaining the limits. If there is
no joint solution, measure the best joint coverage and find
the first two distances whose union works.

Compare all [596 windows](prime_thirteen.csv) within the same
1 ≤ h < 15,015 and require positive prime corners. Also compare
inside that strip on the original line. Windows in a longer run
may share sites. Check any records directly and independently
repeat the scans using a different primality method. Use a
single low-priority CPU thread offline. The inputs are previously
identified ordinary prime lines. These counts are descriptive.

### After finding 298 joint matches on the saved line

The first hit at h = 140,706 lies beyond the original half-row
strip. Keep h = 6 and try adding just one symmetric column pair
at j < 15,015. Require both projections to be complete and
consider the smallest number of triples. Allow extra columns
even if some corners there are composite. Separately choose
both widths freely in this strip, also allowing them to divide
the four extreme triples between them. Use different offsets
within the same AP only if they are opposites. Count the gaps
as signed directions according to the left and right row indices,
so k is comparable between widths. Compare with counting
actual numeric step lengths. Find the nearest examples, check
all ties and, if possible, give a shortest 14-triple selection.

On a single width, the smallest numbers of side sites and
selected triples are eight and fourteen respectively. Check
their tradeoff, count sharp configurations and find the first
occurrence of each optimum on the saved line and in the 596
strips. Test whether a solution can be realized using only
primes in one original grid column on one side in all seven
alternating rows and the two corners on the other side.
Also check whether all thirteen lengths could themselves
be prime after dividing out any common integer factor.

### The common endpoint at 654

The first two widths are 6 and 654. Four of the new triples
with right endpoint 14,964,307 fill both missing rows and both
missing rises. The five left endpoints incident to this right
prime are equally spaced. Check if fewer new triples or primes
can suffice here or at a later width. Classify every possible
single endpoint for such repairs in the entire original strip.
Test whether the seven alternating left rows can all connect to
one right prime, and the reverse, with both corners on the
opposite side when possible. Test the seven-row condition on
the saved line without requiring the opposite corners as well.
Inspect the endpoints against the known [closest symmetric
replacement](prime_thirteen_moments.md) at the same radius.
Check each finding by sieving a contiguous interval and working
from the actual values around the middle numbers.

### Can a single prime reflect the whole line into primes?

At distance 2,526 a seven-entry progression on one side
of the line connects with a common prime opposite it.
Release the restriction to thirteen rows. Let Q be a prime
and reflect Q through each of the thirteen primes p
to give 2p−Q. Require all 27 numbers to be distinct. Search
all positive Q for a complete set, then maximize the number
of prime partners and the longest run of consecutive rows
if no complete set exists. Use the existing census at twice
the step as an independent test for complete sets. Check
whether one Q can work on **another** of the 596 lines.
Here apply the upper bound of 536,838,145 to the hub Q and
each partner as well. Ask whether this becomes possible
with two hubs instead of one on the original line, using
rows further out if necessary. For a pair, minimize the
maximum distance of any partner or hub from the original
interval. Check all the prime values directly.

For partial matches exclude hubs equal to any of the thirteen
originals and count only partners outside that original set.
Allow positive Q through twice the last term minus two so
partial runs near the far end count. Include Q = 3 and a
partner of 3 as possible exceptions. For a two-hub solution
assign exactly one partner to each midpoint and require all
28 primes distinct. Before a full two-hub scan, note that
seven alternating rows at distance 2,526 occur opposite
row 3, with neither corner on the right. Both outside
midpoints must be reached. For an allowed overhang R below
half a row, this forces one hub to lie within R of each end
of the line. Each then reaches at most seven middle terms.

The census at twice the step contains several matches on
other lines. Check all 596 windows as center lines, including
any where the reflected line can use more than one hub.
Test if multiple successes are adjacent windows of a longer
run, and measure how many rows can be reflected simultaneously
in that case. Count both ordered center and partner windows.

### How few other primes generate the original thirteen?

Allow partner primes to be reused. Require all new primes
to be distinct and outside the set of the original thirteen.
Each of the original primes must be the average of two of
the new primes. A single common endpoint only covers eleven
rows. For two fixed endpoints, can seven other partners
supply all thirteen averages? This asks for a 2 × 7 rectangle
of midpoint values, allowing one extra value or duplicate.

With no restriction on shared endpoints, eight new primes
are necessary. The edges giving original averages connect
opposite residues about the first center modulo twice the
step. For a self-opposite residue the positions are all on
the original arithmetic line but outside its thirteen terms.
They must pair from opposite ends of the interval. Thus all
edges form a bipartite graph and seven primes give at most
twelve pairs.

Test whether eight suffice and find the smallest interval
extension on each side needed, as measured by the maximum
overhang of any of the eight values. Check both 3 × 5 and
4 × 4 sets. Ask separately if **all** 15 or 16 averages
can belong to the saved line, with every original represented.
Prove the minima by exact search, verify witnesses directly,
and try an independent algorithm. Include shapes giving a
duplicate midpoint. For a full rectangle investigate the
number of choices of index sets and whether any particular
offset is forced. Test analogous rectangles for the 596
windows in the original common strip of 15,014 on each side
where affordable. These are exact questions on ordinary
prime positions.

### Returning the eight primes to the visible grid

The closest four-by-four set has overhang 35,640, exactly
one step plus 5,610. In the original row coordinates the
two groups sit in columns −5,610 and +5,610. The left rows
are −1, 1, 11 and 13 and the right rows are 1, 5, 7 and 11
(counting the original rows from zero). Their symmetries
suggest that their differences cover all thirteen row rises
as well as their sums covering every midpoint.

Try allowing extra rows of endpoints at both ends, from zero
to six on each end. Require each midpoint to be on the
original line, and keep the same thirteen target rises.
Count any single width in the original strip with all rises
and midpoints, then require just eight side sites to suffice.
Test whether the 5,610 layout is the first such example and
whether every pair in it is necessary. Check uniqueness and
the same four prime sites on the closest equal-cube paths.
Check the symmetric normalized four-by-four shapes using
subset sums of four weights.

### Can thirteen triples suffice after moving the endpoints?

At h = 1,824 eight sites cover both lists with fourteen
triples if four extra rows are allowed. Can thirteen triples
do it, pairing every original prime with a different rise?
Keep midpoints and rises fixed, so six extra rows suffice
to cover all possibilities. Test every width through 15,014
on the original line. Record any exact matchings and
smallest endpoint counts, and the first width at each
margin. Check the geometric minimum with eight sites by
exhausting every arrangement of eight, even with no
primality requirement. Check any stronger obstruction
independently. At h = 1,824 inspect the extra pairs outside
the two lists and test their primality. Compare with the
five-by-three configurations using the same overhang.
