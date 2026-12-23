# What survives when the 35 prime pixels are erased?

**Two pairs of primes 120,108 apart distinguish the original
picture from three alternatives.** The pairs run diagonally
across the full width of the square. Both cross the line of
13 primes at their exact midpoints. The original and one
alternative have 35 marks apiece and agree on 64 spacing
parities. Their center columns differ in six places.

![Four possible grids and the diagonal that separates the original from all three alternatives](prime_thirteen_spectrum_plot.png)

## A seven-prime path hiding in the thirteen rows

Start at the top right. Read every other row using the column
offsets +6, 0, −6, 0, +6, 0, −6. The gaps along this path form
a palindrome. Each pair at equal distances from the middle
adds to **30,227,606**.

| Row | Offset | Prime | Gap from previous |
| ---: | ---: | ---: | ---: |
| 1 | +6 | 14,933,629 | |
| 3 | 0 | 14,993,683 | 60,054 |
| 5 | −6 | 15,053,737 | 60,054 |
| 7 | 0 | **15,113,803** | 60,066 |
| 9 | +6 | 15,173,869 | 60,066 |
| 11 | 0 | 15,233,923 | 60,054 |
| 13 | −6 | 15,293,977 | 60,054 |

Rows 1, 3 and 5 give one three-prime progression. Rows 9, 11
and 13 repeat it exactly **240,240** higher. Rows 5, 7 and 9
form a third progression joining the two. In general with row
step D and signed displacement h, the outer two triples have
step 2D − h and the connecting triple has step 2D + h.
This forces the reflection symmetry whenever the seven positions
are filled. What needs testing is whether each position is prime.

For the [596 original windows](prime_thirteen.md#where-the-saved-line-ranks),
only three carry the entire seven-prime path inside the central
13 columns. Each uses +6. There are 1,192 orientations at absolute
distance six. Exactly 13 of them miss by one of the four side
marks, 125 have two, 360 have one and 691 have none.

| First center prime | Row step | Outer triple step | Connecting step |
| ---: | ---: | ---: | ---: |
| 234,803 | 34,234,200 | 68,468,394 | 68,468,406 |
| **14,933,623** | **30,030** | **60,054** | **60,066** |
| 83,402,653 | 3,603,600 | 7,207,194 | 7,207,206 |

**Why six?** Because D is divisible by six, all centers have
the same residue modulo six. Both signs of h must work. An odd
h lands on an even integer. If h is nonzero modulo three, one
sign lands on a multiple of three. This proves the absolute
minimum of six for a nonzero displacement in this pattern.

## The next copy is 444 columns away

At the original step, search every signed h with 0 < |h| < 15,015.
There are 14 hits, in order of increasing distance.

~~~text
6, 444, −1974, −2436, 3756, 3984, −4584, −6936,
8400, 8550, 10140, 11460, −13566, 13944
~~~

At **444** the outer triples advance by 59,616 and the middle
triple by 60,504. They share the same three center primes as
the path at six. The last triple is 15,174,307 → 15,233,923 →
15,293,539. Those three primes also sit on the previously
observed [12-of-13 path](prime_thirteen_magic.md) repeating
−444, 0, +444. Its third row falls at the composite 14,994,127.
The seven-prime path uses 14,993,683 on that row.

Through 444, the 596 windows yield **129 complete paths**.
There are 481 windows with zero, 101 with one and 14 with two.
Only the original window works at both 6 and 444, allowing
either sign. Three windows combine a complete seven and at
least twelve out of thirteen on a repeating three-column cycle
at the same absolute displacement. Their starts and signed
seven-path offsets are (766,439, +372), (14,933,623, +444) and
(123,209,861, −288). The distances came from the observed grid.
The counts describe this census, including overlapping windows.

## What information recovers the 13-prime line?

Erase the location of each of the 35 primes. Even discard all
78 pairs entirely inside the central line. Give the solver
the 13 × 13 shape and the step D = 30,030. For a positive
horizontal width w, let d be the left pixel's row minus the
right pixel's row, with rows increasing downwards. The numerical
gap is |dD − w|. Record a 1 if that many units separate an odd
number of marked pairs, a 0 otherwise, including absent gaps.

Take w in {6, 8, 10, 12} and |d| from 5 through 12. These are
**64 yes/no questions**. They cover 117 of the original 595
pairs, with 47 distinct gaps and 29 odd counts. The solver
receives only the bits. In particular the total number of marks,
the center occupancy and the endpoints of every pair are hidden.

All four corners are forced by the two extreme gaps at width 12.
Any odd-prime pattern on these rows must occupy columns of one
parity and miss a residue modulo three. The corners rule out
omitting residue zero in coordinates relative to the middle.
Up to a half-turn, the possible columns are −6, −2, 0, +4, +6.
Use this orientation for the picture. The other three pictures
are binary alternatives under these constraints. The actual
primes in the original square are the first picture.

| Marks | On original sites | On center | Pairs 120,108 apart |
| ---: | ---: | ---: | ---: |
| **35** | **35** | **13** | **2** |
| 35 | 20 | 7 | 1 |
| 31 | 20 | 5 | 1 |
| 24 | 17 | 5 | 1 |

Even if the number of marks is supplied, two images survive.
The 35-mark alternative erases six of the original center primes
and moves 15 marks overall. Each of the four shapes misses at
least one residue for every prime modulus, checked through
its size and automatic for larger moduli. This is a necessary
condition for a simultaneous prime translation.

Among the eight possible gap questions exactly four rows apart
at these widths, **just one** resolves the ambiguity on its own.
It is 4 × 30,030 − 12 = **120,108**. Both pairs in the original
have their endpoints off the line. The entry in each column
below counts the surviving images after adding that one bit
to the 64 initial bits.

| Width | Left pixel 4 rows higher | Left pixel 4 rows lower |
| ---: | ---: | ---: |
| 6 | 4 | 2 |
| 8 | 2 | 3 |
| 10 | 4 | 2 |
| 12 | 3 | **1** |

This shows sufficiency of 65 selected bits and uniqueness of
the last question among these eight. The question was chosen
after inspecting the surviving pictures. The minimum over all
possible sets of bits is open.

## How the enumeration works

Encode a column by a polynomial with coefficient one at each
marked row over the field of two elements. Star reverses the
13 coefficients. Name the five columns A, V, C, U★, F★, left
to right. The coefficient of degree 12 + d in these expressions
is the required bit for the indicated horizontal spacing.

| Width | Polynomial |
| ---: | --- |
| 12 | AF |
| 10 | AU |
| 8 | VF |
| 6 | AC★ + VU + CF |

Allow all 512 fillings for the nine hidden bits at width 12.
There are **256 ordered choices of edge columns** in aggregate.
Once A and F are fixed the next two rows of the table depend
on U and V independently. For each possible pair, subtract VU
at width 6 and solve for the middle C. Each remaining problem
is linear on 13 unknown bits. A [second implementation](prime_thirteen_spectrum_check.py)
factors each outside product, tries the inner masks directly and
checks all 8,192 possibilities for the center on surviving branches.
Both methods obtain the same four images by population and the
same counts after each additional question.

## Tests with weaker assumptions

* Allow arbitrary binary pictures on all 169 sites. Keep the full
  25 row displacements at every width from 6 through 12, including
  the zeros at odd widths. This leaves **four** images with 35,
  45, 75 and 75 marks up to half-turn. Every image has all 13
  center marks. A single pair inside a column contributes zero
  information to this reconstruction.
* Use only parity of the integers to restrict the columns. Widths
  6, 8, 10 and 12 now recover the whole picture even after every
  same-row pair is discarded. Removing any one whole width from
  the four full records allows a broken center. Removing also
  every pair one row apart leaves eight possibilities. Restoring
  just the parities for **30,022 and 30,020** recovers the original.
  It is the only two-question solution among the eight one-row gaps.
* Keeping full widths 12, 10 and 8 leaves four outer configurations
  and a free 13-bit middle. These give 32,768 distinct width-six
  records. The four outer contributions XOR to zero, so together
  with the linear middle contribution they form a 15-dimensional
  affine space. Any projection to fewer than 15 bits has a
  nontrivial kernel and leaves at least two solutions for this
  target. Fifteen consecutive bits suffice exactly at starting
  row displacements −7, −5 and −4.
* Among the 596 windows, 115 have marks on both outside edges.
  At these 115 the same four full widths with the even-column
  constraint identify **48 whole images**. Another 46 force
  the entire center but leave ambiguous side marks. The remaining
  21 allow at least one center gap. This test gives the positions
  of all pair counts at those widths, including zeros.

## Exact spacing recovery on all 596 windows

The original 35 primes have **595 pairs, 139 distinct gaps and
79 gaps with odd multiplicity**. For each of the 596 crops the
complete multiset of positive numerical gaps determines the
integers up to translation and reversal. The [direct search](prime_thirteen_spectrum.py)
sets the extremes to zero and the largest distance M. At each
step the largest remaining distance t must reach one of these
extremes, so try t and M − t. Subtract every newly formed
distance with its multiplicity and reject a negative count.
This exhausted 297,534 search nodes across all windows.

There is a second proof. On a known grid use just the parity
of every pair count and of the mark count. Let F(X,Y) be the
sum of X^column Y^row over the marks after translation to the
leftmost occupied column. Over the field of two elements these
data give the product F(X,Y)F(X⁻¹,Y⁻¹). If F is irreducible,
unique factorization of Laurent polynomials leaves only a
translation and possible half-turn.

For the original, setting X = 0 yields irreducible factors of
degrees 5 and 7 in Y. Setting X = 1 yields degrees 1, 1 and 10.
Both preserve degree 12. A factor of positive degree at most
six would have to have a degree attainable as a subset sum
in both lists. None exists. A factor in X alone would divide
both the single monomial in row 6 and the first row with its
nonzero constant term. The independent check extends this
test to all 596 grids using finite fields through size 2¹³.
There are 577 distinct parity records in grid coordinates.
Repeated records correspond to identical shapes up to translation
and reversal. The largest repeated shape has 16 marks.

For unrestricted integer competitors the exact multiset supplies
the point count and permits the grid reduction. Every distance
from the least integer has form rD + x with 0 ≤ r ≤ 12 and
|x| ≤ 12. Subtracting two gives a horizontal part at most 24
in magnitude. Since D > 36, agreeing with a signed recorded
gap forces the two coordinates to agree separately. Hence the
horizontal span is at most 12 and the proof on the grid applies.

## Reproduction

Use [Python 3.12 with the pinned packages](prime_thirteen_magic.md#reproduction)
and Matplotlib 3.11.2 for the image. Each run used one low-priority
M4 thread. The independent verifier checked 84,800 distinct integers
by trial division. Figures and comparisons use publicly described
ordinary primes. The recovery questions require observed gaps and
give no measured advantage for selecting a 100-million-digit prime.

| Command | CPU seconds | Wall seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| `python -B prime_thirteen_spectrum.py` | 5.69 | 5.94 | 42,696,704 |
| `python -B prime_thirteen_spectrum_check.py` | 2.88 | 2.91 | 52,314,112 |
| `python -B prime_thirteen_seven.py` | 0.48 | 0.51 | 40,108,032 |
| `python -B prime_thirteen_spectrum_plot.py` | 1.52 | 1.66 | 134,938,624 |

Pilots and development runs were additional. The [seven-prime
check](prime_thirteen_seven.py) intersects signed offsets using GMP,
compares them with FLINT and verifies the reported paths by trial
division. The [plot](prime_thirteen_spectrum_plot.py) recomputes the
four solutions from the long gaps.


## Test fixed before reconstructing the grid · December 23, 2026

Use the [original 13 × 13 crop](prime_thirteen.md#where-the-saved-line-ranks).
Keep only pair spacings, dropping both endpoints of every pair.
An integer difference identifies a signed column difference and a
row difference at the known step. First ask if every set of integers
with the **exact same multiset of positive gaps** must be a translate
or a reversal. Check the 596 crops, counting each overlapping window
once. Use independent polynomial and combinatorial checks where
possible, and allow alternative sets of ordinary integers.

For the original image keep just the **odd or even** count at each
displacement. Test uniqueness among binary 13 × 13 grids by factoring
over the field of two elements. Investigate a stronger reconstruction
which erases all pairs inside a column, including all 78 pairs on
the original line. Determine which horizontal separations are needed.
Assume the known five possible columns only where stated. Try allowing
arbitrary columns. Count orientation once under a half-turn and check
any ambiguity by rebuilding both spacing records. Record what relies
on the 13-row geometry, and what generalizes to other windows.

The saved image motivated all choices. This is an exact reconstruction
test, using low-priority offline arithmetic on existing ordinary primes.
A recovery from observed pairs supplies no prior primality information.

## Follow-up after the first reconstruction

At widths 6 through 12 the original has four solutions up to
a half-turn. Each includes a fully occupied central column, and
only one uses exclusively even column differences. Check this
using binary linear systems and a separate direct enumeration.
For grids of odd numbers use only widths 6, 8, 10 and 12. Quantify
how many bits at width 6 suffice given the three wider records.
Test whether any one of these four whole records can be discarded.
Also count the [other windows](prime_thirteen.csv) that occupy both
outer columns and apply the same four-width rule to each under
the same even-column constraint. Check both whole-image uniqueness
and whether every solution contains the original central line.
Exclude no competing image on the basis of its pixel count, prime
status, residue modulo three or larger prime factors.

## Further loss of information

The 25-bit records for widths 12, 10 and 8 leave four choices for
the six outer columns up to a half-turn. The middle is then free,
so 32,768 possibilities remain. Verify that the 25 bits at width
6 arise from an affine map of 15 independent bits. Look for a
shortest **consecutive** 15-bit segment that distinguishes them all.
As a separate test erase every same-row pair at all four widths.
Then also erase the pairs one row apart and continue to the first
ambiguity. Give an explicit competing image when uniqueness fails.
Count the actual pairs retained and check the parity records directly.

## Adding the first small-prime constraint

Erasing pairs zero or one row apart left eight binary pictures
on even columns. The seven alternative pictures occupy all seven
such columns. Test how much more can be erased if occupied sites
must also miss one residue modulo three. The visible corners
prevent the omitted class from being zero, leaving two possible
sets of five columns related by a half-turn. Keep one orientation.
Require no other small-prime cut. Increase the minimum vertical
separation until a second picture fits, at most six rows. Retain
an example to show where recovery fails. Test both full recovery
and whether the central column survives.

## Symmetry suggested by the deciding pairs

The two pairs 120,108 apart have midpoints in rows 3 and 11.
Read them together with the middle of the original line. The seven
marks are spaced by two rows, with column offsets +6, 0, −6, 0,
+6, 0, −6. Compare all 596 windows in both horizontal orientations.
Check every integer correction h from 1 through 6 in place of 6.
Count complete paths and the number of the four outer marks
present. For the original step, widen to each h from 1 through
15,014, the largest displacement strictly below half a row. Count
every h in both directions separately, report the next hit and
independently verify the counts. Describe the geometry of these
observations on the known prime line.

The next hit at 444 also occurred in a previous twelve-of-thirteen
path. Count which of the 596 windows support both the signed +6
and +444 paths, and which support both distances in either
orientation. Check the same question across all displacements
through 444. Count the joint occurrence of a complete seven and
at least twelve marks on a three-position cycle using the same
distance. Treat the comparisons as retrospective.
