# How many of the same primes survive several shifts?

[Switch row 5](prime_thirteen_core.html#original)
· [Try the two twelve-match triangles](prime_thirteen_core.html#first)
· [Proof for any odd number of rows](prime_thirteen_core_proof.md)
· [When rows must change together](prime_thirteen_locks.md)
· [The fifth prime in 674 exact partitions](prime_thirteen_cubes.md)

**The original line has exactly one triple of successful distances
sharing any side prime. Fourteen primes appear at all three distances.
Nine is the most that can be chosen together, and five of those nine
are compulsory.** Even making every side site prime would leave the
maximum at nine for these particular distances.

## The switch on row 5

Start with the thirteen primes \(14{,}933{,}623+30{,}030i\),
\(i=0,\ldots,12\). At each distance choose the prime on the left
or right of every center. A distance succeeds if each row has at
least one choice and all 39 center and side sites are distinct.
The original has [159 successful distances](prime_thirteen_neighbors.md).
The only triple with a shared prime uses the following distances.

| Column | Distance | Increase from A |
| --- | ---: | ---: |
| A | 1,247,046 | 0 rows |
| B | 1,337,136 | 3 rows |
| C | 1,367,166 | 4 rows |

On row 5 the center is 15,053,743. Subtracting B gives **13,716,607**,
the same prime as A on row 2. Adding B gives **16,390,879**, the
same prime as C on row 4. Switch just this one row in the viewer.

| Choice on B row 5 | A and B | A and C | B and C | All three |
| --- | ---: | ---: | ---: | ---: |
| 13,716,607 | 12 | 10 | 9 | 9 |
| 16,390,879 | 11 | 10 | 10 | 9 |

The pairwise maxima are 12, 10 and 10. No single selection achieves
all three. There are four ways to achieve them by changing only
one choice between comparisons. **Every one changes B row 5.**
The two selections above even keep the same nine shared values.

| Shared prime | A row | B row | C row | In every best set |
| ---: | ---: | ---: | ---: | :---: |
| 13,686,577 | 1 | 4 | 5 | Yes |
| 13,746,637 | 3 | 6 | 7 | |
| 13,866,757 | 7 | 10 | 11 | |
| 13,896,787 | 8 | 11 | 12 | |
| 13,926,817 | 9 | 12 | 13 | Yes |
| 16,300,789 | 5 | 2 | 1 | Yes |
| 16,330,819 | 6 | 3 | 2 | Yes |
| 16,450,939 | 10 | 7 | 6 | |
| 16,510,999 | 12 | 9 | 8 | Yes |

## Why the ceiling is nine

For this proof use zero-based indices. Put \(D=30{,}030\).
The only possible common left and right sites are
\[
 L_x=13{,}686{,}577+xD,\qquad R_z=16{,}300{,}789+zD,\qquad 0\le x,z\le8.
\]
A left prime moves down four rows from A to C, so its A index
can be at most 8. A right prime moves up four, so its C index
can be at most 8. At shift \(j=0,3,4\) their rows are \(x+j\)
and \(z+4-j\). A collision means \(x-z=4-2j\).
Pair the nine indices in this order.

| x | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| z | 2 | 5 | 6 | 7 | 0 | 1 | 8 | 3 | 4 |
| Collision column | B | C | C | C | A | A | B | A | A |

Every site belongs to exactly one of the nine pairs. Both members
of a pair cannot be selected in their collision column. This proves
the ceiling even before testing primality. With all sites available
40 different nine-sets work.

Four pairs have just one prime. Their winners \(L_0,R_7,R_0,L_8\)
are compulsory at nine. Then \(R_7\) rules out \(L_5\) in B row 9,
forcing \(R_1\) in A row 6. This fifth compulsory value explains
why **13,836,727** appears at every distance yet belongs to none
of the best sets. It competes with two compulsory primes.

The remaining choices are exactly these.

* Choose \(L_2\) or \(R_6\) in C row 7.
* Choose \(L_6\) or \(R_8\) in B row 10.
* Choose one of \(L_1,R_5\) in C row 6 and one of \(L_7,R_3\)
  in A row 8. The combination \(L_1,R_3\) collides in B row 5.
  The other three combinations work.

The collision equation gives no other restrictions on these
choices. There are \(2\cdot2\cdot3=12\) best sets. Filling the
remaining rows gives 20 maximizing selections among 1,024 full
assignments. A chosen prime can occur on another row in a
different column because the center and distance change together.

## A shortest closed tour

Choose **Next move** in the [viewer](prime_thirteen_core.html).
The following switches visit all twelve sets and return to the
exact starting selection. Each move switches just one row to its
other prime. Letters identify columns and numbers are one-based rows.

~~~text
B10  C7  C6  C7  B10  C7  C6  B5  A8  B10  C7  B10  A8  B5
~~~

A closed tour through 12 sets must change the common set at least
12 times. One set uses \(L_1\) and another uses \(R_3\), so B5
has to change at least twice. Switching B5 alone cannot replace
\(L_1\) by \(R_3\) while staying at nine. When \(L_1\) is common,
\(L_7\) must also be common and occupies the A row needed by
\(R_3\). The reverse argument uses \(R_5\) in C. Thus the B5
switches require two extra moves. **Fourteen is minimal.**

Joining the 20 selections when they differ on one row gives a
connected graph. Its shape is a path of five positions with two
independent binary choices, B10 and C7. Along the path the four
switches are C6, B5, A8 and C12. B5 and C12 leave the common set
intact when they connect best selections. Identifying selections
with the same nine primes reduces the five positions to three,
with both binary choices still free. The [example checker](prime_thirteen_core_examples.py)
verified adjacency on every pair of vertices in both graphs.

## A general bound for any odd number of rows

Suppose \(m\) different distances on a line of \(n\) rows have
\(k\ge1\) selected values in common. If n is odd, then
\[
                         \boxed{k+m\le n+1}.
\]
Thus three distances on thirteen rows allow at most eleven common
values even in the most favorable geometry. The [interval proof](prime_thirteen_core_proof.md)
classifies every equality case, including all the possible gaps.
Here is a separate proof using the rows left over.

Orient each distance so one shared value is always on the left.
Their signed differences are multiples of D and have magnitude
at most \((n-1)D\). A shared value changing sides would give the
same property for a sum, forcing a collision within the smaller
view. Normalize the signed distances to integer shifts j beginning
at zero and ending at w. Let X be the common left rows at zero and
Z the common right rows at w. At j the common rows are \(X+j\)
and \(Z+w-j\), disjoint. Write \(h=n-k\). Consider
\[
 F(j)=[t^{h+1}]
 \frac{\prod_{i=0}^{n-1}(1+it)}
 {\prod_{x\in X}(1+(x+j)t)\prod_{z\in Z}(1+(z+w-j)t)}.
\]
For each valid shift the quotient reduces to the product over the
h unused rows, so \(F(j)=0\). Expanding formally around \(t=0\)
gives a polynomial in j of degree at most \(h+1\). The leading
coefficient is
\[
 [t^{h+1}](1+t)^{-|X|}(1-t)^{-|Z|}.
\]
Pair the common factors into powers of \((1-t^2)^{-1}\).
If the sizes differ, all contributing terms have the same sign
and at least one is nonzero. If the sizes agree then k is even,
so \(h+1\) is even and the coefficient is positive. Thus F has
degree exactly \(h+1\), giving at most that many distinct shifts.
For even n this coefficient can vanish. Two values can survive all
four shifts on four rows by occupying rows j and \(3-j\).

Consecutive shifts and all common sites on one side attain the
bound geometrically. For existence on unrestricted prime lines one
can embed any finite such construction with \(D=3,\delta=1\)
from the interval proof into a sufficiently long arithmetic
progression of primes by an increasing affine map. All site
identities survive. This uses the [Green–Tao theorem](https://arxiv.org/abs/math/0404188)
and gives no size guarantee on the saved grid.

## All 596 windows

Count each set of distances once per window, whenever at least one
side prime occurs at every distance. A chain requires twelve shared
primes on successive moves and one fixed selection at each distance.

| Distances | Sets examined | Best common count | Sets at best | Windows | Maximal runs | Best sets forming a chain |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 6,688 | 12 | 1,374 | 395 | 325 | 1,374 |
| 3 | 1,062 | 11 | 149 | 92 | 85 | 111 |
| 4 | 307 | 10 | 40 | 27 | 24 | 28 |
| 5 | 94 | 9 | 13 | 9 | 7 | 5 |
| 6 | 20 | 8 | 4 | 4 | 3 | 1 |
| 7 | 2 | 6 | 2 | 2 | 1 | 0 |

Eight distances never share a side prime in this census. The
two seven-distance groups occur on adjacent windows beginning at
77,342,297 and 77,912,867, both with step 570,570. Both miss the
general bound by one. Of the four six-distance records, only the
[previous chain](prime_thirteen_swaps.html#chain-1) can obtain eight
through successive twelve-matches. Among triples at eleven, 127 have
consecutive shifts, 12 use normalized 0,6,7 and 10 use 0,1,7 in the
sign convention of the scan.

Across the 4,095 possible normalized sets with at least two shifts,
only 35 allow equality on thirteen rows. They give 162 arrangements
of common left and right positions, 138 using both sides. A direct
subset search and a bipartite matching calculation agreed on every
maximum. The enumeration checked all equality sets against the
classification for three or more shifts.

## The two triangles

If the selection can change from one comparison to the next, exactly
two triples permit twelve matches on each of their three pairs.
Both have consecutive shifts. Each has a unique eleven-set common
to all three at the optimum, with four ways to fill the remaining
rows. Each requires exactly six changed row choices to achieve
all three pairwise maxima. In both, B can stay fixed.

| First center | Step | Distances A, B, C | Change in A | Change in C |
| ---: | ---: | --- | --- | --- |
| [33,478,433](prime_thirteen_core.html#first) | 4,294,290 | 5,368,044, 9,662,334, 13,956,624 | 2, 6, 10 | 4, 8, 12 |
| [204,227,593](prime_thirteen_core.html#second) | 3,063,060 | 62,549,646, 65,612,706, 68,675,766 | 4, 8, 12 | 2, 6, 10 |

In the two examples, 11 and 19 rows respectively offer two primes,
summed across the three views. This is distinct from the six switches
actually required. For a purely geometric lower bound take a pair of
sign words attaining twelve for each edge. Union the required sites,
propagating each to every view containing it. Count the resulting
double rows. The [exhaustion](prime_thirteen_core_shapes.py) gives
minima 9, 14, 19 and 7 for consecutive jumps (1,1), (1,2), (3,3)
and (1,6), up to reversal. Each minimum has four availability masks.
The [two-view jump rule](prime_thirteen_swaps.md) excludes every
other jump pair.

## Verification and cost

The [census](prime_thirteen_core.py) checks the SHA-256 of the
[previous independent sweeps](prime_thirteen_swaps.md#verification)
covering all eligible distances through the 536,838,145 grid boundary.
One calculation groups signed distances by residue and solves the
bipartite conflicts by matching. The other inverts actual prime
values to distance lists, enumerates all subsets and branches on
each conflicting row. They agree on all 8,173 groups. FLINT checked
the 39 sites in 2,652 record or triangle views. Trial division
independently checked the three displayed examples.

Regenerate the two identical sweep files as in the previous study.
Use the [offline environment](gfn_fourth_partial.md#reproduction)
with assertions enabled and the path to that sweep file.

~~~sh
nice -n 19 python -B prime_thirteen_core_shapes.py
nice -n 19 python -B prime_thirteen_core.py /tmp/swaps.txt
nice -n 19 python -B prime_thirteen_core_examples.py /tmp/swaps.txt
~~~

The three main runs used 3.83 M4 CPU seconds combined, peak
86,933,504 resident bytes. The saved sweeps, development runs and
browser checks are extra. Headless Chromium checked the six preset
views, every row choice and both directions of the tour at eight
widths from 320 to 1,150 pixels. No GPU, Colab or prize candidate
data. These identities concern the positions of ordinary primes
on the grid. They supply no demonstrated enrichment of large-prime
candidates.

## Protocol before counting · December 23, 2026

Keep the thirteen centers and the 39 distinct sites per view from
[the two independent sweeps](prime_thirteen_swaps.md). Use the saved
119,436 successful distances on 596 windows, checking the file digest.
Choose m different distances on a single window. Each view must
choose one prime per row. Allow both sides, without requiring a
periodic word or a particular overlap on intermediate moves.
Let k be the maximum number of selected prime values common to
**all** m views. Require k positive when reporting records.

* Predict \(m+k\le n+1\) for any odd number n of rows. Normalize
  signed distances in a residue class. If h rows are unoccupied
  by common primes, the elementary symmetric polynomial of degree
  h+1 of those empty positions vanishes. Its leading coefficient
  as a polynomial in the shift should be nonzero. Check sharpness,
  including what fails at even n. For n=13 exhaust the 4,095
  nontrivial subsets of row offsets containing zero using both
  maximum matching and direct subset checks. Count equality shapes
  by m and by whether both signs can occur in the common set.
* On the actual prime grid enumerate all sets of distances sharing
  a side prime, including across the sign change. Compute k by
  matching and independently by testing subsets of actual integers
  for distinct row positions in every view. Count the original
  line separately. For each m report the maximum k, the number
  of maximizing distance sets, and the number of windows and
  maximal runs reaching it. Compare with the known 1,374 pairs
  retaining twelve and the six-view chain retaining eight. Check
  whether any maximum survives without successive twelve-matches.
  Independently recheck all record sites by FLINT. Give concrete
  rows and primes on the original line.
* Also test the weaker triangle condition. May each pair among
  three distances preserve twelve if the selection can change at
  a distance between comparisons? Count such triangles, comparing
  with the earlier fixed-selection result. State which double
  rows are needed for any example found.

These are descriptive questions about the full known grid.
No inference of prime enrichment or prize savings. Run on one
low-priority M4 thread at a time without GPU or Colab.

## Equality test before enumeration

Let J be the integer shifts starting at 0 and ending at w, and
let g = w+1−m count the missing shifts. Independently of the
polynomial, the left and right sites occupy two intervals each
of length n−w, offset by w−2j. For equality their union must
have at least n−w+g sites. This forbids the center of J.
Predict that equality forces two consecutive blocks of nearly
equal sizes at opposite ends, with the g omissions together.
For odd m at least three and g positive also test whether
k must equal 2g+1. For even m check for additional restrictions.

Two more predictions from the interval argument. For even m at
least four and positive g, expect k=2g or 2g+2. With g zero
and m at least three expect one direction alone or a pair of
alternating progressions. Check the exact position sets, not just
the counts. For pairwise re-selection, exhaust the unions of three
pairs of side words, allowing the same site to supply a prime in
a different row. The predicted minimum counts of double rows,
summed over views, are 9, 14, 19, 7 for jumps (1,1), (1,2),
(3,3), (1,6) up to reversal. Count a double when both values
are available at the same row of the same view.

## Follow-up for the three examples

The original has only one triple and two other windows permit
three pairwise twelve-matches with re-selection. For each example
derive the maximum common choices and all pair maxima by explicit
enumeration of the available signs. Count the number of three-view
selections at the maximum, the raw prime intersection and the
fewest rows needing a different choice between the two pairwise
comparisons involving each distance, summed over the three distances.
For the original triple also compare the best overlap with the
geometric maximum at those exact shifts if every side were prime.
Display a maximizer in each case and a set of three pair choices
attaining the fewest changes. Verify them by direct trial division.

## Which primes are forced?

On the saved triple 14 side primes recur, but only nine can be
chosen together. For the actual increasing shifts 0,3,4, try
pairing x=0..8 with z=2,5,6,7,0,1,8,3,4. Check that every
pair collides in a row and that four singletons and five pairs
remain after the primality constraint. Intersect the 12 best
nine-element sets, count every remaining choice, and check which
single-row changes can jointly achieve the three pairwise maxima.
For both re-selection triangles also count every minimum change
pattern. These are consequences of the observed triples.

## A tour of all twelve sets

Five primes occur in every best selection. The four other
positions appear to give two binary choices and a path of three
choices. Can a viewer visit every best set by switching a single
row on each move while keeping nine throughout? Build the graph
on all 20 maximizing selections, joining words at Hamming
distance one. Count connected components before and after
identifying equal nine-sets. Check whether a cycle visiting
each of the twelve sets once is possible and, if so, whether
one can use the row-five comparison as a starting point.
If a single switch is insufficient, find the minimum required
number on the largest move. Check changed masks, sets and
primality independently in the browser.

The cycle search found a 12-step tour with two double moves.
Each double move changes B5 and A8. Insert a B5-only bridge
before the first and after the second, and check the resulting
14 moves. Predict that every closed single-switch tour requires
at least 14 moves because at least two B5 changes are necessary,
and neither can change the nine-set while preserving its size.
Check that the full graph is a path on five vertices times two
independent binary choices, with the reduced graph a path on
three vertices times those choices.
