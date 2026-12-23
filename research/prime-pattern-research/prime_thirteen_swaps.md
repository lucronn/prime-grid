# Moving twelve of thirteen primes to new rows

**Four pairs of rows have to swap primes.** At a three-row jump
that keeps twelve primes, row 2 exchanges its selected prime with
row 5, row 3 with 6, row 8 with 11, and row 9 with 12. Only rows
**1, 7 and 13** can give up or receive the single replacement.

[Trace a prime between rows](prime_thirteen_swaps.html#original-2)
· [Follow five consecutive moves](prime_thirteen_swaps.html#chain-1)
· [See all five possible jumps](prime_thirteen_swaps.html#jumps-1)

The original line has one triple of distances sharing any side
prime. Nine survive together. Switching just row 5 changes which
pair gets an extra match. [Try the switch](prime_thirteen_core.html#original)
· [Why nine is optimal](prime_thirteen_core.md)

## The original thirteen

Write the thirteen center primes as \(14,933,623+i\,30,030\) for
\(i=0,\ldots,12\). At distance d, pick either the prime d below
each center or the prime d above it. A row with two primes gives
a choice. Compare the thirteen selected values with a second
selection at a different distance. Keep the centers fixed.

Of the [159 successful distances](prime_thirteen_neighbors.md)
on this line, **exactly three pairs** can keep twelve selected primes.
The distances in each pair differ by **90,090**, or three row steps.
This holds even when the choices can vary freely from row to row.

| First distance | Second distance | Choices keeping twelve | Row losing a prime → row gaining one |
| ---: | ---: | ---: | --- |
| [1,223,634](prime_thirteen_swaps.html#original-1) | 1,313,724 | 1 | 13 → 13 |
| [1,247,046](prime_thirteen_swaps.html#original-2) | 1,337,136 | 2 | 7 → 13 or 13 → 13 |
| [9,279,486](prime_thirteen_swaps.html#original-4) | 9,369,576 | 3 | 13 → 13 in two ways, or 13 → 7 |

In the second pair, one selection loses **13,866,757** on row 7
and gains **16,631,119** on row 13. Follow **16,541,029** from row
13 to row 10. Then choose Next. That same prime now leaves the
selection, and **13,866,757** moves to row 10 instead. Both choices
keep twelve. Neither uses the three-left, three-right repeat at
the first distance. The earlier [rotation search](prime_thirteen_phases.md)
could detect only the first and last pairs in the table.

Exactly 20 of the 596 windows had at least one twelve-match and
used only three-row jumps. Fifteen had one pair of distances,
three had two, and two had three. The original and
[the line starting at 19,689,101](prime_thirteen_swaps.html#companion-1)
with step 2,852,850 tie for the most in this group. These counts
describe the saved grid after choosing the original for study.
The windows overlap and this comparison was chosen after the scan.

## The rule for any odd number of rows

Let D denote the step. Require all center and side sites within
each view to be distinct. If positive distances \(d<e\) share a
side value, either \(e-d=tD\) or \(e+d=tD\) for a positive
integer t smaller than the number n of rows. Both cannot hold.
Subtracting the two equalities would give \(2d=kD\) with
\(1\le k<n\), so two sites in the first view would coincide.

In the sum case replace d by \(-d\) and reverse the first
selection's signs. The selected integers stay the same. For
signed distances x and \(x+tD\), a selected left value moves
from row i to row \(i+t\), a right value to \(i-t\). This
follows by equating \(a+iD\pm x\) and \(a+jD\pm(x+tD)\).
All row numbers below start at one unless specified.

Group the rows by residue modulo t. For a group of m rows,
draw two copies of it, one per selection. Connect first-view
rows to second-view rows exactly one jump away. The graph
splits into two paths, each with m vertices alternating between
the copies. A shared prime uses both endpoints of an edge.
No two shared primes can use the same endpoint. Conversely
a matching specifies consistent signs on every matched row,
so these bounds are sharp for the geometry.

Each path allows \(\lfloor m/2\rfloor\) disjoint edges.
The total maximum is therefore
\[
 n-\#\{\text{residue groups of odd size}\}.
\]
For odd n, keeping all n is impossible. Keeping \(n-1\) is
possible exactly when **t divides \((n-1)/2\) or \((n+1)/2\)**.
Indeed, write \(n=qt+r\) with \(0\le r<t\). There are r groups
of length \(q+1\) and \(t-r\) of length q. If q is even,
exactly one is odd when \(r=1\). If q is odd, the condition
is \(t-r=1\). Together these say \(n\equiv\pm1\bmod 2t\).
An independent augmenting-path calculation checked every jump
for every odd n from 3 through 101.

For thirteen rows, the divisors of 6 and 7 give exactly
**1, 2, 3, 6 and 7**. With t from 1 to 12 the respective
maximum overlaps are 12, 12, 12, 10, 10, 12, 12, 10, 8, 6, 4, 2.

## Which rows can change?

At a twelve-match the even paths have a unique perfect matching.
On each of the two odd paths one vertex must be left out. Its
position along the path must be first, third, fifth, and so on,
leaving even lengths on both sides. One path loses a first-view
vertex and the other loses a second-view vertex. Once those
rows are fixed, each unmatched vertex has two possible signs.
Thus an odd group of length m gives \((m+1)^2\) ordered pairs of
side choices, four for each ordered pair of unmatched rows.

| Jump | Where a replacement is possible in either view | Ordered row pairs | Possible pairs of side patterns | Observed |
| ---: | --- | ---: | ---: | ---: |
| 1 | 1, 3, 5, 7, 9, 11, 13 | 49 | 196 | 196 |
| 2 | 1, 5, 9, 13 | 16 | 64 | 64 |
| 3 | 1, 7, 13 | 9 | 36 | 36 |
| 6 | 1, 13 | 4 | 16 | 16 |
| 7 | 7 | 1 | 4 | 4 |
| **Total** | | **79** | **316** | **316** |

Every one of the 316 patterns has an actual prime example on
the grid, using the signed-distance convention above. For
a three-row move the odd group consists of 1, 4, 7, 10, 13.
The even groups are 2, 5, 8, 11 and 3, 6, 9, 12. Their unique
matchings give the four mandatory swaps. Counts for the 484
three-row path pairs are below. Rows show where the old prime
leaves, columns where the new prime enters, taking d smaller
than e.

| Leaves ↓ / enters → | Row 1 | Row 7 | Row 13 |
| --- | ---: | ---: | ---: |
| Row 1 | 57 | 58 | 51 |
| Row 7 | 54 | 48 | 47 |
| Row 13 | 61 | 52 | 56 |

If each row has only one prime side in each view, the endpoints
of an edge must agree on selecting the integer it represents.
This forces constant signs along each alternating path in the
normalized convention. Each odd path then has two choices,
leaving a hole at an endpoint. Thus only four sign pairs per
jump are compatible with exactly one prime side everywhere.

## The full grid

Both searches start with all 596 windows of thirteen centers
from 494 maximal runs ending by 536,838,145. They cover
**47,258,424,089** eligible combinations of window and distance.
A total of 119,436 give a side prime on every row, 15,314 with
exactly one on every row. There are 687,904 possible selections.
593 windows have at least one successful distance. The 1,374
pairs that can keep twelve occur in 395 windows on 325 runs.

| Jump | Difference equals tD | Sum equals tD | Distance pairs | Path pairs | Both paths forced |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 743 | 92 | 835 | 3,611 | 38 |
| 2 | 230 | 51 | 281 | 1,008 | 1 |
| 3 | 142 | 26 | 168 | 484 | 2 |
| 6 | 57 | 13 | 70 | 150 | 0 |
| 7 | 14 | 6 | 20 | 23 | 0 |
| **Total** | **1,186** | **188** | **1,374** | **5,276** | **41** |

Of the 5,276 path pairs, 37 use one whole column in each view,
nine use a whole column in one view, and 5,230 use both sides
in each view. Six of those 5,230 are forced. At 260 of the
1,374 distance pairs the rows losing and gaining a prime are
fixed. At the others the choices can change these rows, with
as many as 15 different ordered row pairs for one distance pair.

Two windows realize every possible jump. Their starts and steps
are **104,685,359 with 12,762,750** and **115,139,911 with 2,072,070**.
[Compare five moves on one line](prime_thirteen_swaps.html#jumps-1)

## How many times can the primes move?

The longest chain has six distances, with five successive
twelve-matches. Start at **77,342,297** and add **570,570**
for each new center. The six distances are 6,001,386, 6,571,956,
7,142,526, 7,713,096, 8,283,666 and 8,854,236. Two chains tie
for the record. They differ only at the final row of the last
view. Each uses eighteen distinct side primes. The **same eight**
survive every move.

| Move down one row at each step | Move up one row at each step |
| ---: | ---: |
| 71,340,911 | 86,196,533 |
| 72,482,051 | 87,337,673 |
| 73,623,191 | 88,478,813 |
| 74,764,331 | 89,619,953 |

For example, row 1 gives \(77,342,297-6,001,386=71,340,911\).
On row 6 the center has increased by \(5D\), and so has the
distance. The difference is still 71,340,911.
[Select that prime and step through the chain](prime_thirteen_swaps.html#chain-1)

Count chains up to reversal, with distinct distances, one fixed
selection at each and all subchains included. For lengths two
through six the counts are **5,276, 152, 38, 6, 2**. The longest
fully forced chain has four views, each choosing every left
prime. Its first center is 90,296,663 and its step is 9,699,690.

### Why three views cannot all keep twelve pairwise

Fix one selection at each distance. Normalize a connected set
of distances to signed distances in one residue class modulo D.
If that residue equals its negative, all allowed distances in
it exceed \(6D\) by distinctness, so all can be taken positive.
Otherwise exactly one sign per distance gives the chosen class.
All edges then use signed differences.

For each jump t, collect the first sign words allowing twelve
matches to a larger signed distance. Enumerating all 8,192 first
words gives a finite check. Shift its left bits up t places
and its right bits down t, discarding out-of-range bits. Each
occupied destination row can independently choose one incoming
prime. The number of occupied rows is exactly the achievable
overlap. Reversing the two distances and negating their signs shows that
the second-word sets are sign reversals of the first-word sets.

* A fixed word can lead to two different larger distances only
  at jumps 6 and 7. Their two common starting words are six
  left then seven right, or seven left then six right. The
  same holds with signs reversed for two smaller distances.
* A word with a neighbor on each side can use only jump 1
  in both directions. The four possibilities are constant or
  alternating signs. Thus three distances in increasing order
  cannot form a triangle. The middle would require two jumps
  of one, and the smallest would require jumps one and two.

There is no branching with a fixed selection per distance.
A chain must run by unit steps or turn back and forth with
alternating jumps of six and seven. Neither can close into a
cycle, since two steps in the latter case advance by one in
a consistent direction. A turn requires a double-prime row.
At a common start for jumps six and seven, the two endpoint
primes both land on row 7 of the six-step neighbor.
[Follow a six, seven, six chain](prime_thirteen_swaps.html#turn-1)

Two successive twelve-matches have at least eleven primes
in common across the three views. Twelve would give a triangle.
All 152 three-view chains have exactly eleven.

## Verification

The [packed scan](prime_thirteen_swaps.cpp) compares 64 even
distances at once, reading forward and backward prime bitmaps.
An odd distance fails on row 2, where both sides are even and
above two. The [scalar replay](prime_thirteen_swaps_check.cpp)
uses a separate sieve and 1,485 residue classes per 30,030.
It checks exceptions from all same-step center progressions and
all possible left endpoints equal to small wheel primes. This
recovers 195 distances outside the wheel. Both files agree
byte for byte, with SHA-256
<code>71abaf5713eb07fd5e133d984777746bf1bee924c99cc883cff5c212546cac9b</code>.

The [classification](prime_thirteen_swaps.py) also inverts the
map from side primes to distances, enumerates all selections on
pairs sharing at least twelve side values, and intersects the
actual integer sets. The two methods agree on every path pair.
FLINT checks the 39 sites for each of the 2,611 participating
window and distance combinations. The local viewer checks
the center and selected primes by trial division. Chromium
tested 23 comparisons at six widths from 320 to 1,150 pixels.

From the research directory, use fresh temporary output paths
and the [offline Python environment](gfn_fourth_partial.md#reproduction).
Keep assertions enabled.

~~~sh
clang++ -O3 -std=c++17 -Wall -Wextra -Werror prime_thirteen_swaps.cpp -o /tmp/swaps
clang++ -O3 -std=c++17 -Wall -Wextra -Werror prime_thirteen_swaps_check.cpp -o /tmp/swaps_check
nice -n 19 /tmp/swaps > /tmp/swaps.txt
nice -n 19 /tmp/swaps_check > /tmp/swaps_check.txt
cmp /tmp/swaps.txt /tmp/swaps_check.txt
nice -n 19 python -B prime_thirteen_swaps.py /tmp/swaps.txt
~~~

On one low-priority M4 thread the two sweeps used 6.85 and
20.99 CPU seconds with peak resident sizes of 68,681,728 and
35,553,280 bytes. The final classification used 1.64 CPU seconds
and 80,609,280 bytes. Compilation, earlier analyses and browser
checks were extra. These are ordinary-prime identities and
finite counts. The search used no GPU or Colab. This study
establishes no improvement to the large-prime discovery estimate.

## Protocol before the census · December 23, 2026

Drop the six-letter constraint from the [rotation study](prime_thirteen_phases.md).
For every one of the 596 thirteen-term windows in [the grid](prime_thirteen.csv)
let the centers be \(a+iD\) for \(i=0,\ldots,12\). Include each positive
distance d through \(\min(a-1,536838145-a-12D)\) with all 39 sites
\(a+iD,\ a+iD\pm d\) distinct. A path chooses exactly one side prime
on every row. Count unordered pairs of different distances on the same
window admitting paths that share twelve values. Count path pairs separately.
Also count pairs with exactly one side prime per row at both distances.
Include the original line and all overlapping center windows, reporting the
number of different maximal runs. Keep the window fixed during a move.
This is a finite census of known ordinary primes. No assumptions about
independent trials or transfer to larger candidates.

* Predict that distinct distances cannot share all thirteen chosen values,
  and that twelve requires the sum or difference of distances to be
  \(tD\) for \(t=1,2,3,6,7\). Compute the exact maximum for every t
  by disjoint row chains and independently by enumerating 8,192 first
  masks and maximizing over the second. Count which mask pairs can
  be forced by the shared site identities alone. Test whether three
  distinct distances can share twelve pairwise with one path per distance.
* Compare a packed forward/backward sieve of all distances with an
  independent scalar wheel search, including prime divisors of the
  wheel themselves and entire side progressions. Compare records and
  masks exactly. Reproduce the 159 distances on the original line, the
  40 short-crop cases and previous three-step examples. Verify every
  twelve-match by direct integer set intersection and recheck witnesses
  by separate primality tests. Distinguish whole-column translations
  from zigzags using both sides.
* Look for the longest chain of different distances sharing twelve on
  each successive move, with the same choice of path at internal vertices.
  Test both forced and optional cases. Report any cycles, dependence on
  the original window, and whether a new type of move appears there.
  Keep the existing prize estimate fixed throughout. Use a single
  low-priority M4 CPU thread at a time. No GPU or Colab.

## Follow-up after finding three pairs on the original

How many windows have only jump three, and how many have at least
three different distance pairs all at that jump? Check both window
and maximal-run counts. On the original line identify the changed
rows and check whether all three pairs can be described by the
six-letter cycle. For each longest chain count its common primes
and union, identify any common center run, and record how far the
three-way overlaps approach the pairwise limit. Check the counts
of forced zigzags and examples of alternating 6/7 jumps. Treat these
comparisons as descriptive, since the original and record lengths
were selected after looking. Derive the 12-overlap criterion for
any odd row count and check it by an independent finite recurrence.

## Which row has to change?

In the original six choices only rows 7 and 13 lost or gained
a prime. An unmatched vertex of a maximum matching must occupy
an even position along the sole odd chain, counting from zero.
For jump three this predicts rows 1, 7 and 13 as the only
possibilities, with both holes at the ends of the chain if
all sides are forced. Test the predicted missing rows, their
multiplicities and the four mandatory swaps by direct integer
intersection on artificial columns, then count every realized
ordered hole pair in the census. Report what changes if the
distance pair is fixed but the path choice varies.
