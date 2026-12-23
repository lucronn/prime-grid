# How far do the rows have to move?

**Move rows 1 and 3 left by two, and row 8 right by six.**
Start at 2,498,803 and add 30,030 per row. The thirteen resulting
primes reproduce the original [rank crossing](prime_thirteen_ranks.md)
at **2,678,983**, the 195,200th prime. This is the only way to
reproduce the crossing with total movement ten or less, allowing
every row to move and excluding the original thirteen primes.

The first fit replaces the selected primes with a list of primes
evenly spaced in rank, minimizing the largest change of rank.
The second also uses evenly spaced ranks and minimizes the largest
change of value. Each may freely choose its first rank and positive
integer step. Each must have just one optimum. Their steps must
differ and both fitted lists must agree with the chosen middle.

| Rows allowed to move | Least maximum movement | Example start | Changes by row |
| ---: | ---: | ---: | --- |
| 1 | 10,276 | 1,498,141 | 13 → +10,276 |
| 2 | 38 | 232,420,049 | 4, 6 → +38 |
| 3 | **6** | **2,498,803** | 1, 3 → −2 and 8 → +6 |
| 4 through 12 | 4 | 280,540,567 | 1, 3, 9, 11 → +4 |
| 13 | 2 | 280,540,569 | The preceding choices recentered on their midpoint |

The one-row search allows every replacement in the full grid.
The [two-row minimum](prime_thirteen_ranks.md#why-38-is-the-minimum-in-this-grid)
allowed each shift independently. The earlier three-row answer
of 26 required all moves to be equal.

### The two fits at the minimum total movement

| Row | Prime | Rank | Rank fit | Value fit in ranks |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 2,498,801 | 182,989 | 183,020 | 183,014 |
| 2 | 2,528,833 | 185,029 | 185,050 | 185,045 |
| 3 | 2,558,861 | 187,056 | 187,080 | 187,076 |
| 4 | 2,588,893 | 189,125 | 189,110 | 189,107 |
| 5 | 2,618,923 | 191,154 | 191,140 | 191,138 |
| 6 | 2,648,953 | 193,188 | 193,170 | 193,169 |
| **7** | **2,678,983** | **195,200** | **195,200** | **195,200** |
| 8 | 2,709,019 | 197,261 | 197,230 | 197,231 |
| 9 | 2,739,043 | 199,250 | 199,260 | 199,262 |
| 10 | 2,769,073 | 201,291 | 201,290 | 201,293 |
| 11 | 2,799,103 | 203,290 | 203,320 | 203,324 |
| 12 | 2,829,133 | 205,350 | 205,350 | 205,355 |
| 13 | 2,859,163 | 207,392 | 207,380 | 207,386 |

The steps are 2,030 and 2,031. The maximum errors are
31 places and 396 in value. Rows 1, 8 and 11 alone force
both answers. For the value fit, row 3 can stand in for 1.

### Why ten is minimal

At most three moves leave at least ten primes on the base
column. The scan allows shifts from −26 to +26, including
moving a prime to a different prime. The following counts
exclude the original 13-prime column. The starts column is
counted before filtering replacements.

| Base primes | Starts | Lists | Rank fit unique | Also keeps middle | Crossings |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 14,274 | 319,242 | 140,989 | 2,119 | 117 |
| 11 | 1,058 | 277,202 | 122,966 | 1,515 | 29 |
| 12 | 53 | 84,042 | 40,874 | 190 | 0 |

Of the 146 crossings over 23 starts, only one has largest move
six or less. Two more have largest move eight. For a total of
ten or less an eight would require at most two moves, already
excluded. Every eligible start above exceeds 28, so all moves
are even.

If at most twelve rows move, at least one base prime stays.
With radius at most three a start at most five fails on row 3,
where all entries from 60,058 through 60,068 are composite.
For larger starts, the fixed prime forces odd parity and
nonzero residue modulo three. All selected primes are odd,
so only offsets 0, ±2 are possible. One of the two shifts
always gives a multiple of three greater than three. Thus the
[earlier exclusion at separation two](prime_thirteen_ranks.md#why-no-narrower-strip-works)
applies. Allow all thirteen rows to move and the spread-four
solution works centered between its extremes. A radius of
one would contradict the minimum spread of four.

For total movement ten, an even base needs at least twelve
unit changes. Odd starts through twelve have at most seven
base primes. They need at least six changes, at most one of
which can land on 2, costing at least eleven. Larger odd
starts require even changes. Five changes must all have size
two and four changes must have sizes 2,2,2,2 or 2,2,2,4.
The radius-two exclusion handles all but the last. In that
case the two searches agree on **2,183** lists, ten unique
rank fits keeping the center and zero crossings.

### Replacing one prime anywhere

Of the 53 starts with twelve primes, two already contain
original primes. Of the 51 eligible, three have a missing
middle. The bounds below leave 16,009 replacement ranks.
Only 87 give a unique first optimum through the middle.
Both full successes start at 1,498,141. Replace the composite
1,858,501 on row 13 by either of the following primes.

| Replacement | Change | Rank step | Value step | Maximum places | Maximum value |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,868,777 | 10,276 | 2,153 | 2,152 | 335 | 4,626 |
| 1,869,173 | 10,672 | 2,155 | 2,154 | 345 | 4,788 |

Both pairs meet at 1,678,321, rank 126,627. In both cases
rows 1, 12 and 13 suffice to force both answers.

Index rows from −6 through 6. If the missing row j is off
center, the fitted center m is fixed. Any proposed slope b
predicts m+jb at j. Change b by ±1, shifting the intercept
to keep this prediction fixed. Whenever the new line stays
in bounds, its largest fixed-row error must strictly exceed
the proposed full error, or uniqueness fails. Both pivots
therefore bound the possible replacement rank. The C++ check
tries every legal b.

The Python search also bounds b analytically. Take an
integer slope c from m to the fixed endpoint opposite j,
rounding down. Let L be the maximum fixed-row error of this
line. Write d = |b−c|. If d exceeds 2L+12, the old error
at a fixed endpoint is at least 6d−L. Pivot one step toward
c. At any interior fixed row the new error is at most
5d+L+12, strictly smaller. Both fixed endpoints, or the
only fixed endpoint, improve since the old signed errors
there point toward the target on that move and have
magnitude greater than twelve. A missing endpoint stays
fixed. The step remains positive and the endpoints stay in
bounds. This rules out such a b.

For a missing middle, a line meeting its replacement rank y
has error at least the distance from y to the average of
the two endpoint ranks. Take a trial chord with slope rounded
down and with center rounded toward y. Its middle error is
at most that lower bound. If y is farther from the mean than
the largest fixed-row error of either rounded chord, this
other line ties or improves. This bounds the Python search.
The C++ replay instead deletes the middle at radii at least
six. At the winning radius any other feasible slope permits
a neighboring slope because feasible integer slopes form an
interval. The nearest intercept at that slope is within six
places of y since every shifted interval endpoint moves by
at most six. An alternative intercept at the same slope
permits an adjacent one. Either alternative still fits y,
contradicting uniqueness. For smaller radii the two endpoints
directly bound y.

### Verification

The [Python search](prime_thirteen_ranks_moves.py) uses
the viewer bitmap and all eligible moved row sets. The
[three-row check](prime_thirteen_ranks_moves_check.cpp) uses
all odd starts, integer convex optimization for ranks and
direct endpoint enumeration for values. The [one-row check](prime_thirteen_ranks_one_check.cpp)
uses a full slope sweep with the pivot bounds above. All
summary counts, surviving single-row rank fits and final
crossings agreed. Use the [offline environment](prime_thirteen.md#reproduction)
with one numerical thread and assertions enabled.

~~~sh
nice -n 19 c++ -std=c++17 -O3 prime_thirteen_ranks_moves_check.cpp -o /tmp/check-moves
nice -n 19 c++ -std=c++17 -O3 prime_thirteen_ranks_one_check.cpp -o /tmp/check-one
nice -n 19 /tmp/check-moves > /tmp/three.txt
nice -n 19 /tmp/check-moves four > /tmp/four.txt
nice -n 19 /tmp/check-one > /tmp/one.txt
nice -n 19 python -B prime_thirteen_ranks_moves.py /tmp/three.txt /tmp/four.txt /tmp/one.txt
~~~

The four final checks took 0.86, 0.43, 0.94 and 7.45 M4 CPU
seconds and up to 476,266,496 bytes resident. Earlier checks
and compilation add work.

## Search rules fixed before the runs

Use the [two rank fits](prime_thirteen_ranks.md) on all thirteen
rows, with all 28,191,098 primes in the grid as the reference list.
Both fits must be unique, advance by different positive numbers of
places and pass through the prime on row 7. Use no prime from the
original thirteen. The base positions are s + 30,030i for i from
0 to 12, all in 1 through 536,838,145. Require every replacement
in the same grid. Minimize the largest absolute movement from the
base positions. Count each successful list once per base start.

* Test all independent shifts through 26 on at most three rows,
  including changes to positions already prime. The common move
  of 26 provides an upper bound. Compare two enumerations, the
  number retaining the middle after the first fit and every final
  witness. Report all minimizers.
* For a single change test all 53 starts having twelve primes.
  Allow even long moves, with the replacement anywhere on the
  prime list. Use necessary bounds on a unique rank fit and test
  any survivors by both optimizers. Check with an independent
  search. If any solutions exist, check their ordering in value.
* Combine the results with the two-row search through 38 and
  the minimum spread of four. Check whether three integers of
  motion could ever suffice with more rows allowed to move.
  Check the small-prime exceptions at the edges separately.

These are finite questions prompted by earlier fits. They measure
patterns in a known prime list, with no holdout or prize-test credit.

### Additional question after the first three-row scan

The first run found a list at total movement ten (2, 2 and 6).
Minimize the sum of absolute movements across all thirteen rows,
including ties. Use the same grid, disjointness and fitting rules.
For ordinary odd starts, four changes within ten can only have
sizes 2,2,2,2 or 2,2,2,4 and five changes must all have size 2.
Use the earlier width-four result to handle moves through two,
and check the 2,2,2,4 case independently. Handle the prime 2 and
small starts separately. Check whether an even start can compete.
