# What a line of thirteen primes predicts

**The spacing rule repeats every 6,678,671 multipliers.**
With five neighbors kept, the largest overlap allowed by
divisibility is always 0, 27, 54 or 169 cells. Each neighbor
is necessary at every step that forces disjointness.
[Explore the spacing map](prime_thirteen_repeats.html#spacing)
· [Proof](prime_thirteen_steps.md)

**Does that predict a prize prime?** An early divisibility check
ruled out 451 of 1,584 prize-sized Mersenne candidates from the
lines. After the first exclusion, 1,133 passed the extended
screen versus 1,143 nearby controls. On fresh small generalized
Fermat numbers the neighboring rows picked 3,504 primes against
3,503.85 expected by chance.
[Mersenne comparison](prime_thirteen_predict.md#matched-screen-results)
· [Replication and limits](prime_thirteen_survival.md)

**Five neighbors keep two copies of the square apart.** Keep
the center line, its first prime’s smaller twin and the four
primes forming an L beside rows 7–9. Two distinct copies can
never share even a blank cell, including after flips.
[Remove one of the five primes](prime_thirteen_repeats.html)
· [The proof and the three qualifying windows](prime_thirteen_repeats.md)

**There are 13 ways to cover the 13 center primes** by
shifting the two triplets in column +4. Both shortest
covers use three shifts. In one, three pairs meet on
row 8. In the other, they meet on row 6.
[Overlay the six shifts](prime_thirteen_triplets.html#alignments)
· [Proof and comparison of all 15 patterns](prime_thirteen_boxes.md)

**The six diagonal pairs occur 58 times through 2³⁷ starts.**
Only the original has thirteen prime centers. Two copies share
four pairs and give sixteen different primes.
[Compare all 58](prime_thirteen_triplets.html)
· [Why the gaps matter](prime_thirteen_triplets.md)

The original square has **7 pairs two apart, 13 six apart
and 19 one row apart**. This combination occurs once in
17,179,508,812 placements at step 30,030. A group of three
diagonal pairs also repeats exactly 150,150 higher.
[See the diagonals](prime_thirteen_order.html)
· [Extended search and row order](prime_thirteen_order.md)

[Interactive comparison](prime_thirteen_equal_gaps.html)
· [Gap equations and density checks](prime_thirteen_equal_gaps.md)

## Plan fixed before the full census · December 22, 2026

Use the saved line \(14,933,623+30,030i\) as the motivating
example. The [previous result](prime_line_13.md) established its
minimum spacing. Explore three independent consequences.

1. Scan every positive step ending within 1 through 536,838,145.
   Count 13-term windows, maximal runs, shared grid positions and
   visibility at width 32,767. Check the start 13 separately.
   Match the earlier viewer's prime bitmap digest and its 58
   straight windows, using each integer once. Require a second
   search and direct checks of all reported lines. Record the
   earliest end for every length at least 13. Compare the saved
   line's 31-pixel-wide neighborhood with every eligible column.
   This part is descriptive.
2. For regular steps \(30,030m\), weight each step by its available
   starts with the log-density adjustment for all 13 terms.
   Compare this with multiplying by \((p-1)/(p-13)\) once for
   each distinct prime \(p>13\) dividing m. The predicted relative
   factors at 17, 19 and 23 are 4, 3 and 2.2. Score by summed
   log probability per observed window after normalizing across
   steps. Count overlapping windows throughout. Compare counts
   for each of the three factors, their intersections and the
   highest scoring tenth of steps. Break ties by smaller step.
   Use two disjoint higher intervals each the length of the
   original grid, starting at 536,838,146 and 1,073,676,291.
   Require a better log score and higher hit count in the top
   tenth in each new interval to favor this spacing rule.
3. Hide the middle term and require primes in all twelve other
   positions. Use the same steps and intervals. Compare the
   distinct middle terms with ordinary numbers in the same
   interval, column modulo 30,030 and block of 512 grid rows.
   Include all eligible controls in those cells except selected
   centers and their twelve observed neighbors. Test the raw
   column and then the column screened through 719. Compare
   after matching by the number of selected centers in each
   cell. Report selection costs, counts, missed primes and a
   reference random-sampling deviation. The center can occur
   on overlapping lines. Use a single observation per center
   and check all centers and neighbors independently. The
   primary test for a useful next-prime signal is a positive
   excess above three reference deviations after the screen
   in both higher intervals. Any significance calculation
   remains conditional on an exchangeable-label model.

## Plan for the prize grid

Count complete 13-base lines at the already observed 32-, 40-,
41- and 42-bit cuts. Use the [fixed-product proof](prime_line_13.md#all-13-term-lines-of-bases-in-the-selected-grid)
and the archived masks, checking their digests. Deduplicate
overlapping lines, number of distinct products and total bases
covered. Compare the previously observed 41-to-42 losses on
members of complete 41-bit lines with controls matched on d.
Check whether even perfect setup reuse across remaining lines
would substantially change the existing 95,750.485438 T4-year
estimate. Keep historical allowances, measured setup and
per-candidate work explicit. Preserve the reserved 43-bit
outcomes and five-set label panels. Use one low-priority CPU
thread offline with no Colab allocation.

### Extra prediction before the two higher panels

On the original grid, 596 out of 3,331 hidden centers were
prime. Only 971 centers passed the 719 screen. For primes
\(13<p\le719\) with \(p\nmid m\), the twelve surrounding
positions exclude 12 distinct residues, leaving one bad
middle residue in \(p-12\). For \(p\mid m\) every position
has the same residue and the neighbors already exclude zero.
For the two higher panels, compute the conditional local
survival product over these primes for each line. Sum the
predictions of how many centers should pass the 719 cut.
Compare with ordinary matched control survival. This adds
a test of the explanation for the deficit. The scoring
criteria above still apply.

### Extension fixed before looking beyond the grid at width 30,030

Can a fourteenth prime occur at the very same width? Search for
the first at step 30,030 with a final term at most two trillion.
Try batches of 64 equally spaced starts using small divisor masks,
then prove surviving terms with FLINT. If successful, require
agreement from different wheel factors and a separate primality
test, including all earlier starts. Check both neighbors and every
member by trial division. Check the 13-term starts at the same
spacing through the first 14-term run if the effort is comparable.
The bound is specific to the finite search. The prior ceiling of
16 at this step is a mathematical upper bound.

The first two 14-term runs both appeared below one trillion.
Make a further bounded search for fifteen at the same step with
a last term through 20 trillion. Verify any reported hits and
use an alternative wheel for a second check through the first
hit or the limit. Do not extrapolate a first sixteen-term
position from a finite count.

## Where the saved line ranks

**The square centered on the saved line has 35 primes, the
highest count among 596 windows.** The first column entry is
14,933,623. The other twelve are exactly 30,030 apart. Put
the six consecutive integers on each side of each of these
thirteen primes into the same row. The resulting square has
13 center primes and 22 neighboring primes. The second place
square has 32. The census covers all increasing 13-term prime
progressions ending by 536,838,145, including windows inside
longer runs.

If the numbers are hidden and shuffled, the first three primes
or the last three can independently recover the order up to
reversal from their square relationships with the other ten.
Only 16 of the 596 windows work from both ends.
[Shuffle the line and slide through a 16-prime example](prime_thirteen_residues.html)
· [The four-test rule and its proof](prime_thirteen_residues.md)

The middle thirteen of a 15-prime line starting at 99,197,234,713
reproduce all 156 square answers. Slide left or right by one
prime to get the two closest alternative orders. Each changes
exactly ten answers. Four wrong answers still allow recovery.
[Slide the window and compare two 14-prime lines](prime_thirteen_distance.html)
· [Order distances and the prime-gap formula](prime_thirteen_distance.md)

The 87 positive square answers alone locate the original
line among all positive starts at step 30,030 on this grid.
The first repeat starts at **2,962,129,213,783**. Its ninth
entry is composite. A later line even reproduces every
product answer with two composite entries.
[Inspect the rows](prime_thirteen_copies.html)
· [Full census and shortest overlap proof](prime_thirteen_copies.md)

**Exactly 18 positive square comparisons locate the line.**
Restrict the clues to four columns and the only working columns
are 7, 9, 11 and 12. If each selection includes both a row
and its column, the only working triple is 2, 5 and 12.
On those crosshairs, 21 different lists of 22 cells exclude
every rival until the line starting at 938,027,047.
The best 18 alone reach **935,483,407**. That rival starts
with seven primes and has ten in total.
[Compare the two rivals](https://lucronn.github.io/prime-grid/milestones/#square-clues)
· [All twelve winning lists](prime_thirteen_reach.md)
[Hide one clue to reveal a rival](prime_thirteen_clues.html)
· [Why every set of 17 fails](prime_thirteen_clues.md)

![The leading 13 by 13 squares](prime_thirteen.png)

Widening the search to six mirror pairs per row gives **169 distinct
primes** with the original thirteen down the middle. At the minimum
radius of 7,020 under the changing-gap rule, all 28 row, column and
long diagonal averages are prime in 123,283 different tables.
[Explore the tables](prime_thirteen_bows.html)
· [See the two fixed averages and the proof](prime_thirteen_bows.md)

The [neighborhood calculation](prime_thirteen_pixels.py) used
FLINT and GMP, then recomputed all 100,724 cells in the
596 squares by trial division. This local comparison was
chosen after inspecting the saved residue. The lead depends
on width, as shown by varying the number of adjacent columns
symmetrically while keeping the same thirteen rows.

| Columns | Primes on the saved block | Higher counts | Ties including the saved block | Best |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 18 | 49 | 48 | 22 |
| 9 | 25 | 1 | 3 | 26 |
| 13 | 35 | 0 | 1 | 35 |
| 17 | 35 | 0 | 1 | 35 |
| 21 | 35 | 3 | 2 | 41 |
| 25 | 35 | 32 | 19 | 43 |

### Why five columns stand out

Each center value p is odd, \(p+2\) is divisible by
\(105=3\cdot5\cdot7\), and \(p+10\) is divisible by
\(143=11\cdot13\). This specifies exactly \(p\equiv8713\)
modulo 30,030. Consequently just **five offsets** from −13
through +17 can avoid all six small primes.

| Offset | −6 | −2 | 0 | +4 | +6 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Prime pixels | 5 | 5 | 13 | 7 | 5 |

Even the central 13-column crop has all five. It attains
the maximum possible number of eligible columns for this
width. Of the seven odd positions two or three must be
multiples of three. Twelve rows have at least one other
prime within six. The single exception has center 15,083,773.
The first and eighth rows each contain four primes.

That sixth row has its closest neighbor 14 places to the left.
Two fixed columns at −230 and +94 reach all thirteen rows.
At a larger distance, **1,223,634**, exactly one side is prime
on every row. It switches after each group of three rows.
[Trace the switching pattern](prime_thirteen_neighbors.html)
· [Check all 159 distances](prime_thirteen_neighbors.md)

Selecting six more widely spaced column pairs gives
[two mirrored paths](prime_thirteen_queens.md) whose
row-by-row midpoints recover all thirteen originals.
Below radius 15,015 exactly one of 23,868 pairs has equal
squared sums. At radius 20,436 the first pair agrees
through cubes. [Inspect the rows and their true gaps](prime_thirteen_queens.html)

Of 5,760 coprime column classes, 96 admit all five offsets
and 14 have exactly this pattern over the 31 columns.
Only one other window in the census has that exact pattern,
starting at 281,676,253 with step 5,105,100. Its −6 column
vanishes because every entry there is divisible by 17.
That window has just eight side primes. Two coincide with
the saved pattern, in the first row at +6 and fourth at +4.

For an aligned overlay, pair equal row indices and equal
integer offsets, without reversal. The centers always
supply 13 matches. Three of the 595 other windows reach
the best additional count of nine, for 22 matches each.

| Starting prime | Step |
| ---: | ---: |
| 143,501,719 | 32,011,980 |
| 223,766,299 | 19,399,380 |
| 249,451,063 | 15,585,570 |

## What the original width hides

The [list of 494 maximal runs](prime_thirteen.csv) has 6,524
distinct prime members. No two maximal runs share a prime in
this interval. They account for 596 thirteen-term windows
when each length n contributes \(n-12\). Only 58 of the 596
windows fit straight on the original 32,767-wide half-grid.
Rewrapping with a row width equal to the step reveals the
others.

Beyond this interval, the eighth prime on the saved line starts
two other progressions of lengths 14 and 13. The [two nearest
spacings](prime_thirteen_radial.md) select that prime uniquely
by divisibility by 17. [See the overlay](prime_thirteen_junction.png).

| Terms | Maximal runs | Earliest start by final term | Step of that example | Earliest final term | Smallest step seen |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 13 | 413 | 4,943 | 60,060 | 725,663 | 30,030 |
| 14 | 64 | 31,385,539 | 420,420 | 36,850,999 | 420,420 |
| 15 | 13 | 115,453,391 | 4,144,140 | 173,471,351 | 510,510 |
| 16 | 4 | 53,297,929 | 9,699,690 | 198,793,279 | 9,699,690 |

The [census](prime_thirteen.py) sieved segments of odd
numbers, kept 5,760 bits in each 30,030-wide row and matched
the original viewer's SHA-256 digest. For starts above 13
the [step argument](prime_line_13.md#the-minimum-jumps-by-a-factor-of-13)
leaves exactly 1,489 positive step multiples to check. Testing
the exceptional start 13 directly at every multiple of 2,310
added zero. The two [bit scans](prime_thirteen.cpp) share
the verified bitmap. One intersects the six positions on
either side before revealing the middle. The other works
backwards and intersects three interleaved progressions.
Every complete window agreed and direct FLINT checks covered
every candidate line with twelve prime neighbors.

## The first fourteen at the same step

With step fixed at 30,030, only five starts give a full
13-term line before the first 14-term line begins. They are
14,933,623, 2,085,471,361, 132,420,258,931, 185,041,386,139
and 682,539,280,751. The first two 14-term lines are the only
ones ending by two trillion.

| First prime | Fourteenth prime | Factor just before | Factor just after |
| ---: | ---: | ---: | ---: |
| **834,172,298,383** | **834,172,688,773** | 1,201 | 17 |
| 856,378,247,603 | 856,378,637,993 | 17 | 577 |

The [extension search](prime_thirteen_extend.py) tested
14-term starts by a [residue sieve](prime_thirteen_extend.cpp)
with period 497,668,710. For each surviving residue it
tested 64 successive periods in one word. For each further
prime through 719 the corresponding mask removes precisely
the starts with a multiple in any of the fourteen positions.
It handled small prime starts separately. Of 269,969 larger
starts reaching FLINT, two passed. Direct division through
each square root confirmed all terms and the adjoining
divisors.

A second pass with period 628,716,270 and GMP tested 13-term
starts through the first 14-term endpoint. It found seven
starts, with exactly one pair separated by 30,030, beginning
at 834,172,298,383 and 834,172,328,413. The two checks share
the bit-mask code and use different periods, term counts
and primality routines.

At this same step **no 15-term progression ends by
20,000,000,000,000**. Two choices of period each left 557,024
larger starts and both checks eliminated every one. Existence
beyond the cut remains open in this study. Since 17 does
not divide 30,030, the proven ceiling at this step is 16.

## Which spacings deserve a scan?

For \(d=30,030m\), a prime \(p>13\) dividing m excludes
one starting residue. A prime \(p>13\) missing from m
excludes thirteen distinct residues. The relative local
weight is \((p-1)/(p-13)\), independent of the power of
p dividing m. Thus a step divisible by 17 and 19 receives
\(4\cdot3=12\) times the local weight of a step with neither,
other factors held fixed. The top-ranked step on all three
intervals is **9,699,690**. On the original grid it has the
largest observed count, eight windows.

The score uses the Hardy–Littlewood prime-tuple heuristic.
For an interval \([L,H]\), normalize over m after multiplying
these factors by
\[
 E_m=\int_{\max(17,L)}^{H-12d}
           \frac{dx}{\prod_{j=0}^{12}\log(x+jd)}.
\]
The baseline uses only \(E_m\). Increasing Gauss–Legendre
quadrature from 48 to 80 nodes after \(t=\log x\) agreed
to relative tolerance \(10^{-11}\). Another calculation
reproduced the predicted shares. The three disjoint panels
are the intervals 1–536,838,145, 536,838,146–1,073,676,290
and 1,073,676,291–1,610,514,435. Each window stays within
one panel.

| Panel | Windows | Exposure top 148 | Weighted top 148 | Predicted weighted count | Mean log score, exposure | Mean log score, weighted |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original | 596 | 125 | 189 | 196.09 | −7.100849 | −6.942052 |
| Higher A | 253 | 33 | 80 | 81.53 | −7.150511 | −6.984121 |
| Higher B | 146 | 24 | 50 | 47.03 | −7.071675 | −6.849797 |

The weighted ranking passed both checks in each higher
interval. The top 148 of 1,489 steps found **130 of 399**
higher windows, compared with **57 of 399** at the same step
count by exposure. This is 2.28 times the window yield per
selected step. The weighted shortlist misses 269 windows.
Time per step depends on its length and implementation.
All steps were scanned to validate this comparison.

| Divides m | Original, observed / expected | Higher A | Higher B |
| --- | ---: | ---: | ---: |
| 17 | 102 / 108.03 | 47 / 46.33 | 33 / 26.74 |
| 19 | 86 / 75.33 | 27 / 32.38 | 23 / 18.69 |
| 23 | 42 / 46.15 | 25 / 19.89 | 6 / 11.48 |
| 17 × 19 | 11 / 11.05 | 3 / 4.94 | 7 / 2.85 |
| 17 × 23 | 2 / 6.25 | 3 / 2.82 | 0 / 1.63 |
| 19 × 23 | 4 / 4.07 | 0 / 1.84 | 0 / 1.06 |

## Can twelve primes predict the hidden middle?

In the two higher panels together, **399 of 2,412** hidden
centers were prime (16.54%), versus 25.08% expected from
matched columns. After screening through 719 the same
399 primes remained among 695 centers (57.41%), versus
56.86% expected. The small post-screen difference changed
sign between the two higher panels.

| Panel | Cut | Prime centers / candidates | Screened control primes / draws | Matched expectation | Difference in reference SD |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 13 | 596 / 3,331 | 454,894 / 1,666,802 | 909.07 | −12.17 |
| Original | 719 | 596 / 971 | 130,508 / 212,555 | 596.53 | −0.03 |
| Higher A | 13 | 253 / 1,423 | 182,517 / 719,421 | 360.99 | −6.57 |
| Higher A | 719 | 253 / 419 | 53,420 / 92,709 | 241.38 | +1.15 |
| Higher B | 13 | 146 / 989 | 123,069 / 498,904 | 243.95 | −7.22 |
| Higher B | 719 | 146 / 276 | 33,439 / 60,025 | 153.81 | −0.94 |

There is a reason the unscreened rate falls. Take step
30,030. Modulo 17, the six neighbors on each side account
for 12 different forbidden center residues. Among the five
remaining possibilities one makes the center divisible by
17. Its fraction under uniform sampling is **one in five**
instead of the ordinary one in seventeen. Multiplying
\((p-13)/(p-12)\) for all non-step primes between 17 and 719
predicts 431.47 and 299.49 survivors in the higher panels,
versus the observed 419 and 276. The ordinary column model
predicted 629.56 and 437.55.

The control expectation sums the number of targets in each
matched cell times its control prime fraction. The deviation
uses finite-population label shuffles within cells. Shared
neighbors can induce dependence across cells. These are
reference scales. Neither higher panel reached the required
positive three-deviation excess. Selecting only these centers
would miss nearly every ordinary prime in the interval.

## Actual prize grid after published cuts

The [base replay](prime_thirteen_bases.py) intersected the
field ranks for the 18 possible multiplier sequences in
the unscreened geometry, matching 57,288 windows and 451,380
distinct bases. It then applied the published masks. All
counts refer to bases, each representing one target candidate.

| Divisors screened | Active | 13-term windows | Distinct bases in windows | Distinct products | Maximal runs |
| --- | ---: | ---: | ---: | ---: | ---: |
| 32 bits | 4,701,323 | 3,717 | 33,225 | 2,381 | 2,459 |
| 40 bits | 3,785,596 | 210 | 2,046 | 153 | 153 |
| 41 bits | 3,692,511 | 141 | 1,425 | 107 | 107 |
| 42 bits | 3,603,715 | 112 | 1,156 | 87 | 87 |

Among 1,425 members at 41 bits, the next cut eliminated 25
versus 34.12 expected when matching on multiplier. This is a
retrospective difference of −1.58 reference deviations.
Surviving a cut supplies no proof that a target is prime.

On one complete 42-bit line the [field scales and carry matrix](gfn_discovery_parity_check.py)
and [witness](gfn_discovery_parity_schedule.py) agreed across
all 13 positions. The [carry parameters](gfn_discovery_parity_kernel.py)
differed at every position for both multipliers. The
[screen](gfn_discovery_grid_t4.md#device-computation-and-checks)
already shares small products across the entire candidate
grid. Under the [published root setup price](gfn_discovery_height_blocks.py)
of 160.119797 ms, even perfect reuse within each of these
87 products over all 1,156 primaries saves at most **171.17
T4-seconds** of this charge, before further eliminations.
Even crediting the entire separate [3,600-second preparation
allowance](gfn_wave_bisect_overlap.md) for all 1,069 reusable
starts would save only 0.1221 T4-years. That stress case
includes work specific to individual candidates. Neither
calculation discounts the modular powers or retries.

Keep **95,750.485438 modeled T4-years** at 50.008899%
conditional delivery. No measured gain on the prize search.
The ordinary line ranking has a measurable advantage for
finding examples to display.

## Reproduction

Use the [offline Python environment](gfn_discovery_prefix42.md#reproduction)
with clang++ and the existing GMP headers. Add matplotlib 3.11.2
for the image. Run each command separately.

~~~sh
python -B prime_thirteen.py --export prime_thirteen.csv
python -B prime_thirteen_pixels.py --plot
python -B prime_thirteen_extend.py
python -B prime_thirteen_extend.py --fifteen
python -B prime_thirteen_bases.py
~~~

The final single-thread M4 runs used 22.47, 1.84, 5.68, 21.27
and 10.84 CPU seconds respectively, with peak resident memory
306,151,424 bytes. The first total includes 8.63 CPU seconds
for the hidden-center scans, 7.26 for the separate complete
searches and 2.68 for the controls. Development runs and
interface checks are additional. Zero GPU or Colab use.
The original 43-bit outcomes and reserved five-set labels
stayed sealed.
