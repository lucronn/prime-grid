# Which shifts reach a second prime on all thirteen rows?

**Subtract 1,223,634 on the first three rows, add it on the
next three, then repeat.** All thirteen results are prime.
Every time, the unchosen side is composite. Among all distances
keeping the 39 integers positive and distinct, this is the only
one that forces a side on every row and repeats within six rows.

[Explore the prime shifts](prime_thirteen_neighbors.html)
· [Move the columns by three rows](prime_thirteen_neighbors.html#1313724)
· [Closest unequal shifts](prime_thirteen_neighbors.html#pair)

The [follow-up on 493 other lines](prime_thirteen_phases.md)
found a second example with two forced patterns. Choose
[Six pairs swap rows](prime_thirteen_neighbors.html#12456708)
to follow the same primes between them. For rotations of LLLRRR
on a fixed line, having more than nine selected values in common
requires the distances to differ by or sum to three row steps.

With **any choice of sides**, the original line has three pairs of
distances that keep twelve selected primes. Every pair moves them
three rows. Across all 596 windows five different jumps occur.
[Trace the twelve primes](prime_thirteen_swaps.html#original-2)
· [See the full count and proof](prime_thirteen_swaps.md)

## The six-row repeat

The middle column is the [original progression](prime_thirteen.md)
starting at 14,933,623 with step 30,030. On row six, for
example, adding the distance gives 16,307,407, a prime.
Subtracting it gives 13,860,139, divisible by 19. The last
column below is the least factor on the unchosen side.

| Row | Original | Side | Other prime | Opposite factor |
| ---: | ---: | :---: | ---: | ---: |
| 1 | 14,933,623 | L | 13,709,989 | 71 |
| 2 | 14,963,653 | L | 13,740,019 | 211 |
| 3 | 14,993,683 | L | 13,770,049 | 19 |
| 4 | 15,023,713 | R | 16,247,347 | 193 |
| 5 | 15,053,743 | R | 16,277,377 | 1,051 |
| 6 | 15,083,773 | R | 16,307,407 | 19 |
| 7 | 15,113,803 | L | 13,890,169 | 79 |
| 8 | 15,143,833 | L | 13,920,199 | 23 |
| 9 | 15,173,863 | L | 13,950,229 | 103 |
| 10 | 15,203,893 | R | 16,427,527 | 181 |
| 11 | 15,233,923 | R | 16,457,557 | 23 |
| 12 | 15,263,953 | R | 16,487,587 | 67 |
| 13 | 15,293,983 | L | 14,070,349 | 29 |

**One step farther** gives 14,100,379 on the left, also prime.
The center there is 15,324,013, divisible by 19. The next
left value 14,130,409 is divisible by 47. One step before the
start, the required right value 16,127,227 is divisible by 37
and the center is divisible by 29. The side pattern alone
therefore lasts 14 rows. Taking every sixth term separately
gives six progressions of step 180,180.

| Start row | First and last prime rows at that step | Least factors just before and after |
| ---: | ---: | ---: |
| 1 | 1 through 13 | 389, 173 |
| 2 | 2 through 20 | 569, 1,759 |
| 3 | −3 through 9 | 53, 47 |
| 4 | 4 through 16 | 443, 19 |
| 5 | −7 through 17 | 619, 641 |
| 6 | 6 through 18 | 37, 127 |

## How twelve primes reappear

In the viewer, choose **Switch to 1,313,724**. The purple
numbers move three rows, six of them down on the left and six
up on the right. The change in distance is exactly
\(90{,}090=3D\). For either sign,
\[
 p_i-(d+3D)=p_{i-3}-d,\qquad p_i+(d+3D)=p_{i+3}+d.
\]
Choose three right and three left, repeating. Only the last
selected number changes membership. It goes from 14,070,349 to
16,607,707. Two other side primes, 13,619,899 and 16,577,677,
give optional choices in rows 1 and 12.

Of the 12,561 unordered pairs of successful distances, just
16 share any side prime. Across the 159 distances there are
2,386 side prime appearances and 2,185 distinct values.
The largest overlap is 16 values. It occurs for 1,337,136
with 1,367,166, for 6,626,430 with 6,656,460, and for
14,785,674 with 14,875,764. For shifts of signed size x and
y, a shared number requires \(i-j=(y-x)/D\). Direct set
intersections and aligned row masks agree for every pair.

## How rare the repeat is on this line

Take any integer d from 1 through 14,933,622. The smallest
value is then positive. Exclude the 18 distances at which
d or 2d equals kD for k from 1 to 12. These are exactly the
collisions among the 39 sites. For example, shifting by D
would reuse the original primes themselves.

**159** distances out of 14,933,604 give at least one side
prime on every row. The [closest](prime_thirteen_neighbors.html#235656)
is **235,656**. This is eight rows less 4,584 positions,
so the positive shift lands eight rows down and 4,584 to
the left on the original grid, and the negative shift does
the reverse. Rows 8 through 10 have two choices. The first
distance with exactly one choice everywhere is 1,148,220.

| Rows where both sides are prime | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Distances | 17 | 39 | 53 | 30 | 17 | 2 | 1 |

Call a word periodic with period k if rows k apart always
have the same sign wherever both are present. The end may
stop partway through a repeat. With two choices, allow
either sign. Two distances permit period three, the shortest
possible. At [8,235,504](prime_thirteen_neighbors.html#8235504)
choose RLL repeatedly. At [14,875,764](prime_thirteen_neighbors.html#14875764)
choose LRR. The first gives one double row and the second six.

| Shortest period | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| All 159 | 2 | 2 | 3 | 10 | 11 | 5 | 14 | 19 | 28 | 34 | 31 |
| Forced signs only | 0 | 0 | 0 | 1 | 1 | 0 | 0 | 1 | 2 | 8 | 4 |

The [period check](prime_thirteen_neighbors_words.py) compared
all permitted words with a second count. Intersect allowed
signs on the rows in each residue class modulo k, then multiply
the sizes of those intersections. For equal blocks of two,
the only solution is 6,562,944 with LLRR repeated. For blocks
of three the five matches are below. Alternating single signs
never works on this line under the distinctness rule.

## The original square and its missing row

At radius six, **12 of the 13 rows** have a neighboring
prime. Five of 596 windows tie for this maximum. The missing
row is number 6. Its two immediate neighbors are 15,083,759
and 15,083,797, respectively 14 below and 24 above the center.
This one row fixes the minimum radius to reach every row at
**14**. Row 5 fixes the radius for both sides at **34**.

| Requirement | Original | Better windows | Ties including original | Best | First start and step at best |
| --- | ---: | ---: | ---: | ---: | ---: |
| Smallest radius for one neighbor each | 14 | 20 | 16 | 8 | 35,496,443 and 7,657,650 |
| Smallest radius for one on each side | 34 | 12 | 5 | 24 | 503,213 and 4,504,500 |
| Smallest radius for two fixed signed shifts | 230 | 81 | 1 | 22 | 1,941,389 and 18,018,000 |
| Most rows reached at a single distance within 15,014 | 12 | 38 | 249 | 13 | 96,461 and 930,930 |

For the original line, the only minimizing pair of signed
shifts is **−230 and +94**. The first hits rows 1, 2, 4, 5,
7, 10 and 12. The second hits rows 3, 5, 6, 7, 8, 9, 11, 12
and 13. Inside radius 229 there are 83 different nonempty
row masks. No union of two contains even the eight rows
1, 2, 4, 5, 8, 10, 12 and 13. This is the only eight-row
obstruction and every seven-row subset can be covered.
The record window uses −22 and −18, both on the left.

Within a single original row, exactly two symmetric distances
come as close as twelve. At [7,566](prime_thirteen_neighbors.html#7566)
row 12 misses with least divisors 41 and 233. At
[8,814](prime_thirteen_neighbors.html#8814) row 13 misses
with least divisors 41 and 23. Across all windows 40 perfect
distances occur on 38 windows from 33 maximal runs. The
smallest is 516 at start 187,007,243 and step 26,696,670.
Left covers rows 3, 5, 6, 7, 8 and 13. Right covers rows
1, 2, 4, 8, 9, 10, 11, 12 and 13. Only three of the 40
have exactly one prime on every row. None permits blocks of
one, two or three equal signs alternating between sides.

## Screening and the six rotations

Each entry below counts distances for the given window or
window collection. The columns for 13 and 719 count distances
with a surviving site on every row after removing proper
multiples of primes up to that cutoff. The next number in
parentheses counts surviving side sites at those distances.
The coprimality column is a separate necessary condition here.

| Range | Allowed | Both coprime to D | Through 13 | Through 719 | Prime |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original within 15,014 | 15,014 | 742 | 5,017 (74,867) | 5 (80) | 0 |
| 596 windows within 15,014 | 8,938,272 | 416,741 | 2,986,766 (44,570,502) | 3,573 (58,786) | 40 (597) |
| Original through 3,003,000 | 3,002,982 | 148,488 | 1,003,488 (14,975,688) | 826 (13,330) | 18 (264) |
| Original full range | 14,933,604 | 738,461 | 4,990,294 (74,473,816) | 3,932 (63,294) | 159 (2,386) |

If one starting value \(a\pm d\) has a common prime divisor
with D, its whole column has that divisor. Barring equality
to the divisor itself, coverage requires another complete
13-prime progression at that same step. The [census](prime_thirteen_parallel.md)
puts different runs with the same step at least 400,302
apart, and the original step occurs on only one run.
Same-run shifts by a step are outside the short crop and
the distinctness rule excludes them on the original.
The only short-crop start small enough to reach a prime
divisor is 4,943 with step 60,060. Every divisor prime of
any step is at most 1,489. For that boundary and for the
full original range the replay checks each possible small
left prime and finds another row with both sides composite.

For D = 30,030, each allowed d avoids one class modulo
2 and two classes at every odd prime through 13. This leaves
\(1\cdot1\cdot3\cdot5\cdot9\cdot11=1,485\) classes.
Removing zero and pairing opposite residues gives 742
distances inside half a row. For a fixed six-letter rotation
each sign appears at least six times, making this filter
valid independently of the census.

The [distance sieve](prime_thirteen_neighbors_sieve.py)
keeps one byte for each d, one bit per rotation. At q the
required sign \(s_i=\pm1\) excludes \(d=-s_i p_i\bmod q\).
A single table lookup removes every affected rotation at once.
The implementation preserves an entry equal to q itself.

| First six signs | Through 13 | Through 43 | Through 97 | Through 719 | Distances with all required primes |
| :--- | ---: | ---: | ---: | ---: | --- |
| LLLRRR | 738,461 | 10,375 | 1,173 | 16 | 1,223,634 and 9,279,486 |
| LLRRRL | 738,461 | 5,310 | 566 | 5 | None |
| LRRRLL | 738,461 | 6,929 | 723 | 6 | None |
| RRRLLL | 738,461 | 10,324 | 1,179 | 16 | 1,313,724, 1,337,136 and 9,369,576 |
| RRLLLR | 738,461 | 5,386 | 585 | 3 | None |
| RLLLRR | 738,461 | 6,852 | 738 | 5 | None |

There is a reason the two phases starting with a complete
block do better at small primes. Modulo 17 the original
centers are \(7+8i\) starting at i = 0. The six pairs with
\(i+j=11\) sum to zero modulo 17. In LLLRRR the two rows
in each pair choose opposite signs, so they exclude the
same distance. Only seven residues are blocked, leaving ten.
Starting one or two rows later leaves six.

For q above 13, equal signs never duplicate an exclusion,
since q divides neither D nor the difference in row indices.
Opposite signs duplicate one exactly when q divides the
sum of their two centers. Factoring the 78 sums therefore
captures every prime at which the three phase pairs can
differ. Normalized products of allowed proportions give
47.00%, 23.93% and 29.07% for the pairs of rotations starting
at positions 1 and 4, 2 and 5, or 3 and 6. These proportions
describe complete residue systems. The five observed hits
share some prime values, and the pattern was selected after
looking at the data.

## Timings and replay

All three implementations gave the same five matches and
the same locations of optional second primes. Through 719
only **51** rotation and distance pairs remained, costing
245 exact tests in row order plus 65 checks of opposite
sides. Independent direct division matched all four cuts.
The dense reference sieves the full interval of odd values
and looks up the same candidates. All runs include setting
up the distance wheel and returning every match.

| Median milliseconds on one M4 thread | First CPU | First wall | Repeat CPU | Repeat wall |
| --- | ---: | ---: | ---: | ---: |
| Dense prime sieve | 56.640 | 59.124 | 49.338 | 49.418 |
| Six separate distance sieves | 48.754 | 55.480 | 42.029 | 42.080 |
| One six-bit mask | 21.939 | 22.689 | 20.305 | 20.350 |

Each process warmed all implementations and used all six
orders. Shared CPU times were 19.753–24.169 ms, separate
41.670–62.377 ms and dense 45.847–73.176 ms. The mask took
51.7–55.0% less CPU time than separate scans (2.07–2.22×)
and 58.8–61.3% less than dense (2.43–2.58×). These measurements
are for the six rotations on this progression. The large-prime
search has a different divisor structure and its cost estimate
receives no timing credit here.

Use the [offline Python environment](gfn_fourth_partial.md#reproduction)
with NumPy 2.5.5 and python-flint 0.9.0, from the research
directory. Use a scratch path for the binary and both lists.

~~~sh
python -B prime_thirteen_neighbors.py /tmp/neighbors.txt
clang++ -std=c++17 -O3 -Wall -Wextra -Werror prime_thirteen_neighbors_check.cpp -o /tmp/neighbor-check
/tmp/neighbor-check > /tmp/neighbor-replay.txt
python -B prime_thirteen_neighbors_words.py /tmp/neighbors.txt /tmp/neighbor-replay.txt
python -B prime_thirteen_neighbors_sieve.py --check /tmp/neighbors.txt
python -B prime_thirteen_neighbors_sieve.py --benchmark
~~~

The [viewer bitmap calculation](prime_thirteen_neighbors.py)
finds the smallest radius containing each possible superset
of a 13-bit row mask and joins each mask to the complement.
The [C++ replay](prime_thirteen_neighbors_check.cpp) uses
descending divisors on local strips and pairs columns by
population. Both agreed on all 1,407 records. Their final
runs used 3.28 and 1.67 CPU seconds with peak resident sizes
299,646,976 and 3,981,312 bytes. Compilation took 0.57 CPU
seconds. The word analysis used 0.62 CPU seconds and 52,772,864
bytes. The shared replay used 0.58 CPU seconds and 92,258,304
bytes. The two full benchmark processes, including interpreter
startup and warm-ups, took 1.16 and 1.07 CPU seconds and 1.30
and 1.23 wall seconds. Initial capped runs, pilots and browser
checks were extra. Chromium reproduced all 159 pairs of masks
by direct trial division and passed the preset, overlap, factor
and layout checks from 320 to 1,260 pixels. No GPU or Colab.

## Protocol before measuring the gaps · December 23, 2026

Keep the [494 maximal prime runs](prime_thirteen.csv), each
13-term window exactly once. In the original
[35-prime square](prime_thirteen.md) row six has no other
prime in the picture. For each window let \(p_i=a+iD\) for
\(0\le i<13\). Mark a row at signed shift x if \(x\ne0\)
and \(p_i+x\) is prime. Use complete symmetric crops inside
1 through 536,838,145, up to radius 15,014, so each shift stays
inside the original row. Only 2 can be an even prime. Include
it if encountered.

* For each row find both immediate prime neighbors. Rank the
  saved line on the radius needed for one neighbor per row,
  and for one on each side per row. Also rank by how many
  rows have a neighbor within six. Count all ties and give
  the earliest leaders by start and step.
* Limit the drawing to **two vertical bands**. First allow
  two arbitrary signed shifts. Find the smallest maximum
  absolute shift to reach every row, and every minimizing pair
  on the saved line. Then insist the shifts are opposite
  signs of the same distance d. Count every perfect coverage,
  the smallest d, the maximum number of rows reached on each
  window and the signs on the record cases. Count distinct
  maximal runs represented. Check overlaps in the two columns.
* For the original line also allow arithmetic shifts through
  3,003,000, across row boundaries. Require all 39 positions to
  be distinct. Find the first perfect distance if any and count
  all successes. If the first perfect distance is outside the
  original row, show where its two columns fall when rewrapped.
* Measure how much the condition that both offsets avoid divisors
  of D reduces the number of trials. Account for small primes
  and the possibility of an entire parallel prime column. Compare
  the number of full coverage candidates passing division through
  13 and through 719 with the actual number. Count surviving cells
  if a second prime in every row is required. These are descriptive
  counts on known data. Preserve the prize holdouts.

Use the original bitmap and an independent computation of prime
values and of the cover minima. Recheck all reported examples
by direct division. Use one low-priority thread, with tens of
CPU seconds per independent run and no GPU or Colab.

## Follow-up after the first 18 symmetric hits

At distance 1,223,634 the left and right masks are 4,551
and 3,640. They form blocks of three, left left left then
right right right. Each row has exactly one side prime.
For every perfect hit in both scans, enumerate all possible
words by resolving the overlaps either way. Count the shortest
periods, meaning agreement wherever both indices exist. Test
the stricter case with exactly one possible side on every row.
For the three-row pattern itself check both phases of the sign,
all translations of the six-letter word, and the same phase
extended beyond the endpoints. Determine whether either a
side break or a center break stops each extension. Include
divisibility witnesses. Test for any shorter equal-block
patterns, including alternating signs.

As a check on the small-distance part, compare the two 12-row
symmetric hits. Find the failing rows and divisors. For every
window with signed radius 22 or less, verify all minimizing
pairs directly. For the saved line give an explicit short
certificate for the signed minimum and recheck the near gaps.
Use direct enumeration for the period test and a second count
from the constrained signs in each residue class.

## Completing the positive range for the saved line

Remove the provisional upper limit of 3,003,000 on this line.
For every d up to 14,933,622 the two outside columns are
positive. The same 39-distinct rule applies. Check all of
them, including when the bottom or top values are small
primes themselves. Count all perfect and exact-one cases,
the same period and block tests, and the cases attaining
the shortest period. Check each such witness directly, and
give independent total counts using the second strip sieve.
Count square-free or other arithmetic features only if
needed to explain a result. This scan is exhaustive for the
original 13 entries when both offsets must stay positive.

## Repeated numbers in the striped pattern

The next distance with three left and three right is 90,090
farther out, exactly three row steps. Check how many of the
159 distances share any *actual side prime*. Count common
values across each pair, including both values in a row if
both are prime. Compare against shifting row masks by the
difference or sum of the two distances divided by 30,030.
Find all pairs attaining the maximum. For the 1,223,634 and
1,313,724 pair distinguish the primes on the repeating path
from any additional prime on a double row. Also record the
first missing term above and below each of the six progressions
forming the 3-left, 3-right path at distance 1,223,634.

## Searching for the six phases directly

Having seen the three-row pattern, fix the six rotations of
LLLRRR before this replay. Work on the 14,933,604 allowed
distances for the original centers. Instead of classifying a
grid, sieve d itself. The sign at i is fixed, so one prime q
blocks d equal to the signed negative of the center modulo q.
Preserve the case where the value is q itself. Count survivors
at 13, 43, 97 and 719. Charge final exact prime tests with
early exit in row order, include the cost of testing unchosen
sides at hits, and compare the list against the earlier census.
Check the survivors at each cutoff using direct division of the
shifted integers on all survivors of the preceding small wheel.
Report a full-run timing separately from replay. These phases
were chosen after the discovery. This measures enumeration,
without an out-of-sample enrichment claim.

## Matched comparison and a counting explanation

The phases starting with three equal signs supplied 32 of
51 survivors through 719 and all five hits. For each prime
compare the number of different blocked residues across
phases, including coincidences between opposite signs at
divisors of sums of centers. Compute exact relative products
across all relevant primes, then compare with the 43, 97
and 719 counts. This is an explanation after observing the
outcomes. Use local proportions on complete residue systems.

Compare against a conventional odd-only Eratosthenes sieve
of the full interval of reachable values and vector lookups
on the same distance wheel, filtering the thirteen rows
successively. Include constructing the sieve, obtaining the
wheel and checking alternate sides on hits. Require identical
answers. Alternate order for six pairs on one low-priority
thread, with one untimed warm-up pair. Report median CPU
and wall time. Scope the ratio to these two implementations
of this ordinary-prime search.

## Sharing every residue check across the six rotations

The separate-phase search had a 41.039 ms median CPU time,
versus 46.710 ms on the dense baseline. Try replacing six
independent candidate lists by one byte per distance. Give
each of the six rotations one bit. For each prime q, index
a table of masks by d mod q. Keep the distance if any bit
remains, compacting after 23, 31, 43, 61, 97, 167, 331 and
719. Recheck all surviving (rotation, distance) pairs against
the separate passes at each of 13, 43, 97 and 719. Verify
the same exact tests and answers without assuming a unique
rotation. Use all six orders of the three methods once each,
after warming each once. Charge wheel preparation, table
construction and exact tests. Report timing as a new comparison.
Avoid choosing a winner across several compaction schedules.

## Repeat before reporting

In the first paired run the shared mask took 21.939 ms of
CPU time at the median, versus 48.754 ms for separate scans
and 56.640 ms with a dense sieve. Repeat the six orders in
a new process on the same host with the same implementations.
Report both sets of medians, the range and the script costs.
Keep the matched comparison local to this six-rotation task.
