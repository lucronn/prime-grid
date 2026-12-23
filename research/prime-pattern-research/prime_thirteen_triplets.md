# Does the six-pair pattern repeat away from the 13 primes?

**The pattern around the 13 primes appeared 58 times in
137,438,953,472 starts.** Only the original had thirteen
prime centers. Two of the other copies share four pairs.
Together they form a set of **16 primes** at the only
location with eight of nine pairs in the entire scan.

[Explore all 58 copies](prime_thirteen_triplets.html)
· [The first repeat](prime_thirteen_triplets.html#repeat)
· [The two overlapping copies](prime_thirteen_triplets.html#overlap)

The same six fixed primes in the original square admit
**six shifts** onto the center. Exactly thirteen subsets
of shifts cover the whole line.
[Overlay the shifts](prime_thirteen_triplets.html#alignments)
· [Why the number thirteen comes back](prime_thirteen_boxes.md)

## What repeated

Start at **14,963,657** on row 2, four columns right of
the center in the [original square](prime_thirteen_order.md).
Moving down adds D = 30,030. Moving four rows down and
four columns left adds H = 120,116. Both ends are prime
on rows 2, 3, 4 and again on rows 7, 8, 9.

For the calculation, number rows relative to the first
of these starts, n. Write S for the six rows {0,1,2,5,6,7}.
Require all twelve numbers n + rD and n + rD + H for r in S
to be prime. Call n + rD a side entry and n − 4 + rD a
center. Each pair ends at the center four rows later.

The **first repeat starts at 226,357,073**. Its six endpoints
are the only prime centers in the original alignment.
Of the 57 repeats, the best have ten prime centers. They
start at 15,741,321,527 and 75,762,119,747. No start has
eleven or twelve prime centers in this alignment.

| Prime centers | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Rows −1 through 11, original alignment | 18 | 23 | 12 | 2 | 2 | 0 | 0 | **1** |
| Rows 0 through 12 | 20 | 17 | 14 | 6 | 0 | 0 | 1 | 0 |

These are the only two 13-row placements containing the
six pairs. The twelve in the second alignment come from
shifting the original square. Among the 58 starts, both
middle side entries are composite 37 times. Just the
first is prime nine times, just the second eight times
and both are prime four times. This last case is impossible
with a full center line, as shown below.

## Six pairs become eight

The copies starting at 5,141,592,503 and 5,141,622,533
start one row apart. The second adds rows 3 and 8 to S.
Rows 1, 2, 6 and 7 belong to both. No other two copies in
the range begin kD apart for k = 1 through 7.

| Relative row | Side prime | Center prime four rows later |
| ---: | ---: | ---: |
| 0 | 5,141,592,503 | 5,141,712,619 |
| 1 | 5,141,622,533 | 5,141,742,649 |
| 2 | 5,141,652,563 | 5,141,772,679 |
| 3 | 5,141,682,593 | 5,141,802,709 |
| 4 | 107 × 48,053,389 | 157 × 32,750,527 |
| 5 | 5,141,742,653 | 5,141,862,769 |
| 6 | 5,141,772,683 | 5,141,892,799 |
| 7 | 5,141,802,713 | 5,141,922,829 |
| 8 | 5,141,832,743 | 5,141,952,859 |

Independently choosing whether to add each of **30,030,
60,060, 150,150 and 120,116** to 5,141,592,503 produces
all sixteen distinct primes. Reversing the four choices
pairs each prime with another summing to **10,283,545,362**.
The first three choices select exactly rows 0–3 or 5–8.
The last choice switches columns.

No other start through 2³⁷ has eight prime pairs among
nine consecutive rows, even allowing the missing row to be
anywhere. Exactly 57 have seven of nine, none have all nine.
Every window with seven or more must already have six in
its first eight rows, so testing one further pair at each
of the 1,094 retained starts covers the full range,
including its upper boundary. The longest completely
unbroken run of pairs is six. Forty such runs start in range.

## Why the two triplets rank first

Of the 28 ways to pick six out of eight rows, the two
triplets have both the largest local weight and the largest
observed count. Their 58 occurrences beat 54 for the runner-up,
which omits rows 2 and 6. Each of 1,081 windows with exactly
six hits contributes once, and each of thirteen windows with
seven hits contributes seven times, giving 1,172 occurrences.
There are no windows with eight of eight. Earlier first
occurrences are possible for other patterns. The first six
pairs at any positions start at 136,991.

**17 explains the largest part of the advantage.** D is 8
modulo 17, and H = −5D modulo 17. The end of each pair
in the second triplet therefore has the same remainder
as the start of the corresponding pair in the first.
That makes three duplicates among the twelve remainders,
so nine distinct remainders are forbidden and eight
possible starts remain. The only pairs of row indices five
apart are (0,5), (1,6) and (2,7). To get all three duplicates
requires exactly the original six rows. Fifteen other choices
leave seven starts, and twelve leave six.

For each prime p and a set of twelve offsets A, the number
of starting residues avoiding divisibility by p is
p − |A mod p|. The Chinese remainder theorem multiplies these
counts. If p divides no difference between any two potential
offsets then every six-row choice excludes exactly twelve
residues. Such factors cancel. Thus a **finite** computation
gives the exact ratio of local weights, also the ratio of
the Hardy–Littlewood singular series for the two tuples.
Using these weights to predict counts of primes is heuristic.
They count residue classes exactly.

The original's weight is 1.24280 times the mean over all
28 patterns. Removing 17 makes it 1.02547 times the mean
and drops it to ninth. Considering only the fifteen patterns
spanning all eight rows gives 1.19076 times the mean with
17 and 0.99901 without it.

| Set | Interval for n | Matches | Triplets | Log gain | Gain omitting 17 |
| --- | --- | ---: | ---: | ---: | ---: |
| All 28 | (2³², 2³⁶] | 609 | 27 | +0.006539 | +0.000918 |
| All 28 | (2³⁶, 2³⁷] | 350 | 20 | +0.001102 | −0.001784 |
| Full span | (2³², 2³⁶] | 325 | 27 | +0.008150 | +0.000061 |
| Full span | (2³⁶, 2³⁷] | 185 | 20 | +0.003590 | −0.000407 |

Gain is the mean natural log of weight divided by average
weight over the listed choices, counting every match.
The score favors the full local calculation in both higher
intervals. The original pattern led neither interval outright.
The pattern came from the original picture. Overlaps, tied
ranks and translated copies preclude treating these matches
as independent draws.

## A prediction that failed

Keep D and move the endpoint another four columns left,
from the center to column −4. H′ = 120,112 now equals 3D
modulo 17. The only six rows with four differences of three
are {0,1,3,4,6,7}. These form three doublets. They leave nine
good residues at 17 versus six for the original two triplets.
They also have the highest full local weight among the 28.
The predicted doublets-to-triplets ratio changed from 0.73449
to 1.25053. We tested these two patterns at the new width.

| Width | Start interval | Triplets | Doublets | Log gain | Gain omitting 17 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 4 | [1, 2³⁷] | 58 | 32 | +0.03272 | +0.00296 |
| 8 | [1, 2³⁷] | 39 | 30 | −0.02081 | +0.00773 |
| 8 | (2³⁷, 2³⁸] | 15 | 11 | −0.02343 | +0.00986 |

At width eight, divisibility checks through 719 left **434,985**
doublet starts and **349,071** triplet starts above 719, a
ratio of 1.24612. The predicted lead disappeared at the prime
test. The triplets led in both ranges and won **54 to 41**
overall. Two independent searches reproduced the reversal.
The [overlap check](prime_thirteen_boxes.md#did-shared-primes-explain-the-width-eight-result)
found 1,140 distinct primes across all 95 matches.
With only 95 matches, this does not establish a general law
for the wider spacing. The result gives no basis for reducing
the estimated cost of finding a prize prime.

## What a full center line forces

For all six pairs and a full center crop, **at least one
of the two gaps on the side must be a multiple of 17**.
This already follows from twelve prime centers, rows 0–11.
Since −4/D is 8 modulo 17, center t has the same residue as
side t+8. The centers exclude side rows 8 through 16 and
0 through 2 as locations for the zero residue. The side
triplets exclude 5,6,7 as well. This leaves only **3 or 4**.
Putting the center at row 12 too eliminates 3. On the actual
line the two gaps are

- 15,053,747 = 101 × 113 × 1,319
- 15,083,777 = 17² × 19 × 41 × 67

The second gap shares 17 with center row −4, and 19 with
center row 12. The first gap shares 101 with center row −3.
The nearest breaks in the original line are row −2,
14,903,593 = 29 × 513,917, and row 12,
15,324,013 = 19 × 31 × 26,017.

### If the center reached sixteen primes

The [longest possible prime run at this step](prime_thirteen_records.md)
is sixteen. Fix center rows 0–11 as part of the run for every
six-row choice. A placement is locally admissible if every
prime leaves at least one possible starting residue. This
permits avoidance of any finite set of divisors.

Among the 28 patterns, nine admit no placement of the sixteen,
eleven admit one and eight admit two. For the fifteen with
both outer rows present the counts are five, five and five.
**Only the two triplets admit sixteen while forcing both
unused side rows to be composite in every admissible placement.**

Write j for the first center row, −4 ≤ j ≤ 0. Modulo 17
the sixteen centers leave just one possible location for
the zero in the side column, h = j+7. Hence h must be a hole
among rows 3 to 7. Modulo 19, −4/D is 11, so the possible
zero locations are h+1, h+2 and h+3. Primes through 13 divide
D and permit both columns. The other primes exceed 22, the
number of required sites.

- If either hole is at h ≥ 5, choose that placement and
  put the zero modulo 19 at row 8, outside the side strip.
  Even filling the other hole passes all local tests. The
  extra prime to check is 23. Here −4/D = 12, so the rows
  h−2 through h+4 are available for the zero and include 8.
  This covers eighteen choices of holes.
- With both holes before row 5, the only possible choice
  is 3 and 4. Now j = −4, and rows 3 and 4 must be multiples
  of 17 and 19 respectively. One of them also takes the
  multiple of 23. This is exactly the pattern found in the
  original. Its actual residues differ from the ones required
  for a sixteen-prime extension.

The exceptional case of a prime equal to the divisor cannot
alter the argument. A positive center run of length twelve
starting at or below 23 fails direct trial division for all
23 starts. The relevant gaps themselves exceed 23.

## Verification

The [column sieve](prime_thirteen_triplets.cpp) keeps 1,485
residues modulo D where both endpoints are coprime to D.
In any excluded residue one column can have at most one
prime. It crosses off proper multiples through the square
root of the largest endpoint in each segment. The last
seven rows extend across the segment boundary. A lookup on
fifteen bits covers eight consecutive eight-row windows.

The [independent wheel](prime_thirteen_triplets_check.cpp)
searches each pattern separately. All twelve positions
must pass small-prime checks through 719, followed by the
first seven prime Miller–Rabin bases under their deterministic
bound. Starts through 719 use direct trial division. The
[replay](prime_thirteen_triplets.py) checks the prefix through
2²⁵ by a direct odd sieve and every retained pair by FLINT.
The [second calculation](prime_thirteen_triplets_replay.py)
matches the entire start list for each of the 28 patterns and
reconstructs all relative weights from row differences.
The [width-eight sieve](prime_thirteen_triplets_width.cpp)
uses periodic bit masks on entire columns through 211 and
a base-two filter. The [final comparison](prime_thirteen_triplets_width.py)
uses FLINT on all survivors and matches both independent lists.

Use the [offline environment](prime_thirteen.md#reproduction)
with one thread and assertions enabled. Run these commands in
order, with text outputs in a scratch directory.

~~~sh
nice -n 19 clang++ -O3 -std=c++17 prime_thirteen_triplets.cpp -o /tmp/triplets
nice -n 19 clang++ -O3 -std=c++17 prime_thirteen_triplets_check.cpp -o /tmp/triplets_check
nice -n 19 clang++ -O3 -std=c++17 prime_thirteen_triplets_width.cpp -o /tmp/triplets_width
nice -n 19 /tmp/triplets 1 137438953472 > /tmp/triplets.txt
nice -n 19 /tmp/triplets_check 137438953472 > /tmp/tripCheck.txt
nice -n 19 python -B prime_thirteen_triplets.py /tmp/triplets.txt /tmp/tripCheck.txt
nice -n 19 python -B prime_thirteen_triplets_replay.py /tmp/triplets_check /tmp/triplets.txt /tmp/tripCheck.txt
nice -n 19 /tmp/triplets_width > /tmp/widecheck.txt
nice -n 19 python -B prime_thirteen_triplets_width.py /tmp/triplets_check /tmp/triplets.txt /tmp/widecheck.txt
~~~

The six numerical runs used 18.27, 0.68, 0.37, 15.97, 9.52
and 2.23 M4 CPU seconds respectively, including system time.
Peak numerical resident memory was 99,139,584 bytes. Chromium
checked all 116 views against FLINT, covering 19,604 cells and
1,044 pair tests, plus keyboard navigation, controls and six
widths from 320 to 1,200 px. The final browser run used
1.91 CPU seconds. Pilots, earlier checks and builds add work.
All runs were offline with one low-priority numerical thread
and no GPU or Colab allocation.

## Plan fixed before the scans · December 23, 2026

The [six diagonal pairs](prime_thirteen_order.md) start at
n = 14,963,657. Take D = 30,030 and H = 4D − 4 = 120,116.
For r = 0,…,7 a hit requires both n + rD and n + rD + H
to be prime. Retain all starts with at least six hits. Our
primary question is where the six at rows 0,1,2,5,6,7 occur
again. Count even when an additional row hits. Inspect the
two gaps, the first repeat, and how many of the thirteen
original center positions n − D − 4 + iD (0 ≤ i ≤ 12) are
prime at each occurrence. Also allow the other possible
13-row crop beginning one row later. Both contain the
six side marks and their partners. Identify any divisibility
constraints on the gaps and on extending the center line.
Treat small primes separately.

Compare all 28 choices of six rows. Count every start for
each mask it contains, retaining overlapping windows. For a
second comparison keep both outer rows, giving 15 masks that
span the full eight rows. Compute exact relative densities
of translations avoiding small prime divisors. Only primes
dividing differences between the sixteen positions can make
two masks differ, so the ratio can be computed without a
truncated product. Compare the original mask with the
best-scoring mask, natural ties and the observed rankings.
Use the log score per occurrence relative to equal weights
over the 15, and repeat over the 28. Check the direction of
the score in two disjoint higher intervals. This is a
comparison of ordinary prime constellations, with known
overlaps and a retrospectively chosen example.

Use all positive n through 2^32 to test a segmented sieve,
including the original. Compare a direct integer sieve over
a shorter prefix and independently search for the original
mask by a translation wheel and primality tests. Based on
the pilot choose the largest power of two up to 2^39
projecting under about 25 CPU seconds for the combined
sieve, with a minimum of 2^34. Freeze the end before
extending. Use (2^32, half the end] and (half the end, end]
for the two score panels. Check every reported pair and
gap independently with FLINT. Upper limits apply to n.
One low-priority CPU thread, offline. No prize search data
or device runs.

### Limit after the pilot

The scan through 2^32 took 0.43 M4 CPU seconds. It includes
eleven translations of the six pairs. Freeze the limit at
2^37 = 137,438,953,472 (32 pilot lengths). The two higher
panels are (2^32, 2^36] and (2^36, 2^37]. Before describing
the counts check the separate one-mask enumeration and a
direct integer sieve through 2^25. In addition, compare all
28 masks in the same twelve-row footprint, side rows 0…7
and partners on center rows 4…11. For a run of sixteen
center primes containing rows 0…11, classify the masks
that can admit any such extension locally. Test the claim
that only the observed six-row mask admits the run and
forbids both gaps from filling in every possible embedding.
Check also the same question fixing both outer marks.

### Follow-up prompted by two neighboring starts

The second scan lists two starts one step apart near
5.14 billion. This implies eight prime pairs in nine
positions. Verify all sixteen values, inspect the two
unrequired numbers and count every instance with two
copies separated by kD for k = 1,…,7. Count the longest
consecutive run of paired rows and the densest nine rows
recoverable from the eight-row windows. Test whether the
two runs of four are uniquely placed in that range. Use
only starts of the nine-row windows through 2^37. Recheck
the right boundary. Check whether the longer shape admits
a full center line, and compare this with actual centers.
The choice of nine follows inspection.

### Independent checks after the full scan

The pattern led both the exact local weights and observed
count. Repeat all remaining 27 counts with the independent
wheel, verify the complete correspondence including the
nine-row record, and reconstruct the relative weights using
counts of row separations. At p > 13, a collision between
columns is a row difference equivalent to H/D modulo p.
Isolate the contribution of 17 by recomputing the ranks
and score gains without it. Check the sixteen-prime example
as all subset sums of D, 2D, 5D and H. Count other eight-pair
possibilities when a single different row among nine is
omitted. The comparison with and without 17 is descriptive.

### A new prediction before the wider-diagonal scan

Keep the 30,030 row step and move the end four columns
farther left. The gap becomes H′ = 120,112, from +4 to −4.
Then H′/D = 3 modulo 17. Three groups of two pairs at
{0,1,3,4,6,7} uniquely maximize the number of collisions.
They have four, leaving nine good starting residues, versus
one collision and six good residues for the two triplets.
First compute the complete local ratio on the two masks at
both widths. If the predicted direction survives all primes,
count both masks at the new width in the same range through
2^37 with the independent wheel and FLINT. Require the new
mask to lead at width eight and the original at width four.
Then check the width-eight counts on a disjoint range of
starts (2^37, 2^38] if the two searches cost under five CPU
seconds. Verify the width-eight result with a separate sieve.
Report both ranges even if the order fails. Score the two
masks with and without 17. The new width shares possible
prime values with the first census. The extension has fresh
starts. These comparisons describe patterns at fixed numeric
differences, with overlapping samples.
