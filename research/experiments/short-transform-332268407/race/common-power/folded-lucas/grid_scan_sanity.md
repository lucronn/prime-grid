# Does a prime at the preferred spacing predict another prime?

I checked two disjoint samples of 45,088,000 pairs in the upper half
of the Prime Grid. Each of the 180,352,000 addresses occurs once.
The spacing rule gave **1,160,099 double primes**, compared with
**1,160,334.14 expected** after matching on small divisors and position.
The difference was −0.58 standard deviations under the random-selection
comparison.

[Replay](grid_scan_sanity.py) · [Prime Grid](<../../../../../../Explore Prime Grid.html>)

## Thirteen primes at a spacing of 30,030

Set **Grid width** to **30,030**, go to **15,113,803** and zoom out
until the column shows at least 15 rows. Choose **Find patterns**.
The unique longest run at this spacing is
\(14{,}933{,}623+30{,}030i\) for \(0\le i\le12\).
The previous value 14,903,593 is divisible by 29 and the following
value 15,324,013 is divisible by 19.
[Magnified grid](<../../../../../figures/13 primes at a step of 30030.png>) · [Viewer](<../../../../../../Explore Prime Grid.html>)

The viewer's progression sieve covered every integer from 1 to
536,838,145 once, ignoring reflected copies. Each window counts
once, including shorter windows within longer runs. A second
sieve over consecutive odd numbers agreed on all counts.
FLINT verified the 13 members and the two composite neighbors.
The [16-prime example](grid_straight_runs.md) uses a different spacing.

| Terms | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Windows | 28,191,098 | 7,607,517 | 2,020,408 | 527,014 | 135,462 | 34,063 | 8,298 |
| Terms | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
| Windows | 1,966 | 464 | 109 | 19 | 5 | 1 | 0 |

### Finding the line without scanning every pixel

For a start n above 719 and a step d of 30,030, reject n whenever
\(n+id=0\bmod p\) for any \(0\le i<13\) and any prime \(p\le719\).
Each prime dividing d rules out just the zero residue. Every other
prime in the screen rules out 13 distinct residues. For example, only
4 starts modulo 17 and 6 modulo 19 survive. For starts through 719,
test prime starts separately because the first term can equal p.

Combining the allowed residues for 2, 3, 5, 7, 17, 19, 23 and 29
gives 184,320 starts per 45,242,610 integers before the other filters.
The screen left **284 of 536,477,785** possible starts for the line.
Testing in order until the first composite took 787 term checks.
The complete search used 0.062 CPU seconds on one local thread.
The 1,889,006-fold reduction counts possible starts for this exact
13-term pattern. A single prime can have composite neighbors.
[Search and independent trial checks](grid_scan_line.py)

### Does the same rule select better single numbers?

I applied the rule to 512 new periods from 72,388,176,000 through
95,552,392,319. I scored only the first number of each surviving
window. For each such start I drew eight uniform controls with
replacement from the same period, requiring just the first number
to avoid prime divisors through 719. The seed was 30,030.

| Selection | Primes | Draws | Rate |
|---|---:|---:|---:|
| All 13 positions pass the small-prime screen | 5,877 | 12,530 | 46.9034% |
| First position passes the screen | 46,988 | 100,240 | 46.8755% |

The controls predict **5,873.5** prime starts for this sample.
The difference of +0.028 percentage points is small compared with
the 0.462 percentage point reference standard error computed from
the 512 period differences. The controls contained 100,233 distinct
values and shared none with the selected starts. A second calculation
using a 40,072,026-integer period and GMP reproduced all four counts.
The test found no useful gain for predicting individual primes.

### Does a pair predict a third prime?

On four further blocks of 196,608 rows above the viewer I checked
\(n,n-30030,n-60060\) for each prime start
\(n=536838145+32767r-x\). I used the original ten bands below and
rows 1,343,491 through 2,129,922. Dropping columns with a fixed
multiple of 7, 31 or 151 left 55 source columns. All 165 column
residues are distinct, and the smallest term exceeds the preceding
[paired sample](#comparing-two-gaps-on-the-same-prime-starts).

| Prime starts | Neither partner prime | Third only | Middle only | Both prime |
|---|---:|---:|---:|---:|
| All 2,118,734 | 1,303,564 | 359,019 | 359,500 | 96,651 |
| Both partners clear through 719, 426,182 | 116,964 | 106,389 | 106,178 | 96,651 |

Within each column and group of 4,096 rows let s count screened starts,
a count prime middle terms and b count prime third terms. A uniform
shuffle of the third labels within the group predicts \(ab/s\) triples.
Summing gives **96,650.72 expected and 96,651 observed** with a
reference standard deviation of 160.80. An independent FLINT replay
agreed on the two tables for each block.

~~~sh
rtk proxy nice -n 19 node grid_scan_viewer_check.cjs --triples
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_scan_line.py
~~~

## The best pair between purple lines

In the original 32,767-column grid with both halves visible, choose
**30,030 apart**. The two six-column bands share **3,348 prime pixels**.
The viewer labels these columns **1,063–1,068** and **31,093–31,098**.
The preset zooms to 13 matches in rows 15,609–15,636 using zero-based
coordinates. The next highest total was 3,347.

All 3,348 pairs in the winning overlay are distinct. **3,347** have
numerical difference 30,030. The center row crosses the fold at 1,
so its pair is 15,319 and 14,713, a difference of **606**. The preset
measures column displacement.

I checked all **10,948,860 unordered pairs** among the 4,680 complete
six-column bands starting immediately after an upper purple line for
divisor 7. The starts are \(5+7j\), zero-based. Rotating the entire
grid by 180 degrees gives the same counts for the lower alignment.
The comparison fixes the alignment for both bands and counts all
32,767 rows. Free placements, mixed alignments and other widths have
different search spaces. [Full replay](grid_scan_purple.py)

| Left start | Right start | Above | Center | Below | Total |
|---:|---:|---:|---:|---:|---:|
| 1,062 | 31,092 | 1,844 | 1 | 1,503 | 3,348 |
| 1,461 | 31,491 | 1,803 | 0 | 1,544 | 3,347 |
| 215 | 30,245 | 1,794 | 0 | 1,543 | 3,337 |
| 810 | 30,840 | 1,806 | 0 | 1,525 | 3,331 |
| 670 | 30,700 | 1,797 | 0 | 1,530 | 3,327 |
| 530 | 30,560 | 1,833 | 0 | 1,492 | 3,325 |
| 1,671 | 31,701 | 1,801 | 1 | 1,523 | 3,325 |
| 411 | 30,441 | 1,821 | 0 | 1,494 | 3,315 |
| 1,923 | 31,953 | 1,825 | 0 | 1,486 | 3,311 |
| 2,322 | 32,352 | 1,785 | 0 | 1,511 | 3,296 |

The ten rows sum to 33,262 pixel matches and **25,972 distinct
unordered pairs**. Rotating the grid maps left column x to
\(32766-30030-x=2736-x\) and reverses the row order and endpoints.
The bands starting at 1,062 and 1,671 share four such columns.
The same holds for 810 and 1,923 and for 411 and 2,322.
The [viewer replay](grid_scan_viewer_check.cjs) records each hit by
its smaller and larger integer to count the 7,290 repeats directly.
The fresh samples use only the upper extension, with disjoint addresses.

### Locating these pairs from coordinates

Of the 14 multiples of 2,310 that fit, only 30,030 preserves an
additional prime divisor, 13. Take that gap and check the six column
pairs separately above and below the center. In each half mark the pair
as clear if neither entry in the outer row is divisible by 7, 31 or
151. All integers in that half exceed 151 and each vertical step
preserves these residues. The six upper columns avoid multiples of 7
by construction. Below the center the forbidden residue moves two
columns and blocks one of the six pairs. At most **11 of 12** can be
clear. Count the center row separately because it contains small primes.

Keeping 11 clear positions at this gap leaves **195 of 390** placements.
They contain all ten leaders across the full search. This reduces the
number of pairs to inspect by a factor of 56,148 on this grid. The
gap was already a known preset. This is a retrospective count, with
no guarantee for a different layout. The factor measures comparisons
and excludes sieve, selection and display time.

### Independent checks

An odd gap flips parity everywhere, so a match must use one of the
two pixels for 2. For each of the 5,473,260 even-gap pairs I counted
intersections of packed bands. Above the center, a column can have
a prime in only one row of each consecutive two-row block. Even gaps
preserve this choice. I stored one bit per block, used reflected
columns for the lower half and appended the center separately.
Ordinary row counts agreed on all 30,870 pairs at multiples of 2,310.
The ranking took 12.97 CPU seconds, including the reference counts.

The installed viewer's line sieve reproduced all ten totals and their
rotated counterparts. Direct FLINT checks confirmed the winning pair.
With the source fixed at 1,062, the viewer worker also chose 31,092
among all 32,761 possible destinations, including unsnapped ones.

Run the replay in this directory using the installed viewer, Node and
cached Python packages.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_scan_purple.py
~~~

## Does the winning spacing predict primes beyond the grid?

I fixed the ten leaders in the table above, then used the installed
viewer's line sieve on **new integers above 536,838,145**, the largest
value in either half. The original winner ranked **52nd among the 195**
placements with 11 clear positions at the same gap, with no tie.
On the first extension it had 2.92% more matches than expected.
On the next extension the excess was 0.11%.

| Original selection | New rows | Pairs | Matches | Matched expectation | Difference in reference SD |
|---|---:|---:|---:|---:|---:|
| Winner | 1–16,384 | 98,304 | 1,544 | 1,500.12 | +2.75 |
| Top ten | 1–16,384 | 983,040 | 15,210 | 15,141.29 | +1.37 |
| Other 185 with 11 clear | 1–16,384 | 18,186,240 | 281,121 | 280,913.15 | +0.96 |
| All 390 at this gap | 1–16,384 | 38,338,560 | 547,551 | 547,058.22 | +1.63 |
| Winner | 16,385–65,536 | 294,912 | 4,211 | 4,206.16 | +0.18 |
| Top ten | 16,385–65,536 | 2,949,120 | 41,986 | 41,872.42 | +1.29 |

The winner is included in the top ten. The totals for the ten bands
over both extensions are **57,196 matches against 57,013.71 expected**
in 3,932,160 pairs, an excess of 0.32% or 1.80 reference standard
deviations. I chose the second extension after seeing the first
result. The pooled figure describes these samples. There is no
demonstrated gain in the chance of finding a prime at prize size.

For each left column x and new row r the pair is
\(n=536838145+32767r-x\) and \(n-30030\). Every pair of columns
is disjoint in this upper extension. The other half of the viewer
would repeat numbers under rotation. I recomputed the sieving limit
for the largest new number and matched the pairs on small divisors
through 719 within blocks of 256 consecutive rows in each column.
The reference mean for a block with s eligible pairs and a,b primes
on its two sides is \(ab/s\) when s is positive. The reference
variance assumes a random pairing within each block. Prime positions
are deterministic. A separate Python calculation with a gcd screen
and direct FLINT primality checks reproduced both extensions for all
ten bands, including the expected values.

[Viewer replay](grid_scan_viewer_check.cjs)

~~~sh
rtk proxy nice -n 19 node grid_scan_viewer_check.cjs --extension
~~~

### A third sample with all 195 placements

I fixed the ten original bands and the next 49,152 rows before
counting. These rows extend from 65,537 through 114,688 above the
display. Every pair is new. All 195 placements use the same 30,030
gap and pass the 11-position rule. Counting only the upward extension
gives **57,507,840 disjoint pairs**. The maximum address bound is
4,294,819,841, so the viewer's 16-bit inverse table suffices.

| Original selection | Pairs | Matches | Expected with small divisors matched | Difference in reference SD |
|---|---:|---:|---:|---:|
| Winner | 294,912 | 3,903 | 3,962.31 | −2.14 |
| Ten leaders including the winner | 2,949,120 | 39,636 | 39,643.25 | −0.08 |
| Other 185 | 54,558,720 | 731,455 | 731,438.62 | +0.04 |

The original winner tied for **164th of 195** by total matches.
Exactly 163 bands scored higher and one other band tied. The top
ten's combined shortfall against the matched expectation was 0.018%.
I also compared entire bands. A uniformly drawn set of ten of the
195 bands without replacement has mean 39,543.13 and standard
deviation 156.24 matches. The original ten were 0.59 of those
standard deviations above the mean. Both comparisons are consistent
with ordinary variation in overlap counts.

For a separate check I evaluated both numbers in each of the
2,949,120 selected pairs with FLINT. A gcd against the product of
primes through 719 checked the joint screen. The 137,178 eligible
pairs, 39,636 hits and matched mean agreed with the viewer. The
[prize-size divisor grid](grid_return_supply.md) tests a related
row-selection rule on integers with at least 100 million digits.

~~~sh
rtk proxy nice -n 19 node grid_scan_viewer_check.cjs --holdout
~~~

### A fourth sample beyond the 32-bit address range

I kept the same ten bands and 195 allowed placements for the next
49,152 rows, from 114,689 through 163,840. On these **57,507,840**
new pairs the original winner tied for **94th of 195**. The group
of ten fell 0.22% below the expectation after matching on small divisors.

| Original selection | Pairs | Matches | Matched expectation | Difference in reference SD |
|---|---:|---:|---:|---:|
| Winner | 294,912 | 3,821 | 3,814.72 | +0.23 |
| Ten leaders including the winner | 2,949,120 | 37,909 | 37,993.58 | −0.96 |
| Other 185 | 54,558,720 | 706,033 | 705,972.92 | +0.16 |

The highest possible address here is 5,905,383,425. The replay loads
the viewer's progression sieve with a 32-bit inverse table so that
it can use sieving primes above 65,535. As an independent check I
tested both integers in every pair of the selected ten with FLINT
and checked their product against the primes through 719 by gcd.
This reproduced the 136,765 eligible pairs, the hits and the matched
expectation. Drawing ten whole bands uniformly without replacement
from the 195 gives 38,150.87 matches on average and a standard
deviation of 170.80. The observed total is 1.42 of those standard
deviations below average.

~~~sh
rtk proxy nice -n 19 node grid_scan_viewer_check.cjs --next
~~~

## Comparing two gaps on the same prime starts

On four new blocks, spacing the columns by **30,030** gave **9.04%
more matches** than 2,310. Once both possible partners passed the
same screen through 719, the difference fell to **−0.065 percentage
points**. The two spacings work well for finding dense overlays.
This comparison found no reproducible extra advantage after screening.

For each of the ten original left bands, use the six columns x in
the table and new rows r above the viewer. For a prime
\(n=536838145+32767r-x\), compare \(n-2310\) and \(n-30030\).
Before testing, drop columns where any of the three integers is
always divisible by 7, 31 or 151. This leaves 57 of 60 columns.
The 171 source and partner columns are all distinct. Each row uses a
new interval of integers. The paired comparison keeps a prime source
only if **both** partners avoid all prime divisors through 719.
This rule can be applied before learning either partner's primality.

The first block gave 509 more screened hits for 30,030, or 2.18
reference standard deviations. I then fixed the next four consecutive
blocks of 196,608 rows for a replication with identical rules.

| New rows | Prime starts | Raw hits at 2,310 | Raw hits at 30,030 | Starts after screen | Hits at 2,310 | Hits at 30,030 |
|---|---:|---:|---:|---:|---:|---:|
| Initial 163,841–360,448 | 593,712 | 126,520 | 138,905 | 109,136 | 56,042 | 56,551 |
| 360,449–557,056 | 580,536 | 120,909 | 131,850 | 106,986 | 53,806 | 53,822 |
| 557,057–753,664 | 571,028 | 117,565 | 127,863 | 104,973 | 52,138 | 52,051 |
| 753,665–950,272 | 565,444 | 114,714 | 125,220 | 104,027 | 51,137 | 50,891 |
| 950,273–1,146,880 | 560,756 | 112,611 | 122,972 | 103,310 | 50,116 | 50,161 |
| Four replication blocks | 2,277,764 | 465,799 | 507,905 | 419,296 | 207,197 | 206,925 |
| Additional check 1,146,881–1,343,488 | 557,022 | 111,633 | 121,882 | 102,720 | 49,608 | 49,788 |
| Five follow-up blocks | 2,834,786 | 577,432 | 629,787 | 522,016 | 256,805 | 256,713 |

Of the 419,296 screened starts, 102,270 had two prime partners
and 107,444 had none. Only 2,310 succeeded on 104,927 starts and
only 30,030 on 104,655. The difference of −272 is −0.59 standard
deviations under independent fair choices of which gap wins each
one-hit comparison. This is a reference scale for fixed integers.
The extra factor 13 in 30,030 explains the size of the raw advantage.
The [residue calculation](#same-pixels-different-shifts) predicts
9.09% with other effects held fixed.

As a follow-up, I counted exactly where the advantage came from.
Since \(30030=13\cdot2310\), a prime start above 13 always avoids a
multiple of 13 at the larger gap. At the smaller gap, the partner is
divisible by 13 whenever \(n=9\bmod13\). In the four replication
blocks this forced **189,887** misses at 2,310. The larger gap
scored **42,376** hits on those same starts, explaining the entire
raw lead of 42,106. On the other 2,087,877 starts, the larger gap
scored 465,529 against 465,799 at the smaller gap. An independent
FLINT pass visited only the specified residue every thirteenth row
and confirmed both counts.

The [viewer replay](grid_scan_viewer_check.cjs) uses the installed
progression sieve with 32-bit inverses. An independent Python check
struck residues through 719 in each column, tested surviving sources
with FLINT and tested both partners of each prime source directly.
The two implementations agreed on each block.

### Fifth follow-up block

I extended the same 57 columns by a further 196,608 rows. The installed
viewer and a separate FLINT check agreed. The nearer partner was a
multiple of 13 on 46,504 prime starts. The farther one scored 10,342
matches on these rows, accounting for its entire raw lead of 10,249.
With the joint screen, 24,075 starts had two hits, 25,533 had only the
nearer hit, 25,713 had only the farther hit and 27,399 had neither.

Across the five blocks after the initial sample, the larger gap gained
**9.07%** before screening and lost **92 of 522,016** comparisons on
net after screening. Its 130,368 sole wins versus 130,460 for the
smaller gap give a difference of −0.18 reference standard deviations.
The screened difference is −0.018 percentage points. The spacing helps
choose dense overlays but supplies no demonstrated advantage for
ranking unsolved prize candidates.

~~~sh
rtk proxy nice -n 19 node grid_scan_viewer_check.cjs --paired
~~~

## A shortcut for finding dense overlays

On the 32,767-column grid, overlay columns **8,706–8,711** with
**6,396–6,401**. These are zero-based coordinates. The six-column
bands share **1,667 prime pixels** above the center, the most of the
180 placements tested at this spacing. The next best pair started at
8,622 and 6,312 with 1,659 matches.

The width is \(7\cdot31\cdot151\). Each step down a column above
the center subtracts 32,767 from the number, preserving its residues
modulo all three primes. For a source column x let
\(n=536838145-x\). At a shift of 2,310 columns left, check whether
either n or \(n+2310\) is divisible by 7, 31 or 151. If so, the pair
cannot match anywhere in the tested rows because every number there
exceeds 151. Keep bands where all six column pairs pass.

I fixed this rule before counting overlaps on 180 further bands
starting at \(7914+6j\) for \(0\le j<180\), with rows 0 through
16,382. The shortlist contained **14 of 180 bands** and **all ten
highest counts**. Its average of 1,617.79 overlaps exceeded the overall
average of 1,273.79 by **27.01%**. The rule predicts where to look first.
It gives no guarantee about the maximum on another region.

Counting both halves changes this ranking. Among these 180 placements
the bands at 8,622 and 6,312 lead with 3,045 matches (1,659 above, two
on the center row and 1,384 below). The upper-half leader has 2,963
across both halves and ranks 11th. These placements advance by six
columns, so only some begin immediately after a purple line.

| Column pairs passing | Bands | Total matches | Mean per band |
|---:|---:|---:|---:|
| 3 | 3 | 2,436 | 812.00 |
| 4 | 55 | 59,215 | 1,076.64 |
| 5 | 108 | 144,982 | 1,342.43 |
| 6 | 14 | 22,649 | 1,617.79 |

## Do high scores repeat on unseen rows?

I ranked 300 other six-column bands at the same displacement, starting
at \(25884+6j\) for \(0\le j<300\). For the first ranking I used
the match count. For the second I subtracted the matched expectation
and divided by the reference standard deviation. Both rankings used
only rows 0 through 8,191 and broke ties by lower source column.
I took the top 30 under each ranking and rescored them on rows 8,192
through 16,382. This used 29,489,400 pairs in all.

| Selection | Ranking rows, observed / expected | Unseen rows, observed / expected | Unseen difference in reference SD |
|---|---:|---:|---:|
| All 300 | 177,147 / 177,255.39 | 206,568 / 206,534.38 | +0.22 |
| Top 30 by count | 22,140 / 22,031.41 | 25,300 / 25,275.39 | +0.45 |
| Top 30 by adjusted score | 17,992 / 17,501.65 | 20,105 / 20,113.76 | −0.18 |

On unseen rows the bands chosen by count averaged **22.48%** more
matches than the full set. Matching on small divisors through 719
and position predicted **22.38%**. Selecting by adjusted score produced
an excess of 490.35 matches on the rows used to select the bands and
a deficit of 8.76 on the unseen rows. Neither ranking showed a reliable
advantage beyond the small-divisor screen.

The viewer replay checks that these two experiments use disjoint
addresses above the center and avoid both earlier samples and the
shift comparisons below. An independent Python sieve reproduced the
counts for both experiments and the two rankings' matched expectations.
[Viewer replay](grid_scan_viewer_check.cjs)

## Independent check in the installed viewer

I ran the line sieve and coordinate functions of the installed HTML
viewer with both halves enabled. The December 18 replay uses the viewer's
current layout and reads each bit through its own `linePrime` function.
It reproduced both earlier counts with 32 pixels packed per word and
matched the Python expectation to two decimals for the first sample.
The second sample used the same shifts and pair counts on each axis.
The replay checks
the intervals on every row for overlap between any of the source and
destination strips, including across samples. Only upper-half addresses
enter the statistics because the lower half repeats the same integers.
[Viewer replay](grid_scan_viewer_check.cjs)

| Sample | Prime sources after screening both numbers through 719 | Double primes | Matched expectation | Difference in reference SD |
|---|---:|---:|---:|---:|
| Original | 950,754 | 578,221 | 578,140.83 | +0.28 |
| New strips | 954,689 | 581,878 | 582,193.31 | −1.11 |
| Combined | 1,905,443 | 1,160,099 | 1,160,334.14 | −0.58 |

The combined raw expectation was 399,866.84. Matching on the screen
and local position raises the reference rate to 60.8958%, against
60.8834% observed. These samples test the specified spacing rule.

## Same pixels, different shifts

On December 19 I compared horizontal shifts on the installed 32,767-column grid.
The **30,030 apart** preset overlays six columns starting at 1,062 and
31,092. I counted **3,348 matches** across both halves, including 1,844 above
the center, one on the center row and 1,503 below. Thirteen appear in rows
15,609 through 15,636. The two halves repeat integers, so the comparisons
below use only the upper half. [Viewer replay](grid_scan_viewer_check.cjs)

Both comparisons use new rectangles disjoint from the 90,176,000 earlier
pairs. Within each rectangle the same prime pixels serve as sources for every
shift. Moving left by D columns adds D to the source integer. All shifts
preserve parity. Positions use zero-based inclusive bounds.

| Source columns | Rows | Positions per shift | Prime sources |
|---|---|---:|---:|
| 3,300–5,603 | 8,192–12,287 | 9,437,184 | 493,771 |
| 30,770–32,305 | 12,288–16,127 | 5,898,240 | 330,385 |

| First row | Shift left | Prime overlaps | Matched expectation | Difference in reference SD |
|---:|---:|---:|---:|---:|
| 8,192 | 2,308 | 34,065 | 34,071.80 | −0.12 |
| 8,192 | 2,310 | 121,643 | 121,799.55 | −1.23 |
| 8,192 | 2,312 | 36,580 | 36,505.07 | +1.27 |
| 12,288 | 2,310 | 86,482 | 86,534.16 | −0.55 |
| 12,288 | 30,030 | 94,903 | 94,840.57 | +0.62 |

At 2,310 the first rectangle had 3.57 times as many matches as at 2,308
and 3.33 times as many as at 2,312. In the second rectangle, multiplying
the shift by 13 changes the number of allowed residues modulo 13 from
11 to 12. Holding other effects fixed predicts \(12/11-1=9.09\%\) more
matches. The measured increase was **9.74%**. Matching on divisibility
through 719 and position predicted **9.60%**.

Each expectation uses blocks of 256 consecutive columns within a row,
as described below. The shifts reuse sources and sometimes targets, so
each row of the table has its own comparison. An independent sieve of
contiguous integers in 128-row batches reproduced all five counts and
expectations. Direct primality checks with FLINT reproduced the preset's
counts. The two spacings help locate dense overlays. Neither showed a
reliable advantage beyond the small-prime screen.

## What the overlap measures in the original sample

The scanner moves a vertical or diagonal band 2,310 columns left, or
a horizontal band 330 rows up. In the upper half each pair is
\(n,n+D\). For the first three orientations \(D=2310\). For the rows
\(D=330\cdot32767\). Both displacements are divisible by
\(2,3,5,7,11\). If the first number avoids any of those divisors, so
does the second. More generally, a prime dividing D forbids only one
residue in the pair while any other prime forbids two. The line
direction matters too. For instance, diagonals already have fixed
parity, so matching within a diagonal absorbs that effect.

In each block of up to 256 consecutive positions along one line, keep
the pairs where both numbers pass the indicated divisibility screen.
Among those pairs, pick every prime source and count prime targets.
Compare to choosing the same number of positions uniformly without
replacement from that block. With s eligible pairs, a picks and b prime
targets, the expected count is \(ab/s\), with variance
\(ab(s-a)(s-b)/(s^2(s-1))\) for \(s>1\). Empty blocks contribute zero
and singletons have zero variance. The standard deviation describes
independent random draws across blocks on this fixed grid.

| Screen on both numbers | Eligible pairs | Picks | Double primes | Expected | Observed / expected |
|---|---:|---:|---:|---:|---:|
| All pairs | 45,088,000 | 2,336,661 | 578,221 | 199,408.05 | 2.89969 |
| Through 11 | 9,370,203 | 2,336,661 | 578,221 | 584,032.13 | 0.99005 |
| Through 251 | 2,163,115 | 1,116,848 | 578,221 | 577,940.71 | 1.00048 |
| Through 719 | 1,566,783 | 950,754 | 578,221 | 578,140.83 | 1.00014 |

Every prime exceeds the screen limits, so each row retains every
double prime. Through 719 the source-prime rule gives **60.8171%**
versus **60.8087%** on the matched draw. The expected variation is
285.47 hits. The data show no reliable predictive gain beyond screening.

| Axis | Pairs | Picks after 719 | Double primes | Expected | Difference in SD |
|---|---:|---:|---:|---:|---:|
| Columns | 12,582,144 | 265,857 | 164,270 | 164,196.51 | +0.50 |
| Rows | 15,728,640 | 327,696 | 191,809 | 192,019.70 | −1.23 |
| ↘ | 8,388,608 | 172,962 | 104,151 | 104,103.49 | +0.38 |
| ↗ | 8,388,608 | 184,239 | 117,991 | 117,821.13 | +1.40 |

## Checks and scope

The replay uses the viewer's numbering \(n=536838145-32767y-x\)
above the center, checks every row for reused addresses and excludes
the reflected half. It sieves each line through the square root of the
largest value, including primes which divide the stride. It checked
714,752 positions against the coordinate map and FLINT. An independent
implementation reproduced the column counts. The SHA-256 of the
eligibility and pick masks was
62e51ebbeb7bcd9379aace5c3d5be9cf8880f1f384cd2c833fef2db120cd1c62.

The spacing rule remains useful for locating visual overlaps. On
16 earlier six-line bands, a shortlist of 640 placements from
723,182 recovered 12 winners. A separate randomized mapping to
365-bit candidates gave 292 primes versus 293 controls across 10,844
pairs. Independent reconstruction reproduced those counts. Only
direct tests on the large numbers could establish prize eligibility.
[Viewer scans and larger candidates](grid_scan_winners.md)

There is also a mathematical bound for two specific
100,000,001-digit grids with independent inputs. A method using a
small-prime residue, survival through \(2^{84}\) and 16,384 adaptive
parity observations per input still needs at least 177,898 Proth tests
or 236,734 certified-step tests for a 50% chance. The bound concerns
that observation model. [Derivation and checks](grid_scan_walsh.md)

A separate check used the 2,310 and 30,030 shifts to choose among
surviving Proth inputs. On 4,194,304 fresh positions the selection rule
gave 33.32680% primes versus 33.32376% for a uniform pick within each
strip. A bound for the prize-size grids permits 262,144 adaptively
chosen neighbors sharing one random starting point.
[Experiments and proof](grid_scan_shared.md)

## Other candidate selection checks

* The [Mersenne divisor score](grid_select_conditional.md) placed six
  of twelve known winners in the top tenth of their groups. It placed
  two of ten older winners and neither of the two later winners there.
  Scores fitting the original cases equally well favored different
  candidates. These retrospective comparisons do not establish a speedup.
* The [fractional power rule](grid_select_formula.md) identified an
  entire class of composite candidates in one progression. The direct
  rule after screening still needs at least 1,538,967 independent tests
  for a 50% chance under the specified sampling procedure.
* The [Fourier simulation](grid_select_fourier.md) selected primes at
  33.84% among returned candidates on a 16,384-position grid. Ordinary
  screening through 63 gave 43.10%. The ideal 14-draw calculation at
  prize size requires over 64 million logical qubits in the direct
  design and assumes access to a large coherent signed state.

## Time estimate

The [December 19 census](grid_census.md) expands the shortlist below to
2,329,806 archived candidates. Its modeled 50% schedule needs about
165,479 T4-years for the tests alone.

A recheck of the December 16 archive found 39,197 distinct Mersenne
exponents. Under independent modeled odds, testing all of them gives
**1.54%** discovery probability. The earlier 110,663 T4-year projection
assumes 1,546,929 independent candidates at the reference odds
of 1 in 2,231,746, equal cost and 365 days per year. The available
archive falls short of that assumption.

The fastest T4 plan averaged 6.689922 ms over 4,096 checked steps.
Extrapolating to the top 14 candidates gives 363.38 days and a modeled
0.00062333% discovery chance before setup, retries and proof. Using
the slower 2,048-step interval alone gives 367.4 days. The grid checks
give no basis for increasing those odds.
[Measurements](../../broad-screen/cuda/report.json) · [Candidate archive](../../broad-screen/refresh-8m/result.json)

## Offline replay

Run from this folder with Node.js, Python 3.12, python-flint 0.9.0 and NumPy 2.5.5.

~~~sh
rtk proxy nice -n 19 node grid_scan_viewer_check.cjs
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_scan_sanity.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_scan_walsh.py
~~~
