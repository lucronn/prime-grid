# Testing the strongest ↗ diagonal overlap

The live search checked 321,356,372,900 placements across widths 1–150.
The 150 diagonals starting at **30,760** overlapped **63,650** primes
when shifted to **33,070**. An independent recount found 33,260 above
the center, four on the center row and 30,386 below. The score counts
matching pixel positions. Wider bands have more chances to score.

At this source and width, the grid boundaries and divisibility by small
primes alone put **+2,310 first among 65,383 shifts**. On eight samples
outside the picture, the shift provided no measurable additional gain
after screening. [Placement model and eighth sample](#why-this-band-wins)

[Interactive grid](<../../../../../../Explore Prime Grid.html>) · [Replay](grid_diagonal_holdout.py)

## Checking the shift outside the picture

Write \(r=y-16383\) and \(z=x+y-32766\) for zero-based \(x,y\).
The screen's diagonal number is \(z+32767\). Its value at row \(r\)
is \(1+|32766r+z|\). The source has \(-2007\le z\le-1858\).
For a shift \(h=2310\), clip the common rows to
\(z+h-16383\le r\le16383+z\). Both ends lie on the grid there.

To test the pattern on new numbers, continue the arithmetic progressions
beyond the picture. Take \(j=16385,\ldots,32768\) and both signs
\(\sigma=\pm1\). Compare \(a=1+32766j+\sigma z\) with
\(b=a+\sigma h\). All these integers exceed 536,838,145, the largest
grid entry. Within each shift the 600 endpoint progressions have
distinct residues modulo 32,766. Compare the winning shift with the two
adjacent even shifts and the two adjacent multiples of 210.

Each row uses 4,915,200 pairs. In blocks of 256 consecutive steps on
each signed diagonal, predict a prime at the destination when the source
is prime. For the screened comparison, keep only pairs where both ends
avoid every prime through 251. If a block contains \(s\) eligible pairs,
\(a'\) prime sources and \(b'\) prime destinations, random selection of
\(a'\) positions without replacement has mean \(a'b'/s\) for \(s>0\).
The [earlier strip test](grid_strip_holdout.md) gives the variance.

| Shift | Both prime | Raw observed / expected | Screened expectation | Screened observed / expected |
|---:|---:|---:|---:|---:|
| 2,100 | 50,761 | 1.41210 | 50,707.91 | 1.00105 |
| 2,308 | 16,455 | 0.88108 | 16,403.52 | 1.00314 |
| **2,310** | **58,268** | **1.55968** | **58,406.28** | **0.99763** |
| 2,312 | 17,505 | 0.93668 | 17,556.19 | 0.99708 |
| 2,520 | 50,718 | 1.41276 | 50,908.36 | 0.99626 |

The 2,310 shift leads again. Since \(2310=2\cdot3\cdot5\cdot7\cdot11\),
the two numbers share divisibility by all five primes. In particular,
for a fixed source diagonal the shift preserves its residue modulo 3.
Both adjacent even shifts lose many eligible diagonals. For primes
\(p\nmid32766\), the local ratio over a complete period is \(p/(p-1)\)
if \(p\mid h\) and \(1-1/(p-1)^2\) otherwise. Multiplying through 251
gives 1.56675 at 2,310, close to the raw ratio 1.55968.

After screening, 247,341 pairs remained, including 120,410 prime sources
and 120,015 prime destinations. The observed 58,268 hits fall 1.13
reference standard deviations below the matched mean. An independent
sieve reproduced the count and expectation. The new data show no
additional predictive advantage over small-prime screening.

## A second check farther from the center

I reran the installed viewer's scanner with the source fixed at 30,760.
It checked 9,818,625 placements across widths 1–150 and reproduced
the same destination and all 63,650 matches. I then kept those bands
fixed for \(j=1,048,577,\ldots,1,081,344\) on both sides. These
9,830,400 pairs use 19,660,800 distinct integers. A separate FLINT
primality check agreed with the progression sieves at 155,400 endpoints.
[Scanner and fresh sample replay](grid_diagonal_recheck.py)

| Screen at both ends | Eligible pairs | Both prime | Matched expectation | Difference in reference SDs |
|---|---:|---:|---:|---:|
| None | 9,830,400 | 83,544 | 53,260.40 | +150.55 |
| Through 11 | 2,042,677 | 83,544 | 85,436.78 | −8.16 |
| Through 251 | 495,760 | 83,544 | 83,498.03 | +0.27 |
| Through 719 | 353,776 | 83,544 | 83,524.83 | +0.13 |

At the original cutoff of 251 the two sides contributed 41,770 and
41,774 matches, versus 41,715.97 and 41,782.06 expected. The screen
through 11 accounts for shared divisibility. At subsequent primes that
do not divide the step, the endpoints must avoid two different residues.
The four rows use the same pairs and the same 256-row matching rule.

## Direct verification and a third sample

I kept the 150 original diagonals, shift 2,310 and 256-row blocks.
The [independent check](grid_diagonal_recheck.py) tested both numbers
of **every** pair passing the 251 screen with FLINT. It reproduced
the preceding sample's 83,544 matches and matched mean of 83,498.03.
On rows 4,194,305 through 4,227,072 the same calculation used another
9,830,400 pairs, with 37,277 hits on the negative side and 37,504
on the positive side. All 26,760 GMP spot checks agreed with the
990,108 endpoint tests. Direct gcd checks verified the screens at
every 257th position on the admissible progressions.

| Screen | Eligible pairs | Prime sources | Both prime | Matched mean | Difference in reference SDs |
|---|---:|---:|---:|---:|---:|
| Through 251 | 495,054 | 192,398 | 74,781 | 74,889.51 | −0.66 |
| Through 719 | 353,352 | 162,511 | 74,781 | 74,810.85 | −0.21 |

With the original screen, **38.87%** of the selected destinations
were prime against **38.92%** expected from the matched blocks.
Across the three disjoint samples at shift 2,310, the screen retained
1,238,155 of 24,576,000 pairs. Of 516,213 prime sources, **216,593**
had a prime destination against **216,793.82** expected, a difference
of −0.093% relative to expectation. The spacing helps prioritize visual
overlays. The three samples showed no consistent increase in prime
yield after screening.

## Fourth sample and relevance to the prize grid

I ran the installed scanner again with the same starting band. It checked
9,818,625 placements and returned the same 63,650 overlapping pixels.
Four matches on the middle row cross the fold at 1. The other 63,646
have an arithmetic gap of 2,310.

For \(j=67{,}108{,}865,\ldots,67{,}117{,}056\), the same bands and both
signs give another 2,457,600 pairs. The 251 screen kept 123,802 pairs,
including 43,264 prime sources. FLINT checked every eligible endpoint.
There were 7,582 matches on one side and 7,583 on the other, giving
15,165 against a matched expectation of 15,269.18. The check through
719 gave an expectation of 15,215.35 for the same hits.

Across all four disjoint ranges, 231,758 of 559,477 screened prime
sources had a prime destination, **41.424%** against **41.479%**
expected. The 2,310 gap also cannot link two members of the
[current Proth grid](grid_affine_word_shifts.md). Every member is 1
modulo four and the gap is 2 modulo four.

## Fifth sample at the same spacing

The installed scanner reproduced 63,650 matches across 9,818,625
placements with the source fixed. For a further 2,457,600 pairs on
rows 268,435,457 to 268,443,648, the screen through 251 left 123,764
pairs. FLINT checked all 247,528 eligible endpoints. Of 41,155 prime
sources, 13,722 had prime destinations, against 13,638.68 expected
in matched blocks. The difference is +1.08 reference standard deviations.
At a cutoff of 719 it was +0.72.

Across all five samples the original 251 screen gives **245,480 matches
from 600,632 prime sources** (40.870%) against 245,701.68 expected
(40.907%). These rates apply to the screened small-number pairs here.
The test found no consistent predictive gain from the diagonal spacing.

## Sixth sample and transfer to the powered Gaussian grid

The installed viewer again returned the same 150 diagonals and 63,650
matches among 9,818,625 placements with the source fixed. Continuing
both signs over rows 68,719,476,737 through 68,719,484,928 gave
2,457,600 new pairs. The 251 screen retained 123,816 pairs, with
34,865 prime sources and 34,908 prime destinations. FLINT checked
both endpoints of every retained pair. A separate pass using GMP
primality tests and gcds against the two primorials reproduced the
counts and means. [Replay](grid_diagonal_recheck.py)

| Screen | Both prime | Matched mean | Difference in reference SDs |
|---:|---:|---:|---:|
| 251 | 9,892 | 9,852.14 | +0.57 |
| 719 | 9,892 | 9,843.10 | +0.75 |

Across all six samples the screen through 251 gave 255,372 prime
destinations from 635,497 prime sources (**40.185%**). The matched
expectation was 255,553.82 (**40.213%**).

Every number in the powered Gaussian grid is 1 modulo four. A gap
of 2,310 cannot connect two members. Extending the destination
diagonals alone selects 48,295 survivors there. The group's retention
from 40 to 42 bits was 95.270% against 95.238% across the grid.
[Exact band counts and selection limit](grid_affine_word_twist.md#the-viewers-diagonal-bands)

## Seventh sample and pooled check

The [installed viewer](<../../../../../../Explore Prime Grid.html>)
again checked 9,818,625 placements from diagonal 30,760. It returned
the same 63,650 matches at diagonal 33,070. The independent pixel
count was 33,260 above the center, four at the fold and 30,386 below.

I kept both signs, all 150 diagonals, the shift of 2,310 and the
256-row blocks fixed. The seventh sample ran from \(j=2^{40}+1\)
through \(2^{40}+8192\), adding 2,457,600 pairs. A direct gcd screen
and GMP tests reproduced the progression screen and FLINT counts.
The original cutoff retained 123,877 pairs. The two sides contributed
4,258 and 4,171 matches. [Seven-range replay](grid_diagonal_recheck.py)

| Sample and cutoff | Prime sources | Both prime | Matched mean | Difference in reference SDs |
|---|---:|---:|---:|---:|
| Seventh, through 251 | 32,374 | 8,429 | 8,464.63 | −0.53 |
| Seventh, through 719 | 27,418 | 8,429 | 8,511.42 | −1.32 |
| All seven, through 251 | 667,871 | 263,801 | 264,018.45 | −0.72 |

Across 34,406,400 pairs, 1,733,414 cleared the 251 screen.
Of the prime sources, **39.499%** had a prime destination against
**39.531%** expected. The pooled reference SD of 303.73 assumes
independent random re-pairing within each block, holding its endpoint
counts fixed. This comparison found no additional predictive gain
from the spacing after screening. A separate check on exponents
found both neighbors prime for only one of 14 historical Mersenne
discoveries above the exponent cutoff. [Exponent check](grid_census_diagonal.md#does-this-spacing-help-select-exponents)

## Why this band wins

For a fixed sign and offset z, the row step is
\(32766=2\cdot3\cdot43\cdot127\). If either endpoint shares a
divisor with that step, the same small prime removes the entire
progression away from the fold. At shift 2,310 only 100 of the 300
signed progressions in this band survive. This is the maximum possible
since parity removes half and divisibility by three removes a third
of the rest. The band avoids any further losses to 43 and 127. Over
all 32,766 possible source residues the average is 93.8473 and only
548 starts (1.67%) achieve 100.

With the source and width fixed, let \(C(h)\) count visible pairs
off the center row on the surviving progressions at shift h. For each
prime \(p\le251\) coprime to the row step, the two endpoints exclude
one residue of the row index if \(p\mid h\), and two otherwise.
Rank placements by their complete-period survival, dropping a common
factor. The resulting score is
\[
 C(h)\prod_{\substack{p\le251,\ p\mid h\\p\nmid32766}}
       \frac{p-1}{p-2}.
\]
The highest score belongs to +2,310 with 1,522,700 eligible positions.
It exceeds the score of +2,730 by 7.58%. This retrospective ranking
uses zero primality tests on the grid entries. Its score estimates
relative availability over finite rows. The [replay](grid_diagonal_recheck.py)
also runs the installed scanner and verifies the actual match count.

### Eighth sample

I kept the shift, source, both signs, block size and screen fixed for
\(j=2^{48}+1,\ldots,2^{48}+8192\). The 2,457,600 pairs lie just
below \(2^{63}\). A separate check used gcds against products of small
primes, exact fractional block means, and both FLINT and GMP on all
247,838 eligible endpoints. The two signs gave 3,313 and 3,197 matches.

| Range and screen | Eligible pairs | Prime sources | Both prime | Matched mean | Difference in reference SDs |
|---|---:|---:|---:|---:|---:|
| Eighth, through 251 | 123,919 | 28,264 | 6,510 | 6,471.30 | +0.63 |
| Eighth, through 719 | 88,530 | 23,867 | 6,510 | 6,446.83 | +1.10 |
| All eight, through 251 | 1,857,333 | 696,135 | 270,311 | 270,489.76 | −0.58 |

The eight ranges are disjoint and the 600 endpoint progressions have
distinct residues modulo 32,766. The 36,864,000 pairs therefore use
73,728,000 distinct integers. The pool counts the 2,310 shift once
per range and excludes the overlapping neighboring-shift comparisons.
Among screened prime sources, 38.830% had prime destinations against
38.856% expected from re-pairing within blocks. The reference SD of
309.86 matches describes that re-pairing model.

## Applying this exact strip to Mersenne numbers

For a prime exponent \(p>7\), \(2^p-2\bmod32766\) belongs to
\(\{0,6,30,510,2046,8190\}\), since \(32766=2(2^{14}-1)\)
and \(p\bmod14\) is a unit. To equal \(2^p-1\), a cell would
require \(z\) or \(-z\) in that set modulo 32,766. Neither endpoint
band qualifies, even on extending the diagonals indefinitely.
This exclusion concerns the Mersenne number itself. Other prime
families and selection on the exponent require separate tests.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_diagonal_holdout.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_diagonal_recheck.py
~~~
