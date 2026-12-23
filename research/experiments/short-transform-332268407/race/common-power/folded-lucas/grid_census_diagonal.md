# Prime Grid sanity check at the saved exponent

The [viewer](<../../../../../../Explore Prime Grid.html>) found
a shift of **2,310 columns** on the falling diagonal through the paused
exponent. These three pixels in the same row are prime.

| Column (zero-based) | Exponent | Public trial depth at 09:03 UTC |
|---:|---:|---:|
| 3,047 | [332,270,717](https://www.mersenne.org/M332270717) | 81 |
| 5,357 | [332,268,407](https://www.mersenne.org/M332268407) | 82 |
| 7,667 | [332,266,097](https://www.mersenne.org/M332266097) | 72 |

Both neighbors are prime at **127,892** of the 2,329,806 exponents in the
[December 19 archive](grid_census.md), including the paused exponent.
The pattern also occurs at 105 known
composites' exponents. A search that required it would have missed 13 of
the 14 known Mersenne primes with exponents above ten million.
Across eleven disjoint samples beyond the picture, the shift produced
**524,919** prime pairs against **524,671.90** expected after screening.
The difference was 0.76 reference standard deviations. The evidence
gives no reason to prioritize this candidate based on the pattern.
Its saved base-3 test is at step 19,575.

[Reproduction script](grid_census_diagonal.py) · [Earlier independent sample](grid_diagonal_holdout.md) · [PrimeNet reports](https://www.mersenne.org/report_exponent_simple/?exp_lo=332268407&exp_hi=332268407&faclim=1&json=1)

## What the scanner counted

Using both halves at width 32,767, start at displayed ↘ diagonal
**31,881**, passing through the pixel at \((5357,6243)\) in zero-based
coordinates. The installed scanner checked 9,818,625 placements across
widths 1–150. At width 150 the best destination was diagonal **34,191**.
An independent sieve recovered all **60,179** matching positions,
with 30,702 above the center, six on the center row and 29,471 below.
The six center-row matches cross the fold at 1 with gaps 546, 594,
606, 654, 666 and 774. The other **60,173** have gap 2,310.
The fixed-width control at width six found 2,354 matches at shift
−2,310. Raw counts favor wider strips.

For the line with \(z=x-y\) and row offset \(r=y-16383\) the two
labels are
\[
 1+|32768r+z|,\qquad 1+|32768r+z+2310|,\qquad -886\le z\le-737.
\]
Clip to \(-16383-z\le r\le16383-z-2310\). Away from \(r=0\), all
600 progressions have different residues modulo 32,768, so mirrored
copies contribute no duplicate integers in this sample. These residues
also exclude \(-1\bmod32768\), the value of \(2^p-1\) for every
\(p\ge15\). The Mersenne numbers themselves therefore miss both
strips even when the picture extends indefinitely.

The shift is \(2\cdot3\cdot5\cdot7\cdot11\). Both endpoints on the
same side of the center automatically share divisibility by all five
primes. For each signed diagonal, split the common rows into blocks of
at most 256. Keep pairs avoiding every prime through 719 at both ends.
If \(s\) remain and \(a,b\) of their respective endpoints are prime,
uniformly re-pairing the endpoints within that block gives expected
overlap \(ab/s\) for \(s>0\).

| Comparison away from the center row | Count |
|---|---:|
| Eligible pairs | 156,256 |
| Prime sources | 96,507 |
| Prime destinations | 97,048 |
| Observed overlaps | 60,173 |
| Sum of matched expectations | 60,143.25 |
| Reference standard deviation | 90.06 |

The excess is 29.75 matches, or **0.0495%** above the matched mean and
0.33 reference standard deviations. The scanner chose this shift on
these data. This comparison is descriptive. The previously tested
[rising diagonal](grid_diagonal_holdout.md) also had an observed to
expected ratio near one on numbers beyond the picture.

## Why the scanner favors 2,310

Using the same source and width 150, the [replay](grid_census_diagonal.py)
recovered **+2,310** as the unique highest score using geometry and
primes through 719 alone. For an even shift d, count the visible pairs
on odd-valued lines outside the center row. At each odd prime p, stepping
by 32,768 visits every residue in a complete cycle. The two endpoints
rule out one residue if p divides d and two otherwise. Write this number
as \(u_p\). Over a complete joint period, the share clearing both ends
and its ratio to independent screening of two odd numbers are
\[
 P(d)=\prod_{3\le p\le719}(1-u_p/p),\qquad
 R(d)=\prod_{3\le p\le719}\frac{p(p-u_p)}{(p-1)^2},
\]
with products over primes. Rank shifts by visible odd pairs times
\(R(d)\). At +2,310 there are 2,284,200 such pairs and the ratio is
2.347671. The opposite shift clips more of the diagonals at the edge.
The lengths are finite and prime density varies with position, so
this is an explanatory model for the observed ranking.

## Same diagonal on new numbers

Fix the winning 150 lines, shift, block length and cutoff through 719.
Continue each progression with \(j=32769,\ldots,49152\) and both signs
\(\sigma=\pm1\). Use \(A=1+32768j+\sigma z\) and
\(B=A+\sigma\,2310\). Every endpoint exceeds \(2^{30}\), beyond both
the picture and the earlier rising-diagonal sample. The 600 progressions
use distinct residues modulo 32,768. All 9,830,400 endpoints are distinct.

| Comparison | Pairs | Prime sources | Prime destinations | Both prime | Matched expectation |
|---|---:|---:|---:|---:|---:|
| All | 4,915,200 | 233,451 | 233,268 | 52,190 | 22,162.66 |
| Both clear through 719 | 166,377 | 93,269 | 93,042 | 52,190 | 52,137.41 |

Direct FLINT primality checks independently counted 26,108 matches for
the positive sign and 26,082 for the negative sign, agreeing with the
sieve. The raw ratio was 2.355. Once both ends clear the small primes,
the excess is **0.101%**, or **0.54** reference standard deviations
(SD 97.58). This measures ordinary prime pairs. Selection of exponents
for Mersenne tests is a separate question.

### Repeat on the next 4,915,200 pairs

I kept the same 150 lines, offset, signs, block boundaries and cutoff.
The next run uses \(j=49153,\ldots,65536\), so every endpoint is new.
FLINT separately checked primality for all 9,830,400 endpoints and
agreed with the progression sieves on every value.

| Comparison | Pairs | Prime sources | Prime destinations | Both prime | Matched expectation |
|---|---:|---:|---:|---:|---:|
| All | 4,915,200 | 230,125 | 229,874 | 50,768 | 21,523.85 |
| Both clear through 719 | 166,769 | 91,988 | 92,079 | 50,768 | 50,770.18 |

The second sample gave a raw ratio of 2.359 and an adjusted ratio
of 0.999957. Under independent re-pairing within each block, the two
samples' reference variances add. The combined standard deviation
is 138.32, compared with 50.41 extra matches across 9,830,400 pairs.
The screened ratio is 1.000490. This comparison tests the incremental
value of the shift after the known divisibility effects.

### Third sample

The same rule at \(j=65537,\ldots,81920\) gave 4,915,200 new pairs.
The model gives \(2457600\,P(2310)=166191.66\) pairs clearing the
screen. The sieve found 166,191. Direct FLINT checks agreed at every
endpoint. A separate JavaScript sieve reproduced the counts and
the matched mean.

| Comparison | Pairs | Prime sources | Prime destinations | Both prime | Matched expectation |
|---|---:|---:|---:|---:|---:|
| All | 4,915,200 | 227,552 | 227,504 | 49,528 | 21,077.33 |
| Both clear through 719 | 166,191 | 90,833 | 90,634 | 49,528 | 49,518.22 |

The raw ratio 2.349823 fell to 1.000197 after screening. Across
**14,745,600** pairs in three samples, 499,337 cleared the screen.
The observed 152,486 matches exceed the matched mean of 152,425.81 by
60.19, or **0.0395%**. The combined reference standard deviation is
169.59. This is consistent with the spacing effect arising from
small-prime divisibility.

### Fourth sample

The next 4,915,200 pairs used \(j=81921,\ldots,98304\), keeping the
same diagonal, signs, block size and threshold. The direct primality
checks agreed with the progression sieves at all 9,830,400 endpoints.

| Comparison | Pairs | Prime sources | Prime destinations | Both prime | Matched expectation |
|---|---:|---:|---:|---:|---:|
| All | 4,915,200 | 225,580 | 226,023 | 48,651 | 20,747.45 |
| Both clear through 719 | 166,040 | 89,827 | 89,754 | 48,651 | 48,559.23 |

The fourth sample alone is 0.93 reference standard deviations above
the screened mean. Across all four samples, 665,377 of **19,660,800**
pairs cleared the screen. The **201,137** matches exceed the matched
mean of **200,985.04** by 151.96, or **0.0756%**. The combined
reference standard deviation is 196.00. The comparison conditions
on the observed prime counts on each side of every block. It measures
how often these primes line up after accounting for divisibility.

### Fifth sample

On a repeat scan the installed worker recovered the same 60,179 matches.
I extended the disjoint comparison to \(j=98305,\ldots,114688\)
and checked all 9,830,400 new endpoints independently with FLINT.

| Comparison | Pairs | Prime sources | Prime destinations | Both prime | Matched expectation |
|---|---:|---:|---:|---:|---:|
| All | 4,915,200 | 224,080 | 224,204 | 48,014 | 20,450.31 |
| Both clear through 719 | 166,190 | 89,258 | 89,389 | 48,014 | 48,033.95 |

Across 24,576,000 pairs, 831,567 cleared the screen. The 249,151
overlaps were 132.01 above the matched mean of 249,018.99, or 0.0530%.
The reference standard deviation was 219.28. The last sample by itself
was 19.95 below its matched mean. The counts measure ordinary prime
neighbors. The historical Mersenne check below tests a different claim.

### Sixth sample

I fixed the geometry, shift, block size and screening cutoff again for
\(j=114689,\ldots,131072\). Direct FLINT checks agreed with the sieve
at all 9,830,400 new endpoints.

| Comparison | Pairs | Prime sources | Prime destinations | Both prime | Matched expectation |
|---|---:|---:|---:|---:|---:|
| All | 4,915,200 | 222,517 | 222,566 | 46,717 | 20,152.25 |
| Both clear through 719 | 165,501 | 88,193 | 87,898 | 46,717 | 46,835.47 |

The sixth sample fell 118.47 matches below its screened expectation.
Across 29,491,200 pairs, 997,068 cleared the screen. The combined 295,868
matches were 13.53 above 295,854.47, or 0.0046%. The reference standard
deviation was 240.37. This compares observed alignments to random
re-pairing inside the same blocks. It provides no measured improvement
in the odds of finding a Mersenne prime.

### Seventh sample

The installed scanner again found 60,179 overlaps at the same shift.
I kept the 150 diagonals, both signs, 256-row blocks, shift of 2,310
and cutoff of 719 fixed for \(j=131073,\ldots,147456\). Direct FLINT
decisions agreed with the sieve for all 9,830,400 new endpoints.

| Comparison | Pairs | Prime sources | Prime destinations | Both prime | Matched expectation |
|---|---:|---:|---:|---:|---:|
| All | 4,915,200 | 221,367 | 220,978 | 46,788 | 19,900.44 |
| Both clear through 719 | 165,851 | 88,034 | 87,975 | 46,788 | 46,665.22 |

The raw overlap ratio was 2.3511. After matching, it was 1.0026,
an excess of 1.25 reference standard deviations. Across all seven
samples, 1,162,919 of 34,406,400 pairs cleared the screen. The
observed excess was 136.31 pairs, or 0.0398%, with a reference
standard deviation of 259.74. This measures the alignment of ordinary
prime pairs after accounting for small divisors and local density.

### Eighth sample

The viewer again selected the same shift. On the next 4,915,200 pairs
at \(j=147457,\ldots,163840\), the progression sieve and FLINT agreed
on every endpoint. Within the 165,909 pairs clearing the screen,
87,328 sources and 87,257 destinations were prime. The observed 45,997
matches exceed the matched expectation of 45,926.81 by 0.71 reference
standard deviations.

Across 39,321,600 pairs in eight disjoint samples, 1,328,828 cleared
the screen. The 388,653 matches exceed the expectation of 388,446.50
by 206.50, or 0.0532%. The reference standard deviation is 277.83.
The comparison uses random pairing within blocks. It measures the
remaining association between ordinary prime pixels after screening.

### Ninth sample and combined result

Keeping the same 150 diagonals and shift, I checked the next 4,915,200
pairs at \(j=163841,\ldots,180224\). The sieve and direct FLINT tests
agreed on all 9,830,400 endpoints. Of 165,690 pairs clearing the screen,
86,870 sources and 87,197 destinations were prime. The 45,710 matches
were 0.35 reference standard deviations above the expectation of 45,675.09.

Across **44,236,800** pairs, 1,494,518 cleared the screen. The 434,363
matches exceeded the matched expectation by 241.41, or **0.0556%**.
The reference standard deviation was 294.78. The shift has a simple
explanation. Since \(2310=2\cdot3\cdot5\cdot7\cdot11\), each pair
necessarily agrees on divisibility by all five primes. Screening removes
the advantage from these shared exclusions.

### Tenth sample and combined result

The installed worker again found 60,179 overlaps. On the next 4,915,200
pairs at j = 180,225 through 196,608, the progression sieve and FLINT
agreed on all 9,830,400 endpoints. Of 165,671 pairs clearing the screen,
86,839 sources and 86,587 destinations were prime. The 45,502 overlaps
were 1.10 reference standard deviations above the expectation of 45,393.14.

Across **49,152,000** pairs, 1,660,189 cleared the screen. The observed
479,865 exceeded 479,514.73 by **0.0730%**, or 1.13 reference standard
deviations. An independent recount traversed the rows in increasing
order and directly tested both endpoints of every screened pair. It
recovered 892,439 prime sources, 891,812 prime destinations, the same
overlap count and a reference standard deviation of 310.81.
This comparison gives no detectable advantage for predicting
prime neighbors beyond shared small divisors and local prime density.

### Eleventh sample and combined result

At \(j=196609,\ldots,212992\), the sieve and direct FLINT checks agreed
on all 9,830,400 endpoints. Among the 166,080 pairs clearing the screen,
86,373 sources and 86,835 destinations were prime. The 45,054 matches
fell 1.04 reference standard deviations below the expectation of 45,157.17.

Across **54,067,200** pairs, 1,826,269 cleared the screen. The 524,919
matches exceeded the expectation of 524,671.90 by **0.0471%**. A second
calculation screened only through 719, then used direct primality checks
on the surviving pairs in increasing row order. It reproduced the total,
the matched mean and the reference standard deviation of 326.12.

Replaying all eleven samples in one pass gives **2.346826 times**
the raw expectation of 223,671.87 overlaps from re-pairing within
blocks. The small-prime model above predicted a ratio of 2.347671
for this shift. Re-pairing only the pairs that cleared the screen
gives **1.000471 times** expectation, or 0.76 reference standard
deviations above it. The shift identifies shared divisibility patterns
that a sieve can already use.

## Does this spacing help select exponents?

The [twelfth sample and fitted score](grid_full_score.md) add 4,915,200
pairs of integers to the spacing test. The cumulative excess over
the matched expectation is 0.91 reference standard deviations.

Apply the arithmetic rule directly, allowing \(p-2310\) and \(p+2310\)
to cross row edges. The historical samples use the
[existing GIMPS split](../../ll-prefix/screen.py). The positive and
negative exponents differ in size and screening history, so their
relative frequencies give no calibrated estimate of predictive gain.

| Centers \(p\) | Neither neighbor prime | One | Both | Total |
|---|---:|---:|---:|---:|
| Known Mersenne primes above the exponent split | 7 | 6 | 1 | 14 |
| Known Mersenne composites | 1,241 | 814 | 105 | 2,160 |
| Archived candidates | 1,351,613 | 850,301 | 127,892 | 2,329,806 |

Only \(p=43112609\) has both neighbors prime among the 14 discoveries.
Restricting to centers with both neighbors visible in the same row gives
1 of 11, 85 of 1,687 and 109,756 of 2,000,519 respectively.

### Matched historical rows

For each of the 14 discoveries, I took its upper-half viewer row and
listed all prime exponents congruent to that discovery's exponent
modulo eight, including the discovery itself. The row limits the
difference in size to 32,766. The congruence preserves the low three
bits. I tested both arithmetic neighbors at distance 2,310, allowing
them to cross row boundaries. The progression sieve and FLINT agreed
on every center and endpoint.

The 14 rows were distinct. Of 6,508 prime centers, 435 had two prime
neighbors. Let \(r_i\) be this fraction within row i. Drawing one prime
center uniformly and independently per matched row gives
\(\sum_i r_i=0.93115\) expected matches and
\(1-\prod_i(1-r_i)=61.88\%\) probability of at least one.
The historical count of **one** is ordinary under this comparison.
These controls match size and residue. Actual search histories and
screening effort can differ within a row. [Replay](grid_census_diagonal.py)

### Selection limits

Let \(K>0\) be the unknown number of winning inputs among \(N\)
candidates. For a subset of size \(m\) containing \(k\) winners, the
ratio of one-draw success probabilities under uniform sampling is
\(Nk/(mK)\le N/m\). Even granting every winner to the 127,892 centers,
that is at most **18.217×**. Requiring both neighbors to be in the
candidate archive as well leaves 19,705 centers, with an analogous
ceiling below **118.235×**. These ceilings apply to each rule on its own.
The original independent
GIMPS model gives a 4.1985% chance for testing all 127,892 centers,
with screening credit and no extra credit for spacing. The estimated
49,990,658,723,351 remaining steps take 10,604.82 T4-years at the
[common extrapolated rate](grid_census.md).

One calculation used a segmented prime sieve and checked the sparse
tail directly. A second read the first columns of 29 archived reports
and tested the neighboring integers with FLINT. Sorted little-endian
32-bit center lists matched by SHA-256 for both subsets. The replay
checks both digests and runs the installed viewer worker unchanged.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_diagonal.py
~~~
