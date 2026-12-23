# How many 13-prime columns can stand side by side?

## Protocol · December 23, 2026

Keep the saved line, the [original census](prime_thirteen.csv) and its
cutoff of 536,838,145. Use ordinary increasing integers with row step
d, 13 rows and 13 consecutive integers per row. Exclude folded images,
reversals of rows and cropped runs. Count every 13-term window inside a
longer run. A full column has 13 primes. A set of columns is locally
admissible if for each prime p some translation avoids every multiple
of p on the selected cells. This tests an obstruction, with no assumption
that simultaneous primality follows.

1. At d = 30,030 predict gaps 8 and 10 as the only possible horizontal
   separations for two full columns. Prove it with the forbidden row
   modulo 17, including small prime exceptions. Check the forced rows
   on all four flanking columns of the saved square.
2. For two through five columns, normalize the leftmost offset to zero
   and keep reflections distinct. Determine the first locally admissible
   step, the number of qualifying steps in the grid's step range, and
   which gaps work. Check by direct residues and a separate row-based
   test. For the maximum within the step range, construct explicit
   translations witnessing every local condition. Check small starts
   before drawing conclusions about exact prime patterns.
3. Recount the 596 centered squares and all sideways placements. For a
   single companion column, count the largest number of primes and
   the longest consecutive run, both on the saved square and across
   the original grid. For two actual complete progressions with the
   same step anywhere in this census find the minimum positive difference
   between their first terms. Exclude shifted copies of the same run.
   Verify extremal cases independently. Compare direct primality tests
   and a separate sieve or trial division.

These are exact finite comparisons and a local divisibility test.
They make no claim about new candidate yields or the prize cost.
Use one low-priority CPU thread. No GPU, Colab or new prize labels.

## Follow-up before counting shorter rectangles

At step 30,030 a full middle column forbids every second complete
column in the same square. Widen the crop or stagger the starting
rows to test the limits of this statement. For three aligned columns,
find the narrowest locally admissible crop. For full columns at any
row shifts within thirteen positions horizontally, count patterns
with a common row and maximize common height. Check the twin-prime
gap of two separately. Use both blocked residues and circular gaps.

Then hold the step fixed and release the requirement of thirteen
rows. Over 1 through 536,838,145, find the greatest number of
consecutive rows with the same m prime positions (m from one to
five), allowing any horizontal span up to 12. Count each block by its
leftmost and smallest prime and exact column offsets, independent of
where a 13-column frame could be drawn. Record all ties by height,
the earliest witness, and the greatest product of width in primes
and height. Test the saved square against these records. Compare
with local ceilings and independently check the maxima and absence
of taller blocks using a second sieve and opposite intersection order.
This is an arithmetic count, including row wraps when viewed on a
particular display. Require a height of at least two, so every site
must be coprime to 30,030. Include the gap-two (twin prime) special
case in the two-column count.

## Prediction before the two new panels

The original seven-row winner has gap eight. Test whether that gap
has a transferable advantage for shorter stacks, and whether the
geometry predicts the frequencies of two-column blocks. Use panels
(3N, 4N] and (4N, 5N], N = 536,838,145, beyond the earlier three
line panels. Split each panel into 32 consecutive blocks of nearly
equal length. Use only starts with all seven rows and all offsets
through 12 inside their block, for identical opportunities. Count
gaps 2, 4, 6, 8, 10, 12. Four consecutive pairs are primary for
sample size. Heights five through seven are descriptive.

For each height h compare the normalized Hardy–Littlewood local
weights with equal gap weights and with only the six primes dividing
30,030. Use exactly the primes dividing differences of two sites.
The leading prediction is the gap of greatest weight, breaking ties
by smaller gap. For success require higher mean log score per
four-row occurrence than both references in both panels, a positive
lower 95% block-bootstrap bound on the pooled log advantage over the
six-prime reference, and more hits for the predicted top gap than the
mean gap in each panel. For the direct gap-eight question require
above-average counts in both panels and a positive lower 95% bound
on its pooled advantage over an equal share. Use 10,000 bootstrap
draws within panels, seed 3003013. Check an exposure-matched shuffle
of gap labels within blocks against equal weighting. Treat intervals
and shuffles as diagnostics, since divisibility ties nearby integers
together. These tests estimate pattern frequency per checked start.
No projection to individual prime odds or search time.

## The single line and the seven pairs

**The only column of 13 at step 30,030 has a forced gap in every
neighboring column.** The same scan contains a unique pair of
columns that stay prime together for seven rows. The pair starts
at **13,064,633 and 13,064,641**, eight places apart. In each row
these are consecutive primes. The single column wins on height,
while the paired columns contain one more prime in their repeated
pattern.

![The saved line and the seven pairs](prime_thirteen_figure.png)

| Row | Left prime | Right prime |
| ---: | ---: | ---: |
| 1 | 13,064,633 | 13,064,641 |
| 2 | 13,094,663 | 13,094,671 |
| 3 | 13,124,693 | 13,124,701 |
| 4 | 13,154,723 | 13,154,731 |
| 5 | 13,184,753 | 13,184,761 |
| 6 | 13,214,783 | 13,214,791 |
| 7 | 13,244,813 | 13,244,821 |

If a is the left member of any pair, the odd intervening
numbers a+2, a+4, a+6 are divisible by 5, 3, 7 respectively.
All even intervening numbers exceed two. The same divisibility
persists because every row adds a multiple of all four primes.
In fact the two highlighted values are the **only primes in
[a−3, a+13]** on each of those seven rows. Direct division
checked all 119 sites. The left run extends one row above and
two below, for ten primes. The right run has exactly seven.

### Why the saved column forces four breaks

Let a be the first entry in a column. Since 30,030 is 8 modulo
17 and 8 has inverse −2, its row of divisibility by 17 is
i = 2a modulo 17, counting from zero. For a full 13-prime
column that row has to fall in {13,14,15,16}. The one possible
exception a = 17 fails at row four since 120,137 = 19 × 6,323.
Two full columns with positive horizontal difference x therefore
require 2x within three places of zero modulo 17. The only even
gaps through 12 passing this test are **8 and 10**. Both omit at
least one residue at every prime. Neither fits beside a line
in the middle of a 13-column crop.

For a = 14,933,623 the residue modulo 17 is 7. Of the twelve
neighboring columns, eight are entirely composite by divisors
of 30,030. The four others each contain a forced multiple of 17.

| Offset | Row counting from 1 | Multiple of 17 | Primes in column |
| ---: | ---: | ---: | ---: |
| −6 | 3 | 14,993,677 | 5 |
| −2 | 11 | 15,233,921 | 5 |
| +4 | 6 | 15,083,777 | 7 |
| +6 | 10 | 15,203,899 | 5 |

The [neighbor scan](prime_thirteen_parallel.py) checked all 25
offsets from −12 to 12 around the 596 windows with both FLINT
and trial division. The saved square is the sole 35 among 7,748
placements. Its strongest second column has seven primes, three
consecutive. Over the 596 centered squares the best companion
reaches **nine** at offset +2 from the line starting at 100,654,511,
step 24,474,450. Letting the line move sideways adds a second nine
at offset −10 from 68,168,921, step 17,477,460. The longest
consecutive companion is six in both comparisons. The closest
two complete windows from different runs with equal step start
400,302 apart at 46,883,579 and 47,283,881, step 2,462,460.

## What changes if we vary the spacing?

For m columns at offsets X, the 13m sites have differences
i d + x from the top left prime with i from 0 to 12 and x in X.
For each prime p up to 13m they must omit a residue to avoid a
fixed divisor. Larger primes cannot be covered. At a prime
missing from d an independent test multiplies the offsets by
the inverse of d and sorts them modulo p. Each point then covers
13 consecutive residues. A cyclic gap greater than 13 is necessary
and sufficient to leave a hole. If p divides d, check X directly.
The Chinese remainder theorem combines the separate permitted
starts into one translation. This establishes only local feasibility.

With two full columns the larger first prime exceeds 13, so
30,030 divides d. The smaller first prime is at least 13, or its
own row index gives a multiple of itself. A first prime equal to
13 would divide the entire column. The only remaining exceptions
to a fixed-divisor obstruction have first term a prime from 17
through 61. The [calculation](prime_thirteen_parallel.py) checked
all 511,632 such starts and steps through 1,280,359,080 and found
zero full columns. For more than five columns, parity leaves at most
seven odd positions. At least two of seven are divisible by three.

| Full columns | Least locally possible step | Offsets at that step, up to reflection | Allowed steps in range | Of these, with center |
| ---: | ---: | --- | ---: | ---: |
| 2 | 30,030 | 0,8 or 0,10 | 1,177 | 743 |
| 3 | 1,531,530 | 0,4,10 | 93 | 41 |
| 4 | 30,120,090 | 0,2,6,8 | 2 | 2 |
| 5 | 1,280,359,080 | 0,2,6,8,12 | 0 | 0 |

The range comprises the 1,489 multiples of 30,030 that can fit
thirteen rows. A translation passing the local tests may lie
outside the grid. To include the middle column in a pair, the
minimum rises to 60,060. The second four-column step is 37,777,740
with offsets 0,4,6,10. The only possible five-column patterns are
the two reflections already seen in the [densest squares](prime_squares.md).
Both require 17 and 19 in the step in addition to 30,030. The
first allowable multiple of 9,699,690 is 132. The exact proportion
of multiples of 30,030 passing all five-column local conditions is
952,875 / 20,703,589,723 by multiplication of the residue shares.

### Widening the square or shifting a column vertically

With step fixed at 30,030 the locally allowed separations through
26 are 8, 10, 18 and 26. Below span 26, the only pairwise-compatible
triples have offsets 0,8,18 or 0,10,18. Each covers every residue
modulo 29. The first admissible triples are 0,8,26 and 0,18,26,
so **27 columns** is the minimum locally possible width.

Let the right column begin k rows later than the left and x places
to the right. Test a translation by k × 30,030 + x. For x = 2,
the distances of k−4 from zero modulo 17 and k+4 from zero modulo
19 must be at most three and five respectively. Among −12 through
12 this forces **k = 1**. The only possible left start is then
219 modulo 323. A pair of full lines two columns apart that share
any row would have to form twelve consecutive twin-prime rows.
The saved line cannot be either member, by its residue modulo 17.

Allowing arbitrary vertical shifts, at most three complete columns
in thirteen horizontal positions can share any row. Three can
share at most six rows. Two of the three offsets must agree modulo
3, forcing gap 6 or 12 by parity. For these gaps the 17 and 19
conditions force an absolute shift of at least seven rows.
[Two enumerations](prime_thirteen_stagger.py) using bit masks
and pairwise lags followed by circular gaps agree. For three
columns 92 of 5,159 normalized shapes pass, four with six common
rows, including offsets 0,4,12 and shifts 7,0,0. Of 62,600
four-column shapes, 60,171 fail at 17, 2,413 at 19 and the
remaining 16 at 31. These are local limits.

## Shorter prime rectangles in the original grid

At spacing 30,030 the [two scans](prime_thirteen_rectangles.py)
agreed on all 28 possible horizontal patterns. The first packs
vertical columns from the original grid, intersects positions
horizontally and counts consecutive set bits. The second sieves
odd integers with overlap across blocks, intersects consecutive
rows first and checks every offset set at its claimed height
and one higher. Every first witness passed direct trial division.

| Columns | Local height limit | Height in saved square | Greatest observed height | Ties | First number | Offsets |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 16 | 13 | 13 | 1 | 14,933,623 | 0 |
| 2 | 15 | 3 | 7 | 1 | 13,064,633 | 0,8 |
| 3 | 11 | 2 | 4 | 13 | 264,881 | 0,8,12 |
| 4 | 8 | — | 3 | 2 | 8,096,107 | 0,6,10,12 |
| 5 | 4 | — | 2 | 7 | 165,701 | 0,2,6,8,12 |

An isolated row does not meet the two-row minimum. The saved
square has two isolated rows with four primes each. The observed
maxima by number of columns give 13, 14, 12, 12 and 10 prime
sites. Under these rules the unique **seven-by-two** wins. At
gap two the longest stack of twin primes has six rows, with two
examples and the first beginning at 287,237. The local height
limits for pairs at gaps 2, 4, 6, 8, 10, 12 are 12, 8, 11, 15,
13, 9 respectively. The observed heights are 6, 6, 6, 7, 6, 6.

## Fresh tests of the gap prediction

For h rows and gap x, let ν(p) count distinct residues in the
two columns. The relative weight uses p−ν(p) for p ≤ 13 and
(p−ν(p))/(p−2h) for p > 13. All primes exceeding the maximum
difference contribute one in the latter product. Independently
factor each difference x + k × 30,030 for |k| < h. Each prime
above 13 can divide a difference at only one such k, because
2h−2 ≤ 12. It then merges exactly h−|k| residues. The two
methods agreed as rational numbers at all 24 height-gap pairs.

Gap eight puts one column one row away from the other modulo
17, three rows away modulo 19 and one row away modulo 23.
The forbidden residues overlap. For seven rows the fourteen
sites forbid only 8, 10 and 8 residues respectively. For four
rows the model ranks gap six first, while for seven rows it
ranks gap eight first. The underlying Hardy–Littlewood estimate
is heuristic. The [two counting implementations](prime_thirteen_pairs.py)
agreed in all 1,536 cells of the fresh comparison.

| Gap | Predicted share, four rows | Panel A | Panel B | Total |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 10.41% | 192 | 159 | 351 |
| 4 | 10.39% | 180 | 161 | 341 |
| 6 | 21.81% | 405 | 340 | 745 |
| 8 | 17.56% | 334 | 313 | 647 |
| 10 | 19.85% | 384 | 352 | 736 |
| 12 | 19.98% | 368 | 296 | 664 |

Panel A covered 1,610,514,436–2,147,352,580 and B covered
2,147,352,581–2,684,190,725. The common cutoff excludes
180,192 right-edge starts per block. Of 3,484 four-row
occurrences, gap eight took **18.57%**, 1.90 percentage
points above an equal share. Its 95% block resampling interval
for the excess is +0.59 to +3.21 points. Gap six took 21.38%
of hits or 1.283 times the average per gap. It led A, and gap
ten led B. The two leading pooled counts differ by only nine.

Mean log score per occurrence improved by 0.04552 and 0.04447
nats over equal weights, and by 0.02712 and 0.03855 over the
six-prime rule. The pooled gains are 0.04503 and 0.03244, with
95% block intervals [0.03447, 0.05509] and [0.02583, 0.03909].
Zero of 10,000 within-block shuffles reached the observed
gain over equal weighting. Both predeclared four-row criteria
passed. Five rows produced 178 hits, six produced five, and
only one reached seven, starting at 2,476,305,439 with gap
ten. This sample is too small to establish a seven-row winner.

The gain is in finding repeated ordinary prime patterns per gap
checked. All gaps were run to validate it. There is no measured
wall-time gain or evidence of improved single-prime yield in the
prize search. A next test could time a fixed work budget on fresh
ranges against a wheel-only ranking, including preprocessing.

## Reproduction

Use the [same offline Python environment](prime_thirteen.md#reproduction)
and add matplotlib 3.11.2 for the figure. Run each file from this
directory with assertions enabled. One low-priority M4 thread.
These times cover the final individual runs. Development checks
are additional.

| File | CPU seconds | Elapsed seconds |
| --- | ---: | ---: |
| [Column limits and census](prime_thirteen_parallel.py) | 1.40 | 1.59 |
| [Staggered columns](prime_thirteen_stagger.py) | 0.42 | 0.60 |
| [Shorter rectangles](prime_thirteen_rectangles.py) | 2.70 | 2.92 |
| [Held-out comparison](prime_thirteen_pairs.py) | 4.29 | 4.46 |
| [Figure](prime_thirteen_figure.py) | 1.04 | 1.06 |

Peak reported resident memory 187,318,272 bytes. No GPU or
Colab time. The saved data and prize labels were unchanged.
