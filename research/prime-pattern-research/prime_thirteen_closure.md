# Rebuilding the line by reusing prime averages

**Two primes generate exactly the original thirteen.** Begin with
**14,693,383** and **15,654,343**. In each round average every pair
of distinct numbers you have, keeping all prime results for the
next round. After five rounds the thirteen new values are precisely
14,933,623 through 15,293,983 in steps of 30,030. The process then
stops. The same rule applies at every step, with no selection of
which prime averages to keep.

[Replay the five rounds](prime_thirteen_closure.html#original-two)
· [Use the six side primes](prime_thirteen_closure.html#original-six)
· [Inspect a matching grid with zero prime centers](prime_thirteen_closure.html#empty-two)

Three outside primes can also generate **all 35 prime cells**,
including the 22 neighbors. [Trace the square](prime_thirteen_square_seeds.html#three)
· [Proof that three are necessary](prime_thirteen_square_seeds.md)

## The five rounds

Write P(i) = A + iD, with A = 14,933,623 and D = 30,030.
The starting primes are P(−8) and P(24). Their first average
is P(8) = **15,173,863**. Averaging that with the smaller starting
prime gives P(0), the top of the line. The table counts positions
from one as in the viewer. The formulas use indices from zero.

| Round | New positions | How the indices arise |
| ---: | --- | --- |
| 1 | 9 | Average −8 and 24 to get 8 |
| 2 | 1 | Average −8 and 8 to get 0 |
| 3 | 5, 13 | Average 0 with 8 and 24 |
| 4 | 3, 7, 11 | Bisect the three gaps between 0, 4, 8 and 12 |
| 5 | 2, 4, 6, 8, 10, 12 | Bisect all six remaining gaps |

The earlier [eight-prime minimum](prime_thirteen_slopes.md)
applies when all thirteen must appear in the first round. Reuse
allows two, the minimum possible to form a pair.

### Why it stops

The fifteen values make 105 distinct unordered pairs. **41**
averages belong to the thirteen. Another **54** are even and
greater than two because their indices have opposite parity and
D/2 is odd. The remaining **ten** are all composite. Here are
divisors anyone can check by multiplication.

| Index | Average | Divisor | Index | Average | Divisor |
| ---: | ---: | ---: | ---: | ---: | ---: |
| −4 | 14,813,503 | 179 | 13 | 15,324,013 | 19 |
| −3 | 14,843,533 | 17 | 14 | 15,354,043 | 17 |
| −2 | 14,873,563 | 101 | 15 | 15,384,073 | 59 |
| −1 | 14,903,593 | 29 | 16 | 15,414,103 | 157 |
| | | | 17 | 15,444,133 | 37 |
| | | | 18 | 15,474,163 | 89 |

Four other primes lie on the same spacing between the seeds,
at indices −5, 21, 22 and 23. None can appear first among
these four since every available pair has just been accounted for.

### Why five rounds are necessary, even with off-line primes

For two seeds x < y, every value after r rounds has the form
x + j(y−x)/2ʳ, by induction on taking averages. Thus three rounds
allow only seven interior positions. In four rounds there are
fifteen. Thirteen equally spaced interior targets must occupy
consecutive positions because twelve gaps of size two cannot
fit. This forces the seeds to have indices (−1, 15), (−2, 14)
or (−3, 13). The table above excludes every one of them.

The five-round solution is unique for this line, even allowing
auxiliary primes. On a subdivision into 32 parts, the target
step spans at most two parts. Two would put the seeds 16D
apart. If the displacement from the first seed to A were an
odd multiple of D/2 that seed would be even, and an even
multiple gives the four-round placements already excluded.
With a one-part step the seeds are on the extended line 32
indices apart. Checking all 19 placements, the only pair
of positive primes that generates the targets within five
rounds is (−8, 24).

## How often this happens

Across [596 windows](prime_thirteen.csv), **18** admit two
outside primes whose unrestricted averages add exactly the
thirteen target primes and stop. Sixteen take four rounds.
The two five-round examples are the original and the line
starting at 125,251,669 with step 6,396,390 and seed indices
−4 and 28. Allowing seeds beyond the original grid, each of
the 18 has exactly one such pair. The counts refer to windows.
Overlapping windows can belong to one longer run.

There is a finite proof that the count covers every possible
positive seed pair, at any distance and any number of rounds.
Temporarily discard every outside average. The first new index
m must come from the two seeds, then a different index n must
use m and one seed. The seed indices are therefore 2n−m and
3m−2n, both integers. Their
separation is 4|m−n|, at most 48. Since a difference
of one between consecutive targets
must equal a dyadic fraction of this integer separation,
the separation is a power of two. Only 16 and 32 can fit.

Enumerating these placements gives exactly seven possibilities
before checking seed primality. Each entry below gives both
indices. The [second enumeration](prime_thirteen_closure_check.py)
instead solves for the seeds from m and n directly.

| Rounds | All seed indices allowing target-only reconstruction |
| ---: | --- |
| 4 | (−3, 13), (−2, 14), (−1, 15) |
| 5 | (−16, 16), (−12, 20), (−8, 24), (−4, 28) |

These patterns give **98** prime seed pairs on **87** windows
if outside results are discarded. Checking every pair in
each final set of fifteen for any further prime reduces this
to the 18 exact cases. This test also rules out an extra
prime earlier, since every earlier pair is in the final set.
[Classification and divisors](prime_thirteen_closed.py)

When extra primes may be generated and reused, the number of
successful windows grows to **219** through eight rounds.
The complete bounded search keeps every candidate subdivision
that can contain the targets. In the first implementation
reduce the common power-of-two denominator until the first
index or stride is odd. The tick then has to be an even
integer, since the corresponding displacement between odd
primes is even. The second implementation uses all 256 parts
and allows fractional ticks when the actual values are integral.
Both check all **524** successful (window, pair) combinations.

| Rounds | Windows first completed | Pairs completing in this round |
| ---: | ---: | ---: |
| 4 | 31 | 31 |
| 5 | 104 | 144 |
| 6 | 27 | 103 |
| 7 | 15 | 81 |
| 8 | 42 | 165 |

The remaining 377 windows have no solution in eight rounds.
The search places no upper bound on how many may work later.

## The 13 × 13 square

Within the original square we can start with **five** of
its 22 prime side cells. All four corners are required. For
the fifth, choose the left edge of row 5 or the right edge
of row 9, counting rows from one. Each solution takes three
rounds. Either edge of row 11 also works, in five rounds.

Choose **both** the left edge of row 5 and the right edge
of row 9 with the four corners. The following six primes
rebuild the whole line in **two** rounds.

| Left edge | Row | Right edge | Row |
| ---: | ---: | ---: | ---: |
| 14,933,617 | 1 | 14,933,629 | 1 |
| 15,053,737 | 5 | 15,173,869 | 9 |
| 15,293,977 | 13 | 15,293,989 | 13 |

Every left-right average is one of positions 1, 3, 5, 7, 9,
11 or 13. All seven occur. The second round fills the six gaps.
Three sets of six finish in two rounds on this square. This is
the only one across all 596 squares whose first round gives
precisely those seven positions. [See the two rounds](prime_thirteen_closure.html#original-six)

**Proof of the minimum.** Within a square the step is large
enough that row and column coordinates must average separately.
To reach a center from side primes needs opposite offsets.
Odd offsets give even numbers, and one side at either ±2 or
±4 is divisible by 3 since D is divisible by 3. Only ±6 works.
At the first and last rows the two corners on each row are
necessary. No corner can itself arise from two different
points of the square. The four corners alone stay on row
indices divisible by three under integral averaging. Thus a
fifth input is essential. The argument still works if new
prime side cells can also be used, since an extreme column
can only be generated within itself.

Only the original and the square starting at 193,152,983
with step 15,825,810 have four prime corners. Both permit
five inputs. In every other square even all the side primes
together reach at most eleven centers. The [square search](prime_thirteen_closure_sides.py)
compares a coordinate traversal with direct integer reflection.

## Do the outside clues predict a new line?

The two outside seeds and six square seeds give eight
positions that can be checked without looking at the line.
In the original grid **802** placements at step 30,030 have
all eight prime. Just one has thirteen prime centers. **Ten
have zero**. Even requiring the same ten composite averages
in the table above leaves 36 placements including both extremes.

At **369,694,883** all eight outside primes and all ten
composites match, yet every center is composite. The two
seeds are 369,454,643 and 370,415,603. Their first average
is 369,935,123 = 4,513 × 81,971. The following divisors witness
all thirteen failures, from top to bottom.

    8263, 163, 8429, 19, 1361, 29, 41, 89, 4513, 47, 239, 17, 1597

[Compare the grids](prime_thirteen_closure.html#empty-two)

In two higher ranges the eight prime clues failed the
predeclared test. Of 346 matches the best line contained
seven primes. After screening all eight clues and each
center through 719, the fraction of surviving centers that
were prime was lower in both panels when all eight clues
were prime. The controls have at least one composite clue
despite passing the same screen.

| Range, inclusive | Eight-prime placements | Prime centers among survivors | Controls |
| --- | ---: | ---: | ---: |
| 1–536,838,145 | 802 | 3,110 / 4,657 (66.78%) | 114,560 / 186,812 (61.32%) |
| 9,126,248,466–9,663,086,610 | 183 | 518 / 1,016 (50.98%) | 91,905 / 178,126 (51.60%) |
| 9,663,086,611–10,199,924,755 | 163 | 439 / 899 (48.83%) | 92,464 / 180,397 (51.26%) |

The original range includes the example used to select the
pattern and a wide mix of prime densities. Counts include
repeated center occurrences. The two higher panels support
retiring this rule for ranking. Each generated value still
requires a primality check. There is no measured saving for
the 100-million-digit search.
[Translation search](prime_thirteen_closure_blind.py)
· [Independent search](prime_thirteen_closure_blind_check.py)

## The closest pair leaves a second set of thirteen

Minimize the larger distance that either seed extends past
the line, with all prime intermediates allowed. The unique
closest pair is **14,900,023 and 15,330,103**, extending 33,600
and **36,120** respectively. It reaches the thirteen in round
15 with 483 primes then known. It stops at 510 primes after
22 rounds.

Write y−x = 2ˢg with g odd. Every integer produced is congruent
to x modulo g by taking averages. All values are odd, so
the congruence holds modulo 2g. A seed of 2 cannot start
the process with an odd prime. Consequently 2g divides D
and A−x. Enumerating these constraints through the winning
radius gives 5,947 possible pairs, 183 with both seeds prime
and 25 with prime first average. All other 24 stop with at
most six primes. A second scan checks candidate gaps by the
reduced denominator of D/(y−x).

Here y−x = 2,048 × 210. Number the 2,049 possible positions
by j, with value 14,900,023 + 210j. Of 549 primes, **39**
are missing at the end. Start again with all 549 and repeatedly
remove any nonseed prime with no pair of distinct remaining
parents. This rules out 26. Each of the other thirteen has
a possible parent pair, but
their dependencies prevent any of them from appearing first.

    1929, 1932, 1934, 1966, 1967, 1968, 1969, 1971, 1976, 1983, 1990, 1994, 2012

These indices give a separate set of thirteen primes with
irregular spacing beyond the end of the original line. To generate the set from the 510 known
primes, just one of the thirteen works as a single extra
input, **15,314,983** at index 1976. The other twelve follow
in six rounds. After removal, 1976 can only be the average
of 1969 and 1983. In turn 1983 needs 1976 and 1990. One of
1976 and 1983 must therefore be supplied. Adding 1983 alone
produces just 1934 and 1966. With 1976 the new indices are

    2012
    1929, 1932, 1994
    1968, 1990
    1966, 1983
    1934, 1967, 1971
    1969

The count of thirteen here is a follow-up observation.
[Closest pair](prime_thirteen_closure.py) · [Missing positions](prime_thirteen_closed.py)
· [Independent verification](prime_thirteen_closure_check.py)

## Reproduction

Use Python 3.12 with gmpy2 2.3.2, python-flint 0.9.0 and
NumPy 2.5.5, assertions enabled. Run in this directory.

    python -B prime_thirteen_closure.py
    python -B prime_thirteen_closure.py --panel
    python -B prime_thirteen_closed.py
    python -B prime_thirteen_closure_sides.py
    python -B prime_thirteen_closure_check.py
    python -B prime_thirteen_closure_blind.py
    python -B prime_thirteen_closure_blind_check.py

The seven final runs used about 11.1 CPU seconds in total
on one low-priority M4 thread with peak resident memory
51,511,296 bytes. Development and browser checks were additional.
The two translation searches agree on the sorted starts,
center counts and ten-composite flags in every panel. The
offline viewer passed arithmetic checks for all 86 displayed
pairs and navigation checks at 320, 375, 850 and 1,360 pixels.
No GPU, Colab or reserved labels were used.

## Plan before the search · December 23, 2026

Start with two distinct primes outside the thirteen target values.
In each round retain every known prime and add any prime that
is the exact arithmetic mean of two different previously known
values. All generated numbers, even those off the line, may feed
a later round. Require positive integers and check every generated
prime. Measure the least possible number of rounds to recover all
thirteen, and separately the least possible extension
R = max(A − x, y − B) beyond the target interval [A,B], where
the seeds are x < y. Record ties. This is a reconstruction problem
on ordinary primes. The decision to retain an average requires
a primality check.

First try the saved line A = 14,933,623 and D = 30,030. Check
the sharp geometric limit of four rounds on all 596 previously
enumerated windows, allowing seeds beyond the original grid.
Try increasing the round budget up to eight for all windows.
Use the common dyadic lattice to avoid searching arbitrary pairs.
Check the minimum R on the saved line with no round cutoff.
Start with R up to 12D and extend if affordable. If two seeds
fail there, try the next size and look for a short certificate.
Compare with requiring every generated value to lie on the line.
For the original 13 × 13 square, ask how many of its 22 side
primes are necessary if the averages may be reused. Check the
other windows under the same rule where affordable.

Use a second enumeration for claimed optima and verify positive
examples by direct primality checks. Measure one low-priority CPU
thread, no cloud or GPU. Distinguish exact geometric and arithmetic
results from predictive evidence. Keep any comparisons descriptive.

## Follow-up after the depth and radius runs

The fastest saved pair uses indices −8 and 24. It has produced
only the thirteen desired values after five rounds. Check the
stronger condition that even unlimited reuse gives **exactly**
the thirteen new primes. Count such seed pairs over all positive
primes for all 596 windows, without any round or extension cap.
Also count pairs if off-line values are discarded before reuse.
For the closest pair (14,900,023 and 15,330,103), compare the final
closure with every prime on the necessary lattice from seed to seed.
Look for an exact explanation of any holes. Check the two forms
of closure with different enumeration methods. Inspect the interaction
with the small square and how many of its eligible six-seed solutions
yield every alternating row on the first pass. These are follow-up
descriptions chosen after observing the first results.

## Blind translation check before counting

Test whether the two-seed and six-side constructions together
identify further prime centers. Keep D = 30,030 and use the
eight outside offsets −8D, 24D, ±6, 4D−6, 8D+6, 12D±6 from A.
Require the complete interval from A−8D to A+24D in a single
panel. Compare [1,N], (17N,18N] and (18N,19N], N = 536,838,145.
The first includes the selected original and is descriptive.
Use one orientation. Require every outside value to be prime.
Count all matches by how many of the thirteen center positions
are prime, plus those where all ten blocked odd averages of
the original are composite. Record the first counterexample
with zero primes down the middle if one exists.

For a comparison, first screen all eight offsets by every prime
through 719, keeping a prime equal to its divisor. Among these
placements compare center positions surviving the same screen
for fully prime outside clues versus all other placements.
Use the fraction of such surviving center positions that are
prime, with multiplicity, weighted equally by position occurrence.
Require positive differences in both higher panels for further
consideration. This is an exploratory check, with overlapping
windows and shared positions. A positive result would still need
a separate test for sampling variation, dependence and cost.
Verify the complete prime-clue matches using a separate search
and check the scores with different primality and sieve logic.
