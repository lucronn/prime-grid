# One 13-prime line has both ends fixed by its neighbors

Among the [596 windows](prime_thirteen.csv), just **one** has neighboring
primes that force both immediate extensions to fail by local divisibility.
Start at **173,191,091** and add **22,912,890** at each row. Seven of
the eleven side primes suffice. In any translation keeping these seven
marks and the center line prime, the preceding center is divisible by 19
and the following center by 17. The [original 35-prime square](prime_thirteen_positions.md)
allows a locally admissible extension to fifteen.

## A proof with seven neighbors

Let the 13 centers be a + rD for r = 0 through 12 and D = 22,912,890.
A neighboring position (r, x) has value a + rD + x. The table uses
zero-based rows. The equivalent center row modulo p is r + x/D modulo p.
Here D is 1 modulo 17 and 11 modulo 19, with respective inverses 1 and 7.

| r | x | Side prime | Row mod 17 | Row mod 19 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | +2 | 196,103,983 | 3 | 15 |
| 2 | +2 | 219,016,873 | 4 | 16 |
| 3 | −4 | 241,929,757 | 16 | 13 |
| 3 | +2 | 241,929,763 | 5 | 17 |
| 4 | −4 | 264,842,647 | 0 | 14 |
| 9 | +6 | 379,407,107 | 15 | 13 |
| 12 | +2 | 448,145,773 | 14 | 7 |

The centers cover rows 0 through 12 at both primes. The side marks
cover 14 through 16 modulo 17. Only **row 13** remains for a multiple
of 17. Modulo 19 the marks cover 13 through 17. Only **row 18**, which
is −1, remains for a multiple of 19. Thus a must be 4 modulo 17 and
11 modulo 19. In the saved window the two breaks are

- a − D = 150,278,201 = 19 × 7,909,379
- a + 13D = 471,058,661 = 17 × 27,709,333

For small starts, a prime a through 13 divides the next term. If a = 17,
the mark (4, −4) is a proper multiple of 19. If a = 19, the mark
(9, +6) is a proper multiple of 17. Hence a > 19 and every marked
value exceeds both divisors. A preceding center equal to 19 would
give a = D + 19, or 3 modulo 17, contradicting the required residue 4.
This proves both breaks for every translation to positive primes.

### Why seven are necessary in this square

Even keeping all eleven side marks, the only prime covering every
residue upon appending a center is 17. Upon prepending one it is 19.
This follows by checking the primes up to 25, the number of marked
positions after extension. A subset can only lose coverage.
The three required rows 14, 15 and 16 modulo 17 force (12, +2),
(9, +6) and (3, −4). The last two already cover row 13 modulo 19.
Rows 14 and 16 modulo 19 force (4, −4) and (2, +2).
Two choices remain for each of the last two rows.

- Row 15 modulo 19 requires (1, +2) or (5, −4).
- Row 17 modulo 19 requires (3, +2) or (7, −4).

These choices give exactly four shortest local certificates. Seven
is a minimum for this observed square at its own step.

## All 596 windows at their observed steps

Keep each positive mark in the square and let the first center vary.
A placement is *locally admissible* when its offsets miss at least
one residue at each prime. For any finite list of primes, the Chinese
remainder theorem then gives translations avoiding them simultaneously.
Actual simultaneous primality of a new translation is a separate question.
For a proposed extension by k terms test all k + 1 ways of putting them
before and after the original thirteen.

Both immediate extensions pass separately in 575 windows. Eleven
windows forbid only the next center, nine forbid only the previous
one, and one forbids both. Testing through length sixteen gives
one maximum of thirteen, six of fifteen and 589 of at least sixteen.

| First center | Step | Local maximum through 16 | Fewest side marks to exclude 16 | Choices at that minimum |
| ---: | ---: | ---: | ---: | ---: |
| 11,000,111 | 24,384,360 | 15 | 6 | 1 |
| 14,933,623 | 30,030 | 15 | 4 | 2 |
| 59,217,421 | 3,843,840 | 15 | 4 | 2 |
| 77,847,713 | 13,723,710 | 15 | 4 | 1 |
| 173,191,091 | 22,912,890 | 13 | 5 | 8 |
| 189,932,921 | 15,435,420 | 15 | 6 | 2 |
| 431,465,543 | 8,138,130 | 15 | 5 | 1 |

## When does a quartet need a vertical triple?

The original square had nine four-mark subsets blocking more spacing
classes than its [L](prime_thirteen_positions.md#how-does-the-l-compare-with-the-other-four-prime-patterns).
All nine contained three consecutive marks down one column. Across the
whole 13 × 13 geometry the exact threshold is **five** blocked classes.
Four classes can be blocked even without two vertically adjacent marks.

Score a quartet by the number of m modulo 323 for which D = 30,030m
admits the thirteen centers and four marks locally but excludes all
four extensions to sixteen. Keep the orientation and let m vary
independently of where a quartet was observed. The score of the L is 3.

| Score | Shapes without a vertical triple | Shapes with a triple | Observed occurrences without | Observed occurrences with |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 505,693 | 18 | 100,171 | 6 |
| 1 | 14,284 | 196 | 2,898 | 79 |
| 2 | 2,324 | 2,104 | 456 | 1,052 |
| 3 | 284 | 776 | 42 | 348 |
| 4 | 169 | 492 | 62 | 185 |
| 5 | 0 | 84 | 0 | 43 |
| 6 | 0 | 76 | 0 | 66 |

The 62 score-four counterexamples occur in 45 windows. The 66
score-six occurrences span 54 windows. Only one score-six occurrence
actually blocks its own spacing. In the window starting at 77,847,713
the marks at x = −4 on rows 2 through 5 block m ≡ 33, 134, 147, 250,
267 or 317. Its multiplier is 457 ≡ 134.

### A counterexample that occurs twice

At a = 2,280,917 and D = 870,870 take the primes **4,893,521** and
**6,635,261** on the left edge, then **8,377,013** and **10,118,753**
on the right. These are (3, −6), (5, −6), (7, +6) and (9, +6).
The identical pattern recurs at a = 17,746,277 and D = 6,726,720.
It blocks m ≡ 163, 201, 265 or 303. Neither observed step belongs
to those four classes.

The same proof covers eleven patterns. Choose r from 0 through 10.
Put two marks on the left at r and r + 2, then rotate by a half turn
to place the two right marks at 10 − r and 12 − r.
For a sixteen-term extension let t range from 13 to 16. Its missing
rows are t modulo 17 and the triple t, t + 1, t + 2 modulo 19.
The four side marks can cover at most two such triples modulo 19,
and then they correspond to adjacent t.

Reflection in the center sends a projected row u to 12 − u.
Modulo 17 the missing rows are paired as {13, 16} and {14, 15}.
Covering all four would already rule out thirteen. To block every
extension the marks must cover {13, 16}, leaving the adjacent pair
{14, 15} for the other prime. The left pair must therefore begin at
projected row 11 or 16 modulo 17. Starting it at 13 or 14 would
cover both pairs after reflection. Modulo 19 the marks must cover
14 through 17, forcing the left pair to begin at 14 or 15.
All four required starts differ from r, so each determines one nonzero
multiplier residue at its prime. Combining the two choices at each
prime gives exactly four classes. A step divisible by either prime
cannot block all placements here.

### Why four consecutive side marks attain the maximum

For any of the six even side columns, take four consecutive rows
starting at r from 0 through 9. Their projections at either prime
form a four-row interval. Modulo 17 a start at 13 eliminates the
initial thirteen and is excluded. Starts 12 and 14 leave one end
of the missing rows uncovered. Each allows two starts modulo 19
covering the required triple. Starts 11 and 15 leave two adjacent
ends uncovered. Each allows one start modulo 19 covering both
triples. Other starts leave at least three placements open, beyond
the capacity of four marks modulo 19. All required projected starts
exceed r, so 2 + 2 + 1 + 1 = 6 classes work for every one of the
sixty vertical four-runs.

## Reproduction and scope

The [script](prime_thirteen_obstruction.py) expands the saved run census
into windows, including overlaps. It checks primality by deterministic
Miller–Rabin in this range and rechecks every positive mark by trial
division. For each proposed extension it tests the occupied residues
for all primes up to the number of marks. Larger primes have a missing
residue by cardinality.

For quartets, parity leaves six possible side columns. Modulo three
the center and sides must miss a residue, leaving either {−6, −2, 4, 6}
or its reflection. Both lists leave an unused residue modulo five
even with the center. Larger primes dividing the step have room by
cardinality of the columns. Thus there are exactly
2 × C(52, 4) − C(26, 4) = 526,500 shapes. Reflection negates m and
preserves the score. At 17 and 19 a mark (r, x) covers missing row t
precisely when (t − r) × 30,030m ≡ x. The script records these solutions
as bit sets, removes classes precluding the original thirteen, then
intersects the four extension failures. A separate replay enumerating
both orientations and allowed first residues directly at each prime
reproduced the complete score table.

Run from the research directory with Python 3.14.6 and the standard
library.

~~~sh
/usr/bin/time -l nice -n 19 python3 -B prime_thirteen_obstruction.py
~~~

The M4 check used 2.01 CPU seconds, 2.15 elapsed and 21,250,048 peak
resident bytes. The independent quartet replay took 1.58 CPU seconds,
1.59 elapsed and 17,448,960 peak resident bytes. Exploratory runs
were additional. Both used one low-priority thread. GPU and Colab
usage was zero. These results concern ordinary integer patterns.
They eliminate zero tests from the prize search.
