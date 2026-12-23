# The 13-prime line through 15,113,803

Four additional prime positions force the original line to end
on both sides. The same step of 30,030 gives one diagonal rule
for both breaks. Inside the original square, nine prime pairs
match when the picture turns through 180°.

[See the four marks](#four-extra-primes-force-the-original-line-to-stop-at-exactly-thirteen)
· [Compare the half-turns](#nine-prime-pairs-around-15113803)
· [Reproduce the scans](#reproduction)

## Plan before counting · December 23, 2026

Put the origin at the middle prime c. Rotate a 13 × 13 square
through 180° about that pixel. Count each pair of different prime
pixels that coincide after rotation once. A pair contributes two
matching pixels and the center contributes one. Split out pairs
in the middle column, since every complete 13-prime line already
supplies six. Distinct pairs have distinct distances from c in
the integers. These are three-term arithmetic progressions with
the same middle prime, including the vertical ones.

* For each of the [596 full lines](prime_thirteen.csv) count the
  pairs and check the rank of the [original](prime_thirteen.md).
  Among the lines tying or exceeding its score, also check the
  two corner-to-corner diagonals. Compare their side pairs under
  a shuffle fixing the central line, the cells surviving division
  through 719 and the observed total of side primes per square.
  The rank and shuffle are retrospective descriptions.
* At fixed step 30,030 drop the full-column requirement and
  include every prime center with the whole square inside
  1 through 536,838,145. Include arithmetic row wraps with
  no fold or duplicated centers. Check the joint histogram
  by two sieves and different pair calculations. Verify
  the leaders and the small endpoint cases directly.
* Bound the number of pairs using only local divisibility.
  A set of symmetric distances is locally admissible if the
  center and all selected endpoints together miss a residue
  modulo every prime. Find the sharp bound at the saved step
  with the full line, without that condition and with all 35
  original marks required. Compare the bound over all multiples
  of 30,030 small enough for the grid. Produce local witnesses
  and check them directly. Simultaneous primality is a separate
  question.

Use one low-priority CPU thread, the existing ordinary prime data
and no GPU. The statistics concern this visible pattern. A prize
estimate requires a separate measured effect on prize candidates.

## Additional test after seeing the seven neighboring primes

A separate [obstruction search](prime_thirteen_obstruction.md)
found seven side marks that force a line to break at both ends.
Check the 596 lines independently by taking the greatest common
divisor over possible center residues, or directly by enumerating
missing residues for each prime. Count the minimal certificates
in the exceptional square. Then allow any five side marks inside
the centered frame. Test every multiplier class modulo 17 × 19
for either assignment of the two divisors to the two ends. Can
even a single neighboring column suffice, and does the minimum
spacing itself admit such a construction? Check the possibility
of small prime exceptions. Distinguish a locally possible set of
marks from an example with actual prime values.

## Follow-up after classifying five-mark shapes

There are two locally admissible single-column arrangements at
step 30,030. Neither occurs in the saved square. Look for an
actual five-mark witness in the same 596 lines, first by widening
the frame equally on both sides, then by sampling every h-th
integer in the original 13 columns. Keep the step along the line
fixed in every case. Find the minimum radius and minimum positive
integer h separately. Count each set of five once per window and
retain every tie at the first radius or stride. Bound the checks
at radius 120 and h = 60. Include the two extrapolated end values
in the divisibility argument even if the previous value is negative.

For the original 14,933,623 test the least radius forcing both
breaks, then the least radius achieving the theoretical minimum
number of neighboring prime marks. Its actual endpoints have
smallest divisors 29 and 19, respectively. Check a second possible
certificate using 31 at the far end, and use an explicit translation
argument to address exceptional small primes.

## Four extra primes force the original line to stop at exactly thirteen

Keep the 35 prime positions in the original square. Four additional
primes determine the length of **every translated copy** of this
pattern at step 30,030. They force a multiple of 29 immediately
before the line and a multiple of 19 immediately after it. With just
the 35 original marks, a line as long as fifteen still passes the
[local tests](prime_thirteen_positions.md). The row step and the
relative positions remain fixed throughout. Only the starting number
can change.

![The original square outlined within a wider grid. A, B, C and D fill the missing rows modulo 29 and 19.](prime_thirteen_ends.png)

| Mark | Picture row | Column offset | Prime | Equivalent row mod 29 | Equivalent row mod 19 |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 1 | −20 | 14,933,603 | **18** | 17 |
| B | 2 | −20 | 14,963,633 | 19 | **18** |
| C | 8 | +24 | 15,143,857 | **26** | 17 |
| D | 13 | −14 | 15,293,969 | **13** | 3 |

**Why one diagonal rule works twice.** Put a at the top of the
line and count r from zero. The number at row r and offset x is
a + 30,030r + x. The identity

**2 × 30,030 − 1 = 19 × 29 × 109**

means that this number has the same remainder as the center at row
**r + 2x** for both 19 and 29. A move one column right and two rows
up preserves both remainders. Every prime mark larger than these
divisors therefore rules out a possible row for their multiples.

* Modulo 29 the original 35 positions leave rows 13, 18, 26 and
  28 free. D, A and C remove the first three. The remaining
  row 28 is −1, immediately above the line.
* Modulo 19 the original positions leave rows 13 and 18. B
  removes 18, leaving row 13, immediately below the line.

Because 30,030 is invertible modulo each prime, exactly one row
per period is divisible by that prime. In the actual picture the
two breaks are **14,903,593 = 29 × 513,917** and
**15,324,013 = 19 × 31 × 26,017**. The proof also covers a translation
to small values. Direct tests rule out every prime first center
through 155 for the complete line. A preceding term equal to 29
would put 90,119 = 227 × 397 in the line. If a preceding value is
nonpositive it cannot be a prime either.

### The narrowest frame and the fewest marks

Measure width by the farthest horizontal offset on either side
of the same thirteen rows. The first frame forcing the following
break has radius **18**. The first forcing both has radius **24**,
a 13 × 49 rectangle. Of the 45 side primes there, **15,143,857**
is the only one mapping to row 26 modulo 29. Removing it allows
the preceding position to pass the local tests again. This means
every finite set of primes can be avoided by some translation.
It gives no guarantee that a translated extension is prime.

These minima concern divisibility proofs from the **positive prime
positions**. For an extension to be impossible locally, adding that
position must cover all residues at some prime p. Because the existing
positions are actual large primes, the forcing p must divide the
actual extension value. With at most 59 positions including the
extension, cardinality rules out all p above 59. This leaves only
29 before and 19 or 31 after. Direct residue counts across all
smaller radii check both possible divisors at the far end.

There are two ways to count the marks.

* **Retain the original 35.** Within 24 columns of the center, A,
  C and D are the only ways to fill the respective three missing
  rows at 29. None fills row 18 at 19. Use either B or 14,963,671
  at offset +18 in picture row 2. Thus four extra primes suffice
  and three fail in that frame. To use just three, widen to radius
  **126**. The prime **15,053,617** at offset −126 on picture row 5
  covers row 13 at 29 and row 18 at 19 simultaneously, replacing B
  and D. Its index 4 + 2(−126) is −248. A scan of the intervening
  offsets found no earlier prime filling both gaps in one mark.
  A proof at 31 would need eight extra residues even before
  satisfying 29.
* **Retain just the central thirteen.** A multiple of 29 must be
  forced at the previous term. That takes 28 other residues. The
  center supplies 13, so **15 side primes** are necessary. At radius
  24 there are 7,776 ways to choose one prime for each of the other
  required residues. Exactly **2,160** also force the following break
  at 19. All use A–D and the two original neighbors 15,113,807 and
  15,263,959. Four sets use eleven original neighbors and only A–D
  outside the old frame. All four include the [four-prime L](prime_thirteen_positions.md).

### Five neighboring primes are enough on other lines

For a general 13-term progression with step a multiple of 30,030,
local proofs of the two immediate breaks require distinct primes.
The primes through 13 divide the step. A prime dividing the step
cannot force either break without also dividing all thirteen
centers. Every other prime has one forbidden row per period and
cannot hit both ends, fourteen rows apart. So at least one divisor
must be 19 or larger. There must be **at least five** side marks to
cover 18 residues jointly with the central 13. At the minimum the
two divisors are 17 and 19.

At step 30,030 a particularly simple sufficient pattern is **five
consecutive primes in column +4 on picture rows 6 through 10**.
Their zero-based rows 5 through 9 project to 14, 15, 16, 0, 1
modulo 17 and 13 through 17 modulo 19. This forces the following
term at 17 and the preceding one at 19. The reflected pattern uses
column −4 on rows 4 through 8. Both pass every local solvability
test for the 18 specified prime marks. The original square has
only the middle three of those five +4 marks.

Across all 323 multiplier classes for a step 30,030m, there are
**6,684** combinations of a locally possible five-mark pattern
in the centered 13 × 13 and a class forcing both ends. Exactly
140 classes occur. There are 108 combinations using a single
side column, spanning 54 classes. At m = 1 there are 32 qualifying
sets, two in a single column. To enumerate them choose which
endpoint is divisible by 19, then choose one mark for each of the
five required residues there. Check the three required residues
at 17 and admit a common start at all smaller primes. For a single
column the five row indices must be consecutive since the five
required residues at 19 are consecutive. Direct enumeration of all
such runs matched the count.

**Actual primes.** The [ordinary 13 × 13 census](prime_thirteen_obstruction.md)
found one line with both ends forced, beginning at 173,191,091 with
step 22,912,890. It needs seven neighbors in that frame. In the full
596-line census, 38 lines have endpoints divisible by 17 and 19 in
either order. Recheck their neighbors with two different ways to
change the horizontal scale. Each minimum below occurs once.

| Change | First center | Step | Five positions as (picture row, offset) |
| --- | ---: | ---: | --- |
| Widen to 33 columns, radius 16 | 273,058,243 | 17,777,760 | (2, −6), (2, +16), (3, −6), (4, −12), (5, −12) |
| Keep 13 columns, sample every sixth integer | 85,396,879 | 28,258,230 | (4, −30), (5, −30), (5, +12), (6, −30), (7, −12) |

At the first minimum the five primes are 290,835,997, 290,836,019,
308,613,757, 326,391,511 and 344,169,271. At the second they are
170,171,539, 198,429,769, 198,429,811, 226,687,999 and 254,946,247.
Both examples force 17 before and 19 after. Direct checks covered
all small starts at which a marked value might itself equal a
forcing prime, and the possible preceding 17.

## Nine prime pairs around 15,113,803

![Half-turn matches for the original line and the two leaders at spacing 30,030.](prime_thirteen_rotation.png)

The center **15,113,803** has nine pairs of opposite primes, so a
half-turn matches **19 prime pixels** including the center. Six
pairs lie on the complete line. All three other pairs run across
the two edges. Each pair adds to **30,227,606**.

| First prime | Second prime | Distance to center |
| ---: | ---: | ---: |
| 15,053,737 | 15,173,869 | 60,066 |
| 14,933,629 | 15,293,977 | 180,174 |
| 14,933,617 | 15,293,989 | 180,186 |

Above 3, a prime center c and prime endpoints c ± k require 6
to divide k. Odd k gives two even endpoints, and if 3 does not
divide k, one of c and c ± k is divisible by 3. Each row step
here is a multiple of six, so the only possible offsets are
−6, 0 and +6. There are six possible vertical pairs and thirteen
possible edge pairs. Small endpoints were checked separately.

| Opposite pairs | 6 | 7 | 8 | 9 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 596 complete lines, all steps | 520 | 47 | 21 | **8** | 0 |
| 28,165,798 prime centers, step 30,030 | 8,802 | 1,225 | 135 | **12** | **2** |

Both squares with all four corners prime tie for the lead among
the complete lines. Among all prime centers at the fixed step,
440,177 has four vertical and six edge pairs. It also has the
[highest prime count of 40](prime_squares.md). The other leader,
2,980,183, has five of each and 33 primes. The most edge pairs
alone is eight, at 215,914,493 with zero vertical pairs.

**How surprising is the symmetry?** With the center line fixed,
26 side sites survive trial division through 719 in the original
square. Four pairs have both endpoints still available. If each
choice of 22 of the 26 sites is equally likely to be prime, there
are 14,950 choices. Of these, 7,140 complete three pairs and 3,060
complete four. The chance of at least three is **68.23%** under
this reference model. The fourth possible pair misses because
15,083,779 = 1,493 × 10,103. Its opposite, 15,143,827, is prime.

Applying that shuffle separately to the 596 lines gives an expected
6.39 lines with three or more edge pairs, against eight observed.
Linearity of expectation allows shared sites for this sum of
marginal predictions. The model fixes the selected line and side
count separately for each square. It assumes exchangeable labels
after the cutoff. These descriptive counts give no basis for
increasing the predicted yield of individual prize candidates.

### Sharp local limits for half-turn matches

At step 30,030 the [local calculation](prime_thirteen_rotation_limits.py)
finds these maxima. Each row has a witness avoiding divisors through
the number of required sites. Higher primes miss a residue by
cardinality. Simultaneous primality at the ceiling remains open.

| Required marks | Maximum pairs | Patterns at maximum | Sample center residue | Modulus |
| --- | ---: | ---: | ---: | ---: |
| Center only | 16 | 12 | 63,437,894,557 | 200,560,490,130 |
| Complete line | 15 | 6 | 69,625,786,267 | 200,560,490,130 |
| Original 35 | 15 | 1 | 82,669,949,221,963 | 13,082,761,331,670,030 |

Index an edge pair by the signed row k from −6 to 6 of its right
pixel, relative to the middle. With a complete line, modulo 17 the
center is ±4 or ±5. This removes either {3, 4} or {2, 5}. Modulo
19 the center is ±4, ±5 or ±6. This removes {−4, −1}, {−3, −2}
or {−5, 0}. These removals are disjoint, so at least four of
nineteen pairs fail. All six unions are locally attainable. Keeping
all 35 original marks forces the missing four to be {−5, 0, 3, 4}.

Across all 1,489 step multipliers that fit the range, the local
maxima with the complete line are 14, 15, 16, 17, 18 and 19 for
2, 191, 679, 510, 101 and 6 steps respectively. All 19 pairs
would require three complete columns. The only eligible multipliers
are **430, 437, 957, 1076, 1127 and 1134**. This statement concerns
the step sizes, allowing translation anywhere.

## Reproduction

Use the [offline Python 3.12 environment](gfn_discovery_prefix42.md#reproduction)
with clang++ available, and Matplotlib 3.11.2 for the plots. Run each
file with assertions enabled from this directory. All timings are
from low-priority single-threaded M4 runs, including user and system
CPU time. The two plot images are generated together.

| Command | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| [python -B prime_thirteen_rotation.py](prime_thirteen_rotation.py) | 8.08 | 11.18 | 116,867,072 |
| [python -B prime_thirteen_rotation_limits.py](prime_thirteen_rotation_limits.py) | 0.40 | 0.42 | 52,576,256 |
| [python -B prime_thirteen_five.py](prime_thirteen_five.py) | 0.49 | 0.52 | 55,803,904 |
| [python -B prime_thirteen_ends.py](prime_thirteen_ends.py) | 0.55 | 0.68 | 54,820,864 |
| [python -B prime_thirteen_rotation_plot.py](prime_thirteen_rotation_plot.py) | 4.29 | 23.14 | 139,100,160 |

The rotation scan uses a segmented odd sieve, shifted bit sets and
binary addition of the pair indicators. The [C++ replay](prime_thirteen_rotation.cpp)
sieves all odds in one bitmap and tests every odd endpoint pairing
directly. The script compares every joint histogram bin and high
score. A separate trial-division replay enumerated all five-element
subsets in the two minimal frames, then used inclusion and exclusion
on the missing residues at 19 to confirm all 2,160 sets for the
original. That check took 0.23 CPU seconds. Development runs were
additional. No GPU or Colab use. The 93,490.705158 conditional
T4-year forecast at 50.00891% modeled discovery and proof stands.
