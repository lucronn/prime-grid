# Can four matching pixels locate the 13 primes?

**Four matching pixels narrow the original grid to 24 possible
locations. One more prime identifies the eighth number, 15,143,833.**
At the very next occurrence of those nine clues, every number
on the original 13-position line is composite.

![The same nine prime clues and the hidden line counts at both placements](prime_thirteen_hidden.png)

## Finding the original with all three lines covered

Write D = 30,030, A = 363,836,195,652,930 and B = 445,167,407,594,910.
Each picture has the original line across its top and a second
line down column eight. Column c and row r contain
P + (c − 8)D + (r − 1)s where s is A or B. Count from one.
Hide both lines, plus the whole original neighborhood.

The pink cells each require two primes, one in each picture.
These eight conditions leave **24** choices for P, ranging
from 7,768,477 to 454,190,753. The other 23 placements have
at most six primes along the original line. They also match
at most nine of the 37 remaining side primes on the two grids.

Exactly **one** of those 37 primes rules out all 23 rivals
by itself. The gold cell at column 13, row 6 in A is
P + 5D + 5A = **1,819,180,993,558,633**. That gives a
nine-prime identification of the original placement.

Every one of the nine matters. Each entry below gives another
pivot that matches the other eight clues when the specified
one is dropped. This proves minimality within the nine chosen
positions. Other patterns of clues could be smaller.

| Column | Row | Drop the A prime | Drop the B prime |
| ---: | ---: | ---: | ---: |
| 9 | 2 | 22,527,899 | 35,785,069 |
| 13 | 2 | 16,178,419 | 102,720,889 |
| 13 | 6 | 7,768,477 | B unused |
| 13 | 9 | 35,233,673 | 78,321,797 |
| 9 | 11 | 7,338,469 | 62,783,389 |

## The first repeat is missing two entire lines

The next pivot is **616,908,199**. It has all nine prime
clues, with three additional matches outside the hidden lines.
The 13 original slots and all 14 slots on A are composite.
Only the fifth, tenth and twelfth terms of B are prime.
The first 13 slots start at 616,697,989. Their smallest
divisors, in order, are

    6709, 521, 313, 23, 19, 2377, 29, 751, 1021, 3229, 17, 2957, 739.

All thirteen divisors are different. Each candidate is
coprime to 30,030. The nine prime clues identify a location
in a bounded picture but fail to predict a full prime line
even at the next occurrence.

## What extra marks force

Keep the steps fixed. Test possible values of P by excluding
each residue where a marked number would be divisible by q.
At the bottom of the interval allow the number q itself.

| Marks used | Last sieve prime tried before uniqueness | Pivots remaining | Prime that leaves only 15,143,833 |
| --- | ---: | ---: | ---: |
| 45 side marks from A and B | 73 | 3 | 79 |
| Add 22 neighbors from the original square | 41 | 2 | 43 |
| Include all three lines, 105 distinct marks | 29 | 10 | 31 |

With 45 marks, the two other candidates surviving through 73
are 34,095,161 and 43,628,183. With 67 marks the last rival
is 220,629,973. These calculations use only prime divisors
through the stated bound and the original grid limits.

**Without any upper limit**, keeping all 105 marks forces P
into a single class at each of eight primes.

| q | 2 | 3 | 5 | 17 | 19 | 23 | 29 | 31 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P mod q | 1 | 1 | 3 | 12 | 16 | 12 | 4 | 23 |

The smallest original mark is P − 7D − 6. Direct checks
exclude the exceptional starts where this is a small prime.
The Chinese remainder theorem gives **P ≡ 15,143,833 modulo
200,360,130**. The observed pivot is the smallest positive
possibility. All eight residues already follow with the
fourteenth mark of A hidden.

This fixes the break before the original at a multiple of
29. Both P + 6D and P + 14A must be multiples of **589 = 19 × 31**.
The [38 line primes](prime_thirteen_radial.md) forced only the
19 of those two factors. The additional side primes force
31 too. A preceding term on A would be divisible by 17.
A preceding term on B would be divisible by 19. Neither
can equal that small prime, by the other forced residues.
Every copy has exactly 13 terms on the original line and
14 on A. On B a fourteenth term passes the local tests,
then consecutive terms are blocked by 17, 23 and 31.

## Which original blanks could still become prime?

The 35 original prime positions alone allow
[23 additional sites at once](prime_thirteen_radial.md#which-of-the-original-blanks-can-ever-fill).
Keeping the new grids reduces this to **18**. The eight
fixed residues allow 20 individual additions. Their union
fills every residue at 37 and 41, so they cannot all be prime
together. P may have residue 3, 12 or 29 at 37, and 32 or
35 at 41. These six choices leave layouts of 53, 52, 53, 52,
52 and 51 sites on the original square, respectively.

The two largest layouts both omit row 2 at offset −6 from
the center. One also omits row 6 at +6 and the other omits
row 4 at +6. Each resulting joint layout misses at least
one residue at every prime up to its size. Larger primes
automatically miss one. Thus any finite list of divisibility
tests admits a translation by the Chinese remainder theorem.
Counting the union of the six families of subsets by
inclusion-exclusion gives 532,480 locally possible choices
of additions, including none. Actual simultaneous primality
of a maximal layout remains open.

## Reproduction

Run [prime_thirteen_hidden.py](prime_thirteen_hidden.py) and
[the plot](prime_thirteen_hidden_plot.py) in the [same pinned
environment](prime_thirteen_radial.md#reproduction). The
[C++ filter](prime_thirteen_hidden.cpp) tests 64 odd pivots
per word. A second implementation sieves consecutive blocks
of length 9,699,690. They agree on every survivor through
616,908,199 including 127,608 in the original range
210,217 through 536,687,989. FLINT and GMP checked the
surviving tuples in opposite orders. A separate nine-site
search also recovered the first later hit. Direct division
through the square root verified all 18 clue values across
the two placements. The nine clues were chosen using the
known example.

The final low-priority M4 run used 3.97 CPU seconds, 4.26
wall seconds and 243,908,608 peak resident bytes. The figure
used 0.93 CPU and 1.11 wall seconds with 136,871,936 peak
resident bytes. Exploratory and independent checks were extra.
No GPU or remote runtime was used.

## Test fixed before counting copies · December 23, 2026

Hide the original 13 × 13 grid and both long prime lines in
[the two new grids](prime_thirteen_radial.md). Use only the
four off-axis matches already visible in their overlay. They
occur in columns 9 and 13, at rows 2 and 11 for column 9 and
rows 2 and 9 for column 13. At each match require a prime in
both pictures. Keep both spacings and the orientation fixed.

Vary the hidden eighth entry P over every position that keeps
the original 13 × 13 grid inside 1 through 536,838,145. There
are 536,477,773 choices. Count all exact recurrences of these
eight primes, including the original. For each, open the
hidden lines, count their primes and check for another full
line. Then look for the smallest number of additional marks
among the other 37 off-axis primes needed to identify P.
Verify all survivors in two independent ways.

This is an identification test. The spacings and pixel positions
came from the known example, so the counts are retrospective.
An initial calculation used all 45 off-axis marks and left only
P = 15,143,833 after screening through 79. Check the last rival
and the effect of adding the original 22 side marks. With all
three grids open, determine the exact forced residues, line
breaks and largest jointly admissible additions to the original
square. Use one low-priority thread, offline, with the previously
verified ordinary primes.

## Further test after the nine positions singled out one pivot

The four paired sites permit 24 pivot locations and one additional
prime in grid A isolates the original. Check if every one of those
nine individual sites is necessary within that set, by finding
a competing pivot after dropping each site in turn. Search for
the first later recurrence of the nine marks up to a pivot of
ten billion, stopping at the first hit. Check how many positions
on each of the hidden lines are prime at that later pivot.
