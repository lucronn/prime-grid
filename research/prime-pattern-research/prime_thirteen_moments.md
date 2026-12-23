# How much of the 13-prime line is fixed by its power sums?

**Twelve primes can move and leave three totals exactly unchanged.**
Keep the middle prime 15,113,803. Choose a new prime in each
other row, with opposite moves above and below the middle.
The closest such replacement begins **444 higher** than the
first prime of the original line. The last is **444 lower**.
Only one replacement of all twelve stays within 1,686 columns.

![The original line and the closest replacement of all six pairs, followed by a swap preserving five power sums](prime_thirteen_moments_plot.png)

| Row | Original | Move | New path |
| ---: | ---: | ---: | ---: |
| 1 | 14,933,623 | +444 | 14,934,067 |
| 2 | 14,963,653 | +330 | 14,963,983 |
| 3 | 14,993,683 | +834 | 14,994,517 |
| 4 | 15,023,713 | −1,386 | 15,022,327 |
| 5 | 15,053,743 | −1,686 | 15,052,057 |
| 6 | 15,083,773 | −24 | 15,083,749 |
| 7 | **15,113,803** | 0 | **15,113,803** |
| 8 | 15,143,833 | +24 | 15,143,857 |
| 9 | 15,173,863 | +1,686 | 15,175,549 |
| 10 | 15,203,893 | +1,386 | 15,205,279 |
| 11 | 15,233,923 | −834 | 15,233,089 |
| 12 | 15,263,953 | −330 | 15,263,623 |
| 13 | 15,293,983 | −444 | 15,293,539 |

Each path has the following totals.

| Power | Sum |
| ---: | ---: |
| 1 | 196,479,439 |
| 2 | 2,969,715,662,360,317 |
| 3 | 44,888,658,676,306,153,618,351 |

The new path has the same two endpoints as the earlier
[seven-prime path at 444](prime_thirteen_spectrum.md#the-next-copy-is-444-columns-away).
The new eighth prime at +24 is also mark C in the
[proof that both ends must break](prime_thirteen_rotation.md).
Keeping the entire seven-prime path would also fix moves on
the second and fourth pairs from the middle. Across all 14
seven-prime paths strictly inside half a row, none extends to
13 primes with reflection and these three totals. For each
path we checked every choice for the three remaining pairs.

## Why three totals can agree

Write c = 15,113,803 and D = 30,030. A pair c ± y adds to 2c.
Its squares add to 2c² + 2y², and its cubes to 2c³ + 6cy².
All three totals therefore match exactly when the six squared
distances sum to 91D². For yᵢ = iD + hᵢ this becomes

\[
\sum_{i=1}^6 h_i^2=-2D\sum_{i=1}^6 i h_i .
\]

A nonzero move must be a multiple of six. Otherwise one endpoint
is even or divisible by three, and all endpoints here exceed
three. For any changed line the right side is at least 12D.
Thus the largest shift R satisfies R² ≥ 2D. This arithmetic
limit applies before checking any new primes.

## How close the paths come

Each prime must stay in its own row, at distance strictly below
half the row step. Across the full strip the six pairs have 163,
134, 141, 151, 137 and 143 choices including the originals.
There are 9,110,559,889,002 ways to combine them. We matched
partial sums from two groups of rows. The table gives the
unique minimum for each attainable number of moved pairs.
It lists the moves in rows 8 through 13. Negate and reverse
for rows 1 through 6.

| Changed pairs | Radius examined | Solutions in that radius | Minimum | Moves from the middle outward |
| ---: | ---: | ---: | ---: | --- |
| 1, 2 or 3 | 15,014 | 0 | | |
| 4 | 15,014 | 10 | 10,140 | +5,520, 0, +10,140, −2,640, 0, −4,680 |
| 5 | 3,000 | 2 | **654** | +654, +246, −216, −624, +396, 0 |
| 6 | 3,000 | 23 | **1,686** | +24, +1,686, +1,386, −834, −330, −444 |

Among the [596 windows](prime_thirteen.md#where-the-saved-line-ranks),
the bound R² ≥ 2D rules out 555 at R = 1,686. Only two of the
remaining 41 admit any change. Our line has three alternatives
in this radius. The line starting at **4,943** with step 60,060
has sixteen. Its closest change moves all six pairs, by +726,
+294, −996, +294, +564 and −390. So the original leads on
the smallest change of any size, while 4,943 leads on replacing
all twelve outer primes. These are absolute distances. The
spacing itself influences both records.

## What the fourth power pins down

Now allow the six pairs to move anywhere around c. Matching
the fourth sum also requires their fourth powers to sum to
2,275D⁴. For each prime p through 11 normalize the squared
distances by c² modulo p. A normalized square cannot be 1
because an endpoint would be divisible by p. The sums of
these squares and of their squares again must vanish modulo p.
Enumerating multisets of six allowed squares forces only zeros
for 2, 3, 7 and 11. At 5 a second pattern with five nonzero
squares survives, but modulo 25 only zeros work. All endpoints
are large by the bound on the second sum.

Thus yᵢ = 2,310zᵢ. Find nonnegative integers with

\[
\sum z_i^2=15,379,\qquad \sum z_i^4=64,976,275 .
\]

Even allowing repeated distances and zero, **18** solutions
exist. All have six distinct positive entries. Exactly three
place one pair per row. Divisibility by 13 removes the other
two of those three. With free positions, tests through 13
leave six layouts, through 79 leave two, and through 83 leave
only the original. The last alternative has distances
(6, 31, 37, 52, 65, 78) in units of 2,310. Its two failures are
15,127,663 = 83 × 182,261 and 15,028,333 = 487 × 30,859.

After the 2,310 constraint, just five prime divisors suffice
to reject all 17 alternatives, for example 13, 23, 29, 43 and
83. Five are necessary if using only direct proper divisors.
The [checker](prime_thirteen_moments_check.py) gives five layouts
whose products of new entries are pairwise coprime. A single
prime cannot reject more than one of those five.

Scaling all 17 alternatives by each step divided by 30,030
gave 10,132 comparisons. In 34 cases exactly one prime was
missing. Zero cases supplied all thirteen. The
[search without reflection](prime_thirteen_powers.md) finds
five complete examples among other layouts, then a larger
family with 21 complete examples. It also proves uniqueness
for the saved line from five power sums with no grid assumptions.

## Reproduction

The [search](prime_thirteen_moments.py) matches changes in
squared distances, with FLINT primality checks. The
[second implementation](prime_thirteen_moments_check.py) sieves
the entire strip, alternates rows, matches full squared prime
values and checks solutions by trial division. For fourth
powers the first method joins triples, the second descends
from the largest possible distance with inequalities and an
exact two-value finish. The comparison of all windows uses
both FLINT and GMP and two different partitions of the rows.

Use the [pinned versions and timings](prime_thirteen_powers.md#reproduction)
and run each Python file with assertions enabled. The
[figure](prime_thirteen_moments_plot.py) recomputes the two
paths and both six-entry substitutions.

## Plan before enumerating replacements · December 23, 2026

Start from the [13 primes](prime_thirteen.md) c + iD with
c = 15,113,803, D = 30,030 and i from −6 through 6. The
[seven-prime path](prime_thirteen_spectrum.md) preserves
reflection about c. Test how much of the full line can be
changed while preserving reflection and the first three power
sums. There is no requirement on the gaps between chosen primes.

* Keep the middle, then take one prime in each of the remaining
  rows, at offsets hᵢ below and −hᵢ above for distances i = 1 to 6
  from the middle. Require |hᵢ| < D/2. Find the least possible
  maximum horizontal displacement with all six pairs replaced
  and with any nonempty subset replaced. Count all solutions
  at both minima, test primality directly and check all sums as
  integers. If inexpensive, count by number of pairs changed.
* Now require the fourth power sum too. Allow the six positive
  distances to move freely, including between rows. Determine
  whether even six distinct distances with their endpoints
  coprime to 2,310 can pass. Use small moduli to reduce the
  possibilities and an independent enumeration. Check whether
  the answer depends on the center, and what it implies for the
  other steps in the [596 windows](prime_thirteen.csv).

These are exact questions about ordinary primes. Use low-priority
offline calculations. A geometric identity with already verified
primes carries no credit for selecting a prize candidate.

## Follow-up after the first replacements

The minima are 654 when any number of pairs can move and
1,686 when all six must move. The second solution starts at
+444 and ends at −444, as does the earlier seven-prime path.
Check whether any of the fourteen seven-prime paths through
half a row can be retained in full by a reflected replacement
matching three power sums. Keep the seven selected primes,
including the fixed rows 3, 7 and 11. Test every remaining
opposite pair in its own original row.

Compare all 596 observed windows using the same absolute radius
of 1,686 for every window. Count any matches and all-six matches
separately. If feasible, find the nearest competitors by growing
the radius up to the first window beyond the original with a
match of each kind. Prove which steps can be skipped before any
primality tests. Compare with a second enumeration. Treat these
ranks as descriptive because the windows have different steps.
