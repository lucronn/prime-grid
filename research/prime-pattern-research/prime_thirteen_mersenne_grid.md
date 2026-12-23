# Could the target itself lie anywhere on a perfect line?

**Every placement fails for the 10,294,117 prize-sized Mersenne
exponents in this grid.** A neighbor has a small divisor in
every case. The only candidate left at the million cutoff was
also composite. [Proof and witnesses](#result-for-the-prize-range)

## Protocol before the full-grid calculation · December 23, 2026

Use the increasing order of the [original grid](prime_squares.md).
For every prime exponent p from 332,192,807 through 536,838,145
inclusive, place N = 2^p − 1 at each of the 13 rows with spacing
30,030. Check only for small divisors of the twelve *other*
entries. This extends the [position test](prime_thirteen_mersenne_rows.md)
beyond a fixed exponent period. A negative result excludes a
specific geometric prediction rule. It has no bearing on the
primality of N.

First reconstruct all allowed placements through 43 independently
by forming the product of the odd screening primes and checking
the neighboring values by gcd. Verify the original 35 marks directly
from grid integers, and test every translation placing N at a mark,
including independent reversals of each axis. Then intersect the
bare column's allowed exponent progressions with the prize part
of the grid. Record row counts at 43, 100, 1,000, 10,000, 100,000
and 1,000,000 or until no placements remain. Give the last
exclusions if all are ruled out. Otherwise report the surviving
pairs unlabelled. All neighboring integers exceed the screening
primes. Every prime through 43 is smaller than p, and the orders
at odd primes through 43 divide 27,720.

Use two implementations with different exponent primality checks,
one using explicit row offsets and one using arithmetic progressions
of obstructed rows. Compare counts and last witnesses or survivors.
Confirm a deliberately altered witness fails. Use one low-priority
thread at a time. No new full tests or reserved outcomes.

## The sole survivor through a million

Two implementations independently give the following counts.
Rows 6 through 13 have no entries throughout.

| Divisors through | Row 1 | Row 2 | Row 3 | Row 4 | Row 5 | Placements | Distinct p |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 43 | 85,795 | 42,893 | 64,113 | 32,097 | 42,794 | 267,692 | 176,697 |
| 100 | 15,416 | 9,915 | 10,596 | 3,026 | 2,375 | 41,328 | 29,546 |
| 1,000 | 55 | 81 | 95 | 17 | 0 | 248 | 240 |
| 10,000 | 1 | 2 | 8 | 0 | 0 | 11 | 11 |
| 100,000 | 0 | 1 | 0 | 0 | 0 | 1 | 1 |
| 1,000,000 | 0 | 1 | 0 | 0 | 0 | 1 | 1 |

The unique remaining placement has p = **524,378,347** in
row 2. The previous elimination was at q = 60,509 on row 3
of p = 497,349,563, displacement +8. The second program also
rejects a changed neighbor. The independent reconstruction
of all 35 marks rejected all 560 combinations of site,
reflection and odd exponent class modulo eight.

## Follow-up fixed after the unique placement

Check the public PrimeNet record for p = 524,378,347 after
locking in this nomination. Verify any reported divisor by
two modular computations. Continue the twelve-neighbor test
for this placement in increasing prime order until the first
divisor or 100,000,000, whichever comes first. Skip the
center. Verify any hit independently and reject a changed
neighbor. As a separate check, run the original thirteen
positions on the known prime 2^136279841 − 1. A positive
placement screen supplies no extra modeled probability of
a prime at its nominated row.

## Result for the prize range

**Every one of the 133,823,521 placements has a composite
neighbor.** This statement covers the original step 30,030
and prime exponents from 332,192,807 through 536,838,145.
For each placement a prime at most 21,999,221 divides a
different entry of the proposed line. Even a genuine Mersenne
prime in this interval would fail the perfect-line requirement.

The sole earlier nominee N = 2^524378347 − 1 has 157,853,612
digits. Two independent calculations (Python and FLINT)
verified both prime divisors in its December 23 public record.
The first would already have been caught by a direct screen
through k = 32. [PrimeNet](https://www.mersenne.org/M524378347)

| q | (q − 1)/(2p) | 2^p mod q |
| ---: | ---: | ---: |
| 33,560,214,209 | 32 | 1 |
| 2,207,632,840,871 | 2,105 | 1 |

Each q is strictly between 1 and N. Replacing q by q + 2
breaks each equality. Independently of these two factors,
**row 6** of the proposed line has value N + 4 × 30,030.
For q = 21,999,221 the residue of 2^p is 21,879,102.
Consequently 2^p − 1 + 120,120 is zero modulo q. The
two implementations agreed that this was the first
prime to block the remaining placement. Each rejected a
changed displacement.

The known prime 2^136279841 − 1 also fails the line rule
in all thirteen positions, by the two witnesses at offsets
+60,060 and −150,150. For a different experiment ranking
the *exponents* by partial matches, the original column
retained 7.411 of 20 historical reports with ties averaged
against 5 expected, upper tail .096648. The uncertainty
allows a chance result. [Historical ranking](prime_thirteen_pixel_forecast.md#how-much-did-the-choice-of-range-matter)

## Why the calculation is exhaustive

1. If p is composite, writing p = ab with a,b > 1 exhibits
   the proper divisor 2^a − 1 of N. For the digit boundary,
   p log₁₀ 2 at p = 332,192,806 and 332,192,807 is respectively
   99,999,998.9497… and 99,999,999.2508…. The upper endpoint
   is the grid's maximum. The prime counting functions in
   [mersenne.py](mersenne.py) and SymPy agree on 17,896,981
   below the lower endpoint and 28,191,098 through the upper
   endpoint. The difference is 10,294,117 prime exponents.
2. For row i let k range from 1 − i to 13 − i except zero.
   Strike the pair (p,i) if 2^p − 1 + 30,030k vanishes
   modulo a screening prime. Each strike certifies a proper
   divisor because all these integers exceed the cutoff.
   Through 43, the strikes depend only on p modulo 27,720.
   The 5,760 unit classes cover every prime exponent here.
   Exactly 150 class and row pairs remain. The other classes
   are eliminated in groups before expanding the progressions.
3. [Python](prime_thirteen_mersenne_grid.py) uses the product
   of small primes, FLINT primality on the remaining exponents,
   and direct neighboring offsets with powers tabulated modulo
   q by p mod (q − 1) for large batches. [C++](prime_thirteen_mersenne_grid_check.cpp)
   sieves the exponent progressions through the square root of
   the upper endpoint. It strikes intervals of target rows by
   solving for k modulo each q coprime to the step. For the
   final pair, the Python search uses segmented sieving and
   the C++ replay checks all primes through the first hit with
   a separate sieve. The endpoint and observed pair were added
   as regression checks after the initial runs.

## Reproduction

Use the [pinned run13 environment](prime_thirteen_survival.md#reproduction)
and a temporary output directory.

~~~sh
run13 prime_thirteen_mersenne_grid.py
run13 -c 'from mersenne import prime_count; from sympy import primepi; print([(prime_count(t), primepi(t)) for t in (332192806, 536838145)])'
trial_dir=$(mktemp -d /tmp/prime-positions.XXXXXXXX)
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++17 -O2 -fsanitize=undefined -fno-sanitize-recover=all -Wall -Wextra prime_thirteen_mersenne_grid_check.cpp -o "$trial_dir/positions"
rtk proxy /usr/bin/time -l nice -n 19 "$trial_dir/positions"
~~~

| Final single-thread M4 run | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Python with follow-up | 6.16 | 19.32 | 105,807,872 |
| C++ build | 0.65 | 0.77 | 136,708,096 |
| C++ with follow-up | 0.46 | 0.47 | 17,940,480 |
| Endpoint counts, digits and witness spot checks | 1.64 | 1.85 | 105,775,104 |

The earlier screen through a million took 0.92 CPU seconds in
Python and 0.21 in C++, plus 0.71 for compilation. All runs
used a low-priority thread. No full-size test, GPU, Colab or
reserved outcomes. No search-time credit.
