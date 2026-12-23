# Where can a Mersenne number sit in the original 13 rows?

**Only the four smallest positions survive the periodic screen.**
The [full grid calculation](prime_thirteen_mersenne_grid.md#result-for-the-prize-range)
eliminates those four throughout the prize-sized part of the grid.
Five small primes exclude the other nine rows for all p ≥ 19.
Requiring the 22 original side marks as well
excludes every position, even if the Mersenne number itself is
allowed to occupy a side mark.

For example, the known prime N = 2^136279841 − 1 has
N + 60,060 divisible by 17 and N − 150,150 divisible by 19.
The exponent is 1 modulo 8 and 5 modulo 18. The first hit
blocks rows 1 through 11 and the second blocks rows 6 through
13. Requiring a complete line anywhere would discard this
known prime. [GIMPS discovery](https://www.mersenne.org/primes/?press=M136279841)

For rankings based on the much smaller exponent p, see the
[retrospective comparison](prime_thirteen_pixel_forecast.md).

## Protocol before the residue count · December 23, 2026

Keep the original spacing D = 30,030. Place the actual number
N = 2^p − 1 at each possible row, with p prime and p ≥ 19.
Number rows from 1 to 13 in order of increasing value. The
[middle-row obstruction](prime_thirteen_predict.md#center-test-results)
used 17. The [full-square count](prime_thirteen_pixel_forecast.md)
also held N at row 7. Here allow every row, including both ends.

* For the bare column determine which positions can clear 17,
  then which can clear every prime through 43. Enumerate the
  units modulo 27,720 as in the earlier full-square count.
  Give the count and one witness class for each possible row.
  Verify the modular powers by repeated doubling and the surviving
  position sets by a direct check of each row difference.
* Take the [35 marked sites](prime_thirteen_equal_gaps.md)
  including the 22 side marks. Check every possible location of N
  in those marks. Allow each sign of the row and column steps.
  Use divisibility by 2, 3, 5 and 17 first. If any sites remain,
  check the same residue period through 43. Seek a short proof
  from the occupied columns and the rows of any remaining column.

Use a single low-priority CPU thread. Work only with small
residue classes. This test can rule out placements, or exhibit
classes where the local divisibility conditions permit one.
It gives no primality labels or search-time estimate.

## Extension fixed after the first count

Only rows 1 through 5 had surviving classes through 43, with
150 row and class pairs. Find a smallest subset of the primes
through 43 that rules out the other eight rows. Then keep the
same period and add all primes through 100,000 for which 2 raised
to that period is 1 modulo the prime. This second count tests
whether all five rows remain possible under the extra conditions.
It skips primes requiring a longer period.

The extension left twelve pairs, all on the first four rows.
For row 5 seek a short certificate starting with the same
three-prime cover that excluded rows 6 through 13. List all
twelve pairs and check whether the same exponent class occurs
in more than one row.

## Five small primes exclude rows 5 through 13

For a proposed row i, the thirteen entries are N + kD for
1 − i ≤ k ≤ 13 − i. Even at p = 19 the smallest possible
entry exceeds 100,000, including any shift between side marks.
Every divisibility hit below is therefore a proper divisor.

Modulo 17, D ≡ 8. The hit condition is k ≡ 2N modulo 17.
Intersect this with the interval of thirteen allowed offsets.

| p mod 8 | N mod 17 | All hit offsets between −12 and 12 | Rows still possible |
| ---: | ---: | ---: | --- |
| 1 | 1 | 2 | 12, 13 |
| 3 | 7 | −3 | 1, 2, 3 |
| 5 | 14 | −6, 11 | 3, 4, 5, 6 |
| 7 | 8 | −1 | 1 |

Rows 5, 6, 12 and 13 all require p ≡ 1 modulo 4.
Its residue modulo 36 is then one of six units. The entries
in the next table give one hit offset for each divisor, using
k ≡ −2N modulo 19 and k ≡ 8N modulo 37. Both powers of two
repeat after 36 steps.

| p mod 36 | 1 | 5 | 13 | 17 | 25 | 29 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| k for 19 | −2 | −5 | −4 | 1 | −7 | −9 |
| k for 37 | 8 | −11 | 1 | −12 | 4 | −1 |

Every column has a hit in each of [−5, 7], [−11, 1] and
[−12, 0], excluding rows 6, 12 and 13. The set {17, 19, 37}
is the unique smallest subset of primes through 43 excluding
all of rows 6 through 13, by enumeration over the unit classes.

For row 5 the interval is [−4, 8]. Only p ≡ 5 modulo 36
remains. Together with p ≡ 5 modulo 8 this gives p ≡ 5
modulo 72. Hence p ≡ 5 modulo 12, and primality excludes
the residue 5 modulo 60. The four remaining cases give
the following hits since 2^60 ≡ 1 modulo both 61 and 151.

| p mod 60 | 17 | 29 | 41 | 53 |
| --- | ---: | ---: | ---: | ---: |
| k | 1 | −4 | 2 | 4 |
| Divisor of N + kD | 61 | 151 | 61 | 61 |

## Which classes remain?

Every prime exponent p ≥ 19 is a unit modulo 27,720.
There are 5,760 such classes. The first screen uses the
13 odd primes through 43. The extended one uses all 75 odd
primes q ≤ 100,000 satisfying 2^27720 ≡ 1 modulo q.
For each such q, the residue class of p determines every
row's divisibility by q.

| Row | Classes clearing 43 | Residues of p modulo 27,720 clearing the extended screen |
| ---: | ---: | --- |
| 1 | 48 | 7,087 and 22,207 |
| 2 | 24 | 26,827 |
| 3 | 36 | 2,363, 13,163, 14,549, 18,203, 19,589 and 25,043 |
| 4 | 18 | 14,549, 19,589 and 22,109 |
| 5 | 24 | None |
| 6–13 | 0 | None |

Ten distinct classes remain. Two occur in both rows 3 and 4.
The classes specify necessary conditions only for a complete
13-prime progression at this step.

## None of the 35 marks can hold N

Write each mark as c + (i − 7)D + x with c the center,
and use the [listed side rows](prime_thirteen_sides.md#what-the-search-knows).
Allow either sign on each of the two offsets. For each prime q,
the forbidden residues of c are exactly the negatives of the
marked offsets modulo q. Removing them gives the following table.

| Row sign | Column sign | Allowed c mod 30 | Allowed c mod 17 |
| --- | --- | ---: | ---: |
| + | + | 13 | 4 |
| + | − | 17 | None |
| − | + | 13 | None |
| − | − | 17 | 13 |

For odd p, N is 1 or 7 modulo 30. With both signs reversed,
the five marked columns take residues 23, 19, 17, 13 and 11.
In the original orientation they take 7, 11, 13, 17 and 19.
Only column −6 in the original orientation can hold N,
and this requires p ≡ 3 or 7 modulo 8.

In that column N ≡ 8(i − 7) − 2 modulo 17. The two possible
residues of N, 7 and 8, force i = 6 and i = 4 respectively.
The marked rows in column −6 are 1, 5, 8, 11 and 13.
This exhausts every marked position.

## Reproduction

Run the [residue check](prime_thirteen_mersenne_rows.py) from
the project root with assertions enabled.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_thirteen_mersenne_rows.py
~~~

Modular powers and repeated doubling agreed, as did direct
offset checks and the row test through 43. A separate gcd
check reproduced the 35-site exclusions. The final run used
0.44 CPU seconds, 0.67 elapsed seconds and 19,038,208 bytes
peak resident memory on one low-priority M4 thread. The
three earlier runs used 0.72 CPU seconds together.
