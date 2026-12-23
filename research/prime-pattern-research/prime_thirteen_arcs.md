# Bending the line of thirteen primes

**Forty curves hit a new prime in every one of the original
thirteen rows.** The two nearest curves meet at **15,170,821**
in row 9. On the closer curve the gap grows by 118 each time,
and the rule works for 15 successive terms. On the longest
curve the gap shrinks by 86 and the rule works for **18**.

![The two nearest curves share a prime in row 9. The 18-term curve has two early primes outside the row boundary.](prime_thirteen_arcs.png)

[All 40 curves and their primes](prime_thirteen_arcs_replay.csv)
· [Search proof](#why-the-search-covers-every-curve)
· [Original straight line](prime_thirteen.md)

## Three rules to try

For each formula start at n = 0 and increase n by one. The
first step is the coefficient of n outside the last product.

| Curve | Formula | n giving the run | First gap | Last gap |
| --- | --- | --- | ---: | ---: |
| Closest | \(14\,935\,181+29\,042n+59n(n-1)\) | 0…14 | 29,042 | 30,576 |
| Longest | \(14\,825\,233+31\,996n-43n(n-1)\) | 0…17 | 31,996 | 30,620 |
| Smallest change in gap | \(14\,901\,827+29\,022n+n(n-1)\) | 0…13 | 29,022 | 29,046 |

Every displayed run consists of prime values at consecutive
inputs. There can be many other primes between successive values.
The third curve uses **thirteen consecutive even gaps**. Two is
the smallest possible nonzero change between gaps of odd primes.
It is the only curve among the 40 with this absolute change.

| Curve | Value immediately before | Value immediately after |
| --- | ---: | ---: |
| Closest | 14,906,257 = 31 × 480,847 | 15,383,201 = 607 × 25,343 |
| Longest | 14,793,151 = 223 × 66,337 | 15,388,003 = 821 × 18,743 |
| Smallest change | 14,872,807 = 17 × 874,871 | 15,308,317 = 23 × 665,579 |

## Which primes overlap?

Let \(t\) run from −6 to 6. The original row center is
\(15\,113\,803+30\,030t\). Each row covers the integers up to
15,014 positions either side. Write the new prime as that center
plus \(ht^2+st+c\). The [table](prime_thirteen_arcs_replay.csv)
sorts curves by the largest absolute offset on these rows.

* The nearest curve has offsets \(59t^2-339t-2600\), reaching
  −3,086 on row 10. The next has \(89t^2-193t-3012\), reaching
  −3,116 on row 8. The second minus the first is
  \(2(t-2)(15t+103)\). Their only integer intersection is
  \(t=2\), row 9. Both land 3,042 below the original 15,173,863.
* The 520 positions across the 40 curves contain **514 distinct
  primes**. Six appear twice. The other five shared primes are
  15,067,097, 15,085,633, 15,242,839, 15,299,029 and 15,301,597.
  All 514 differ from the original thirteen.
* Six curves stay left and seven stay right at all thirteen
  sampled rows. Together those 13 curves have 167 distinct
  primes. Two separate pairs share a mark. Even with the
  original included, at most twelve such columns can avoid
  shared primes, since at least one in each pair must go.
  The nearest wholly right curve reaches 7,614, and the nearest
  wholly left curve reaches 8,234.
* Requiring a fixed left-to-right order including the original
  allows **five columns**, hence 65 different primes. The three
  largest layouts in CSV order are (16, 10, original, 18, 31),
  (39, 17, original, 18, 31) and (28, 17, original, 18, 31).
  Checking between integer rows gives exactly the same layouts.
  For a convex difference with vertex inside the interval,
  positivity at the vertex requires \(4ac>b^2\) for \(at^2+bt+c\).

## What causes the longer patterns?

A quadratic taking 13 large prime values in a row must avoid
zero at **every** residue modulo each prime through 13. The
thirteen inputs cover every such residue. For \(an^2+bn+c\)
and odd p not dividing a, the exact condition is that
\(b^2-4ac\) is a nonsquare mod p. Multiply the polynomial by
4a and complete the square to see it. If p divides a, b must
also vanish and c must be nonzero mod p. Check parity directly.

The 18-term example does more. **No integer input ever gives
a multiple of a prime through 41.** For the odd primes 3, 5,
7, 11, 13, 17, 19, 23, 29, 31, 37 and 41, the respective
discriminant residues are 2, 2, 5, 7, 5, 3, 14, 19, 11, 23,
22 and 12. All are nonsquares. At 43 the first obstruction
occurs for \(n\equiv23\pmod{43}\). A larger divisor already
stops the observed run at n = 18. The closest curve avoids
all primes through 23. Each of these rules can rule out some
composites cheaply. We checked the actual terms separately
by trial division.

The 18-term example uses \(t=n-9\). The original rows are
n = 3…15. Its first two offsets are −18,300 and −16,334,
so only the last sixteen fit the row boundary. We extended
each of the 40 curves in both directions without changing
its formula, first requiring the same width in every additional
row, then allowing any value in the original number grid.

| Length including extensions | 13 | 14 | 15 | 16 | 17 | 18 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Same row width | 22 | 10 | 5 | 3 | 0 | 0 |
| Same recurrence anywhere in the grid | 19 | 10 | 6 | 3 | 1 | 1 |

## Keeping some of the original primes

The best score rises one step each time another fixed prime is
released. This result concerns the saved line under its row bound.

| Fixed rows | Best prime count | Curves at that score | Nearest radius | Rows held in that example |
| ---: | ---: | ---: | ---: | --- |
| 2 | 11 | 1 | 7,854 | 6 and 7 |
| 1 | 12 | 5 | 6,088 | 2 |
| 0 | 13 | 40 | 3,086 | None |

For row number i, the two-fixed offset is \(-187(i-6)(i-7)\).
Rows 2 and 8 give 14,959,913 = 23 × 650,431 and
15,143,459 = 349 × 43,391. Among the 73,016 bends,
2,442 have every entry coprime to the primes through 13.
Divisors through 439 already ensure at least one miss on every
bend. Through 1,279 they ensure at least two.
The closest single-fixed offset is \(-101(i-2)^2+1569(i-2)\).
Only row 6 misses, at 15,088,433 = 1,229 × 12,277.
The other four 12-prime curves fix rows 3, 4, 9 and 11.

Releasing the width bound while retaining two fixed primes
gives 41 complete quadratic paths of distinct primes within
1…536,838,145, requiring the other eleven primes to be new.
The nearest has offset \(116004(i-5)(i-9)\) and radius
3,712,128. Exactly one of the 41 is increasing. It begins with
the original first two primes, then the gap grows by 276,436
per row. Its offset is \(138218(i-1)(i-2)\), reaching 18,244,776.

## Across the original grid

Among all 596 windows, a two-fixed bend first succeeds at
radius **5,760** on the straight line starting at **4,943**
with step 60,060. It adds \(-60(i-1)(i-5)\) to each row.
The unique closest path fixing both endpoints starts at
123,330,791, steps by 1,621,620 before bending, and adds
\(-18688(i-1)(i-13)\). Its maximum shift is 672,768.
It continues for two more primes. These two minima are
independently verified. Both are below the 2,000,000 search cap.

Through that cap, still obeying the individual row and grid
bounds, the full census found 168 curves on 141 windows.
There are 82 positive and 86 negative curvatures, with only
two curves preserving both endpoints. This count uses the
primary enumeration. A longer straight progression contributes
multiple windows. The small primes dividing the step allow
all 78 anchor pairs on the saved line and on each of the
two grid winners. The replay finds a coefficient for every
pair for which all 13 values are coprime to the step, within
the row and grid bounds. The largest required absolute
coefficient is 36, 30 and 54 respectively.

## Why the search covers every curve

The difference between a quadratic sequence and the original
straight line is itself quadratic. Its second difference is twice
its leading coefficient. With fixed rows u and v it must be
\(h(i-u)(i-v)\). Integral values allow half-integral h only
for opposite parities of u and v. With an odd numerator over
two the displacement is odd at two positions per four rows.
With integral h and an odd displacement anywhere, it is odd
in one parity class. Either case makes at least six values
even. That rules out thirteen distinct primes even if one is
two. With the saved row bounds all values exceed two.

More generally an integer-valued displacement has the form
\(c+bt+d\,t(t-1)/2\) with integer coefficients. Its parity is
periodic modulo four, balanced in each four rows when d is odd.
If d is even and b odd it alternates. A constant odd parity
misses every row. Scores above seven on the saved rows therefore
require all displacements even. Then write \(ht^2+st+c\)
with h and s integers of equal parity, c even and h nonzero.
At \(t=-6,0,6\), the outer difference is \(12s\) and the
second difference with stride six is \(72h\). Thus
\(|s|\le R/6,\ |h|\le R/18\) at radius R.

The [bitset search](prime_thirteen_arcs_free.cpp) fixes each
h and s, then intersects thirteen shifted strips of prime
positions, omitting zero offsets. This covers 14,819,225,946
odd-valued sequences before removing fixed positions. The
[independent search](prime_thirteen_arcs_one_check.cpp) starts
with prime offsets x, y, z at the first, middle and final rows.
They determine \(s=(z-x)/12\) and \(36h=(x+z)/2-y\).
The congruence \(y=(x+z)/2-36s\bmod72\) enforces parity.
It admits 62,906,448 triples before checking for a straight
line and testing other rows. The two methods agree on every
coefficient triple. The [replay](prime_thirteen_arcs_replay.py)
tests the terms by trial division and checks extensions and
all one-sided subsets.

The [one-fixed search](prime_thirteen_arcs_one.cpp) uses first
and second differences from the chosen row and tests all
16,238,280 odd-valued options. Its independent counterpart
includes every parity and finds 65,125,606 one-fixed curves.
The [two-fixed search](prime_thirteen_arcs.cpp) bounds h from
each row and filters 64 choices per word by small divisors,
allowing equality with a small prime. It tries the surviving
coefficients directly. The [second implementation](prime_thirteen_arcs_check.cpp)
divides the shape by its gcd, uses a separate wheel for the two
grid minima, and checks all relaxed paths with a segmented
sieve. Agreement covers both minima, the 41 relaxed solutions
by count and the unique nearest and increasing examples.

## Reproduction

Use an empty directory named by the shell variable work for
the binaries. Run from this directory with assertions enabled.
The plot uses the [existing plotting environment](prime_thirteen.md#reproduction).

~~~sh
clang++ -std=c++17 -O3 -Wall -Wextra prime_thirteen_arcs.cpp -o "$work/arcs"
clang++ -std=c++17 -O2 prime_thirteen_arcs_check.cpp -o "$work/check"
clang++ -std=c++17 -O3 prime_thirteen_arcs_one.cpp -o "$work/one"
clang++ -std=c++17 -O3 prime_thirteen_arcs_one_check.cpp -o "$work/join"
clang++ -std=c++17 -O3 prime_thirteen_arcs_free.cpp -o "$work/free"
"$work/arcs" prime_thirteen.csv --census
"$work/check" 5760 672768
"$work/check" relaxed
"$work/one"
"$work/join"
python3 -B prime_thirteen_arcs_replay.py "$work/free" "$work/join"
python -B prime_thirteen_arcs_plot.py
~~~

Single-thread low-priority Apple M4 runs took 16.54 CPU seconds
for the capped grid census and relaxed search, 3.82 and 1.33
for the independent checks, 0.11 and 0.17 for one fixed row,
1.61 for both free searches and the replay together, and 0.92
for the plot. Peak reported resident sizes were 35,160,064
bytes for the arithmetic runs and 129,122,304 for the chart.
Compilation, pilots and extra cross-checks were additional.
The counts are exact for the specified grid. These small prime
patterns have no measured effect on the prize-search budget.

## Study log

## Protocol before any curved-path search · December 23, 2026

Start with the [saved thirteen](prime_thirteen.md) and all
596 thirteen-term windows in the [same census](prime_thirteen.csv).
Number rows 1 through 13. Keep any two rows u < v fixed and
replace the progression \(p_i=A+(i-1)D\) by a sequence with
**constant nonzero second difference**. Look for prime marks
on all thirteen rows, at most \(\lfloor(D-1)/2\rfloor\) places
to either side, inside the original interval [1, 536,838,145].
Use actual integer offsets, allowing no pixel to switch rows.
Count each window separately. Minimize the maximum horizontal
displacement R. Break ties by the first prime, step, anchors and
signed coefficient in that order. Report all ties.

For the saved line exhaust every allowed bend and find the
highest number of primes, the shortest excursion achieving it,
and any better local upper bound. For the complete grid find the
smallest excursion giving all thirteen primes. If there is no
success within radius 2,000,000, report a lower bound there and
assess cost before extending. Test the separate restriction
fixing both endpoints if affordable. Check that no smaller
example can be missed, including integer-valued quadratics and
the prime two. Verify every claimed prime by deterministic trial
division and give a divisor for composite gaps in examples.
Use independent enumerations for the extrema. Test whether
the spacing alone forces the observed anchors, using the
small primes dividing the original D. This is a descriptive
grid census. Use one low-priority CPU at a time, with no prize
labels, GPU allocation or Colab work.

## After the first three searches

The saved line reaches eleven. Two misses, on rows 2 and 8,
break the quadratic. The first grid window, starting at 4,943,
wins the free-anchor search. The first observed win for fixed
endpoints needs radius 672,768. Independently verify those bounds.

* Relax the row boundary on the saved line. Keep every number
  in the original numerical grid and require thirteen distinct
  primes. Keep exactly two original numbers in the same positions,
  and require the other eleven to be new. Find both the nearest
  excursion without a sorting constraint and the nearest increasing
  example. Start with a radius cap of 100,000,000. If affordable
  allow the entire numerical range and count every qualifying
  solution. Prove the extrema with independent checks.
* Within the strict row boundary, check one fixed row on the saved
  line. Allow every integer-valued quadratic that keeps exactly
  one original prime and has nonzero second difference. Find the
  maximum prime count, minimum radius for that score, and all ties.
  Include arbitrarily located anchors and evaluate the exact
  score or a certified upper bound for every path. Compare with
  two fixed rows.
* For complete examples check extension at both ends with the
  same quadratic in each case. Inspect any recurring residue
  obstruction in the winning formulas. Count all full two-anchor
  solutions inside their rows on all 596 windows if practical
  under the original radius cap. Keep minima and full counts
  distinct. Compare multiplicity by source window and by
  orientation of the curvature.

## After finding five one-anchor paths of twelve

The nearest 12-hit path fixes row 2 and misses row 6. Remove
the last anchor and try every integer-valued quadratic inside the
saved rows. Require no common primes with the original line. Count
the complete paths over the full radius 15,014, minimize radius,
report all ties and check a second way. Compare positive and
negative curvatures and the extra requirement that **all thirteen
displacements have the same sign**. For every winning example
verify primality directly, its successive gaps and possible
extensions. Use the measured histogram only to motivate this new
census. No forecast of prime counts from the old outcomes.

## After observing 40 complete paths

The two enumerations agree on the nearest example, which extends
to fifteen primes. Check extensions of every path on both sides,
keeping the same recurrence, once inside the original row widths
and once without a horizontal cut until the first composite or
exit from the original number range. Confirm the breaks by direct
division. Count distinct primes, crossings at integer rows, and
the largest set that can be drawn without crossing in the
thirteen rows. For the noncrossing count include the original
as a mandatory column, require strict order at each sampled row,
and also check strict order continuously between rows. If the 13
paths that stay to one side share no pixel, check whether they
and the original can make a 13-by-13 all-prime display.
Check the discriminants of the winning quadratics for small
divisors. Verify the set of complete paths independently.
