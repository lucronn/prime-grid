# Can a repeated 7 × 7 patch predict its center?

## Protocol before hiding centers · December 24, 2026

Use the [published row and spiral catalog](https://github.com/lucronn/prime-grid/blob/9582d9bf/map/counts.js)
from commit 9582d9bf. The [generator](https://github.com/lucronn/prime-grid/blob/9582d9bf/tests/scan_map.cpp)
records every complete positive-arm 7 × 7 patch with ten
or more primes. A 180-degree reflection repeats the same
integers. Count each positive position once.

* Rebuild each published mask by exact small-integer primality
  and check its orientation, prime count, center and group.
  Hide the center. Keep patches with at least ten primes among
  the remaining 48 positions. This condition retains complete
  coverage for either center label. Tabulate singleton masks,
  repeats and masks with both answers by layout. A disagreement
  rules out an exact prediction from that mask. Check all
  contradictory centers by trial division and give an example
  with disjoint integer neighborhoods if present.
* Test a direct memorization rule. Train on center integers
  through 268,435,456. Score larger centers only when all their
  positions are above the boundary. Require all training
  positions at or below the boundary. A mask gets a prediction
  only if its training observations agree. Count coverage,
  correct predictions, errors and the always-composite control
  on identical covered examples. Repeat after the center passes
  division by primes through 13 and through 37, respecting
  equality to the divisor. Fit each layout separately.
* For row masks use the ten or more visible prime positions
  to infer possible center residues modulo 2, 3, 5, 7, 11
  and 13. Omit cases in which a visible prime could equal
  the divisor. Count how often a residue is forced and how
  often a center is ruled composite by these implications.
  Verify every inferred exclusion by direct arithmetic.
* Descriptive transfer check on an existing public catalog,
  one low-priority thread. Preserve the reserved candidate
  sets. No test of a prospective large prime.

## Follow-up before counting admissible positions

All 3,361 eligible row placements forced the center modulo
2 and 3. The center-free 48 offsets split evenly into six
classes modulo 6. Find the maximum number of visible primes
permitted by congruences if the center is also prime. Test
the full patch separately. Enumerate center residues for
primes up to 17 by intersecting masks. Check the extremum
by direct subset enumeration after 2, 3, 5 and 7. Record
a witness to local admissibility and compare with the
observed maximum. State the exception for small primes.

Independently trial-divide every position of the first
contradictory pair surviving the 37 screen in each layout.
Give the full factorizations of the composite centers and
the relative positions. Count the union of the forced
row exclusions and compare it with direct division.

## Follow-up before scanning the maximum masks

The local ceiling is 13 primes in a 7 × 7 row square for
entries above 7, and a central prime allows 12 visible
neighbors. Count every possible 13-position mask through
prime 17. Generate only admissible center classes with
the Chinese remainder theorem. Enumerate the centers in
the public board, check physical boundaries, handle small
prime exceptions directly, and count how many are left
after a wheel through 37. Independently test the remaining
positions for primality to check the published absence of a
13-prime row square. Use the original width, bounds and
positive arm. Record all center remainders modulo 30,030
at the penultimate stage. Measure wall and CPU cost and
avoid applying a local count reduction to the prize budget.

## Final sieve check after locating a near miss

Only 19,217 centers remained after division through 37.
One of these had 12 prime survivors, with the thirteenth
divisible by 41. For every remaining center find the first
prime divisor that excludes one of its 13 required entries,
respecting equality. Record the largest such prime and a
center that attains it. Verify a complete proof using only
small divisors by rechecking that at most 12 cells can
remain at every terminal center and in all 16 edge cases.
Cross-check the last survivor without the last prime.
This is a statement about a fixed set of complete squares.

## The row square has a sharp local ceiling

At width 32,767 the 7 × 7 square has **six** locally possible
13-prime arrangements away from the small-prime exceptions.
The six center classes modulo 210 are 23, 35, 37, 173, 175
and 187. The center is occupied in four of them. In the
35 and 175 classes the center is composite. This geometry
differs from the [13-term line](prime_thirteen.md), and
the spiral uses different offsets.

For center n the cell values have offsets $a+32767b$,
$-3\le a,b\le3$. For each prime p avoid every offset
congruent to $-n\bmod p$ unless its value is p itself.
Intersecting the allowed masks over all center residues gives
the following maxima and counts. The last column counts
different sets of 13 surviving positions when the maximum
is 13.

| Through p | Period | Max possible | Center residues allowing 13 or more | Distinct sets at 13 |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 2 | 25 | 2 | |
| 3 | 6 | 17 | 6 | |
| 5 | 30 | 14 | 25 | |
| 7 | 210 | 13 | 6 | 6 |
| 11 | 2,310 | 13 | 18 | 6 |
| 13 | 30,030 | 13 | 30 | 6 |
| 17 | 510,510 | 13 | 230 | 6 |

For each of the six sets, the members miss a residue class
at each prime through 13. A larger prime always has a free
residue among 13 offsets. The Chinese remainder theorem
therefore permits avoiding every prescribed finite set of
prime divisors simultaneously. Actual simultaneous primality
is a stronger requirement. The 30 classes modulo 30,030 are

~~~text
455 1223 1225 2077 4235 5005 5017 8645 8843 9695
9697 10465 12143 12145 14093 15937 17885 17887 19565 20333
20335 21187 21385 25013 25025 25795 27953 28805 28807 29575
~~~

### A short exclusion for the entire board

A complete positive-arm patch must have its center between
98,306 and 536,739,841 inclusive and stay at least three cells
from both horizontal edges. There are 32,761 possible center
columns. Of the positive half of that centered square, remove
the first $3(32761+1)$ centers to keep the closest corner
strictly positive. This gives **536,543,274** complete centers.
The first 16 centers were checked separately for equality to
a small prime. All later entries exceed 17.

Build possible centers by lifting each surviving residue r
modulo M to $r+jM$ for $0\le j<p$ at the next prime p.
Discard a class as soon as fewer than 13 positions remain.
The 230 classes above yielded 241,717 regular centers.
Checking 19 through 37 reduced these to **19,217**. Thus
19,233 centers including exceptions require the last checks,
about 1 in 27,897 of the initial count. That ratio counts
centers reaching a stage of this particular query.

Testing all 13 required entries of the 19,217 translated
patterns reproduced zero complete hits. One center had
12 surviving primes, eight had 11 and 73 had 10. The
near miss at 5,155,465 failed at 5,155,463 = 41 × 125,743.
There are five 12-prime row patches in the full catalog.
Only this one remained eligible for 13 through 37.
[Open the near miss](https://lucronn.github.io/prime-grid/map/#layout=rows&shape=square&layer=dense&center=L5155465)

A second proof uses only the **369 primes through 2,521**.
Check every final neighborhood of 49 cells by division and
treat a prime equal to its divisor as surviving. At most 12
positions survive in every case. Stopping just before 2,521
leaves 13 positions at 374,832,383. The next strike is
374,930,683 = 2,521 × 148,723. Direct trial division found
eight actual primes there. This proves minimality for the
consecutive-prime cutoff in this sieve.

## Predicting the hidden center

The row patches below match at **all 48 visible positions**.
They have disjoint integer sets. Both centers pass division
through 37. The left center is prime. On the right,
22,758,577 = 137 × 283 × 587. X marks a prime and a dot
marks a composite.

~~~text
187151977    22758577
X...X.X      X...X.X
...X...      ...X...
..X.X..      ..X.X..
...X...      .......
..X...X      ..X...X
.......      .......
....X.X      ....X.X
~~~

[Prime center](https://lucronn.github.io/prime-grid/map/#layout=rows&shape=square&layer=dense&center=L187151977)
· [Composite center](https://lucronn.github.io/prime-grid/map/#layout=rows&shape=square&layer=dense&center=L22758577)

In the spiral, 167,620,891 is prime while 325,357,231 =
191 × 853 × 1,997. The surrounding 48 indicators again
agree and the integer neighborhoods are disjoint.
[Prime center](https://lucronn.github.io/prime-grid/map/#layout=spiral&shape=square&layer=dense&center=L167620891)
· [Composite center](https://lucronn.github.io/prime-grid/map/#layout=spiral&shape=square&layer=dense&center=L325357231)

The [checker](prime_map_blind.py) reproduced 4,352 row
placements and 22,247 spiral placements. These included
212 and nine patterns respectively with at least three copies.
Hiding the center leaves 3,361 and 15,381 qualifying
placements with at least ten visible primes. Among them
2,367 and 14,971 masks are distinct. Every conflicting
mask below had a disjoint pair. Trial division confirmed
each conflicting center and all 98 entries of each example.

| Layout | Center sieve | Repeated masks | Both answers | Test centers | Test primes | Covered | Correct | Composite control | Missed primes | False primes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Rows | None | 756 | 22 | 881 | 8 | 373 | 367 | 371 | 2 | 4 |
| Rows | 13 | 34 | 12 | 45 | 8 | 13 | 10 | 12 | 1 | 2 |
| Rows | 37 | 17 | 7 | 36 | 8 | 5 | 4 | 3 | 1 | 0 |
| Spiral | None | 403 | 48 | 4,359 | 291 | 179 | 148 | 162 | 12 | 19 |
| Spiral | 13 | 68 | 34 | 1,126 | 291 | 37 | 15 | 22 | 10 | 12 |
| Spiral | 37 | 39 | 21 | 851 | 291 | 24 | 11 | 15 | 4 | 9 |

The lookup improved on predicting composite in one comparison
by one correct prediction among five covered examples. It
missed a prime there and lost to the control in the other
five comparisons. Overlapping patches inside each split
can share integers. These are descriptive counts on the
published board.

### Why a mask can reveal so much

Each residue occurs eight times modulo 6 among the 48 row
offsets. All visible primes greater than three have the
same offset parity relative to the center. Nine or more
cannot all have the same residue modulo 6, so at least two
residues modulo 3 occur. The third is forbidden. Thus the
visible mask determines the center modulo 6. This argument
uses only fixed spacing and the absence of divisibility.

| Prime | Placements with forced residue | Forced composite |
| ---: | ---: | ---: |
| 2 | 3,361 | 1,446 |
| 3 | 3,361 | 971 |
| 5 | 3,322 | 1,264 |
| 7 | 2,677 | 657 |
| 11 | 3 | 3 |
| 13 | 0 | 0 |

The union of inferred exclusions is 2,941 centers. Direct
division through 13 excludes 3,159, including every inferred
case. A 100-million-digit search for one prime permits
composite neighbors. Applying the six-class restriction
there would discard viable centers. Neither the lookup nor
the patch-count ratio earns a reduction in the prime search.

## Reproduction

Use Python 3.12 with python-flint 0.9.0 in the public research
directory. The deployed and local files had the same SHA-256
digest, pinned in the script.

~~~sh
nice -n 19 python -B prime_map_blind.py ../../map/counts.js
~~~

The final run used 3.91 CPU / 3.96 wall seconds on one
low-priority M4 thread, 66,420,736 peak resident bytes.
Separate direct checks, pilots and repeats extra. Only the
released small-integer board was used. No GPU or new
large-candidate outcomes entered the analysis.
