# Beyond the original 13-prime line

## Plan before the checks · December 23, 2026

Work at step 30,030. Retain the [published minimum differences](https://oeis.org/A033188)
and [first terms](https://oeis.org/A033189) for lengths 13 through
16 as external records. Check each reported example with two primality
methods and verify the first impossible length at this spacing. Distinguish
verifying a witness from establishing that no earlier start works.

For pairs in 13 columns, fix gaps 2, 4, 6, 8, 10 and 12. Count ordinary
starts a with every site a + 30,030 i + x prime for 0 ≤ i < h and
x in {0, gap}. No folds. The limit on a is inclusive, independent of
gap and height. Find the earliest eight-row block across all six gaps.
Compare seven and eight rows through 100 billion starts, including
the original grid. If eight has no hit, extend eight alone up to one
trillion starts. Count windows, so a longer run can contribute several.
Check the earliest start for primality, intervening primes and maximal
height. Verify completeness up to the witness with a second enumeration.
Only include longer heights if affordable under the same start limit.

Estimate relative counts per gap from the local overlap factors before
scanning. Compare them with the six-prime wheel alone. For equal numbers
of starts and gaps, compare total occurrences and costs for the top two
predicted gaps. Use smaller gap first on ties. Count the cost of ranking
and sieving. Use seven rows for the comparison and reserve starts above
2,684,190,725 for new evidence. Include all gaps for the census, even
if the relative rankings agree or have little power. Report the count
of distinct runs as a dependence check. This is exploratory and cannot
determine individual prime odds.

For the prize search ask whether even three corners of one of these
rectangles, scaled by an arbitrary common rational, can occur among
the selected generalized Fermat bases. Use either orientation and
any of the same six gaps. Test all five-field products allowed by the
field list, even ones omitted from the grid. Check the algebraic
reduction, then look for exact witnesses or certify absence by
enumeration. Use only the public geometry. No outcome labels.

Use one low-priority CPU thread. Keep both GPU and Colab idle.

The prior [relative weight calculation](prime_thirteen_pairs.py) gives
gap 8 then 10 for seven and eight rows. The six-prime reference prefers
6 and 12. Charge actual ranking and scan times separately. Compare new
starts in a separate pass so the timing excludes the previously inspected
panels. The comparison is per start first, then per elapsed second.

## Density check suggested in parallel

Hold the 6,524 line primes in the [census](prime_thirteen.csv) fixed.
For all 596 centered 13 by 13 windows, keep all side cells divisible by
a prime through 719 composite. Independently shuffle the other labels
in each magnitude band [2^k, 2^(k+1)−1] truncated at 536,838,145,
preserving each band's prime count. Rank windows by the number of eligible
side cells, conditional expected prime count and chance of reaching 35.
Calculate bounds on the probability of at least one 35 among the centered
windows, accounting for shared sites and drawing without replacement.
This model is a retrospective diagnostic. The width and the original
line were chosen after seeing the grid.

## Follow-up after seeing two eight-row windows

At gap eight the initial count returned starts 713,747,849,123
and 713,747,879,153, one row apart. The resulting nine-row run
and the original seven-row run start in the same class modulo
2,730. Check for more runs in that class and count the number of
eligible classes without assigning a discovery probability to this
post hoc match. Record how many pairs are consecutive primes,
including cases with larger divisors in the intervening positions.

For a common comparison extend the seven-row count to one trillion
starts per gap and include all 13-term lines at the same vertical
spacing through that start limit. Repeat the original two-gap ranking
on (100 billion, one trillion] counting both windows and maximal runs.
Any window continuing an earlier run contributes no new run. Verify
the two-column counts with a separate sieve and arithmetic, check
all longer blocks via the seven-row starts, and check the 13-term
lines with two different periods. Stop at the common bound.

## What a trillion starts revealed

**The square around 15,113,803 still leads at step 30,030.** Eleven
starts gave a full column of 13. The saved square has 35 primes and
the other ten have at most 20. At this same row spacing two columns
eight apart can stay prime for **nine consecutive rows**. We found
only one run that long among all six gaps through 12. It starts with
713,747,849,123 and 713,747,849,131. Each of the nine pairs consists
of consecutive primes. These 18 primes fill two unbroken columns and
are the only primes in their centered 13 × 13 square.

[Open the nine pairs](https://lucronn.github.io/prime-grid/milestones/#nine-pairs)
· [Return to the original column](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes)

![Seven pairs and nine pairs with divisors of the intervening numbers](prime_thirteen_nine.png)

### Why the pairs repeat

Subtract the original seven-row start 13,064,633 from the new one.
The difference is exactly **261,441,313 × 2,730**. Their residues
modulo 30,030 are 1,583 and 4,313. They agree modulo 2, 3, 5, 7 and
13 and differ modulo 11. Every left prime in both runs is 8 modulo
105. The next three odd numbers therefore have divisors 5, 3 and
7 in that order. Every even number in between exceeds 2. Since
30,030 is a multiple of 210, this proof works on every row.

At the new run the left column has a multiple of 17 immediately
before the first row and a multiple of 29 just after the ninth. On
the right those two numbers have least divisors 173 and 98,479.
The original seven-row run has a longer left column of ten.
Among all 30,030 classes, 1,485 allow both endpoints at gap eight
to avoid the first six primes, 394 also block every interior site
by these primes, and nine of those classes match the original start
modulo 2,730. Of the seven maximal runs at gap eight, the first and
last alone match that remainder. This agreement was noticed after
the search. It explains the empty space between the endpoints,
while primality at the endpoints still requires a test.

| Gap | Seven-row windows | Distinct runs | Runs with every pair consecutive | Maximum rows |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 2 | 2 | 2 | 7 |
| 4 | 3 | 3 | 3 | 7 |
| 6 | 1 | 1 | 1 | 7 |
| 8 | 9 | 7 | 3 | 9 |
| 10 | 3 | 3 | 1 | 7 |
| 12 | 3 | 3 | 1 | 7 |

The two eight-row windows begin at 713,747,849,123 and
713,747,879,153. The second starts one row into the first.
None of the other 18 maximal runs went past seven. All odd gaps
are impossible here. Any pair with an even prime would need 2,
and the next row of that column would be even as well.

### The line of thirteen

| First prime | Primes in the centered 13 × 13 square |
| ---: | ---: |
| 14,933,623 | **35** |
| 2,085,471,361 | 15 |
| 132,420,258,931 | 15 |
| 185,041,386,139 | 19 |
| 682,539,280,751 | 19 |
| 834,172,298,383 | 20 |
| 834,172,328,413 | 20 |
| 856,378,247,603 | 18 |
| 856,378,277,633 | 17 |
| 888,867,525,577 | 16 |
| 931,115,864,233 | 15 |

These 11 windows belong to nine distinct runs. Each of the two
14-term lines gives two windows. This comparison fixes both the
step and a full middle column. The [unrestricted original grid](prime_squares.md)
has a 40-prime square. Prime density generally falls with magnitude.

The [minimum-step records](https://oeis.org/A033189) answer the
earlier open question beyond the 20-trillion cutoff. Trial division
through the square root and FLINT checked all 58 terms. The published
record supplies priority and minimality beyond our own search limits.
[Record history](http://primerecords.dk/aprecords.htm#minimal)

| Terms | First prime | Last prime | Least divisors just before and after |
| ---: | ---: | ---: | ---: |
| 13 | 14,933,623 | 15,293,983 | 29, 19 |
| 14 | 834,172,298,383 | 834,172,688,773 | 1,201, 17 |
| 15 | 894,476,585,908,771 | 894,476,586,329,191 | 17, 223 |
| 16 | 1,275,290,173,428,391 | 1,275,290,173,878,841 | 17, 17 |

At step 30,030 any 17 successive terms cover all residues modulo 17.
The only way the multiple itself can be prime is a start of 17.
Its fifth term is 120,137 = 19 × 6,323. Thus 16 is the sharp maximum.

### How much of the density was predictable?

The [conditional calculation](prime_thirteen_density.py) ranked the
original 596 centered squares using only the known central lines,
divisibility through 719 and counts in 17 bands of numerical size.
The saved square tied for most eligible side cells at 26. Weighting
by the fraction prime among survivors of each magnitude made it the
unique first choice. Its expected count was 31.789, the next best
30.421 at first prime 2,280,917 and step 870,870. Those two actually
finished first and second with 35 and 32.

In the band containing the saved square, 513,607 of 710,722
unfixed survivors were prime. The hypergeometric chance of at least
22 in 26 draws is **11.392%**. The [narrower local comparison](prime_squares.md#how-unusual-are-the-22-surrounding-primes)
used the exact interval of the square and gave 9.20%. Changing the
reference pool changes the answer.

Across the 596 centered windows only 24 have enough survivors to
reach 35. Their 465 unfixed sites split into 16 isolated windows
and four pairs of overlapping windows. For each pair, count the
choices of prime labels on shared, left-only and right-only sites
by the multivariate hypergeometric distribution. Convolve over
bands, counting a shared hit once in each score. Process groups
in decreasing order of their chance of reaching 35. In a band
with K primes among N survivors and r sites already exposed, the
remaining count lies between max(0,K−r) and min(K,N−r). The next
group's success probability is increasing in that count by coupling
with a random permutation of the remaining sites. This bounds
each conditional probability even given all earlier misses.
Multiply the corresponding bounds for misses and take complements.

Under this shuffle the chance of at least one 35 is between
**13.9963% and 13.9968%**, rounded outward. The [independent check](prime_thirteen_density_check.py)
sieved the bands directly and drew labels one site at a time,
including shared sites. It reproduced the marginal and paired
probabilities within 10⁻¹³. The shuffle holds each known line
prime fixed but can create new progressions. It estimates the
maximum on the fixed list only. The crop, threshold and screen
came from earlier observation. The result has no interpretation
as a prospective significance test.

## Cost of the gap ranking

The six-prime rule favored gaps 6 and 12. Including the overlapping
residues at larger primes favored 8 and 10. For seven rows the latter
weights assign 29.60% to eight and 26.65% to ten. Scores compare
equal numbers of starts. Each range includes fresh ranking time,
mask construction, process startup, screening and primality checks.
The timings below are single observations.

| Starts | Gaps | Seven-row windows | Distinct runs | Seconds |
| --- | --- | ---: | ---: | ---: |
| 2,684,190,726–100,000,000,000 | 6 and 12 | 0 | 0 | 0.248 |
| Same | 8 and 10 | 1 | 1 | 0.474 |
| 100,000,000,001–1,000,000,000,000 | 6 and 12 | 4 | 4 | 2.145 |
| Same | 8 and 10 | 9 | 7 | 4.245 |

In the larger range the higher-ranked gaps cost 1.98 times as much
because more starts survive. The rates are 2.12 versus 1.87 windows
per second, or **1.65 versus 1.87 distinct runs per second**.
The nine-row run reverses the comparison if its three windows are
counted separately. There are too few distinct runs to settle a
speed advantage. The ranking remains useful for choosing examples
to display.

The [first sieve](prime_thirteen_records.cpp) uses period
2 × 3 × 5 × 7 × 17 × 19 × 23 × 29. For each admissible residue,
one 64-bit word tests both columns on 64 shifts of the period.
The [second sieve](prime_thirteen_replay.cpp) marks coprime
positions in a circular strip of period 2 × 3 × 5 × 17 × 19 × 23 × 31,
intersects seven vertical positions, then pairs two columns. It
uses the inverse of the period to sieve their common row indices.
Both handle starts through 719 separately. For seven rows the
counts surviving the 719 cut above 719 agreed for each gap,
1,323,641 in total. FLINT and GMP tested opposite ends first.
Trial division verified all endpoints in the surviving runs.
For single lines both periods of the [prior extension sieve](prime_thirteen_extend.cpp)
gave 541,131 large candidates through the same cut and the identical
11 successful starts. The two periods share an implementation.

## Can even three corners appear in the prize grid?

**No three bases in the selected grid form these corners**, even
after uniform rational scaling, translation and either reflection.
A corner means one row step and one gap meeting at an endpoint.
This covers each tested gap 2, 4, 6, 8, 10 and 12. It does not
address changing the step-to-gap ratio.

Use the [public geometry](prime_line_13.md#all-13-term-lines-of-bases-in-the-selected-grid)
with C = dS, 458 ≤ d ≤ 638 and S a product of five distinct
fields 1 + Rk among 58 choices, R = 524,288 and 1545 ≤ k ≤ 2070.
Write V and H for the vertical and horizontal changes from one
corner. A common scale gives gV = ±30,030H for gap g. Modulo R
this same relation holds for the multiplier changes e and f.
In the box |e|, |f| ≤ 180 only zero solves it, checked at all gaps.
Cancel the common multiplier.

Let A be the sum of the five labels k. Then S ≡ 1 + RA modulo R².
The same relation holds modulo R for the vertical and horizontal
changes of A. To bound them, set u = k + 1/R. The function
u − 1800 − 1800 log(u/1800) lies between zero and
(u − 1800)²/(2 min(u,1800)) by integration of its derivative.
The latter is below 22 throughout [1545,2071]. For a pair of
products this gives |ΔA| ≤ 110 + 1800 |Δ log S|.
The strip has upper-to-lower ratio
below 1.4. Vertically the log change is below 0.4 and horizontally
it is below 0.4 × 12/30,030. Thus |ΔᵥA| < 830 and |ΔₕA| < 111.
In this second box the only congruence solution is again zero.

All three products now have the same A. Write S = 1 + RA + R²T.
After appending a field labeled k, update T to (1 + Rk)T + kA,
using the old sum A. The final T fits in 113 bits. A vertical
difference of T must be a multiple of 30,030/gcd(g,30,030),
hence of 1,001. Group all 4,582,116 products by A and T modulo
1,001. For each ordered-by-size vertical pair a < b in a group,
put h = g(b−a)/30,030. Whenever h is integral search the entire
same-A list for a−h, a+h, b−h and b+h.

| Gap | Integral vertical pairs | Third corners |
| ---: | ---: | ---: |
| 2, 4 or 8 | 2,672,257 each | 0 |
| 6 or 12 | 3,499,422 each | 0 |
| 10 | 10,404,917 | 0 |

The [exact search](prime_thirteen_corners.cpp) checked all
13,553,788 same-sum pairs agreeing modulo 1,001, including products
outside the selected grid. All 24 planted orientations passed.
An [independent count](prime_thirteen_corners.py) used products
modulo 15,015 to reproduce every vertical total. These bases are
the inputs to the generalized Fermat expression, so this check
closes the literal geometry route on the current candidate list.
Changing the individual prime rate would require a separate effect.

## Reproduction

Use [the offline environment](prime_thirteen.md#reproduction)
with assertions enabled, clang++ and one low-priority M4 thread.
Each Python entry point builds any required C++ in a temporary
directory. Add matplotlib 3.11.2 for the figure. CPU includes
user and system time. The six final runs used 44.30 CPU and
48.04 elapsed seconds in total. Peak resident size 192,135,168
bytes. Development runs and browser checks are additional.
No GPU, Colab or reserved outcomes.

| Entry point | CPU seconds | Wall seconds |
| --- | ---: | ---: |
| [Record and paired scans](prime_thirteen_records.py) | 19.72 | 20.90 |
| [Independent replay](prime_thirteen_replay.py) | 15.59 | 16.92 |
| [Density ranking and bounds](prime_thirteen_density.py) | 0.64 | 0.66 |
| [Direct sieve and sequential draws](prime_thirteen_density_check.py) | 1.67 | 1.73 |
| [Base geometry](prime_thirteen_corners.py) | 5.06 | 5.67 |
| [Comparison figure](prime_thirteen_nine.py) | 1.62 | 2.16 |
