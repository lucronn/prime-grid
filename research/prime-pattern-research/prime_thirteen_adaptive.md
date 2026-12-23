# Can choosing a different spacing for every exponent predict a prime?

## Protocol before running · December 23, 2026

Earlier tests used [fixed spacings](prime_thirteen_coverage.md)
or compared [individual alternatives](prime_thirteen_predict.md#the-eight-largest-reports).
A ruler that moves for each center could find near-complete lines
missed by any one fixed spacing. To check repeatability within
the same picture, seek two strong lines that share only the center.

Use the prime exponent p as the center. For each integer m from
1 to 13 count the primes at p ± 30,030mj for j = 1 through 6.
All steps have exactly the same set of prime divisors. Take the
largest sum for **two spacings with disjoint neighbor sets** as
the primary score (0–24). Neither score counts p. The strongest
individual spacing (0–12) is a descriptive comparison. Keep
the original spacing and direct screening as controls.

* Replay the [verified stream](prime_thirteen_coverage.md#reproduction)
  on [3 million, 84 million), so all neighbors are positive and
  every million has complete search coverage. Drop the original
  center 15,113,803. Use the common screen through k = 16.
  Rank the top quarter in each million and residue modulo four,
  averaging ties, including millions with no discoveries. Report
  the first possible discovery in descending score order, tie size,
  and the number of known discoveries selected per p² log₂ p work
  relative to uniform. Use the exact within-group uniform tail,
  19,999 shuffled placements (seed 2026122351) and 19,999 whole
  million bootstrap draws (seed 2026122352). Direct control uses
  k through 32. Require at least 1.05× yield, lower 95% endpoint
  above one, upper tail below .025 and better yield than the
  fixed and direct controls to merit further investigation.
* For prize size use all [333 million, 450 million) after the
  common k = 32 screen. Measure survival through 128 in the same
  quarter design, with direct control through 64. Use 19,999
  whole-million resamples, seed 2026122353. Give the highest
  score, its multiplicity and passes, and the lowest exponent
  tied for first. Also check which tied maxima appear on the
  December 19 available list. Check both best lines independently
  for the reports and leading exponents. Use no new full tests.
* Treat this as an exploratory replay on public data used in
  previous comparisons. A pass or an available entry has unknown
  primality. These outcomes cannot establish a prime probability
  or a reduction in total search time. Use one low-priority thread.

## Follow-up fixed after the first replay

The only prize-size maximum was absent from the unassigned list.
After fixing that exponent, look up its public status and verify
the two recorded divisors. Repeat the identical ranking restricted
to the archived unassigned inventory, taking the smallest exponent
among ties. Report the tie size, independently check its neighbors,
then look up its public status and give the generic probability
from the recorded trial depth if unresolved. Reconstruct the
scores by a second method on both full pools and check the top
quarter results by integer counts. This single nomination is an
illustration on previously screened candidates. It earns no
additional probability credit.

## What the moving ruler chose

Among **5,107,068** prize-size exponents, one scored 19 out of
24. Both recorded factors of the 118,416,636-digit number
2^393371549 − 1 passed independent modular checks. For each
factor q, both Python and FLINT gave 2^393371549 mod q = 1.
Both q are prime, lie strictly between 1 and the tested value,
and changing q to q + 2 broke the equality.
[PrimeNet record](https://www.mersenne.org/M393371549)

| Verified q | k in q = 2kp + 1 |
| ---: | ---: |
| 6,901,310,455,657 | 8,772 |
| 506,404,503,375,857 | 643,672 |

Of the 2,315,952 available exponents, **15** tied at 18.
The smallest was **337,597,459**. Its 101,626,962-digit
Mersenne number had cleared trial factoring below 2^76 and
was untested for primality on December 23. At that depth
the Mersenne model gives about **1 in 2,598,221** for a generic
candidate of that size. Selecting the smallest breaks the tie.
[PrimeNet record](https://www.mersenne.org/M337597459) ·
[Probability formula](mersenne.py#L87)

Each row below shows a line through the same exponent p at
the indicated spacing. A filled square marks a prime exponent,
a dot marks a composite and the center is excluded from scoring.

~~~text
p             spacing   −6 −5 −4 −3 −2 −1  0 +1 +2 +3 +4 +5 +6   hits
393,371,549    30,030    ■  ■  ·  ■  ■  ■  p  ■  ■  ■  ■  ■  ■    11
              240,240    ■  ■  ■  ■  ·  ■  p  ■  ■  ·  ·  ■  ·     8

337,597,459   240,240    ■  ·  ·  ■  ■  ■  p  ■  ■  ·  ■  ·  ■     8
              390,390    ■  ·  ■  ■  ■  ■  p  ■  ·  ■  ■  ■  ■    10
~~~

For m < n, the first shared positive displacement divided by
30,030 is lcm(m,n). This fits on both lines exactly when
n/gcd(m,n) ≤ 6. Of 78 pairs, 46 have disjoint neighbor sets.
Each exponent gets all 46 chances to score well. The repeated
search is therefore included in the comparison.

## How well it predicted known discoveries

Of 4,076,222 historical candidates, 12,252 scored strictly
higher than the best discovery at p = 42,643,801. Another
46,502 tied at its score of 15, including the discovery.
Even a favorable ordering of ties would require at least
12,253 picks to reach the first discovery by global score.

For the fixed quarter quotas, fractional counts average ties.
The historical comparison had 15 known discoveries. The prize
comparison had 4,829,694 early passes. Those passes include
the proven composite above.

| Rule | Historical discoveries | Discoveries per work vs uniform (95% interval) | Prize passes | Prize passes per work vs uniform |
| --- | ---: | ---: | ---: | ---: |
| Uniform | 3.750 | 1 | 1,207,423.50 | 1 |
| Two disjoint lines | 3.339 | 0.891 (0.113–1.781) | 1,207,503.47 | 1.000067 |
| Best single line | 1.971 | 0.526 (0.051–1.183) | 1,207,390.90 | 0.999973 |
| Original step | 6.140 | 1.637 (0.694–2.642) | 1,207,060.22 | 0.999699 |
| Direct screen | 3.858 | 1.029 (1.028–1.030) | 1,242,882.38 | 1.029367 |

Under uniform placements the exact upper tail for the pair
was 0.589112. Of 19,999 shuffled placements, 11,904 reached it.
At prize size the pair's interval was 0.999765 to 1.000358.
The direct control gained 35,459 early passes over uniform,
compared with 80 for the pattern. Additional direct screening
eliminates some composites by construction. These measurements
omit ranking and screen costs. Resampling millions is descriptive
because the neighborhoods can cross million boundaries.
The [original step's strongest historical subset](prime_thirteen_pixel_forecast.md#how-much-did-the-choice-of-range-matter)
has already been examined. The adaptive score fails the discovery
criterion. Retire it for candidate scheduling.

## Reproduction

Use the [pinned environment](prime_thirteen_survival.md#reproduction)
and the directory containing the [two verified streams](prime_thirteen_coverage.md#reproduction).
Both scripts accept --archive for a copy of the public inventory.

~~~sh
run13 prime_thirteen_adaptive.py "$coverage"
run13 prime_thirteen_adaptive_check.py "$coverage"
~~~

The [segmented sieve](prime_thirteen_adaptive.py) scores the
46 pairs by the gcd criterion. The [second calculation](prime_thirteen_adaptive_check.py)
uses the archived list, FLINT at the edges, set intersections,
per-step maxima and exact rational quotas. Both gave identical
score streams and selected counts on both pools. SHA-256 of
one byte per exponent in increasing order follows.

~~~text
historical  6ad3fd82da5be6e667ce93a08b126085fa6989ae07ea1406b3ce039dfaabff23
prize       6284e44d069f8ca9178d96d9bbd80b50e2a6fef2a21e34d5b77d2aaee7ab997a
~~~

An initial run stopped on a count assertion when the summary
picked the most frequent score instead of the highest occupied
bin. The corrected runs used 5.20 and 4.38 CPU seconds with
peaks of 514,670,592 and 477,184,000 resident bytes. Earlier
development runs added 7.68 CPU seconds. One low-priority M4
thread, public data, zero GPU and no full primality tests.
