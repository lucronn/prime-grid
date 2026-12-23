# Can the 35 prime pixels pick a Mersenne prime?

## Protocol before scoring · December 23, 2026

Use the [original square](prime_squares.md) with center 15,113,803,
row step 30,030, and column step 1. The 35 primes include a
complete central column. In the literal fixed orientation, remove
the central pixel. Score a translation by the number of its
**34 remaining marked sites** that are prime. The 12 other column
sites are part of that score. Unmarked cells have zero weight.
Use the total number of prime neighbors in all 168 surrounding
cells as a secondary density comparison. Keep the orientation,
scale and center fixed throughout.

### Can the actual number match the picture?

For odd prime exponents p above 13, precompute the row and column
hits forced by primes through 43 at the center N = 2^p − 1.
The multiplicative orders of 2 at these odd primes divide 27,720.
Enumerate the units modulo 27,720. For prize-size p all entries
exceed 43. Give the greatest possible number of the 34 marks
remaining after those exclusions, the counts by p modulo 8 and
one residue attaining the bound for that screen. Check by direct
modular powering and a separate doubling recurrence. A surviving
site can still be composite. This comparison tests feasibility of
the actual geometry, not the probability of a prime.

### Can its exponent pick out a discovery?

Reuse the [two checked intervals](prime_thirteen_coverage.md)
and the common screen through k = 16. Keep the full historical
coverage from 500,000 to below 84 million and the prize snapshot
from 333 million to below 450 million. Drop the example at
15,113,803 itself from the comparison. Check that it scores 34
before dropping it. The reports and the snapshot have been seen
in earlier work. This is an exploratory retrospective test.

* **Primary test.** Rank by overlap. Give the highest quarter of
  each million and residue modulo four a slot, averaging ties.
  Compare expected historical discoveries per unit of work with
  uniform selection, the 12-site column and direct screening
  through k = 32 at the same quotas. Use the previous x² log₂ x
  work proxy, exact within-group random-placement tail and
  19,999 whole-million resamples, PCG64 seed 202612231901.
  Require at least 1.05× uniform yield, lower 95% endpoint over
  one, one-sided tail below .025 and better yield than both
  controls before considering a new test on fresh discoveries.
* **Does the side pattern add anything?** Fix the million,
  exponent modulo 60 and the number of other prime sites in the
  column. Take a quarter within these finer groups. This holds
  the line score and whole-column exclusions by 2, 3 and 5 fixed.
  Report the exact upper tail on the same historical reports.
  Require this tail below .025 too. Density is descriptive only.
* **Single predictions.** Report how many screened exponents
  strictly outrank the highest scoring discovery in the whole
  historical interval and how many tie. Check the top overlap
  at prize size and its multiplicity, both before and after
  intersecting with the December 19 available list. Give the
  smallest tied exponent as an example and verify its marked
  pixels independently. The snapshot measures availability.
  No discovery label is assigned to any open exponent.
* Use the same primary quota comparison for prize availability
  with seed 202612231902. Independently reproduce all pixel
  counts with a packed odd sieve and exercise a corrupted score.
  Use one low-priority CPU thread and no new large tests.

## Results of the original overlap

Centering the picture on the **exponent** gave three equally
strong matches out of 5,242,042 screened prize-sized exponents.
All matched 20 of the 34 pixels. Only the first was in the
unassigned inventory. The two known factors below prove why the
other two dropped out. [Pixel comparison](prime_thirteen_pixel_plot.png)

| p | Digits in 2^p − 1 | Column + side matches | PrimeNet, December 23, 2026 |
| ---: | ---: | ---: | --- |
| 356,185,933 | 107,222,650 | 5 + 15 | [Primality untested, trial factoring through 76 bits](https://www.mersenne.org/M356185933) |
| 391,596,763 | 117,882,372 | 7 + 13 | [Factor 31,295,816,462,417,544,071](https://www.mersenne.org/M391596763) |
| 403,573,063 | 121,487,598 | 6 + 14 | [Factor 30,070,662,886,997,711,235,559](https://www.mersenne.org/M403573063) |

Both Python and FLINT gave 2^p mod q = 1 for each stated factor q.
The factors are strictly between 1 and 2^p − 1. Adding two to
either factor breaks the equality. The [project model](mersenne.py)
gives a generic estimate near one in 2.74 million for an exponent
of the first size with the same trial factoring. The score earns
no extra credit. No new full-size primality tests were run.

### Historical comparison

Of 4,225,244 historical candidates, five scored 21, the highest
overlap after omitting the source. The best of 20 known reports
had exponent 24,036,583 and scored 14. There were 10,506
exponents strictly ahead and 15,105 tied including that report.
In a global ordering by overlap all 10,506 ahead would have to
be passed before the first possible discovery.

| Policy | Reports retained out of 20, averaging ties | Historical reports per work relative to uniform | 95% interval | Prize inventory entries retained |
| --- | ---: | ---: | ---: | ---: |
| Uniform | 5 | 1 | | 578,988 |
| 34 marked positions | 4.849 | 0.970 | 0.307–1.709 | 577,855.98 |
| 12 central-column positions | 7.411 | 1.482 | 0.727–2.322 | 577,930.89 |
| Direct through k = 32 | 5.152 | 1.030 | 1.028–1.032 | 594,288.24 |
| All 168 surrounding positions | 4.937 | 0.987 | 0.280–1.862 | 579,355.53 |

The exact upper tail was .522085 for the marked positions.
Holding the line count, million and residue modulo 60 fixed
gave 5.175 reports, upper tail .442907. Neither comparison
met the advance criteria. Overlap missed 15.151 reports in
expectation. Its relative selection rate per work for prize
inventory membership was 0.99804 (0.99636–0.99972). Inventory
selection measures how often the system picks exponents already
on an untested list. All of them passed the direct screen.

### If the large number itself is in the middle

**At least 14 of the 34 marked neighbors must be composite.**
Every prime exponent p above 13 is coprime to 27,720, whose
prime divisors are 2, 3, 5, 7, 11. The equality 2^27720 ≡ 1
holds modulo every odd prime q through 43. For each unit u,
strike offset z when 2^u − 1 + z ≡ 0 modulo any such q.
For prize-size p ≡ u every strike is larger than q and
divisible by it. Two computations agree on every mark in
all 5,760 classes.

| p mod 8 | Classes | Most unstruck marks | Classes reaching 20 |
| ---: | ---: | ---: | ---: |
| 1 | 1,440 | 20 | 15 |
| 3 | 1,440 | 20 | 23 |
| 5 | 1,440 | 19 | 0 |
| 7 | 1,440 | 20 | 30 |

The first residue reaching 20 is 571 modulo 27,720. This is
a ceiling from small divisors on the neighbors of **2^p − 1**.
The three empirical scores of 20 above concern neighbors of
**p** and their equality with this ceiling is incidental.

## Follow-up protocol before comparing discovery neighborhoods

Test whether the complete prime positions around earlier Mersenne
discoveries predict later ones. Use the eight reported exponents
from 500,000 through 18,999,999 as templates. Leave the next
million unused. Evaluate all screened exponents from 20 million
to below 84 million. No template neighborhood shares an integer
with an evaluation neighborhood. These reports were used in the
preceding comparison. They are unseen by the template construction
but already known to the researchers.

* Keep all 168 neighbors except the center. Compare prime-site
  sets in fixed orientation by intersection divided by union
  (Jaccard similarity). Use the largest of the eight fractions
  as the sole score. Compare fractions exactly. A perfect match
  requires the same prime and composite positions.
* Use the same within-million and modulo-four quarter policy,
  exact tail and work criterion as above. Compare with the
  original template, the column, direct through 32 and uniform.
  Resample whole millions with seed 202612231903. Count strictly
  higher scores and ties for the best report. Require better
  yield than every control, at least 1.05× uniform, lower
  endpoint above one and tail below .025 before applying the
  method to the prize inventory.
* Confirm the template and report pixels separately with FLINT.
  Check all square densities and original overlaps against the
  independently verified stream. Verify the similarity arithmetic
  with exact fractions. Use no new large tests.

### Results with previous discoveries as templates

The eight templates had 7 to 18 prime neighbors. Among 3,165,379
screened exponents, the top similarity was 6/7 at one exponent.
The best known report, at 42,643,801, scored 5/18. It had
446,204 candidates strictly ahead and 41,053 tied including
itself. All 12 report scores agreed with separate FLINT set
comparisons. The template policy recovered **3 of 12**, the
uniform expectation. The exact upper tail was .540948.

| Rule | Expected hits | Reports per work relative to uniform | 95% interval |
| --- | ---: | ---: | ---: |
| Uniform | 3 | 1 | |
| Earlier discoveries | 3 | 1.000 | 0–2.154 |
| Original marked pixels | 3.688 | 1.229 | 0.286–2.319 |
| Center column | 6.140 | 2.047 | 0.945–3.144 |
| Direct through 32 | 3.086 | 1.029 | 1.027–1.030 |

The earlier-discovery score fails the transfer criterion.
The column is an existing control, assessed here on a subset
of the original 20. The lower endpoint is below one.

## Follow-up after seeing the column on the last 12 reports

As a sensitivity check, allow a choice of any number m of the
largest reported exponents from 1 through 20 in the historical
comparison. For the column's tie-averaged hits H(m), use
(H(m) − m/4) / √m to compare different lengths. Keep the
million and modulo-four quotas fixed. Compute the exact tail
for 12 alone and the probability that any length meets or
exceeds the observed statistic at 12. Also compare the best
observed length against the null maximum. Calibrate against
the same independent uniform placements, conditional on each
winning stratum. Check the calculation against full enumeration
on shorter sequences and the previous exact tail for fixed
lengths. This corrects for choice of length within this one
rule only. It is an exploratory calculation on reused data.

### How much did the choice of range matter?

The column's strongest result was among the 11 largest reports.
Under independent uniform report locations, **8.46%** of
replications would have a standardized excess that high in at
least one of the 20 choices of length. This is an exact count
under the model. The 12-report split was fixed for the earlier
discovery experiment. The column became interesting on that
subset after its result was visible.

| Largest exponents retained | Tie-averaged hits | Uniform mean | Upper tail at this length | Upper tail allowing all lengths |
| ---: | ---: | ---: | ---: | ---: |
| 11 | 6.1404 | 2.75 | .007712 | .084579 |
| 12 | 6.1404 | 3 | .015044 | .111519 |
| 20 | 7.4109 | 5 | .096648 | .406394 |

For an exact calculation multiply the hit shares and 1/4 by a
common denominator. The cutoff at each length is then an
integer ceiling obtained by squaring the positive excess. Split
the 20 reports in decreasing exponent order into two groups of
ten. Count first-half paths missing all first-half cutoffs by
their final sum. For each second-half path, the least total
needed from the first half is the minimum of the later cutoffs
less the corresponding partial sums. A prefix sum counts the
first-half paths strictly below that minimum. Multiply by the
second-half path multiplicity, sum and complement. This counts
all ties toward the upper tail. Shorter instances agreed with
direct enumeration and fixed lengths reproduced their separate
convolutions.

The column warrants a fresh check only on independent discoveries
with comparable coverage. None of the neighborhood scores earns
a reduction in projected work.

## Reproduction

Use the [coverage stream](prime_thirteen_coverage.md#reproduction)
as `records.bin`, with the same PrimeNet snapshot and
[run13](prime_thirteen_survival.md#reproduction). Give the first
script a new path for its binary output. The plot command uses
the same offline Python environment with Matplotlib added.

~~~sh
run13 prime_thirteen_pixel_forecast.py "$trial_dir/records.bin" "$trial_dir/pixels.bin"
rtk proxy /usr/bin/time -l nice -n 19 clang++ -O3 -std=c++20 -Wall -Wextra prime_thirteen_pixel_forecast_check.cpp -o "$trial_dir/pixel-check"
rtk proxy /usr/bin/time -l nice -n 19 "$trial_dir/pixel-check" "$trial_dir/records.bin" "$trial_dir/pixels.bin"
run13 prime_thirteen_pixel_transfer.py "$trial_dir/records.bin" "$trial_dir/pixels.bin"
run13 prime_thirteen_pixel_suffix.py "$trial_dir/records.bin"
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with sympy==1.14.0 --with matplotlib==3.11.2 --python 3.12 python -B -u prime_thirteen_pixel_plot.py "$trial_dir/records.bin" "$trial_dir/pixels.bin"
~~~

The Python segmented sieve and the C++ packed sieve agreed on
all 10,762,371 pairs. The stream contains one overlap byte and
one density byte per record, SHA-256
`9aec5c07aa5dc7275572076297538f0986e8be1e57291620a0e23d8928f589b1`.
Flipping the low bit of the first overlap byte in a two-byte
test input made the checker report a mismatch at 500,009.

| One low-priority M4 thread | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Scoring and comparison | 9.75 | 19.82 | 587,153,408 |
| Independent C++ check | 1.79 | 3.42 | 29,736,960 |
| Earlier discoveries | 2.40 | 2.78 | 322,519,040 |
| Choice of range | 2.24 | 2.64 | 259,424,256 |
| Verification and plot | 2.59 | 3.18 | 316,653,568 |

These runs used 18.77 CPU seconds. The pixel calculation alone
used 3.32 CPU seconds. Compilation took 1.53 CPU seconds,
the bad-input check 0.43, and additional nomination and
factor diagnostics 3.33. Public lookups and chart inspection
were separate. No GPU, Colab or reserved data were used.

