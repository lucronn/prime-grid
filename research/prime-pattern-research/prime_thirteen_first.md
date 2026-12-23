# How soon does a 13-row prediction reach a Mersenne prime?

**The first 26,883 candidates by line density contained zero
discoveries** in the historical replay. At prize size, matching
the exact prime positions around any of 21 known Mersenne prime
exponents led to 37,734 passes on the next divisor screen, against
37,717 expected by chance and 38,823 from direct screening.
[Check the identical lines](#exact-copies-around-exponents-of-proven-composites)
· [Pass rates](#how-often-did-a-matching-candidate-pass)

## Protocol before computing first-hit ranks · December 23, 2026

The [quarter comparison](prime_thirteen_coverage.md) showed a
weak historical excess from counting the twelve prime neighbors
of p at spacing 30,030. A prediction that uses only a few tests
depends on the *first* discovery. Use the same complete historical
coverage from 500,000 to below 84 million, omitting the original
example 15,113,803. Keep every prime exponent that passed the
existing divisor screen through k = 32. Pool all exponents,
including the millions with no discoveries. These are previously
seen reports. Use no reserved outcomes or new full-size tests.

* Order by decreasing number of prime neighbors. Measure how
  many candidates precede the first possible discovery, how
  many tie, the expected first rank and median with uniform
  ties, and the chance of finding one in 14 picks. Compare
  against uniform order on the same pool. Use the exact chance
  of reaching at least the best observed winning score under
  independent uniform report locations within each winning
  million and residue modulo four. Require a one-sided tail
  below .025 and at least 5% lower median rank than uniform
  before considering new independent discovery data. Show
  the double spacing as a descriptive control.
* Give an optimistic historical prediction bound. Reveal the
  number of discoveries in each class while concealing their
  positions uniformly and independently within classes. Compare
  using the count of prime neighbors versus the full twelve
  prime flags, with p modulo four supplied in both cases.
  Calculate the optimal single-pick and 14-pick success
  probabilities and minimum number of picks for a 50% chance,
  allowing adaptations after failures. Test the optimum
  independently on small populations. No transfer assumption.
* For the 20 reports plus the known prime exponent 136,279,841,
  look for 100-million-digit or larger composites which match
  **every** one of the twelve prime flags around p, and match
  p modulo four. Use only the previously verified exponents
  from 333 million to below 450 million with first recorded
  divisor at 33 ≤ k ≤ 128. Count both the matches and the
  reports with a match. For each matched report check the
  smallest matching exponent with independent primality and
  modular arithmetic. Include the largest report's example
  if available. Check the earlier example at p = 334,424,399
  separately. Verify a damaged witness fails.
* Work on one low-priority CPU thread. Check all mask counts
  against the existing stream and independently verify the
  rank calculations. The two historical controls and the
  extra known prime have already featured in prior research.
  Cost is measured in equally priced candidate slots. This
  retrospective experiment earns no campaign time credit.

## Follow-up after seeing the exact matches

The 20 historical reports and the extra known prime have 21
distinct signatures. All have matches among 2,132 prize-sized
composites. Measure the denominator too. Treat all 21 signatures
as one prediction rule, without choosing the most successful
templates individually. The hit counts above are already known.
This follow-up is descriptive and uses the same archived data.

Use every prize exponent passing through k = 32. In each
million and residue modulo four spend as many slots as the
rule would select. Compare passes through k = 128 with uniform
selection and with uniform selection among direct passes
through k = 64, in the same slots. Include an additional
comparison holding p modulo 4,620 fixed, to account for the
[small divisor conditions](prime_thirteen_mersenne_partial.md).
Use a paired 19,999-draw whole-million bootstrap with PCG64
seed 202612234321 on each relative pass count. Report the
denominator for the largest known prime's signature separately.
Cross-check exact classes and totals against a different bit
calculation. A pass leaves primality unknown. Look for at
least 1.05× as many passes as matched uniform, a lower 95%
endpoint above one and a gain over direct screening before
investigating this rule on any new outcomes.

## The first discovery in the historical replay

There were 4,103,240 surviving prime exponents. On either spacing
the best score among the 20 known discoveries was seven of
twelve. At the original spacing, p = 1,257,787 was the only
discovery at seven. The 26,883 exponents with eight or more
prime neighbors included **zero discoveries**. Doubling the
spacing gave two discoveries at seven, p = 756,839 and
42,643,801.

| Order | Strictly ahead | Tied | Mean first rank | Median first rank | Chance in 14 picks | Best-score upper tail |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Uniform | 0 | 4,103,240 | 195,392.43 | 139,772 | 0.00682% | |
| Most prime neighbors at 30,030 | 26,883 | 100,834 | 77,300.50 | 77,300 | 0 | .61091 |
| Most prime neighbors at 60,060 | 27,021 | 101,149 | 60,737.67 | 56,647 | 0 | .61221 |

The original order reached a lower median rank in this replay.
Under the stated random-location model, **61.1%** of placements
would give at least one discovery at a score of seven or above.
That fails the advance criterion. The tail tests the best
score. The mean and median describe random tie orders on the
actual historical data. They depend on which reports were in
the best tie, and the tests cost different amounts at different
exponent sizes.

For A candidates strictly ahead of a tie of size n containing
h discoveries, the first rank has mean A + (n+1)/(h+1).
The h successes divide the n−h failures into h+1 gaps with
equal expected lengths. The probability of missing all
discoveries in the first A+t choices, for 0 ≤ t ≤ n, is

    f(t) = binom(n−t,h) / binom(n,h).

The median uses the smallest t with 2 f(t) ≤ 1. For the null
tail each winning stratum has one report. Multiply the fractions
strictly below seven across the 20 strata and subtract from one.
The first-rank comparison pools the whole range, while this
randomization keeps the observed winning strata fixed.

## What could perfect knowledge of the classes buy?

Give the searcher every historical class size and the number
of discoveries inside it. Assume that the searcher cannot
distinguish members of a class and learns only success or
failure from testing. These are optimistic figures on these
specific 20 reports, with information unavailable in a new
search.

| Information plus p modulo four | Winning classes | Best chance in one pick | In 14 picks | Minimum picks for half |
| --- | ---: | ---: | ---: | ---: |
| Number of prime neighbors | 9 | 0.002018% | 0.02825% | 24,778 |
| All twelve prime flags | 20 | 1.36986% | 19.1781% | 37 |

The best count class contains one discovery among 49,555.
The best exact pattern contains one among 73. All 20 exact
patterns differ, so even memorizing the patterns of 19
discoveries misses the twentieth in every leave-one-out test.

**Proof of the bound.** Fix the searcher's random choices.
Until the first success there is just one path of failures.
Let tᵢ be the number of distinct picks from each class along
that path, summing to J. The failure probability is the
product of the fᵢ(tᵢ) above by the independent placement
assumption. We can ignore classes known to have no discoveries.

If any class has n−h < J, taking n−h+1 of its members
guarantees success. Otherwise every winning class admits J
picks. Its successive failure ratios 1−h/(n−t) decrease
with t. The geometric mean of the first tᵢ ratios is at
least that of the first J. Therefore fᵢ(tᵢ) ≥ fᵢ(J)^(tᵢ/J)
for J > 0, and the product is at least the smallest fᵢ(J).
Taking all J picks from the minimizing class attains that
bound. Randomizing the policy cannot improve it. Exhaustive
allocation across every triple of winning classes of sizes
one through four agreed on 2,200 population and budget cases.

## Exact copies around exponents of proven composites

At spacing D = 30,030 the following prime exponents are both
1 modulo four. Each has prime neighbors at exactly the same six
offsets. Here ● means prime, · means composite, and the square
marks the prime exponent being scored.

~~~text
offset / D    −6 −5 −4 −3 −2 −1  0 +1 +2 +3 +4 +5 +6
136,279,841    ●  ●  ●  ●  ·  ●  □  ·  ·  ·  ·  ·  ●
334,030,153    ●  ●  ●  ●  ·  ●  □  ·  ·  ·  ·  ·  ●
~~~

The first gives a [known Mersenne prime](https://www.mersenne.org/primes/?press=M136279841).
The second gives a **100,553,096-digit composite**. Its divisor
can be checked with small integers.

    q = 256 × 334,030,153 + 1 = 85,511,719,169
    2^334030153 mod q = 1

The divisor is strictly between one and the Mersenne number.
Similarly the earlier grid example 2^334424399 − 1 has
17,055,644,349,001 as a divisor at k = 25,500. Both modular
powers agreed in Python and FLINT and changing either divisor
by two broke the equality.

All **21** signatures had proven prize-sized composites among
the 277,374 first hits after k = 32 and through k = 128.
Their 2,132 matches include eight for p = 136,279,841 and
two for p = 1,257,787. A rule accepting any of these exact
signatures must accept a composite on this pool. This fact
alone leaves the possibility of enrichment open.

## How often did a matching candidate pass?

Of 5,107,068 prize-sized exponents that cleared k = 32, exactly
**39,866** matched a known prime's twelve positions and residue.
They included 112 with the signature of p = 136,279,841, of
which 104 passed through k = 128. The rule selected 17 more
passes than expected from random selection and 1,089 fewer
than expected from the direct check. Both controls use the
same number of slots within each million and residue modulo four.

| Selection | Passes through 128 | Pass rate | Pattern / control, 95% interval |
| --- | ---: | ---: | ---: |
| Match one of 21 | 37,734 | 94.65% | |
| Uniform | 37,717.01 | 94.61% | 1.00045 [0.99799, 1.00290] |
| Uniform at fixed p modulo 4,620 | 37,716.64 | 94.61% | 1.00046 [0.99803, 1.00289] |
| Direct through 64 | 38,823.01 | 97.38% | 0.97195 [0.96952, 0.97435] |

The finer control uses each signature selection's quota in its
own million and residue modulo 4,620. The intervals describe
resampling of whole millions on these same data. The direct
rule has an advantage on this outcome because every pass
through 128 necessarily clears 64. This comparison measures
early passes per slot. Actual primality remains open for
the passing candidates on this evidence.

The gain over uniform was compatible with chance, and the
exact matches failed all three follow-up criteria. Retire
matching the known 13-row signatures as a priority rule for
this search. A new predictor would need independent information
about the Mersenne number beyond these neighboring primes.

## Reproduction

Use the two [coverage streams](prime_thirteen_coverage.md#reproduction)
in the same temporary directory and the [run13 environment](prime_thirteen_survival.md#reproduction).
The [Python calculation](prime_thirteen_first.py) checks both
stream digests, computes exact rank probabilities and checks
the first witness per report with Python and FLINT. The
[C++ replay](prime_thirteen_first_check.cpp) independently
sieves odd numbers, packs the flags in a different order with
respect to the residue, uses products of failure probabilities,
and verifies individual witnesses with trial division on the
exponents and their neighbors plus modular powers for the
Mersenne divisors.

~~~sh
run13 prime_thirteen_first.py "$trial_dir/records.bin" "$trial_dir/more.bin"
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++17 -Wall -Wextra -O2 -fsanitize=undefined -fno-sanitize-recover=all prime_thirteen_first_check.cpp -o "$trial_dir/first-check"
rtk proxy /usr/bin/time -l nice -n 19 "$trial_dir/first-check" "$trial_dir/records.bin" "$trial_dir/more.bin"
~~~

The 10,762,371 records agreed with the separate C++ sieve,
including both neighbor counts. Both implementations agreed on
the first ranks, medians, witnesses, pattern counts and expected
control yields to within 0.000001 pass. Altering each example
divisor by two broke the modular equality.

| Final runs on one low-priority M4 thread | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Python | 3.03 | 3.25 | 465,895,424 |
| C++ build | 0.38 | 0.48 | 114,343,936 |
| C++ replay | 1.12 | 1.14 | 13,598,720 |

The initial Python and C++ runs including compilation took a
further 3.49 CPU seconds. No GPU or Colab use, new full-size
primality tests or reserved outcomes.
