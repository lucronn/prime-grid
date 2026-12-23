# Do partial lines around 2^p − 1 predict a discovery?

**The 13-row pattern predicted a small difference in early
screening. We found no reliable improvement in finding a
prime.** A model trained on which of the twelve neighbors
escaped small divisors selected 0.416% more early passes
than uniform selection on later exponents. Comparing exponents
with the same elementary divisor conditions reduced the
difference to 0.0063%, compatible with chance. Direct
screening gained 2.632%. [Transfer](#measured-transfer)
· [Arithmetic check](#what-the-table-learned)

The known prime with exponent 136,279,841 and a
100,646,141-digit composite with exponent 334,339,241 give
identical results on every neighbor check through 43.
[Proof and counterexamples](#all-5760-classes-have-counterexamples)

## Protocol before scoring · December 23, 2026

The [earlier partial ranking](prime_thirteen_pixel_forecast.md)
counted prime neighbors of p. The [perfect line](prime_thirteen_mersenne_grid.md)
around N = 2^p − 1 failed everywhere in the prize-sized grid.
Keep N in the middle and let the new score count how many
of N ± 30,030j for j = 1 through 6 avoid **all primes through
43**. These are possible prime neighbors. Their actual primality
is unknown. Never count N itself. Compare all twelve pass bits
from a doubling recurrence with direct gcd checks independently.

**Arithmetic link.** The inputs to this score depend only on
p modulo 27,720. This also fixes the eligibility of each
possible divisor Q = 2kp + 1 for the conditions Q ≡ ±1 modulo 8
and coprimality to 3, 5, 7 and 11. For example, p ≡ 1 modulo 3
forces 3 to divide 2p + 1. A score could indirectly pick
candidates less vulnerable to such early divisors. Test this
interpretation with an additional comparison at fixed p modulo
4,620 = 4 × 3 × 5 × 7 × 11. This holds those conditions constant.

* Reuse the [independently checked stream](prime_thirteen_coverage.md)
  and the prior pixel comparison pools. Retain exponents clearing
  k ≤ 16 and omit the source exponent 15,113,803. Spend a quarter
  of the slots within each million and p modulo four, averaging
  ties. Rank by descending score. Compare with uniform selection,
  the column around p and direct screening through k = 32.
* For p in [500,000, 84,000,000) measure historical discoveries
  per p² log₂ p work relative to uniform. Use the prior exact
  uniform-placement upper tail and whole-million 19,999-draw
  bootstrap with seed 202612232321. Additionally recompute hits
  and the exact tail with the finer modulo 4,620 quotas. Require
  ≥ 1.05× uniform yield, superiority to both other controls, a
  lower 95% endpoint above one and both tails below .025 to
  justify fresh confirmation. These are the same 20 reports
  studied earlier. The proxy only measures work on selected
  candidates. The comparison cannot earn a campaign discount.
* For p in [333,000,000, 450,000,000) use passage through
  k = 128 as a separate descriptive outcome from the existing
  record. Use the same costs and choices, with seed 202612232322.
  Report the number of top-scoring exponents and how many
  have confirmed divisors through 128. Leave passes unlabeled.
* Test a stronger statement about any possible ranking based
  on N modulo 2^27720 − 1. Count how many of the 5,760 unit
  classes of p have a prize-sized counterexample clearing k ≤ 32
  with a verified divisor at 33 ≤ k ≤ 128. Recheck one witness
  per occupied class by two modular computations. For the class
  of the known prime at p = 136,279,841, compare both large
  residues and give a concrete example if available. Check that
  a corrupted match is detected. Use a single low-priority CPU
  thread, no fresh full tests and no reserved outcomes.

## Measured results

Keeping the densest quarter around N caught **2.343 of 20**
historical discoveries on average over ties. Uniform selection
expects five. The exact upper tail was .965058. At fixed p
modulo 4,620 the score caught 4.482, with upper tail .686355.
The finer quotas change which candidates compete with each
other, so the difference cannot establish a cause.

| Rule | Discoveries, averaging ties | Historical reports per work relative to uniform | 95% block interval | Prize-sized passes through 128 |
| --- | ---: | ---: | ---: | ---: |
| Uniform | 5 | 1 | | 1,207,423.50 |
| Neighbors of N | 2.343 | 0.469 | 0.134–0.936 | 1,206,855.14 |
| Neighbors of p | 7.411 | 1.482 | 0.721–2.313 | 1,207,104.58 |
| Direct through k = 32 | 5.152 | 1.030 | 1.028–1.032 | 1,239,332.96 |

The historical pool had 4,225,244 exponents. The prize-sized
pool had 5,242,042, including 4,829,694 passes. The best possible
score was 11 out of 12. Of 131,132 prize-sized exponents with
that score, **10,956 gave a composite** established by the next
screen. Historical discovery yield and early screen passage
measure different events. No increase in discovery odds is
supported by this ranking.

### All 5,760 classes have counterexamples

Write R = 2^27720 − 1. If p ≡ u modulo 27,720 with
0 ≤ u < 27,720, the least residue of N modulo R is
2^u − 1. Each u gives a different residue. Any prime
exponent above 11 is in one of 5,760 unit classes.
Among prize-sized exponents passing through k = 32, a further
277,374 composites have a verified divisor for k from 33
through 128. There are **21 to 80 in each class**. A second
check in Python and FLINT verified a representative of every
class. Thus any nonempty rule accepting entire classes from
this pool necessarily accepts a composite.

For a concrete pair take the [known prime](https://www.mersenne.org/primes/?press=M136279841)
with exponent 136,279,841 and the composite with exponent
334,339,241. Both exponents are 8,321 modulo 27,720. Yet

    2^334339241 ≡ 1 (mod 24,072,425,353),
    24,072,425,353 = 2 × 36 × 334,339,241 + 1.

For every offset z the two values of N + z agree modulo every
divisor of R. This includes all odd primes through 43 and
every odd q with 2^27720 ≡ 1 modulo q, regardless of its size.
Parity agrees as well. All translated lines and side marks
give the same divisibility answers for those moduli, even
if a rule chooses the next offset from earlier answers.
This statement concerns divisibility by that set of moduli.
It leaves open the actual primality of the neighbors and
the possibility of differences in success rates across classes.

## Follow-up protocol after seeing the low historical count

Consider the reverse order as an exploratory sensitivity check.
Recompute historical hits and the exact upper tail for the
sparsest quarter in the same million × modulo-four groups.
For the earlier prize-sized pool also give the reverse rule's
pass count through k = 128. Do not interpret reversal chosen
after seeing the result as confirmation.

Calculate an upper bound on how many k = 128 passes **any**
reweighting of these pattern classes could select at the same
quota, even given every outcome in advance. In each million
× modulo-four group compare the count of clear sites, the
joint counts around p and N, and the full 12-bit mask around N.
Also pool all millions and compare the full exponent class
modulo 27,720 against the direct rule with the same pooled
modulo-four quotas. Use the [existing exact allocation bound](prime_thirteen_coverage.md#maximum-yield-from-the-observations).
Require the achieved optimum and dual bound to agree. This
measures pass counts only. Direct screening through k = 32
has a built-in advantage on this particular outcome since
each k = 128 pass has cleared the earlier check.

### Reverse order and best possible reweighting

Reversing the score caught **6.187** historical discoveries,
with upper tail .212532 even before allowing for the change
of direction. The reverse order's 1.237× reports per work
had a 95% interval of 0.683–1.804. It selected 1,208,252.02
passes through 128 in the prize-sized sample. This is 0.069%
above uniform and 31,081 fewer than direct screening through
32 in the same slots.

For classes of sizes nᵢ with aᵢ passes, the best rule with
constant inclusion probability in each class fills the quota
in descending order of aᵢ/nᵢ. This uses the future outcomes.
Each calculation checked the matching upper bound at the
boundary class's pass rate using exact fractions.

| Features | Quota groups | Best possible passes through 128 | Direct through 32 |
| --- | --- | ---: | ---: |
| N neighbor count | Million × mod 4 | 1,212,125.61 | 1,239,332.96 |
| N and p neighbor counts | Million × mod 4 | 1,223,013.98 | 1,239,332.96 |
| All twelve N positions | Million × mod 4 | 1,244,183.23 | 1,239,332.96 |
| Full p mod 27,720 | Mod 4 | 1,226,371.38 | 1,239,333.01 |

The last row pools the millions. It covers rules determined
solely by N modulo R. The preceding row lets each million
choose its own pattern weights. Its ceiling is above the
direct comparison at 32, which calls for a transfer test.

## Transfer protocol after seeing the ceilings

Use the [earlier split](prime_thirteen_coverage.md#does-the-full-mask-transfer)
on the prize-sized data. Train on [333, 390) million, leave
one million unused and evaluate on [391, 450) million. Learn
one score for each 12-bit N pattern and p modulo four, the
fraction passing through 128 with one added success and one
added failure. Apply the fitted scores within each evaluation
million and p modulo four. Keep the quarter quota, compare
with uniform and a further direct screen. Measure pass counts
and 95% bootstrap intervals on their ratios to uniform over
19,999 resamples of whole evaluation millions. Use PCG64 seed
202612232323 for the original starting cut of 16 with direct
comparison at 32, and 202612232324 for a deeper starting cut
of 64 with direct comparison at 96. Require both lower
endpoints above one and performance ahead of each direct
comparison to keep studying this pattern for passage.
The two tests share records. Earlier totals used the evaluation
data, so this is a check of transfer to new exponents for the
fitted table only.

Also double the full-pool direct cutoff from 32 to 64 after
the initial screen at 16. Compare exact expected pass counts
with the best per-million 12-position reweighting above.
Verify the new direct calculation by both a fractional
quota and the per-candidate weights.

### Measured transfer

The table selected slightly more **early passes** than uniform
selection on later exponents. Extending the starting screen
from 16 to 64 reduced the learned advantage from **0.416%**
to **0.059%**. Direct checks placed more passes in the same
slots in both cases. No large primality outcomes were used.

| Starting cut → direct cut | Uniform passes | Learned passes | Learned / uniform, 95% interval | Direct passes | Direct / uniform |
| --- | ---: | ---: | ---: | ---: | ---: |
| 16 → 32 | 606,955.50 | 609,478.93 | 1.004158 [1.003603, 1.004718] | 622,930.79 | 1.026320 |
| 64 → 96 | 606,955.50 | 607,311.17 | 1.000586 [1.000240, 1.000933] | 616,700.47 | 1.016056 |

The uniform expectation is the same because every pass at
128 is available at both starting cuts and has a one-quarter
selection chance. The deeper starting cut uses fewer slots.
On the original full prize pool the direct check through 64
selects 1,275,729.19 passes. That exceeds even the per-million
12-position ceiling by 31,545.96. All comparisons charge
equal numbers of selections at a given starting cut. They
measure counts, with no claim about total compute savings.

## Check the mechanism after seeing the small transfer advantage

Replay both learned comparisons independently in C++ using
exact fractions for ordering and a separate implementation
of the quota. Then repeat the two Python comparisons with
each learned table fixed and allocate a quarter within each
million and residue modulo 4,620. This holds the elementary
conditions on Q fixed for **every** k tested. Check the
conditional weights against sorting on individual groups.

As an interpretable control in the original million × mod 4
quotas, count the possible divisor positions between the
starting cut and 128 with weight 1/k. Rank by increasing
total weight. Include k only if Q ≡ ±1 modulo 8 and
gcd(Q, 3 × 5 × 7 × 11) = 1. This ranks potential exposure
using p modulo 4,620, with no primality or divisor decisions.
The weights are a heuristic. Verify the ordering via an
integer common denominator. Give the same block intervals
relative to uniform with the same resamples. A loss of
advantage with the finer quotas is consistent with rediscovery
of these elementary conditions. It cannot prove they are the
only explanation.

## What the table learned

The [independent C++ replay](prime_thirteen_mersenne_partial_check.cpp)
agreed with Python within 0.000001 pass in all six comparisons
of uniform, learned and direct selection. The first model
trained on 2,563,320 exponents and evaluated 2,634,193. The
second trained on 2,425,585 and evaluated 2,493,697. Both
evaluations contained 2,427,822 passes through 128.

Holding p modulo 4,620 fixed reduced the first model's
advantage to **0.0063%**. The 95% interval was −0.0411% to
+0.0530%. The deeper model scored −0.0038% with a 95%
interval of −0.0346% to +0.0272%. Both are compatible with
random selection. A direct ranking of elementary exposure
outperformed the learned model in both comparisons.

| Starting cut | Learned passes with finer quotas | Exposure passes with original quotas | Exposure / uniform, 95% interval |
| --- | ---: | ---: | ---: |
| 16 | 606,993.94 | 612,608.51 | 1.009314 [1.008707, 1.009912] |
| 64 | 606,932.25 | 609,049.06 | 1.003449 [1.003125, 1.003776] |

The learned score can pick up information about possible
small divisors from the shape. These checks give no evidence
of a further gain in predicting prime discoveries. All 20
historical discoveries were already known, and the prize-sized
comparison measures early screening only.

### Why the elementary exposure varies little at large k

For a prime divisor Q of N the order of 2 modulo Q is p.
Hence Q = 2kp + 1 and 2^((Q−1)/2) ≡ 1 modulo Q. The
quadratic character of 2 gives Q ≡ ±1 modulo 8. For each
fixed prime p in the grid, exactly two k classes modulo
four pass this condition. Each of 3, 5, 7 and 11 strikes
one k class modulo itself. Over a complete period of 4,620
positions, exactly 2 × 2 × 4 × 6 × 10 = 960 positions
pass, independent of p.

For a common interval of k and two such exponents, the
difference in pass counts is at most 32. Apply inclusion
and exclusion to the four odd primes. For each of the 16
subsets with product b, the struck conditions together
with the modulo-eight requirement on Q specify two classes
modulo 4b. Counts for any two choices of those classes
differ by at most two. Summing gives the bound, also valid
on every prefix. Summation by parts bounds the difference
in sums of 1/k over passing positions from K to any common
endpoint by 32/K. After a screen through 2^76, any remaining
Q in the grid has k ≥ 2^46 since p < 2^29. On common
intervals starting that late, the difference is at most
4.55 × 10⁻¹³. This bounds only the elementary weighted
exposure. The order condition for actual divisibility is
additional. See the [related wheel argument](prime_thirteen_predict.md#what-remains-at-later-steps).

## Reproduction

Build the two [coverage streams](prime_thirteen_coverage.md#reproduction)
as records.bin and more.bin in the same temporary directory.
Use the pinned [run13 environment](prime_thirteen_survival.md#reproduction)
for the [Python analysis](prime_thirteen_mersenne_partial.py).
The Python reader checks both input digests. The C++ replay
checks record counts, order and the agreement of both streams
through 32. It computes powers separately for each prime and
orders the trained fractions by integer cross-products.

~~~sh
run13 prime_thirteen_mersenne_partial.py "$trial_dir/records.bin" "$trial_dir/more.bin"
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++17 -O2 -fsanitize=undefined -fno-sanitize-recover=all -Wall -Wextra prime_thirteen_mersenne_partial_check.cpp -o "$trial_dir/partial-check"
rtk proxy /usr/bin/time -l nice -n 19 "$trial_dir/partial-check" "$trial_dir/records.bin" "$trial_dir/more.bin"
~~~

| Final runs on one low-priority M4 thread | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Python | 4.91 | 5.89 | 430,800,896 |
| C++ build | 0.81 | 1.07 | 131,809,280 |
| C++ replay | 0.14 | 0.17 | 13,189,120 |

The three earlier Python runs used 11.15 CPU seconds in total.
The two damaged reference checks detected a changed exponent
and divisor. No new full-size tests, GPU, Colab or reserved
outcomes. The experiment gives no search-time credit.
