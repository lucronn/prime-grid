# Binary ranking protocol · 2026-12-16

Written before generating holdout labels. One prespecified model, one cutoff,
two evaluation pools. The question is whether cheap binary statistics improve
yield after identical trial division. Any effect might just encode residues
of omitted factors. No such statistic can safely exclude candidates here.

## Sampling and evidence

Shuffle the odd integers in [2^18, 2^19) with Python Random(20261216).
Take the next 4,096 distinct multipliers k per integer exponent n, in order.
Use N = k·2^n + 1 for training (19–26) and primary testing (27–35).
Use N = k·2^n − 1 for unseen-family transfer (36–44). Reserve n = 45 and all
unused k for a future confirmation. No k, n, or N recurs across blocks.
Sieve all inputs by primes through 97. On survivors require a strong
Miller–Rabin compositeness witness or a Proth (+) / Lucas (−) prime
certificate. Halt on any unresolved label. Independently recheck positive
certificates by a different arithmetic implementation. Keep the generator,
ordered evidence hashes and per-exponent counts to permit exact regeneration.

## Ranking and controls

For k in 19 bits use weight, adjacent transitions, Hamming distance to its
reflection, Hamming distances to cyclic shifts by 3 and 5, and popcount of
the bitwise AND with n. For each feature fit its univariate least-squares
slope after demeaning feature and label within each training n. Sum the six
slope × feature terms. Select the highest floor(0.1 × survivors) per n,
breaking ties in shuffled input order. Train once. All features are available
from k and n before testing. The first q survivors in input order give random
ranking. The first q that also survive trial division through 997 give a
conventional alternative with the same full-test budget q. Time the extra sieve.

Primary enrichment = total selected primes / sum over n of q × (prime
fraction among survivors). Report recall, missed primes, random and sieve
yields, and percentile 95% intervals resampling whole n blocks 4,999 times.
These intervals describe sensitivity to nine observed blocks per evaluation,
not confidence about arbitrary larger n. For each pool draw 1,999 independent
within-n label permutations (sample the q selected positions without
replacement, which has exactly the same null distribution). Report the
one-sided plus-one tail probability and null quantiles. Use separate seeded
streams per pool and control. Exchangeability is a working null.

Advance only if **both** pools show ≥1.10× enrichment, each bootstrap lower
endpoint exceeds 1, each permutation p ≤ 0.025, and yield beats the extended
sieve in both. Otherwise retire this score. The two-pool Bonferroni threshold
also guards separate positive claims. No tuning on either evaluation pool.
Even perfect top-decile selection is limited to about 10× and to the
reciprocal of the observed prime fraction. No extrapolation from these sizes.

Report wall and CPU time, peak RSS, and elapsed sampling, generation, sieving,
feature, fit, ranking, testing, proof and recheck costs. Compare yield per
second for one complete fixed-pool pass including preparation and discarded
inputs. Charge training only to the model. Report total experimental cost
separately, including all labels, controls and resampling.
