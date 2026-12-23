# Do losses among related bases predict the next screen?

## Protocol fixed before opening the 41-bit band · December 21, 2026

Start with the [pinned 32-bit and 40-bit survivors](gfn_discovery_parity_inventory.md).
For a 40-bit survivor C = dS, let a and b count its 32-bit and
40-bit family members, including itself. The family is the unordered
set of the five large field primes in S. Score it by (a−b)/(a−1),
the earlier removal fraction among other members. For a = 1 use
915727/4701323. Within each d rank by decreasing score, then by
increasing (2654435761 × index + 20261221) modulo 2³², where
index = 2675 × row + column with both starting at zero. This tie
key is injective. Select floor(n_d/10) of n_d survivors. Record
the packed selection digest before reading any new outcomes.

* Use the entire next band 2⁴⁰ < q < 2⁴¹. Count each newly removed
  candidate once, even with multiple divisors. Apply the same direct
  screen to the entire starting pool. Cross-check all progression
  primes, all reported matches, three complete sample joins (first,
  middle and last) and the final mask with an independent reverse join.
  Use a single low-priority CPU thread. Keep 42 bits unopened.
* Primary statistic T = selected removals − Σ_d f_d × removals_d,
  where f_d is the actual selected fraction within d. Require both
  at least 10% more removals than this matched expectation and a
  one-sided Cantelli tail bound at most .01 to consider confirmation.
  Only this direction and cutoff count. Compare also with a uniform
  draw and 1,000 within-d shuffled draws using NumPy PCG64 seed
  20261221543 and hypergeometric sampling in ascending d. These
  controls are descriptive. Report recall, missed eliminations,
  ranking time and direct screen time. The rank alone certifies
  zero composites. Survivors are unlabeled. Credit zero search
  savings without a net gain at matched odds.
* Diagnostic only, count pairs in the same family removed anywhere
  in the band, and same-family pairs sharing a divisor, counting
  each shared divisor once per pair. Check each co-strike against
  equality of the two multiplier powers. Check both timing bases.

### Dependence assumption for this comparison

Condition on the starting data and actual multiplier powers. For
this diagnostic model each large field prime has an independent
uniform power coordinate in the subgroup of size 2k for each
q = 1 + 2²²k, independently across q. This randomizes field
signs too. It differs from the fixed-sign deep supply model.
The law is a diagnostic assumption about the grid.

Let h_q = 1/(2k), p = 1 − ∏(1−h_q), w_i = selected_i − f_d.
Each five-set has a uniform product. Two distinct five-sets each
have a private factor, giving pairwise independence. Two members
of the same set have joint strike probability h_q when their
multiplier powers coincide and zero otherwise. Their no-strike
covariance for the entire band has absolute value at most

~~~text
L = Σ_q h_q² + max_{d≠e} Σ_{q with d^(2²¹) = e^(2²¹) mod q} h_q
~~~

by telescoping the products of no-strike probabilities. The same
bound applies to the removal indicators. Thus E[T] = 0 and a
conservative variance bound is

~~~text
V = p(1−p) Σ_i w_i² + L Σ_S b_S (b_S−1).
~~~

The last term uses |w_i w_j| ≤ 1 and ordered pairs. Use V/(V+T²)
for T > 0 and 1 otherwise. A failed criterion retires this scoring
rule. It cannot establish the absence of all correlations.

### Frozen selection before the first holdout read

The ranking-only run selected 378,534 candidates in .790849 s.
The mask uses the inventory's 335 little-endian bytes per row.
Its SHA-256 is

~~~text
cef945fc4f79ae395fbbdc09c7f608f8ef8788cbf3ff1f04f51930f3df48fc90
~~~

## Held-out result

**Retire this ranking.** The top tenth contained 9,351 of the
93,085 new composites. That is 43.13 above the expected 9,307.87,
a relative gain of .4634%. The ranking missed 83,734 eliminations,
with recall 10.0457%. It supplied no direct evidence of primality.

| Comparison | Removals in 378,534 positions |
| --- | ---: |
| Frozen ranking | 9,351 |
| Uniform expectation | 9,307.871 |
| Matched expectation | 9,307.866 |
| Average across 1,000 matched shuffles | 9,309.202 |

The shuffled standard deviation was 89.778. In 317 of 1,000 draws
the shuffled count equaled or exceeded the actual count. The band
model gives p = .02448925939 and 39 distinct pairs of multipliers
with at least one collision. L = 1.89957 × 10⁻⁶ rounded up gives
V < 8,185. The one-sided tail bound is about .815. Neither
preregistered requirement passed.

### Direct check

The [reader](gfn_discovery_parity_siblings.py) confirmed all
18,717 progression primes against FLINT across the whole band.
The [join](gfn_discovery_parity_inventory.cpp) checked all 177,487
matches by direct whole-base reduction. Three full Python joins
agreed. Of the 94,328 strikes on the starting pool, 93,085 removed
distinct jobs, leaving **3,692,511** unresolved. The first timing
base d = 484 was already excluded at the previous cut. The second
d = 538 remains unresolved. The independently reproduced survivor
mask has SHA-256

~~~text
5aa862b91cd4094777e7e5045c2d40f5b3b4e14353377d2a0633a883ea1b32f5
~~~

Among removed jobs, 7,309 unordered pairs shared the five large
factors in their bases. Only two pair-divisor events occurred at
the same q. Both passed the power equality test. An independent
reverse join reproduced the counts and mask.

Ranking took .806 s on the full replay. The compiled join for
the entire new band took .590 s, including direct verification
and streaming the matches. These are component timings. The join
time excludes compilation, progression generation and Python
mask processing. Ranking would still require an elimination check.
The full direct screen already has a budget, so the recorded cost
reduction for this experiment is zero.

## How much could related outcomes reveal after the deep screen?

This calculation uses the [late-gate model](gfn_discovery_parity_grid.md#dependence-on-repeated-five-sets),
which fixes signs and randomizes the higher coordinates of all
odd factors, including those in d. The preceding band test used
a different law. Condition on public data through the deep cut.
For k ≥ K = 234858361249 × 2²², let X indicate a strike on a
given target, A the vector of other observed strike flags at this
gate, and H the event that at least one of those flags is set.
With s observed relatives having the same five-set and m other
observations, write W = 3s + m. Each strike has probability at
most 1/k. The pair bounds imply

~~~text
max(P(X and H), P(X) P(H)) ≤ W/k².
~~~

For any event determined by A, either it or its complement
excludes the all-zero outcome. The absolute covariance of its
indicator with X is therefore at most W/k². Dividing by the
probability of no strike gives a total variation bound W/[k(k−1)]
between the law of A conditional on no target strike and its
unconditional law. Gates are independent under this model.
Summing over all k from K gives W/(K−1). An independent final
thinning of the target preserves the bound.

Consequently, for any inclusion rule I_i in [0,1] based on those
other flags, fixed public data and independent randomness, and
target success Y_i of positive marginal π_i,

~~~text
|E[I_i Y_i] − π_i E[I_i]| / π_i ≤ W_i/(K−1).
~~~

With relatives alone, even using the larger 40-bit population,
the sum of these normalized bounds is at most
3(28,105,598−3,785,596)/(K−1) < 7.407 × 10⁻¹¹. Allowing all
other candidates raises the bound to
[N(N−1)+2(28,105,598−N)]/(K−1) < 1.455 × 10⁻⁵ for
N = 3,785,596. These are average selection bounds. A ranking
that indirectly exposes the target's private flags through
other candidates' scores violates the hypothesis. The calculation
does not bound extra information in actual residues, an individual
posterior after a rare observation, or departures from the model.

## Budget sanity check

The [three T4 assignments](gfn_discovery_ordinary.md#combined-estimate-at-modeled-50-discovery-odds)
replayed successfully. They used two bases for the new arithmetic.
The [second base](gfn_discovery_ordinary.md#grouped-t4-result--december-21-2026)
covered a consecutive prefix of 424/332,716,829 steps, about
.0001274% of one complete test. The later 384-square branch was
a timing workload. The [checked boundary replay](gfn_discovery_boundary.md#cost-at-fixed-nominal-v)
added .851929 T4-years to the pilot charge. Using the prior
generalized Fermat budget as V gives 112,524.691365 − 99,185.889962
= 13,338.801403 projected T4-years saved at nominal 50% odds.
The initial Mersenne estimate used different pricing and odds.

Hold V, discovery rates, allowances and fixed costs constant.
Multiply both new arithmetic times per step by 1 + x for x ≥ 0.
The nominal pilot remains the larger charge because its arithmetic
uses the [most expensive job for every position](gfn_discovery_parity_rates.py)
and its starting bill is higher. Using the [pilot arithmetic component](gfn_discovery_match.md#combined-result-at-modeled-50-discovery-odds)
in T4-years, the adjusted cost is approximately

~~~text
99,185.889962 + 92,593.060448 x.
~~~

The saving falls to 10% at x = .0225323, to 7.74% at x = .05
and to zero at x = .1440583. This sensitivity applies to the
calibrated budget rates, not the raw means. Deep supply, prime
density, sustained hardware rates and incident allowances remain
assumptions.

## Reproduction and resources

Use the [offline low-priority prefix](gfn_discovery_survival.md#reproduction-and-resources)
with `gfn_discovery_parity_siblings.py`. The default
`gfn_discovery_parity_inventory.py` still ends at 40 bits.
The new reader requests `--band41` on a separate join after
checking the high mask. The independent check used a reverse join,
five-set bit masks, exact cross-products for fraction ordering,
C++ nth_element within each d and Python rational expectations.
It reproduced both mask digests, the selected count, all removal
counts and the matched expectation. Its selection component took
.321 s with interprocess communication.

| M4, one low-priority thread | CPU s | Wall s | Peak bytes |
| --- | ---: | ---: | ---: |
| Freeze the ranking | 4.44 | 4.73 | 225,951,744 |
| Read and score the band | 6.72 | 7.22 | 265,060,352 |
| Independent reverse join | 4.79 | 4.89 | 225,280,000 |
| Independent reverse join and ranking | 4.42 | 4.66 | 116,015,104 |
| Repeat the 40-bit census and supply | 4.89 | 4.95 | 201,883,648 |
| Replay three benchmark reports | 6.23 | 6.32 | 179,322,880 |
| Replay checked boundary and prices | 4.90 | 5.05 | 173,031,424 |

The last two commands are the joint replication and receipt
commands documented in the [benchmark](gfn_discovery_ordinary.md#resources-and-offline-reproduction)
and [boundary](gfn_discovery_boundary.md#receipt-and-resources)
reports. Colab status showed zero assignments and zero CU/hour.
No device was requested. The 42-bit band remains reserved.
