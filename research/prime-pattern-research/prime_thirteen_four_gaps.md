# Do tight or symmetric runs of 13 survivors predict primes?

## Protocol before joining the labels · December 23, 2026

Use the same [physical seeds and certified reduced powers](gfn_family_four_yield.md)
as the [earlier 13 × 13 test](prime_thirteen_four_offline.md).
For $P=(4z^4)^n+1$ use all 40-bit survivors at n = 2 and the
fixed every-eighth subsample at n = 4. Recover both reduced
14-bit survivor lists and check the archived hashes for all
three depths. Use the numerical order of the surviving seeds z.
Exclude six endpoints on either side. This is a retrospective
study of two overlapping panels. All centers enter on the
same basis regardless of their ultimate labels.

* The first ranking prefers short spans $z_{i+6}-z_{i-6}$.
  The second prefers left-right symmetry. Minimize
  $\sum_{k=1}^6 |z_{i+k}+z_{i-k}-2z_i|$ divided by the
  span, rounded to millionths using nearest integer with
  ties rounded up. Check samples with scalar integer arithmetic.
  The inputs are entirely available after the direct screen.
* Match by $\lfloor z/2^{30}\rfloor$ and $v_2(z)$. Within each
  stratum take the best half rounded down. Use the same PCG64
  priority for uniform selection and for ties, seed 20261224010+n.
  Print selected seed digests for both powers before recovering
  the previous certified lists. Check both positive digests,
  count missed primes and report recall and prime yield per slot.
* For each score divide observed hits by the exact matched
  uniform mean. Use 19,999 conditional hypergeometric draws
  and 9,999 block bootstrap samples with seed 20261224110+n,
  using consecutive blocks of 4,096 eligible centers. Keep
  whole blocks together to cover overlapping windows. Reuse
  the [fixed resampling helpers](gfn_family_four_lines.py).
  Report percentile 95% intervals and one-sided upper tails.
  These diagnostics assume within-stratum exchangeability and
  approximate independence between blocks respectively.
* Advance a rule to fresh independent data only if it beats
  expectation with lower limits above one and upper tails
  below .0125 in both panels, allowing for the four comparisons.
  Give no credit for a retrospective result alone. Estimate CPU
  per recovered prime charging preparation, ranking and a
  uniform share of full-panel label recovery at equal quotas.
  Use one low-priority thread offline.

## Results

The denser half selected **0.353% fewer** primes than
matched expectation at n = 2 and **0.766% more** at n = 4.
The symmetric half selected **0.368% more** at n = 2 and
**1.554% fewer** at n = 4. Neither direction repeated.
All four intervals include one. No rule advances.

The [earlier gap study](gfn_family_four_gaps.md) tested survival
of a later small-prime screen. Here the outcome is proved primality
of the reduced number. The earlier reflection measure divided by
the sum of radii. Here the denominator depends only on the two
outermost positions. Neighbors can share
prime factors of the parameter z and the rank steps can be uneven.
The n = 4 subsample changes the spacing as well as the power.

| n | Centers | Strata | Slots | Interior primes | Matched mean | Uniform draw |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1,176,524 | 338 | 588,174 | 92,468 | 46,227.07 | 46,172 |
| 4 | 220,978 | 329 | 110,403 | 8,712 | 4,352.65 | 4,345 |

| n | Ranking | Primes | Missed | Recall | Yield per slot | Ratio | 95% interval | Upper tail |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| 2 | Tight | 46,064 | 46,404 | .49816 | .07832 | .99647 | .98693–1.00608 | .87070 |
| 2 | Symmetric | 46,397 | 46,071 | .50176 | .07888 | 1.00368 | .99694–1.01064 | .12095 |
| 4 | Tight | 4,386 | 4,326 | .50344 | .03973 | 1.00766 | .98453–1.03104 | .24095 |
| 4 | Symmetric | 4,285 | 4,427 | .49185 | .03881 | .98446 | .96438–1.00404 | .92955 |

Both ordered positive lists matched their [certificate
digests](prime_thirteen_four_rank.py) before trimming edges.
There were two excluded primes at n = 2 and one at n = 4.
The matched mean sums each stratum's prime count times its
quota divided by its size. The fraction of eligible centers
discarded by the rankings is about half. Using either
partition as a primality criterion would lose thousands
of known primes.

## Price and replay

The [replay](prime_thirteen_four_gaps.py) took .724 and .096
CPU seconds for common preparation by panel. Feature and
ranking charges were .039 and .006 seconds for tightness,
.053 and .008 seconds for symmetry. Recovering the archived
positives from all 14-bit survivors used 14.951 and 12.272
CPU seconds. At the same quotas the estimated milliseconds
per recovered prime were as follows.

| n | Uniform draw | Tight | Symmetric |
| ---: | ---: | ---: | ---: |
| 2 | .17757 | .17882 | .17784 |
| 4 | 1.44025 | 1.42128 | 1.45522 |

These prices use the archived inventory and average CPU per
recovered label. They exclude the original inventory and
proof construction paid equally by all rules. At n = 4 the
small apparent saving of tightness against one uniform draw
falls within the variation of matched selections. There is
no evidence here for a reduction in target jobs or T4 time.

Build [live.bin](gfn_family_four_even_census.md#replay) and use
the [one-thread environment](prime_thirteen_survival.md#reproduction).

~~~sh
run13 prime_thirteen_four_gaps.py live.bin --labels
~~~

One low-priority M4 run took 30.06 CPU / 30.12 wall seconds,
including checks and inference. Peak RSS was 319,864,832
bytes. The shared ranking and label helpers were subsequently
extracted for the [early sign test](gfn_family_four_early_words.md).
The replay prints all six selected seed digests.
