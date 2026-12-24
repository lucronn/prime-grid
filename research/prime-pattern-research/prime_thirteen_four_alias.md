# Does a product's first grid address hide a 13-cell signal?

## Protocol before computing the rankings · December 24, 2026

The [line study](gfn_family_four_lines.md) kept each product
$z=xy$ at its first row-major address and left its other cells
empty. The [address census](gfn_family_four_forced.md) found
721,959 of the 4,093,353 distinct 40-bit survivors at two to
nine addresses. Test whether averaging the neighborhoods of
all addresses improves prime yield on the two previously
released [reduced-power panels](gfn_family_four_axis.md).
These are retrospective comparisons.

* Rebuild the 2,675-square grid with every address of each
  distinct 32-bit survivor. Mark survival through 36 bits.
  Check both public digests, the multiplicities at 40 bits and
  the previous disjoint evaluation splits. Use power 2 at source
  ranks 2, 4 and 6 modulo 8 and power 4 at ranks 0 modulo 8,
  counting from zero in the sorted 40-bit file. Apply the
  existing 14-bit and 16-bit direct screens to the reduced
  numbers $(4z^4)^n+1$. Use no training labels in the rankings.
* Exclude a center if **any** address falls within six cells of
  the outer boundary. At each remaining address pool the six
  neighbors on either side in the horizontal, vertical and two
  diagonal directions. Among these 48 positions omit every
  copy of the center and count each other product at most once
  per address. With b distinct 32-bit neighbors and a surviving
  through 36 bits, score $(a-pb)/\sqrt{\max(1,b)}$,
  $p=4542689/5051947$. Check sampled results by scalar sets,
  including controls with a repeated neighbor and a copied center.
* Use the mean of the address scores as the primary ranking.
  Compare the first and last address alone on the same filled
  board. As a geometry control use the mean after independent
  permutations of the rows and columns, preserving the interior
  and border sets on each axis so the eligible centers match.
  Use PCG64 seed 20261224881 for both panels' common geometry.
  Round each final score to millionths, higher first.
* Match on $\lfloor z/2^{30}\rfloor$, $v_2(z)$ and the exact
  number of addresses. In each stratum of size m take the first
  $\lfloor9m/10\rfloor$ products. Use the same random order for
  ties and the uniform control, PCG64 seed 20261224881 + n.
  Freeze the SHA-256 digests of the sorted selected products
  before recovering labels, in power order 2 then 4 and method
  order mean, first, last, permuted, uniform. Verify the exact
  published evaluation prime digests before reporting yield.
* Report prime count, misses, recall, lift over matched uniform
  expectation and tests saved per recovered prime. Use 19,999
  conditional hypergeometric draws followed by 9,999 whole
  height-block resamples with seed 20261224981 + n. Compare
  mean and first directly, counting replacements and the primes
  gained and lost. With h primes and d products selected by
  just one method in a stratum, the matched variance of the
  hit difference is $h(m-h)d/[m(m-1)]$ for $m>1$, zero for a
  singleton. The two lists have equal quotas, so the signed
  difference weights sum to zero and their squares sum to d.
  Sum variances assuming exchangeability within strata and
  independent stratum assignments. Shared keys may also link
  height blocks, limiting the interpretation of both diagnostics.
* Advance the mean ranking to fresh data only if it saves at
  least 1% of tests per prime against matched expectation,
  beats both permuted geometry and uniform selection, has an
  upper shuffle tail below .025 and a 95% lower block lift
  above one **at both powers**. The paired comparison diagnoses
  sensitivity to address choice. Use one low-priority CPU
  thread, released data only and no accelerator. A search
  saving would need independent validation and full costs.

## Reproduction

Use the [40-bit inventory](gfn_family_four_even_census.md#replay)
and [single-thread environment](prime_thirteen_four_gaps.md#price-and-replay).
The first command prints the frozen ranking digest. The second
repeats it before evaluating the published outcomes.

~~~sh
python -B prime_thirteen_four_alias.py live.bin
python -B prime_thirteen_four_alias.py live.bin --labels
~~~

## Follow-up protocol after the two mean results

The mean missed its matched expectation by 54.35 primes at
power 2 and exceeded it by 25.76 at power 4. Bound the room to
improve the choice of address on these fixed panels. Keep the
same matched strata, random priorities, quotas and three
original-geometry lists. Give an oracle the true labels.

* Let it take the entire best list of mean, first or last in
  each stratum separately. Every such selector, even trained
  on those same outcomes, has at most this many hits. Check
  it independently by splitting the sorted group indicators.
* Then allow arbitrary choices from the union of the three
  lists within each stratum. Cap its prime count by that
  stratum's quota. Verify attainability by taking the primes
  first, then completing every list with non-primes. Report
  the fraction of all recoverable gains above the first list
  needed to save 1% of tests per prime. Use exact rational
  expectations to establish the integer thresholds.

These are in-sample ceilings for a specified menu of choices.
An oracle that passes the threshold would still require a
prediction mechanism and independent evaluation.

## What the line represents

The original vertical line uses integer spacing 30,030.
[Testing this exact spacing](prime_thirteen_four_grid.md)
already found a composite neighbor in all 53,213,589 placements
of the 4,093,353 prize candidates, including every possible row.
A prime in this inventory would also fail that perfect-line
requirement. Here an adjacent cell instead changes one or both
factors in $z=xy$. This comparison tests local screening density
on that product grid against known primes at smaller powers.

## Results on published prime labels

Across both panels 574,815 distinct products had all their addresses
in the interior. Of these, 103,321 had multiple addresses. The mean
recovered **54.35 fewer primes than expected** at power 2 and
**25.76 more** at power 4. Both block intervals contain a ratio of
one. Neither panel passes the rule for testing on new data.

| Power | Passed 16 bits | Excluded near edge | Interior | Multiple addresses | Slots | Interior primes | Primes with multiple addresses |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 387,571 | 4,496 | 383,075 | 69,414 | 344,186 | 34,455 | 6,242 |
| 4 | 193,823 | 2,083 | 191,740 | 33,907 | 172,004 | 8,625 | 1,526 |

There were 1,123 matching strata at power 2 and 1,040 at power
4. Both had 48 height blocks. The matched prime expectations
were 30,959.35 and 7,738.24. The simulated means were 30,959.02
and 7,738.54 with standard deviations 53.37 and 27.65. Negative
savings indicate more tests per recovered prime at a common quota.

| Power | Rule | Hits | Misses | Recall | Hit ratio | 95% block interval | Upper p | Tests saved |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | Mean | 30,905 | 3,550 | 89.70% | .998245 | .99484–1.00142 | .84890 | −.176% |
| 2 | First | 30,942 | 3,513 | 89.80% | .999440 | .99632–1.00235 | .62765 | −.056% |
| 2 | Last | 30,917 | 3,538 | 89.73% | .998632 | .99506–1.00207 | .78905 | −.137% |
| 2 | Permuted | 30,915 | 3,540 | 89.73% | .998568 | .99528–1.00171 | .80035 | −.143% |
| 2 | Uniform | 30,982 | 3,473 | 89.92% | 1.000732 | .99706–1.00427 | .33250 | +.073% |
| 4 | Mean | 7,764 | 861 | 90.02% | 1.003329 | .99699–1.00972 | .18415 | +.332% |
| 4 | First | 7,756 | 869 | 89.92% | 1.002295 | .99603–1.00858 | .26635 | +.229% |
| 4 | Last | 7,761 | 864 | 89.98% | 1.002941 | .99648–1.00933 | .21350 | +.293% |
| 4 | Permuted | 7,717 | 908 | 89.47% | .997255 | .99084–1.00344 | .79035 | −.275% |
| 4 | Uniform | 7,721 | 904 | 89.52% | .997772 | .99145–1.00376 | .74635 | −.223% |

Because the matching includes the number of addresses, all three
original rankings select identical singletons. Going from first
to mean at power 2 replaced 3,847 products, gaining 322 primes
and losing 359. The net was −37 with matched standard deviation
25.19. At power 4, 1,894 replacements gained 100 and lost 92
for a net of +8 with standard deviation 12.82.

### How much can choosing the address change?

For expected hits E, a 1% reduction requires at least
$\lceil E/0.99\rceil$ hits. The best whole list in each stratum
falls **77 primes short** at power 2, even using the answers.
Thus any rule choosing among these three lists once per stratum
misses the joint target on these panels. Selecting individuals
would have to capture 331 of the 582 possible gains above the
first list at power 2 and 61 of 150 at power 4, net of any losses.
The union bound here allows perfect knowledge of every prime.

| Power | Hits required | Best list per stratum | Maximum saving | Best individuals from union | Maximum saving |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 31,273 | 31,196 | .759% | 31,524 | 1.791% |
| 4 | 7,817 | 7,860 | 1.549% | 7,906 | 2.122% |

The [replay](prime_thirteen_four_alias.py) froze the ten selections
at digest `76ee1a5581a6905881cd466a9510125f03fba448a149e65aafbb6a4ef7c88a79`.
It matched both previously certified prime digests covering
43,561 positives before edge exclusions. The fixed rankings,
the independent scalar window checks and both ways of counting
the oracle hits all agreed.

One low-priority M4 thread used 6.24 CPU / 6.76 elapsed seconds
to freeze, then 23.18 / 23.35 to score. The repeat with the
two ceilings took 23.98 / 24.94 seconds and 608,845,824 peak
resident bytes. The two feature and ranking passes in this last
run took .547 and .245 CPU seconds, including the controls and
excluding grid construction. No new target outcomes entered the
experiment. These results give no reason to reorder the prize
search by this rule.
