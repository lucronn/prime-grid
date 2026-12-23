# Full parity grid through 40 bits

## Protocol before opening the next eight bands · December 21, 2026

The new [T4 prices](gfn_discovery_boundary.md#cost-at-fixed-nominal-v)
still assume enough candidates survive the deep screen. Check
the first eight unmeasured bands on these actual target-size
candidates, including the two bases used in timing. A sieve
hit gives a composite label. A survivor stays unresolved.

* Rebuild the [32-bit grid](gfn_discovery_parity_grid.md#census-and-candidate-supply)
  with its pinned mask. Generate every prime q = 1 + 2²²k
  between 2³² and 2⁴⁰. Compare the progression sieve with
  primality checks at every position. Combine the 58 field
  powers and 61 multiplier powers into the two axes. Confirm
  each reported equality by ordinary modular powers of the
  whole base. For the first, middle and last prime of each
  band reproduce the complete join with direct Python powers.
  Require exact agreement of the survivor count and digest
  with an independent reverse-axis calculation. Keep 41 bits
  for a future holdout.
* At 36 and 40 bits compare survivor fractions from 32 bits
  with 32/b and the product of (1 − 1/(2k)) over actual primes.
  Flag a relative error over 1% for either rule. Also report
  deletion counts per band, new distinct-set moments, mask
  hashes and the two timing candidates' status. Require
  stability under retaining only the earliest strike per job.
* Recheck the stronger conditional mean floor of 1,700,000
  from the new 40-bit inventory. Use the [fixed-sign sampler](gfn_aligned_octet_supply.md#conditional-deep-supply)
  on k from 2¹⁸ to 5 × 2⁵⁸ exclusive, seed 20261221542,
  2²⁰ draws, exponent 27 and the updated minimum k in the
  logarithm bound. The cutoff is deeper than 81.773 bits.
  Keep the existing .95 diagnostic only if the new floor
  and grouped fourth moment support the original score.
  Preserve the full screen and all existing charges. This
  is a supply test using no positive prime labels or fitted
  selection and claims no further time discount.
* One low-priority CPU thread, no GPU. Use the existing join
  arithmetic. The target is a few seconds of local computation.

## Measured inventory

**915,727 distinct composites were eliminated** among 4,701,323
32-bit survivors, leaving **3,785,596** unresolved at 40 bits.
For C even, every prime q dividing C^(2²¹)+1 is odd. The order
of C is exactly 2²² modulo q. Hence every such q must occur
in the progression q = 1 + 2²²k. This gives an exhaustive small
divisor check in the stated interval.

| Upper bits | Progression primes in band | First eliminations | Remaining |
| ---: | ---: | ---: | ---: |
| 33 | 85 | 132,375 | 4,568,948 |
| 34 | 164 | 125,691 | 4,443,257 |
| 35 | 315 | 115,254 | 4,328,003 |
| 36 | 660 | 119,205 | 4,208,798 |
| 37 | 1,292 | 113,449 | 4,095,349 |
| 38 | 2,576 | 110,586 | 3,984,763 |
| 39 | 4,992 | 103,371 | 3,881,392 |
| 40 | 9,408 | 95,796 | 3,785,596 |

**The d = 484 timing input is composite.** For the following
base at row 117, column 0 the first new divisor is
49,614,422,017 = 1 + 11,829 × 2²². Repeated squaring in a
separate integer implementation returned 49,614,422,016.
Trial division through the square root also confirmed the
divisor is prime.

~~~python
C = 535255573885629324128182618837934620010063331812
q = 49_614_422_017
assert pow(C, 1 << 21, q) == q - 1
~~~

For d = 538 at row 18, column 1 the [100,157,849-digit
input](gfn_discovery_ordinary.md#unscaled-reference-and-exactness)
survived. Both timing runs measure modular arithmetic, whose
correctness and duration can be checked on composites. The
full search already charges for screening beyond this divisor.

### Independent verification

The [compiled join](gfn_discovery_parity_inventory.cpp) powers
the 58 field factors and 61 multipliers once each per prime
and pads the fixed 120-slot array with one. It uses the existing
batch inversion and bucket functions. A triple column uses two
scaled products of inverse powers. A pair row uses two scaled
products of forward powers including d. The common scale cancels
in the comparison after negating the column. Each axis before
exponentiation fits in 93 bits. The direct check reduces each
whole axis by ordinary division before multiplying the two
remainders. All 1,549,030 raw equalities passed 21 direct
squarings. Only canonical positions in the original live set
count. Keeping just the smallest k per position gave the same
final mask as deleting hits in chronological order.

The [reader](gfn_discovery_parity_inventory.py) checked all
19,492 progression primes against FLINT over the entire range
of k. The 24 complete Python joins reproduced 15,201 raw
equalities. An independent implementation inserted the row
powers in an open-address table, powered the column factors
with exponent q−1−2²¹, and rechecked the live strikes by
ordinary division. It reproduced every band count and both
complete mask hashes. The masks use the original row order,
335 bytes per row, least significant bit first.

~~~text
36  aca88b2ffd6b1496871f2188ee3984ea245cc66f8d92e143663214004de4a0eb
40  61a2522e609ee6272ed9934ab4cd2210f56d4f7fc3eab98f530caafa3cfdcbf1
~~~

### Conditional supply after the measured cut

| Bits | Observed fraction | 32/b | Local product | Relative error vs depth | Relative error vs local |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 36 | .8952369365 | .8888888889 | .8953690695 | .7141554% | −.0147574% |
| 40 | .8052192968 | .8000000000 | .8054096396 | .6524121% | −.0236330% |

Both diagnostics passed their 1% checks on small-divisor
survival. Prime frequency after deeper screening remains
unknown. The 40-bit set contains 821,923
distinct five-sets with maximum multiplicity 27. The sums of
squared and fourth powers of multiplicities are 28,105,598
and 3,974,228,654.

Starting at k = 2¹⁸, 34,947 of 1,048,576 screening proposals
passed the probable-prime gate and 17,365 also passed the sign
test. The upper count at exponent 27 is 18,352 over 43 bands.
The fixed-sign conditional mean bound is therefore

~~~text
3,785,596 × exp(−262144 × 43 × 18352 / (262143 × 1048576))
= 1,783,578.486653
~~~

This depends on the uniform higher-coordinate model. Four
sampling risks sum to at most 3 exp(−27) + exp(−25) < 10⁻¹⁰.
In the [fourth-moment bound](gfn_discovery_parity_grid.md#dependence-on-repeated-five-sets)
the exceptional term now uses 1/(2 × 262143²), obtained by
summing k⁻³ from 2¹⁸. At the fixed mean floor of 1,700,000
and 1,685,000 funded positions, the expected shortage ceiling
fell from 10.561882 to 4.628473279. With 3,356,100 retry
grants the .95 density score is .50024811872914 versus the
target .500088382620094159. Retain the [complete campaign
charges](gfn_discovery_boundary.md#cost-at-fixed-nominal-v).
The measured eliminations belong to a screen already in
the budget.

## Reproduction and resources

Use the [offline prefix](gfn_discovery_survival.md#reproduction-and-resources)
with `gfn_discovery_parity_inventory.py`. It rebuilds both
axes, verifies the independent digests and returns the live
mask from `inventory`. The first run used 5.66 M4 CPU / 6.23
elapsed seconds with 202,309,632 peak bytes. After pinning the
two independent digests, the replay used 5.23 CPU / 5.53 elapsed
seconds with 203,014,144 peak bytes. The compiled join took
1.246 and .982 seconds respectively. The independent reverse
check used 3.50 CPU / 4.14 elapsed seconds, 111,067,136 peak
bytes. Rechecking the previous price calculation after adding
the sampler's starting band took 4.74 CPU / 4.83 elapsed
seconds, 172,949,504 peak bytes. All used one low-priority
thread per run.
