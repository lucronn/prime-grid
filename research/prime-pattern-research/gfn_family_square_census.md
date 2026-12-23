# How far do the square-grid candidates survive?

## Protocol · December 23, 2026

Use only the [new square family](gfn_family_square.md), starting
from all 5,164,853 distinct live cells at the public 32-bit cut.
Test 512 ≤ t < 131,072 with r = 1 + 2²³t prime. Record the full
live mask, ordinary square and twice-square counts and repeated
strikes at 36 and 40 bits. Check by independent enumeration,
including the progression itself and directly testing whole
bases. Compare the entire mask by row, 375 bytes little endian
per row. Keep earlier reserved tags and outcomes sealed.

At each cut compare three quantities with the observed count.

1. The 32-bit count multiplied by 32 divided by the new bit depth.
2. That count multiplied by the product of 1−1/(2t) over actual
   progression primes since the start.
3. The 32-bit count minus the cumulative sum of Aₜ/t. Aₜ counts
   sign-compatible cells **still live immediately before** r,
   using the quartic correction for two. For this diagnostic
   subtract predicted removals along the observed history.
   Count squares and twice-squares separately. Test that every
   removed cell had the required sign.

For the third diagnostic accumulate actual removals minus their
conditional means as a martingale under the earlier higher-coordinate
model. For each of the three groups and both endpoints compare
the absolute residual against a conservative variance scale
√[L(Σ1/t + 0.037)] for starting count L. Flag more than three
such scales for investigation. Flag 1% relative deviation from
the second comparison. These are diagnostic thresholds. Avoid
treating the six comparisons as independent or scoring prime
yield from early survival. If a physical stock count clears
the checks, update the conditional deep supply estimate from
40 bits using fresh proposals.

Use a single low-priority CPU thread per run. Test the proposed
shared-power join on this interval against direct powers. Keep
generation, verification and end-to-end elapsed time distinct.
No credit for GPU speed from a host comparison.

### Fresh estimates and controls before the census

If the checks pass, restart both stock samplers with
2²⁰ draws apiece, seeds 20261223681 and 20261223682.
Use 44 bands from 17 through 60, replacing 512/511 by
131072/131071. Retain the 27-unit Chernoff exponent,
including the earlier six comparisons in the total
error budget. Check the expected shortage against two
for up to 1,670,000 jobs at all three previous depths.
Calculate a new variance ceiling using only the unscreened
tail. Report the lower of the two model floors at each cut.

Implement the [shared-power plan](gfn_family_square_dag.md)
as a sequence of products of integer bases, verifying the
identities for all 5,675 keys before computing powers.
Check each transformed key against direct powering at
every passing prime. Confirm full-grid collisions directly
and order the row mask updates by increasing prime. Use
an independent implementation for the census. Compare
both axis costs on the CPU over identical prime lists,
changing order at consecutive primes. The control uses
direct powering of x and y. The shared plan pays for its
final axis products. Count confirmations and sign
diagnostics separately.

## Observations on the public square family

The [forward join](gfn_family_square_census.py) and
[independent direct powers](gfn_family_square_census_check.py)
agree on every survivor bit at both cutoffs. Counts include
every progression prime after the 32-bit screen.

| Bits | Progression primes | Full-grid hits | Hits on initial live cells | Repeat hits | Removed | Squares left | Twice-squares left |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 36 | 586 | 852,510 | 548,930 | 27,929 | 521,001 | 2,245,954 | 2,397,898 |
| 40 | 9,704 | 1,698,575 | 1,093,492 | 107,999 | 985,493 | 2,021,074 | 2,158,286 |

At 40 bits the counts of cells hit zero through five times
are 4,179,360, 884,956, 93,443, 6,743, 334 and 17 respectively.
The independent implementation checked each of the 1,093,492
positive strikes by powering the full base and tested 9,704
negative probes. The two mask digests in cutoff order are

~~~text
3320bc9924f1eedf433b577606966e0fd5f732264f4e920951e128c86b4a4448
f2288d5cdcef42ce67fd417bab2c6c4366c8c3e717a31a633204c0380d32cf3e
~~~

| Bits | Observed | Depth ratio | Local product | Deviation from product | Sign history |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 36 | 4,643,852 | 4,590,980.44 | 4,644,126.54 | −0.00591% | 4,644,090.57 |
| 40 | 4,179,360 | 4,131,882.40 | 4,179,862.76 | −0.01203% | 4,179,859.89 |

For squares, twice-squares and both, excess removals divided
by the variance scale were −0.363, +0.644, +0.210 at 36 bits
and +0.080, +0.374, +0.324 at 40 bits. All checks passed.
Condition on the live cells before each prime. Under the
specified model, the variance at that prime is at most L/t
plus the ordered pair excess from the [covariance bound](gfn_family_square.md).
This excess sums to less than 0.037 L even using the initial
cells throughout. Increments centered on their conditional
means are orthogonal across primes. These checks concern
survival at intermediate depths. Final prime rates remain open.

## Shared powers and cost of verification

The 363 seeds and 883 internal products need 8,564 modular
calls before the 5,675 final axis products. Direct powering
takes 124,850 calls per prime. The integer identities for
the common scale and all 55,070,200 modular comparisons passed.
In three alternating-order runs the shared and direct axis
times were 0.215682 / 2.75163, 0.223284 / 2.82613 and
0.222130 / 2.81330 seconds. The 12.66–12.76× ratio is for
this CPU step against direct powering. The incumbent device
uses its own reuse scheme and needs a matched comparison.

The final forward host check including both timings took
4.1435 seconds. The direct C++ replay used 7.417 CPU seconds.
The joint run including geometry, compilation, checks and
sampling used 19.91 CPU / 20.09 wall seconds on one low-priority
Apple M4 thread, peak 137,347,072 bytes. Pilots, repeated
timings and the price replay were additional.

## Conditional supply starting at 40 bits

The two fresh samples gave the following compatible-hit counts,
Chernoff upper counts and floors on the conditional mean.

| Bits | Hits A / B | Upper A / B | Floor A / B | Expected shortage bound at 1,670,000 |
| ---: | ---: | ---: | ---: | ---: |
| 82.6875 | 17,241 / 17,295 | 18,224 / 18,280 | 1,945,351 / 1,940,785 | 0.970153 |
| 83.6875 | 17,522 / 17,601 | 18,513 / 18,594 | 1,921,902 / 1,915,381 | 1.070591 |
| 84 | 17,625 / 17,691 | 18,619 / 18,687 | 1,913,373 / 1,907,921 | 1.104160 |

The rank sample checked all 35,459 probable passes directly.
Omitting the quartic term gives 4,639 false compatibilities
and misses 4,546. For the upper crossing use
U − H − H log(U/H) ≥ 27, with combined sampling error at most
12 exp(−27) < 10⁻¹⁰. Using the earlier alternatives for e = 2
through 8 and tail mass 1/[e(131072−e)] bounds the off-diagonal
covariance per cell by 0.001428611. Add 1/4 for the diagonal.
The shortage bound divides total variance by four times the
gap from quota to the lower of the two floors. The model
and its [sign assumptions](gfn_family_square_sign.md) still
need a terminal-rate check.

Run the following in the [pinned environment](gfn_family_square.md#reproduction).

~~~sh
python -B gfn_family_square_stock.py --depth 40
python -B gfn_family_square_frontier.py
python -B gfn_family_square_sign.py
~~~

The [conditional price replay](gfn_family_square_cost.md#depth-sensitivity-after-the-40-bit-census)
retains the conservative two-job debit.
