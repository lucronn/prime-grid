# Checking the cost of one more screening bit

## Protocol before the depth replay · December 21, 2026

The [189-term price](gfn_discovery_odd_189.md#which-arithmetic-cost-would-break-even)
varied its cutoff against a fixed 81.773-bit parity reference. At the
reference price one late bit costs about half of 3,269 T4-years.
Paying for roughly 1/81 more primaries could cost less. Compare full,
half and quarter of 234,858,361,249 windows, rounding up. The primary
comparison is half versus full. Quarter tests for continued savings.
Use the same axes, device rates, screen tariff and total-cost
accounting. Count all additional primary tests and recovery starts.
Also compute the late fee at which half stops saving time.

* Rebuild the [41-bit cohort](gfn_discovery_parity_siblings.md#direct-check)
  and verify its mask, unique owners and multiplicity moments.
  First transfer the existing 40-bit sign certificate to the subset
  by charging it the entire earlier sum of nonnegative log hazards.
  Test a 1,700,000 conditional mean floor. Separately repeat the
  fixed-sign sampler on that 41-bit population with seed 20261221981,
  first band 19, 2^20 proposals, depth index 82 and exponent 27.
  Require a 1,740,000 mean floor for the wider sensitivity and check
  the joint sampling charge. The sign sampler reads quadratic signs
  on random proposals. Leave the next complete band of outcomes sealed.
* Use the 41-bit moments, the new lower mean rounded down to
  1,740,000 (otherwise the transferred 1,700,000 if available) and
  the same conservative bounds for all three depths. Use the exact
  prefix delivery calculation, including the late dependence debit
  at each depth. For each of the three density assumptions match or
  improve the respective original achieved parity score, with its
  original mean and moments. Check both neighboring quotas around
  each crossing. Report any unresolved case within 256 jobs of the
  reciprocal-depth guess. Use the larger of pilot and integration
  bills with the original 32-bit work and overhead envelopes. Verify
  the old full-price figures before comparing.
* Recompute the 189-term deficit at the matched reference. Test
  proportional scaling by the [measured ancestor's](gfn_progression.md#t4-receipts)
  21,746-product count as well as the historical 15,364-product
  host control. Test the corresponding continuous depth relaxation
  on parity. Distinguish relaxation, funded model and elapsed time.
  Charge no speedup to product counts.
* Check a higher late price with 5,350/4,800 replacing 5,350/5,300
  and a separate .349272920 seconds of setup every 64 late windows.
  Evaluate both together and at the original late price. Also test
  a 5% increase in both parity step times with the slower independent
  verifier. A positive depth comparison must survive both stresses
  at nominal and .99 density, and an independent budget replay.
  Use a single low-priority CPU thread, offline only.

## Follow-up after the first replay

The half schedule won in the original price model. The implied
nominal break-even window price exceeds the .278581776 seconds
measured on the older 4,800-key layout. Evaluate unscaled historical
time and remove just the outer 25% stress. Also hold the exact older
mean and fourth-moment allowances fixed at nominal and .99 density
when halving the count. This uses monotonicity of survival at the
shallower cutoff. Compare at the old delivery scores. At the nominal
half quota report the score under a 5% cut to assumed prime density
with the shared 41-bit supply bound. These checks test the price and
supply assumptions without collecting any additional data.

## Evidence for the common supply

The [offline replay](gfn_discovery_parity_depth.py) checked the
41-bit digest and counted 3,692,511 surviving cells across 818,489
five-sets, with multiplicities at most 27. The sums of squared and
fourth powers are 26,824,607 and 3,630,021,647. With first k = 2¹⁹
the [grouped fourth moment](gfn_discovery_parity_grid.md#dependence-on-repeated-five-sets)
is bounded by 134,917,646,847,329.08 rounded to two decimals.

Two conditional calculations support the available pool.

* Under the [40-bit sampling event](gfn_discovery_parity_inventory.md#conditional-supply-after-the-measured-cut)
  the sum of all negative log survival terms is at most
  A = 3,785,596 × 262144 × 43 × 18352 / (262143 × 1048576).
  Retaining fewer candidates and fewer gates can only reduce
  this sum. For n = 3,692,511, Jensen's inequality on the retained
  terms gives n exp(−A/n) = **1,707,026.859472** as a lower bound
  on the conditional expected count. An independent draft used
  the earlier average hazard directly and obtained 1,739,721.61.
  That substitution would require information about the removed
  cells. Transferring the sum gives the conservative bound above.
* On the 41-bit set, 34,863 of 1,048,576 proposals passed the
  probable-prime gate and 17,240 also passed the sign test.
  The exponent-27 upper count is 18,223. The conditional mean
  lower bound n exp(−524288 × 42 × 18223 / (524287 × 1048576))
  is **1,779,612.110993**. Five sampling risks sum to at most
  4 exp(−27) + exp(−25) < 10⁻¹⁰. The sampling bound relies on
  independent draws. The survival model assumes uniform higher
  coordinates after fixing the signs. The 1,740,000 mean used
  below is a modeling input. Observed screening ends at 41 bits.

## Matched cost results

The original three parity scores were .500088522690057,
.500088785091865 and .500246346581272 at relative prime density
1, .99 and .95. We matched each separately. Prices use 31,557,600
seconds per T4-year. Each window covers 2²² values of k.
For W windows use depth b = 44 + log₂ W and conditional marginal
prime rate 1.781072417990198 × density × b / 333192839.
The dependence debit is 3/(2²² W − 1). Expected shortage, retry
and delivery calculations follow the [original pricing method](gfn_discovery_parity_price.py).

| Density | Bits | Primary tests | Retry grants | Delivery score | T4-years |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 81.773 | 1,600,004 | 3,187,193 | .500088585656 | 99,215.691838 |
| 1 | 80.773 | 1,619,814 | 3,226,561 | .500088714359 | **98,766.185452** |
| 1 | 79.773 | 1,640,120 | 3,266,914 | .500088649866 | 99,163.870834 |
| .99 | 81.773 | 1,616,168 | 3,219,315 | .500088961286 | 100,183.012247 |
| .99 | 80.773 | 1,636,177 | 3,259,078 | .500088809796 | 99,745.414684 |
| .99 | 79.773 | 1,656,689 | 3,299,840 | .500088874804 | 100,155.427828 |
| .95 | 81.773 | 1,684,985 | 3,356,070 | .500246381882 | 104,301.304610 |
| .95 | 80.773 | 1,705,849 | 3,397,531 | .500246475601 | 103,914.873398 |
| .95 | 79.773 | 1,727,245 | 3,440,049 | .500246397192 | 104,377.788498 |

Halving the nominal count to 117,429,180,625 windows lowers
late screening from 3,269.102867 to 1,634.084240 T4-years.
Funding 19,810 more primaries and 39,368 more retries consumes
1,185.512241 years of the difference. The net saving is
**449.506386 T4-years**, 0.453060% or 1.004551×. Against the
[older generalized Fermat reference](gfn_discovery_cadence.md#conditional-costs)
of 112,524.691365 years the projected reduction is 12.227099%
or 1.139304×. The quarter schedule costs 397.685382 more years
than the half schedule. These are three discrete choices.

The original lower mean and original 32-bit moment still give
a 449.446538-year saving at 1,619,815 primaries, or 437.178624
at .99 density with 1,636,184 primaries. At .95 density the
fresh supply bound allows 15 fewer primaries at full depth than
the historical quota. Holding the new nominal half quota fixed
and reducing prime density by 5% gives **48.240565%** delivery.

### Price uncertainty

Window prices include two 25% allowances and a 5,350/5,300
factor, giving .439390478 seconds. The [actual T4 measurement](gfn_progression.md#t4-receipts)
was .278581776 seconds on an earlier 4,800-key implementation.
At a common effective rate of **.318591349 seconds per late
window** the full and half nominal bills tie. The thresholds at
.99 and .95 density are .321791694 and .335542001 seconds.
At the raw ancestor rate the nominal half schedule costs
148.879870 years more. Removing just the outer 25% allowance
gives .351512382 seconds and a saving of 122.502661 years.
The current 5,350-key rate requires a matched device measurement.

The higher screening charge uses 5,350/4,800 and the
[batch setup sensitivity](gfn_wave_extend.md#matched-discovery-and-proof-budgets).
The slower arithmetic case uses both rates increased by 5%
and adds 65.511539 years for the slower independent verifier.
These are T4-years saved by half versus full within each row.

| Density | Original rates | Higher screening | Slower arithmetic | Both |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 449.506386 | 640.128352 | 392.186526 | 582.808491 |
| .99 | 437.597563 | 628.219529 | 379.701904 | 570.323870 |
| .95 | 386.431212 | 577.053178 | 326.061638 | 516.683603 |

With both changes and .95 density the half schedule costs
109,106.811441 T4-years, 3.037449% below the fixed older
reference. No timing result on the new screen follows from
these scenarios.

### Rechecking the alternative grid

Giving the parity layout the same continuous price relaxation as
the 189-term proposal yields 98,764.800358 years near 80.854544
bits. This surrogate scales all nonscreen charges inversely with
depth. It omits the exact quota calculation. Under the optimistic
355-constant, two-unit wide-product model the k = 15 grid spends
1,880.900708 additional T4-years versus the half schedule, or
1,232.741819 additional years when normalizing to the earlier
21,746-product graph instead of 15,364. Its late survival and
prime rate also lack calibration on that family.

The 9.810788% reduction in 189-term key assembly would amount
to 0.323260% of the old parity campaign if it applied to every
part of late screening at the old cutoff. This hypothetical
transfer overstates the scope of the key count. At the half
cutoff the entire late bill is 1.6545% of the total.

### Independent check and reproduction

A separate standard-library implementation evaluated binomial
masses and recurrences, Robbins bounds, prefix recovery, the
fourth-moment charge and the pilot bill in 42-digit decimal
arithmetic. It reproduced the three historical prices and all
nine new quotas, grants and totals. For each crossing the
previous job missed, the chosen one passed and the next gave a
higher score. The pilot estimate exceeded the integrated price
in every primary replay, including with 5% slower arithmetic.

Run `gfn_discovery_parity_depth.py` with the
[offline Python prefix](gfn_discovery_survival.md#reproduction-and-resources).
The initial historical price check, supply preparation, original
comparison and extended replay used 10.60, 8.17, 8.80 and 8.67
CPU seconds respectively on one low-priority M4 thread. Peak
RSS was 275,595,264 bytes. The independent calculation took
.22 CPU seconds. The 42-bit outcome band stays sealed. GPU
expenditure was zero.
