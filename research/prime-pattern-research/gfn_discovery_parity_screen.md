# Sanity check of the 5,350-key screening price

## Protocol before computing the new graph or timings · December 22, 2026

The [latest budget](gfn_discovery_height_blocks.md#matched-results)
sets a price of .439390478066 seconds per late window, within
1.5% of the tie against the shallower screen. The rate comes
from a [4,800-key predecessor](gfn_progression.md#t4-receipts).
The 5,300-key denominator came from another grid. Check the two
margins and the effect of adding [replicated wave setup](gfn_wave.md#projected-cost-at-matched-odds)
once per 64 windows. Recalculate all three depth choices and the
prime density sensitivity from the previous scores. At fixed
quota and depth even a free late screen saves only about 1.78%.
Keep the current budget unless supported by matched device data.

* Build a common product tree over the actual left fields.
  Cache all triple keys on **both** axes using a greedy cover
  by pairs. Place the common cube on the 61 multiplier powers.
  Count all input powers, complements, cached pairs and final
  products against 15,364 for the grouped 4,800-key plan.
  Require at least 35% fewer scalar modular products to pursue
  this construction on the device. Report the live working set.
* Use the [host harness](gfn_aligned_octet_screen.py) and its
  grouped control, enabling the bitmap and complete confirmation
  in both. Test the actual geometry, ownership and all 5,350
  output keys. For high windows replace every multiplier d by
  5d to put all products outside the target interval. Check a
  positive case on the original grid in the already recorded
  41-bit band. Leave the 42-bit outcomes sealed. Check both
  planted signs, a bad tag, clipping, overflow, replay and
  nonunits. Audit every passing join by sorting full keys.
  Check endpoint keys by direct integer powers and gate
  membership independently. Run with undefined-behavior
  checks before timing.
* Use Python 3.12 Random seeds 20261222071 and 20261222072
  with the existing six-window selection and order for each.
  Each window covers 8,192 raw positions. Use all four timed
  passes per arm after warmup in each three-window panel.
  The two arms have different progressions at common k.
  Require the new host time below .75 times grouped in all
  four panels, and report differences per accepted position.
  This is a test of host feasibility. Never multiply a CPU
  timing ratio by a T4 rate to book campaign savings.
* Check the prior 5,300-key harness after generalizing the
  shared code. Use offline, one low-priority thread and no GPU.

## Follow-up protocol before the same-grid test

The first four comparisons gave 39.526779% less host time than
the older grouped method. Both the grid and its exponent change
in that comparison. The 8,928-product graph also has 2.43%
more arithmetic than the earlier 5,300-key graph. Isolate
pair reuse directly on the 5,350-key grid.

* Compare the 859 cached pair products plus 5,350 final
  products with two direct products per key, sharing the
  identical 119 seed powers and first 220 internal products.
  Prepack each direct triple in a single 32-bit instruction.
  Compare every key before timing. Require identical masks,
  positions, confirmations, link visits and hits. Preserve
  the synthetic multiplier and the known 41-bit positive case.
* Use new seeds 20261222073 and 20261222074, the same high
  window selection and full paired timing order. Require at
  least 10% lower total elapsed time in every panel at equal
  work. Retain all observations even on failure. This checks
  the incremental value of the pair cache on the CPU.
* The naive fused cache, heads, links and bitmap need 41,472
  bytes, above the 32 KiB shared-memory budget for two
  concurrent blocks on a T4. Check if staging the left lookup
  before two batches of right probes keeps the data below
  32 KiB. This would need new device code and timing.

## Decision

Keep **97,661.934990 T4-years** as the conditional price of
1,618,065 primaries and 3,223,085 retry grants at 50.008879%
modeled delivery. The GFN reference of 112,524.691365 years
used a different grid and 1,562,267 primaries. The 13.208440%
reduction in provisioned work includes a lower price per job
while funding 55,798 more jobs. The [latest incremental
reduction](gfn_discovery_height_blocks.md#decision) is .060408%,
or .013224% after tightening the previous distinct-work bound.
The [earlier campaign](gfn_discovery_survival.md) and the new
one have different empirical and model assumptions.

On the **same** synthetic inputs, caching pair products cut
local screening time by **32.683427%** and by 33.341455% on
a repeat. The pricing proxy for the current grid descends
from a smaller grid that already caches pairs. The new CPU
comparison earns zero additional T4 credit. The entire late
screen accounts for 1.777840% of the nominal budget. The
5,350-key device price and sustained full-test rate are open.

## Checking the projected delivery and screening bill

The [delivery calculation](gfn_discovery_height_blocks.py)
uses a post-screen prime rate near one in 2,313,545. Holding
the funded quota fixed, a relative density reduction of only
**.02554819%** brings the modeled score to 50%. At .99 and
.95 of the assumed rate the scores are 49.660148% and
48.240574%. This is sensitivity to a model input. The [local
survival argument](gfn_prime_dependence.md#replacing-one-progression-prime-at-a-time)
does not establish that prime rate, and repeated calculations
on the same inputs add no information about its accuracy.

Offline inspection verified the archived source manifests
and report digests. Across the [78 revised T4 windows](gfn_progression.md#t4-receipts)
the mean was .152693783 s and the maximum .278581776 s.
That measurement covers the older 4,800 keys at exponent
\(2^{23}\). The first 25% margin enters the [base fee](gfn_aligned_octet_frontier.py).
The [grid price](gfn_discovery_parity_depth.py) scales by
5,350/5,300. The [adverse integration fee](gfn_discovery_parity_rates.py)
adds another 25% on the entire screen. For the shift by 22,
the inherited early range \(k<2^{48}\) ends at 70 bits.
The early allowance is 74.035672 years. The remaining
124,701,395,551 windows at .439390478066 seconds each cost
1,736.272904 years at 31,557,600 seconds per year.

The two [grouped T4 setup receipts](gfn_wave.md#resources-and-replay)
sum common and incremental startup to .335142352 and
.349272920 seconds respectively. Adding the larger startup
once per 64 windows is a sensitivity on top of both margins.
The current model charges fixed preparation separately.
The following prices use the three original rounded bills,
so differences can vary by one millionth of a year. W is
117,429,180,625 windows. All comparisons use the same block
policy, with the funded quota specific to each depth.

| Assumption | W | 17W/16 | 9W/8 | Middle saving vs W |
| --- | ---: | ---: | ---: | ---: |
| Current model | 97,663.462 | 97,661.935 | 97,666.565 | 1.527 |
| Add setup | 97,683.758 | 97,683.500 | 97,689.400 | .258 |
| Scale by product count | 97,687.565 | 97,687.545 | 97,693.683 | .020 |
| Product count and setup | 97,707.860 | 97,709.110 | 97,716.517 | −1.250 |
| Scale by 5,350/4,800 and add setup | 97,853.975 | 97,864.362 | 97,880.906 | −10.387 |

The [5,300-key graph](gfn_aligned_octet_screen.md#fresh-panel-results)
uses \(116\cdot21+980+5300=8716\) modular products.
Substituting 8,928/8,716 for 5,350/5,300 gives .445871475 s.
With setup charged, even moving 17.1% of the way from key
scaling to product scaling flips the decision toward W.
These are sensitivities. Product count alone omits latency,
memory traffic, mask work, output and synchronization.

Among these three nominal choices the middle wins only
between **.41948124 and .44595554 all-in seconds** per
\(2^{22}\) raw positions. Cheaper favors the deepest choice.
With both margins and separate setup, the corresponding raw
5,350-key device interval is .26497527 to .28191882 seconds.
A direct measurement on the current geometry needs no key
count adjustment. Verify gate checks, output, setup and
memory use on that geometry before changing the depth or
committing to a large search.

## Shared products on the actual axes

The [planner](gfn_discovery_parity_screen.py) rebuilds
the 2,675 columns and 2,675 rows, checking the original
5,801,814 distinct owners. Write \(N=2^{21}\), x for a
column, y for a row including d, and P for the product of
the 54 field primes used in columns. The common product
tree supplies P and all products omitting one field.
A column uses three omitted products, giving a key
\((P^3/x)^N\). Mark every multiplier with the same cube
to build the signed row key \(-(P^3y)^N\). When P is a
unit, equality is equivalent to \((xy)^N=-1\bmod q\).
At nonunits every true strike still gives equality by
multiplication. Each accepted tag gets a separate whole-base
check after applying the ownership mask. A degenerate
nonunit control checks the keys alone.

Each seed takes one Montgomery conversion of its square
and 20 modular squares. The 54 leaves use 53 upward and
104 downward products. Cubing needs two products and
marking costs 61. Both arms pay for those 220 operations.
The [host implementation](gfn_aligned_octet_screen.h)
uses prepacked codes for both arms. Greedy pair selection
yields 223 column pairs and 636 row pairs.

| Construction | Products per passing k |
| --- | ---: |
| Grouped legacy control | 15,364 |
| Same grid, direct triples | 119 × 21 + 220 + 10,700 = 13,419 |
| Same grid, cached pairs | 119 × 21 + 220 + 859 + 5,350 = 8,928 |

The direct comparison eliminates 4,491 products per join,
33.467471%. The SHA-256 of little-endian 32-bit graph
and output codes is
`66f0e1bd34d4a83743bc26978cf8f4d1e968532c8e317d9b594e286a9f95c013`.
The high controls have the identical graph and masks.
Their bases use 5d and exceed the maximum eligible base
even before clipping. No new real high-band labels were
obtained. The original 41-bit fixture at q = 1,099,557,765,121
gave 19 exact coincidences and 12 eligible hits. Independent
decoding verified all 5,350 keys for that fixture and a
synthetic high case. The driver also checks all endpoint
keys, link handling above index 2,399, a forced collision,
both planted signs, clipping, capacity overflow and replay.
The existing 7,000-key chain and bitmap controls and the
5,300-key bitmap control passed after the harness changes.

## Measured CPU results

The matched high controls covered 98,304 raw positions and
3,698 joins. All 19,784,300 output keys matched across arms.
Each panel used three synthetic windows after warmup and
four timed passes per arm per window. At every accepted
position the audit checked sorted full-key matches. Six
natural tag coincidences across the 904,317 visited links
failed direct confirmation. No positive high-window traffic
was observed. The two arms had identical outputs, pass
lists, masks, visited-link counts and confirmations.

| Seed suffix, panel | Joins per pass | Direct s | Cached s | Cached / direct |
| --- | ---: | ---: | ---: | ---: |
| 073, 1 | 927 | .403310836 | .270934626 | .671776 |
| 073, 2 | 941 | .428890793 | .299304166 | .697856 |
| 074, 1 | 938 | .414350625 | .272524249 | .657714 |
| 074, 2 | 892 | .388492666 | .257893167 | .663830 |

The pooled time fell from 1.635044920 to 1.100656208 s
(1.485518×), from 110.536 to 74.409 microseconds per
accepted position including mask and gate costs. All 12
windows were faster. Repeating the same panels gave
1.611110081 and 1.073942541 s (1.500183×). The first
comparison with the older 4,800-key grouped method on
seeds 071 and 072 went from 1.800648039 to 1.088909873 s
(39.526779% less). The repeat gave 1.743155921 and
1.060558874 s (39.158691% less). That comparison had
3,658 versus 3,746 joins on two different progressions.
Only the fixed-grid comparison isolates pair reuse.

## Memory and reproduction

The host stores 64,200 bytes of keys. With heads, links and
bitmap the join needs 91,284 bytes in addition to its inputs
and results. A fused device path could consume keys as
generated. Keeping the entire product cache plus that index
would take 41,472 bytes, or 33,280 without the bitmap.
The [slot replay](gfn_discovery_parity_screen.py) instead pins
119 row operands and 54 omitted products, inserts the left
keys with 223 cached pairs, then frees the column operands.
Two batches of 318 row pairs query 2,092 and 583 right keys.
Every logical read saw the expected producer. The largest
cache needs 438 slots including slot zero. This gives
\(438\cdot12+4(2048+2675+2048)=32340\) bytes for the
three-limb cache, heads, links and bitmap. The device would
need synchronization, atomic insertion and a different probe
order. Register pressure, occupancy and elapsed time are open.

Use the [offline Python environment](gfn_direct_sass.md#reproduction)
on one low-priority M4 thread with assertions enabled.

~~~sh
python -B gfn_discovery_parity_screen.py
python -B gfn_discovery_parity_screen.py --paired
python -B gfn_aligned_octet_screen.py --small
~~~

| Run | CPU s | Wall s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Grouped comparison | 11.46 | 12.02 | 153,550,848 |
| Same-grid comparison | 11.53 | 11.92 | 151,453,696 |
| Grouped repeat | 11.56 | 11.90 | 154,697,728 |
| Same-grid repeat | 11.71 | 11.87 | 152,403,968 |
| Prior small-grid comparison | 10.75 | 11.24 | 153,305,088 |
| Three legacy sanitizer checks | 9.91 | 10.61 | 152,993,792 |

The geometry check, independent key replay and archived
receipt check used .85, 1.00 and 1.06 CPU seconds. Zero new
GPU time or Colab spending. The 42-bit outcome sample stayed
sealed. The last [connected T4 check](gfn_discovery_preheat.md#warm-start-result--december-22-2026)
covered 4,780 of 332,504,890 steps on a known composite.
A full target test, qualifying prime and proof remain open.


