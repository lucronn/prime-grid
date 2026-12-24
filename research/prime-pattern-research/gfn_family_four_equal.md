# How far can equal-price substitutions compress the search grid?

## Protocol · December 24, 2026

The [fixed-order audit](gfn_family_four_forced.md) found that
a 2,672 square can cover exactly the first 2,795,997 products in
the 40-bit census when ties go to smaller z. The original price
classes can be much larger than a row. Allow arbitrary exchange
of candidates with the same primary charge. Require the full
histogram of the cheapest K positions, counting a product only
once. Use the original axes and charges for all 4,093,353
survivors of the shallow screen.

A pilot located the first overflowing class on the 16 aligned
sides from 2,432 to 2,672. With all earlier singleton endpoints
kept, only the final class had uncovered positions. At most
five uncovered products had two representations, and every
uncovered address needed just one more endpoint.

* Compute the exact maximum K for all 16 sizes, plus 2,674
  as an unaligned control. Take every possible assignment of
  each uncovered duplicate to a single optional key, then
  select the largest weights under both remaining budgets.
  Recount the optimum with a second enumeration, verify the
  grid by fresh multiplication and check both sides of the
  boundary against the original price histogram. Compare
  the fixed-order prefix and the minimum aligned side at the
  [nominal quota](gfn_family_join_height.md) of 1,548,532.
* For the largest aligned square compute the retention needed
  for this quota and the [same conditional bound](gfn_family_four_forced.md)
  on filling from that list if mean retention is at most half.
  Keep a second bound for any choice of the equal-price
  replacements made **after** seeing later outcomes, using
  every member of the boundary class for free. Check whether
  3,640,000 shallow candidates could keep the original cheapest
  histogram. This concerns exact preservation of the priority
  list. A plan buying extra higher-priced jobs has a different
  budget.
* One low-priority M4 thread. Reuse only the published 40-bit
  list. No GPU, new exposure draws or later outcomes.

## Exact coverage results

The [enumeration](gfn_family_four_equal.py) found just **1,569**
additional positions on the largest aligned square. It covers
2,797,566 positions and falls two short of completing the
boundary class. At 2,448 keys per side the gain reaches
19,132. That still allows at most 1,630,116 candidates.
At 2,432 the optimum is below the quota even if all survive.
Equal-price substitution therefore leaves the minimum aligned
side for 1,548,532 shallow inputs at 2,448.

Give the products an increasing zero-based position with
the original tie break. In each row and column locate its
first product that occurs at just one address. For side s,
the earlier of the two $(s+1)$st order statistics is an
upper bound on the number of positions that fit in order.
To attain it, delete enough keys that become mandatory at or
after that position, preferring fewer earlier addresses.
Check all ranks below the bound. This succeeded on every side.

Only the last partially retained class can change. Every
cheaper position must be present since the desired histogram
contains all members of each cheaper class. Mark the rows and
columns forced by cheaper singletons. On each size, using
just those mandatory keys already covers all cheaper products.
For every address of every uncovered product in the final
class, exactly one axis key is optional. Each such product
has one or two addresses. Direct inspection checks these
properties. They need not hold in a different inventory.

Give each missing product one point on one of its optional
keys. For each assignment of the ambiguous points, keep
the highest scoring keys that fit on each axis. Every point
scored is covered. Conversely, for any feasible square,
assign each covered product to a retained key. Its score
then equals its coverage among the missing products. Thus the
best score is optimal. A separate enumeration of subsets of
all endpoints of the ambiguous pairs confirms it. Sorting
the actual products of the chosen axes verifies the histogram.

| Side | Fixed order | Equal prices | Extra | Missing from last class |
| ---: | ---: | ---: | ---: | ---: |
| 2,432 | 1,533,216 | 1,535,996 | 2,780 | 4 |
| 2,448 | 1,610,984 | 1,630,116 | 19,132 | 92 |
| 2,464 | 1,632,951 | 1,642,412 | 9,461 | 84 |
| 2,480 | 1,706,700 | 1,720,279 | 13,579 | 41 |
| 2,496 | 1,793,623 | 1,814,390 | 20,767 | 138 |
| 2,512 | 1,815,973 | 1,826,740 | 10,767 | 76 |
| 2,528 | 1,895,055 | 1,900,532 | 5,477 | 12 |
| 2,544 | 1,972,529 | 1,990,600 | 18,071 | 56 |
| 2,560 | 2,057,136 | 2,080,648 | 23,512 | 120 |
| 2,576 | 2,085,831 | 2,097,116 | 11,285 | 36 |
| 2,592 | 2,165,681 | 2,174,967 | 9,286 | 9 |
| 2,608 | 2,250,725 | 2,269,179 | 18,454 | 5 |
| 2,624 | 2,367,626 | 2,371,578 | 3,952 | 6 |
| 2,640 | 2,542,382 | 2,551,794 | 9,412 | 14 |
| 2,656 | 2,709,750 | 2,719,713 | 9,963 | 31 |
| 2,672 | 2,795,997 | 2,797,566 | 1,569 | 2 |
| 2,674 | 2,864,267 | 2,879,478 | 15,211 | 10 |

The larger square at 2,674 still cannot keep the original
3,640,000 cheapest positions at equal prices. The prior
[trim](gfn_family_four_prune_price.md) explicitly buys
substitutes in higher classes. With a 2,672 square the
required retention falls from 55.3839% to 55.3528%.
Under the earlier half-mean sensitivity, even giving away
the two missing members of the last class gives a conditional
upper chance of .000109036 of filling from those 2,797,568
positions alone. Reordering all survivors after learning
which failed calls for a separate argument.

The [adaptive calculation](gfn_family_four_after.md) lets
the choice of rows, columns and the entire list depend on
the later screen.

## Reproduction

Use the [40-bit census](gfn_family_four_even_census.md#replay)
and the same Python environment with assertions enabled.

~~~sh
nice -n 19 python -B gfn_family_four_equal.py live.bin
~~~

The final single-thread M4 run used 6.94 CPU / 6.96 wall
seconds and 661,651,456 peak resident bytes. The previous
version used 7.64 CPU / 7.94 wall seconds and 989,708,288
bytes. Both returned identical counts. Pilots and additional
replays cost extra. No accelerator, cloud or new labels.
