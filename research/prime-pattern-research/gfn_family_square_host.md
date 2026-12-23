# Testing the square-family screen on matched host windows

**Removing 105 little-used starting powers saved 23.1034% of
the square screen's CPU time.** It beat the full square grid
on all 64 windows. It took 1.5966 times the incumbent's CPU
time per window, with double the physical divisor range.
The [full campaign replay](gfn_family_square_host_price.py)
would save 187.31 T4-years at the worse panel ratio if the
device and terminal yield assumptions hold. Retain the
93,490.705158 conditional T4-year estimate. There is no
measured device saving.

## Matched host results

The [driver](gfn_family_square_host.py) used two original and
two fresh sets of 16 disjoint 8,192-position windows. Each arm
ran twice per window. The [serial implementation](gfn_family_square_host.cpp)
ran on one low-priority M4 thread. A is the measured ten-level
incumbent algorithm, B the original square grid, C the reduced
square grid. Orders on the new starts reverse the original
starting permutations.

| Window set | A CPU s | B CPU s | C CPU s | A wall s | B wall s | C wall s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original 32 | 0.826025 | 1.696543 | 1.309896 | 0.831163 | 1.699283 | 1.313810 |
| Fresh 32 | 0.823559 | 1.728475 | 1.323825 | 0.825753 | 1.732789 | 1.326127 |

C saved 22.7903% and 23.4108% of B's CPU time, or 23.0804%
of wall time pooled. The pooled B/C CPU speedup was 1.30045×.
Each schedule had a single untimed sweep of correctness tests
and a warmup per arm before timing. The original archive cost
0.225 and 0.224 CPU s to build. Geometry, support selection and
both new graphs together took 0.147 and 0.161 s once.

| CPU ratio to A | B original | C original | B fresh | C fresh |
| --- | ---: | ---: | ---: | ---: |
| First 16 | 2.07769 | 1.60387 | 2.09320 | 1.59774 |
| Last 16 | 2.03040 | 1.56797 | 2.10439 | 1.61717 |
| First order | 2.05669 | 1.58877 | 2.10802 | 1.61327 |
| Reverse order | 2.05104 | 1.58280 | 2.08961 | 1.60166 |
| Largest after leaving out one window | 2.06547 | 1.59483 | 2.11244 | 1.62041 |
| A at 81–83 bits | 2.05737 | 1.58843 | 2.03523 | 1.55702 |

| A bits, square bits | B original | C original | B fresh | C fresh |
| --- | ---: | ---: | ---: | ---: |
| 71, 72 | 2.19331 | 1.69377 | 2.03044 | 1.58064 |
| 72, 73 | 2.05274 | 1.58399 | 2.18009 | 1.67339 |
| 73, 74 | 1.98580 | 1.52283 | 2.09296 | 1.60341 |
| 74, 75 | 1.85433 | 1.42688 | 2.20420 | 1.69003 |
| 75, 76 | 2.00408 | 1.54771 | 2.14240 | 1.64422 |
| 76, 77 | 2.19120 | 1.69841 | 2.15076 | 1.65078 |
| 77, 78 | 2.08232 | 1.60454 | 2.36855 | 1.82094 |
| 78, 79 | 2.05537 | 1.58701 | 2.03754 | 1.53012 |
| 79, 80 | 1.99308 | 1.55358 | 1.99231 | 1.52090 |
| 80, 81 | 2.12512 | 1.63921 | 2.18689 | 1.67445 |
| 81, 82 | 2.02094 | 1.55930 | 2.01060 | 1.55028 |
| 82, 83 | 2.00633 | 1.54563 | 2.00142 | 1.50626 |
| 83, 84 | 2.14754 | 1.66263 | 2.09652 | 1.60893 |

## Correctness and supply

The [original graph](gfn_family_square_census.py) supplies the
column factorizations. Removing 346 columns and all unused
dependencies leaves 258 seeds, 874 interior products, 481
distinct raw operands and 308 transformed operands. The
unpruned version uses 363, 883, 586 and 317. Both use the
same order of the remaining products. The 5y control pays
two extra calls, saving the Nth power of 5 before squaring
it and multiplying that value into the column scale. Calls
before tags fall from 8,566 to 6,352. For the actual grid
the corresponding mathematical counts are 8,564 and 6,350.

For t in a square window the shift-22 implementation uses index
2t, so q = 1 + 2²³t and the exponent in the Euler gate is 2²²t.
One more modular halving supplies the strike origin before
applying each old split. The high panels use 5y. Even the
smallest row times the smallest such column exceeds the strip.
The square join tests the [six-product tag](gfn_discovery_fingerprint.md#modular-identity)
with two dropped bits. The directed error 0 through 9 grows
to 0 through 12. Walk the two ends of this cyclic interval,
combining bitmap bits when both ends share a bucket. Require
the original ownership bit and an independent whole-base
power check before emitting a record. Composite gate passes
are safe because a true strike implies the scaled equality
without dividing by any possibly nonunit axis.

The two runs checked 9,814 and 9,721 high passes on A and
9,514 and 9,629 on both square arms per sweep. Exact
confirmations were 136/173/155 and 139/167/142 for A/B/C,
with no high timing hits. All masks and Euler pass digests
matched independent integer checks. The new joins agreed
with complete modular joins on every pass. One sampled
position per window per arm also matched the digest of
every direct axis power. Positive and negative roots, a
false lookup, wraparound, bitmap and bucket boundaries,
malformed chains and UBSan passed. The final audit repeated
both schedules with planted inputs reaching bit 127.

On the public 40-bit window starting at t = 65,536, all 577
passes were prime. B found 24,583 matches, C exactly the
21,721 with retained columns. Full powers verified every
hit. An [independent direct-power replay](gfn_family_square_census_check.cpp)
with a different radix and batch inversion reproduced the
entire B hit set. This window uses the initial ownership masks.

The [reduced inventory](gfn_family_square_prune_stock.py)
keeps 5,223,305 of 5,925,542 original owners. At 40 bits
1,779,530 squares and 1,905,091 twice squares remain.
Of two fresh 2²⁰-draw samples, rejection gave 17,363
compatible hits, upper count 18,350 and mean floor 1,706,023.
Rank selection gave 17,710, 18,707 and **1,680,656**.
All 70,266 probable passes had matching direct whole-base
and sign checks. The [existing model](gfn_family_square_census.md)
conditions on all earlier strikes. The combined sample debit
is at most 14 exp(−27) < 2.632 × 10⁻¹¹. With population L and
conditional mean floor μ, an upper bound on expected shortage
at quota J < μ is 0.251428611 L / [4(μ−J)].

## A minimum-loss pruning rule

For each of the 299 eligible small primes, its support is the
set of columns divisible by it. Charge each column's 40-bit
live count to its **largest eligible prime factor**, if any.
These charges are disjoint. Removing any k supports loses at
least the sum of the k smallest charges. Removing the k
cheapest complete supports loses at most the sum of their
individual costs. The [exact check](gfn_family_square_prune_bound.py)
finds equality of the two bounds at every k from 0 through
248. At k = 105 the minimum is 494,739 lost survivors. At
k = 249 the bounds separate, 2,263,617 versus 2,263,929.
This certificate fixes the geometry, ownership, retained
row multipliers and the objective of minimizing lost cells.

For any further subset of C of size L′, use the **total**
compatible mass ceiling

    H = 3,684,621 × 44 × 18,707 × 131,072 / (2²⁰ × 131,071).

Every contribution is nonnegative. The subset inherits H,
so Jensen gives mean floor floor(L′ exp(−H/L′)). At five
jobs of expected shortage and the 1,576,360-job quota, the
116-deletion prefix keeps 3,612,720 survivors with mean floor
1,622,316 and supports 1,576,898 jobs. At 117, the supported
quota falls to 1,571,556. For L′ between the requested quota
and the full stock, the derivative of L′ exp(−H/L′) is
exp(−H/L′)(1+H/L′) > 0.4, exceeding the reserve slope
0.251428611/20. Rounding can change this comparison by less
than two jobs. Thus 116 is the largest certified cut among
subsets of C with this mass ceiling. If the average
compatible rate held fixed, the corresponding crossing would
be 124 to 125 deletions. The latter sensitivity needs new
evidence. No timing credit is assigned to either extension.

## Cost at matched discovery and proof odds

Multiply 70.374079 ms by the worst CPU panel ratio for each
arm, rounding the ratio upward. Hold setup at 353.919623 ms
per started batch of 64, keep both 25% window reserves, and
reuse the original full upper bounds on primary capacities,
early costs, verification and retries. The [65-depth replay](gfn_family_square_host_price.py)
checks the adjacent job crossings at each sixteenth of a bit.
Each window already covers twice the physical range on the
square grid. No second credit for doubling is due.

| Scenario | Assumed raw ms | Best bits | T4-years | Saved vs reference |
| --- | ---: | ---: | ---: | ---: |
| B worst panel | 148.09424 | 82.6250 | 93,712.47 | −221.76 |
| C worst panel | 113.80684 | 83.0000 | 93,303.39 | 187.31 |
| B worst width | 166.68437 | 82.5000 | 93,898.43 | −407.72 |
| C worst width | 128.14671 | 82.8125 | 93,487.22 | 3.48 |

At 83 bits C has 274,877,906,944 windows, 1,576,360 tests,
3,140,207 retry grants and modeled delivery 0.5000891349896002.
Five jobs cover expected shortage through quota 1,634,335.
The 80-bit endpoint exceeded that quota, so the replay raised
its debit to six and rechecked the larger plan. The projected
0.200355% gain at 83 bits is 1.002008×. The break-even mixed
rate is 5.2810678 ms, only 0.227031% above the transferred
rate. A 0.25% slowdown raises the price to 93,509.68 years.
At 1% lower terminal yield on C alone, the same depth needs
1,592,284 jobs and costs 94,227.33 years.

The pruned arm passes the host gate. The 116-deletion option
would need just 247 seed ladders, fewer than 256. Check the
actual lifetime of the graph intermediates, shared bytes,
barriers and connected mixed-step cost before a device trial.
The host code stores every graph node separately. It provides
no timing evidence about device contention, occupancy, clock
variation or the additional rotated fields.

## Reproduction

Use the [pinned environment](gfn_family_square.md#reproduction).
The 40-bit mask is 2,675 rows of 375 bytes, digest
f2288d5cdcef42ce67fd417bab2c6c4366c8c3e717a31a633204c0380d32cf3e.
To reconstruct a missing copy use the first command with
a fresh destination. The timings below exclude reconstruction.

~~~sh
python -B -c 'from pathlib import Path; from gfn_family_square_census_check import replay; Path("live").write_bytes(b"".join(x.to_bytes(375,"little") for x in replay()[2][40]))'
python -B gfn_family_square_prune_stock.py live
python -B gfn_family_square_prune_bound.py live
python -B gfn_family_square_host.py live
python -B gfn_family_square_host.py live --replication
python -B gfn_family_square_host_price.py
~~~

| One low-priority Apple M4 thread | CPU s | Wall s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Reduced stock | 3.00 | 3.07 | 89,964,544 |
| Certificate | 0.82 | 0.85 | 79,183,872 |
| Original panels with compilation and checks | 14.52 | 15.25 | 179,109,888 |
| Fresh panels with compilation and checks | 14.63 | 15.25 | 177,963,008 |
| Additional high-limb and direct checks, original | 10.42 | 10.92 | 178,159,616 |
| Additional high-limb and direct checks, fresh | 10.40 | 10.68 | 178,290,688 |
| Cost grid | 5.63 | 5.68 | 94,846,976 |

The final driver includes the additional checks before timing.
Use --check-only to run them alone. Development and exploratory
runs were additional. No GPU, cloud charges or reserved outcomes.

## Protocol before timing · December 23, 2026

The [frozen square geometry](gfn_family_square.md) doubles
the range of possible divisors covered per progression position
and needs 363 seed powers in place of 119. Test whether sharing
products and reducing the number of seeds makes this trade
worth taking to a device trial. Use three arms.

* A runs the ten-level unscaled [incumbent](gfn_discovery_fingerprint.cuh)
  in its serialized form. Pin the primary manifest.
* B uses the 2,675 × 3,000 square graph, a direct 1,024-head
  bitmap and a cyclic 13-position interval. Keep the full
  5,925,542 original owners.
* C removes the 105 least used eligible small prime seeds on
  that grid. For each prime dividing a column and no row
  multiplier, count the 40-bit live owners on columns divisible
  by the prime. Sort by increasing count and then by prime.
  Remove those columns, prune unused graph nodes and retain
  the original owner of each remaining candidate. The choice
  follows a pilot on support sizes, before timing and fresh
  supply tests. A separate inventory check must verify that
  this loss is affordable. Apply the same worst-list charges
  if the conditional expected shortage stays within two jobs
  at the tested quota. Otherwise revise the debit or restrict
  the tested depths.

Use both archived 16-start schedules in
[gfn_discovery_fingerprint_t4.py](gfn_discovery_fingerprint_t4.py).
Take 8,192 consecutive indices at each start. For exactly the
same t, A tests r = 1 + 2²²t (71–83 bits) and B/C test
r = 1 + 2²³t (72–84 bits). Multiply the column axis by five
on all high panels, proving it lies above the strip. Repeat
each arm twice per start by running a permutation and its
reverse, cycling the six possible orders across the two
schedules. Warm each arm first. Report pooled CPU and elapsed
ratios, each panel, both orders, all widths, the high bands
and the worst leave-one-start-out ratio. Include masking,
Euler gates, generation, comparison, confirmation and result
collection. Report one-time preparation separately.

Before timing use undefined-behavior checks. Require exact
agreement with integer progression masks and Euler passes, full
key checks against independent powers at sampled positions,
and identical results to complete modular joins on all checked
passes. Exercise actual hits in the public square 40-bit band,
positive and negative planted roots, a false tag, bitmap and
bucket boundaries including wrap, and controls against cyclic
links. Any unexplained discrepancy fails the experiment.
Leave the original 43-bit outcomes and all reserved tags sealed.

Use one low-priority Apple M4 thread and Clang -O3. To warrant
further screen work require both CPU panel ratios below the
[fixed-setup tie multiplier](gfn_family_square_cost.md#depth-sensitivity-after-the-40-bit-census)
128.46266/70.374079 and adequate conditional stock. Prefer C
only if it also beats B in both panels. Use the worse of the
two CPU panel ratios as a transfer sensitivity, with unchanged
setup and both reserves. A half-percent projected gain needs
a ratio below 94.80946/70.374079. Any campaign credit requires
direct device measurements, connected arithmetic and calibrated
yield. CPU observations are a filter for that work.

### Replication rule after the first two panels

A, B, C took 0.826025, 1.696543 and 1.309896 process seconds.
C beat B on all 32 windows. Repeat on 32 disjoint starts,
using the same generators with indices 2 and 3, reversing
the initial order for each start. Require the same panel
criteria. Price B and C using the worst panel CPU ratio
across all four. Price the worst individual width as an
additional stress. Charge B two jobs and C five for expected
shortage over the 80–84 bit depth grid. Check the latter
quota stays at most 1,634,335. Test a 1% terminal yield loss
on C at its selected depth. Check a separate 0.25% slowdown
on every eligible mixed step. Keep the full pre-screen
capacity upper bounds, early fees and delivery target.

### Combinatorial check after timing

The 105 discarded supports are disjoint and carry exactly
494,739 public survivors. Test whether a different deletion
of 105 eligible prime supports could retain more of the
40-bit population. Try to allocate each column's survivor
count among its eligible prime factors, assigning the full
cost to the chosen 105 primes and at least 6,379 to each
other prime. A feasible allocation certifies optimality on
this frozen geometry. A failure would leave the question open.
Also test whether the certificate can give the exact largest
possible seed drop at the selected quota under an explicitly
fixed survival fraction. This would concern the seed count
and the observed population, with deep yield still conditional.

### After finding a disjoint allocation by largest eligible factor

Test all prefix lengths for which the lower bound from that
allocation equals the cost of deleting the cheapest full
supports. For additional deletions beyond 105 also reuse the
current smaller grid's bound on the *total* compatible mass.
Any subset of L′ cells has at most the inherited total. Apply
Jensen with the corresponding higher mass per cell, then check
the variance allowance. At the selected 1,576,360-job quota
and five-job debit, compare this inherited guarantee with
the fixed-fraction sensitivity above. Avoid any new draws.
