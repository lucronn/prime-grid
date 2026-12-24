# Can fewer fourth-power grid keys fund the same discovery probability?

## Protocol before examining the retained ranks · December 23, 2026

The [deletion experiment](gfn_family_four_prune.md) fixes a
2,448 × 2,448 grid with 3,672,287 distinct public survivors.
It uses the 40-bit list and no later exposure ranks. Retain
the original 337 price classes and ordering. Compare the
trimmed and full grids at the same prices and information.

* Pool the two [archived exposure samples](gfn_family_four_even_census.md)
  under independent proposal streams. Use the original population
  in the denominator for every subset. Certify the surviving
  supply of each price prefix and its 60 shorter subsets with
  exponent 36, taking a union over both grids. Recompute the
  [packing and shortage](gfn_family_four_even_margin.md) charges
  at a cap of 1,620,000 jobs. Require every funded quota below
  this cap and the total supply floor above it. Keep the 956-job
  debit on the height calculation if it still covers both losses.
  Use the original height extremes and tallest-job bound for
  both populations.
* Use the [terminal-rate comparison](gfn_family_join_height.md)
  at all 49 depths from 82 through 85 bits at nominal and .99
  yield. Keep the entire original early screen, pricing of
  arithmetic, setup, incidents, sorting, proof and independent
  replay. Allow one additional T4-day for planning the trim.
  Require the original two unpooled width minima to reproduce.
  Validate the subset counts, both sides of every integer quota
  and every price by alternate calculations.
* Reoptimize the depth for each sensitivity. Compare equal
  window times, time proportional to keys, and the pooled
  and least favorable panel CPU ratios of the new matched
  screen. Solve for the largest timed-window multiplier
  permitting a cheaper new plan. Keep setup fixed. Include
  the crossover for reducing the number of primary tests.
  CPU ratios provide sensitivity inputs only. One low-priority
  M4 thread, no new exposure labels or cloud compute.

## Cost of giving up candidate supply

The [calculation](gfn_family_four_prune_price.py) first
reproduced the earlier 92,111.947095 and 93,026.201518
conditional T4-year minima. Pooling the two samples for
the full grid gives matched controls of 92,105.503389
and 93,019.781323. The difference is a pricing bound
for the same calculation. Use the pooled control when
measuring the effect of removing keys.

At the original timed rate a smaller grid costs an extra
17.739736 conditional T4-years at nominal yield. The price
of losing short jobs and carrying a larger shortage allowance
exceeds the direct saving at that rate. The [shared-multiplier
run](gfn_family_four_prune_host.md) reduced time per window
on the M4 by 3.8992%. If this fraction transfers to timed
late work, extending the optimal depth by a sixteenth
of a bit avoids 1,022 primary tests net, saving 40.860957
conditional T4-years or .04436% (1.000444×).

| Yield | Grid and timed assumption | Bits | Tests | T4-years | Saved vs full |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | Full | 84.375 | 1,548,506 | 92,105.503389 | 0 |
| 1 | Trim, equal rate | 84.375 | 1,548,633 | 92,123.243124 | −17.739736 |
| 1 | Trim, proportional to keys | 84.5 | 1,546,337 | 91,992.813119 | 112.690270 |
| 1 | Trim, pooled CPU | 84.4375 | 1,547,484 | 92,064.642432 | 40.860957 |
| 1 | Trim, slowest CPU panel | 84.4375 | 1,547,484 | 92,065.908056 | 39.595332 |
| .99 | Full | 84.375 | 1,564,158 | 93,019.781323 | 0 |
| .99 | Trim, equal rate | 84.375 | 1,564,285 | 93,037.929097 | −18.147774 |
| .99 | Trim, proportional to keys | 84.5 | 1,561,965 | 92,906.088249 | 113.693074 |
| .99 | Trim, pooled CPU | 84.4375 | 1,563,125 | 92,978.681262 | 41.100061 |
| .99 | Trim, slowest CPU panel | 84.4375 | 1,563,125 | 92,979.946886 | 39.834437 |

At the old depth the smaller grid needs 127 extra jobs at
both yields. The nominal crossover for lower cost is a
1.202408% time reduction. To make the cheapest trimmed
plan use fewer tests than the full optimum takes 2.255382%.
At .99 yield these thresholds are 1.230065% and 1.264830%.

Write each trimmed bill as $A_i+rT_i$, leaving setup in
$A_i$ and applying r only to timed work. Against full bill
B the first tie is $\max_i(B-A_i)/T_i$. Let P be the
trimmed plans with fewer jobs than the full optimum, Q the
remaining trimmed plans. The second tie is

$$
\max_{i\in P}\min_{j\in Q}\frac{A_j-A_i}{T_i-T_j}.
$$

Every pair has positive denominator since jobs strictly
decrease and timed work strictly increases with depth.
The replay checks both sides of each tie at distance
$10^{-12}$ and charges an extra day in every trimmed bill.

## Combined screen

The [three-way benchmark](gfn_family_four_prune_group.md)
compared individual inverse powers, grouped powers on all
keys, and grouped powers with the selected keys. Apply
the measured time of each grouped arm divided by the
individual-power control in the same run. The model
assumes this ratio applies to the timed late charge at
every width, with all other prices held fixed.

| Yield | Grouped full bits | Grouped full tests | Grouped full years | Grouped trim bits | Grouped trim tests | Grouped trim years | Incremental saving |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 84.75 | 1,541,638 | 91,711.258378 | 84.8125 | 1,540,626 | 91,668.142876 | 43.115503 |
| .99 | 84.75 | 1,557,220 | 92,621.435527 | 84.8125 | 1,556,197 | 92,578.064593 | 43.370934 |

At nominal yield, transferring the pooled CPU ratios would
avoid **7,880 tests and 437.360513 T4-years** versus the
full individual-power control, .474847% or 1.004771×.
Trimming contributes 1,012 of those avoided tests and
43.115503 years beyond grouping alone. The combined plan
has 3,069,193 retry grants. At the preceding and funded
quota its modeled delivery bounds are .5000891130478294
and .5000893384639410. The .99 plan has 3,100,137 grants
and bounds .5000890562994982 and .5000892794825904.

For the extra trim alone at nominal yield, the pooled
CPU crossover is a 1.203243% reduction relative to grouped
time. Here are the incremental savings using the same
observations for the numerator and denominator. The panel
and width rows use the smallest incremental improvements
on each clock applied to the whole late screen.

| Transfer | Extra T4-years saved at nominal | Extra T4-years saved at .99 |
| --- | ---: | ---: |
| CPU pooled | 43.115503 | 43.370934 |
| CPU panel 31 | 25.330186 | 25.585617 |
| CPU at 83 bits | 4.711258 | 4.319192 |
| Elapsed pooled | 53.762306 | 54.017737 |
| Elapsed panel 31 | 23.146085 | 23.401516 |
| Elapsed at 83 bits | −2.031249 | −2.423315 |

The width stresses select the same 84.75-bit depth for
both grouped grids. The trimmed plans then need 127 more
primary tests. Under the 83-bit elapsed stress the cheaper
screen fails to pay for the smaller inventory. A real
workload has its own width distribution, and a serial CPU
replay gives no measurement of GPU execution or stalls.

## Why the rank samples apply after deletion

For $L=4,093,353$ the two original streams each made
$2^{20}$ proposals. On both streams each admissible pair
of progression index t and original rank has proposal mass
$1/(45tL)$ before compatibility and primality checks. Fix
the deletion from the released shallow census. Restrict a
subset A of a price prefix to retained products meeting a
height-discount threshold. Count compatible proposals with
rank in A, preserving repeats and counting all other draws
as failures. Under the independent proposal model this uses
$2^{21}$ trials even after shrinking the list. Replacing L
with the retained population would underestimate exposure.

For h pooled hits take the first integer $U\ge h$ with
$U-h-h\log(U/h)\ge36$ or 36 at zero. For $a=|A|>0$, the
[exposure argument](gfn_family_join_height.md#proof-of-the-short-subset-bound)
now gives the conditional 85-bit mean floor

$$
\left\lfloor a\exp\left(-\frac{45\cdot 65536\cdot L U}
{2^{21}\cdot 65535\cdot a}\right)\right\rfloor.
$$

An empty subset gets zero. Maximize the floor so far over
the increasing price prefixes for each threshold. The lowest
threshold includes all members, so this also gives the
whole-prefix floor. The existing 40,440 subset events plus
two grids of 337 × 60 pooled events cost at most

$$26e^{-27}+e^{-25}+23e^{-32}+80880e^{-36}<8.181\cdot10^{-11}.$$

| Grid | Hits in first stream | Second | U | Mean floor | Shortage | Packing | Total debit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Full | 17,584 | 17,518 | 36,716 | 1,861,741 | 3.700210 | 3.406848 | 9 |
| Trim | 15,805 | 15,707 | 33,043 | 1,666,089 | 17.411524 | 3.243609 | 22 |

These are model bounds on means. The 40-bit counts are
measured. Under the existing conditional variance bound
$\operatorname{Var}S\le va$ with $v<.874093$, use
$va/[4(\mu-1,620,000)]$ for expected missing jobs at
the cap, where $\mu$ is the mean floor. Retain the
[price-jump allowance](gfn_family_four_even_census.md#conditional-supply-and-price-ordering)
for packing. Round up the sum of both losses plus one job.
Both total debits plus $\sqrt{va}/2$ are below 956.
The largest funded job counts across the 49 depths were
1,609,649 and 1,609,780 including the .99 sensitivity.
The original height extrema and tallest-job sum bound are
conservative on any subset. There is no narrowing of the
original arithmetic and proof reserves.

The calculations inherit the sign and higher-coordinate
model, field GRH for the transfer and terminal correction,
the inverse-height prime model, incident rates and existing
device price assumptions. The tested pricing compares two
versions of the fourth-power plan. Keep the project reference
at **93,490.705158 conditional T4-years** for modeled delivery
.500089126765061 pending independent support for those
assumptions and hardware measurements.

## Verification

The replay checked all counts against a second assignment by
original sorted ranks. Arb and [independent Decimal arithmetic](gfn_family_join_height_check.py)
checked the exposure bounds. Explicit minima over all price
prefixes matched the ordered envelope, and a sum over first-hit
intervals verified the [delivery scores](gfn_family_join_height.py)
on both sides of each quota. The [independent bill](gfn_family_four_even_margin_check.py)
matched at the two endpoints of each affine rate comparison,
including the grant count and setup of the final partial batch.

Use the [three archived inputs](gfn_family_four_even_census.md#replay).
A single low-priority M4 thread used 26.89 CPU / 27.16 elapsed
seconds with 423,002,112 peak resident bytes for the combined
replay. Initial pricing and repeats are extra. No GPU or
new terminal labels.

The public checkout reproduced all 71 price output lines
in 26.68 CPU / 26.80 elapsed seconds. The separate matched
batch-inverse benchmark repeated on the same machine in
14.62 / 15.09 seconds. Its CPU ratio was .962463 and
elapsed ratio .962765. Both halves again favored the trim.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B -u gfn_family_four_prune_price.py \
  live.bin ranks.bin check-ranks.bin
~~~
