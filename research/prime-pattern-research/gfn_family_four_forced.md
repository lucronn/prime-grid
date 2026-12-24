# Which grid rows and columns must we keep to test the cheapest candidates?

## Protocol before counting · December 24, 2026

The [trimmed rectangle](gfn_family_four_prune.md) targets a count
of candidates. Test whether we can skip computing whole axes while
keeping exactly the same priorities as the full screen. Use the
4,093,353 distinct public 40-bit survivors on the original
2,675 by 2,675 product grid. Compare two orders, smaller z first
and the [337 primary price classes](gfn_family_four_step_margin.md)
with smaller z first to break ties. Keep the same precomputed
prices and class boundaries throughout.

* Record when each key first appears and when it first supports
  a product with exactly one presentation. Identify the smallest
  prefix forcing every key, if any. Check a drop of even one
  complete row or column at 1,548,532, the nominal primary quota
  from the [height comparison](gfn_family_join_height.md). Also
  check 3,640,000, the earlier retention threshold, and the
  complete census. These are ranks in the public inventory.
  We can need a longer prefix when later checks remove entries.
* Count the loss of unique products forced by deleting the
  cheapest three keys on either axis. This bounds **any**
  reduction to an aligned side of 2,672 or less. Try dropping
  three per side together and check the full rectangle, including
  alternative presentations. Retain any zero-loss construction
  for further study. A drop of 19 keys would reach 2,656.
* Verify every multiplicity independently by sorting all raw
  products. Rebuild the order from the original block endpoints.
  For each construction compare direct multiplication with
  address deletion. Run one low-priority thread. Use only
  published inputs and give no time credit for changes to
  logical counts alone.

### Follow-up after counting unique positions

At the nominal quota both orders allowed either deletion, but
all keys were required before rank three million. Use these
counts to test the smallest possible square with side divisible
by 16 at each earlier quota. Compute the last possible prefix
on a 2,672 square from the first rank exceeding its forced
capacity. Attempt to reach that upper bound by deleting the
three unforced keys with fewest active addresses on each side,
breaking ties by increasing key. Verify coverage by fresh sorted
products. Include the smallest square and the area ratio.

For that last prefix, calculate the retention required to fill
the nominal 1,548,532 jobs. As a sensitivity case only, suppose
mean retention through the proposed 84.375-bit sieve is at most
one half on the prefix, and apply the existing conditional
variance bound. Use the one-sided variance inequality on the
chance of filling the quota. The 50% mean here is an extra
assumption. Keep all later outcomes sealed.

## Exact coverage in the published data

The [replay](gfn_family_four_forced.py) counted **3,371,394**
products with a single address among the 4,093,353 survivors.
The maximum was nine addresses. Sorting all 7,155,625
products and subtracting the two insertion ranks of each survivor
reproduced every multiplicity from the address table.

For the first 1,548,532 candidates the following minima hold
on the [original axes](gfn_family_four_even.md). All candidates
have at least 100 million decimal digits. Their primality is open.

| Order | Active rows / columns | Forced rows / columns | Minimum aligned side | Fewer cells |
| --- | ---: | ---: | ---: | ---: |
| Increasing z | 2,299 / 2,306 | 2,296 / 2,305 | 2,320 | 24.7809% |
| Increasing primary charge | 2,438 / 2,446 | 2,437 / 2,444 | 2,448 | 16.2518% |

Every unique address requires its row and column. Round the
larger required count up to a multiple of 16. For these two
prefixes all keys appearing in **any** address fit the resulting
side. Direct multiplication verifies full coverage using those
active keys. Pad with unused original keys. These bounds meet,
which proves minimality. Duplicate representations can help
at other sizes.

### When full coverage becomes impossible

For each key take the first rank of a product unique to that
address. A single deletion first loses coverage at that rank.
Within one row the products are distinct, so a product with any
alternative address occurs in a different row. The same holds
for a column. The last such first rank on each side gives the
threshold forcing the full corresponding axis.

| Order | All rows forced | All columns forced | Largest prefix on a 2,672 square | Required later retention for 1,548,532 |
| --- | ---: | ---: | ---: | ---: |
| Increasing z | 2,030,760 | 2,034,687 | 2,021,257 | 76.6123% |
| Increasing primary charge | 2,864,268 | 2,866,472 | 2,795,997 | 55.3839% |

For side 2,672 the 2,673rd smallest required rank on either
axis makes the next product impossible to include. The following
deletions give the matching lower bound. Indices start at zero
in ascending key order. The driver sorts the remaining products
afresh and checks that the first missing rank equals the upper
bound plus one.

| Order | Rows removed | Columns removed |
| --- | --- | --- |
| Increasing z | 2672, 2673, 2674 | 2671, 2673, 2674 |
| Increasing primary charge | 2667, 2668, 2674 | 2666, 2668, 2674 |

At rank 3,640,000 a reduction to side 2,672 already loses at
least 838 unique products in height order and 389 in price
order. For each axis add the three smallest singleton counts.
A joint deletion could lose the same product on both sides.
The table reports the larger bound and the actual loss of one
joint construction that minimizes singleton loss on each axis
separately. The latter breaks ties by increasing key.

| Required prefix | Side | Lower bound | Joint construction |
| --- | ---: | ---: | ---: |
| Height 3,640,000 | 2,672 | 838 | 1,530 |
| Height 3,640,000 | 2,656 | 7,505 | 14,990 |
| Price 3,640,000 | 2,672 | 389 | 605 |
| Price 3,640,000 | 2,656 | 3,595 | 6,820 |
| All | 2,672 | 1,313 | 2,628 |
| All | 2,656 | 10,331 | 21,970 |

### Why the area saving cannot be used as a time estimate

The target of 1,548,532 jobs comes **after** the proposed
84.375-bit screen in the width scenario including terminal
error. On this board it counts inputs **before** that screen.
They would all have to pass for exactly this many inputs to
fill the quota. Consider even the largest lossless prefix of
length n at side 2,672. For a later survivor count X suppose
$E[X]\le n/2$ and use $\operatorname{Var} X\le vn$ with
$v=0.874092629$ from the [conditional pair calculation](gfn_family_four_depth.md).
The variance sum covers all subsequent cutoffs. With
$K=1548532$, Cantelli's inequality gives

$$
\Pr(X\ge K) \le \frac{vn}{vn+(K-n/2)^2}.
$$

The upper bounds are 0.000006107 for height order and
0.000107841 for price order, rounded up. The mean cap is
a sensitivity assumption, separate from the previously
derived lower bound on expected supply. These probabilities
concern filling from the guaranteed prefix alone. A trimmed
grid can still supply later candidates. Changing priorities,
accepting substitutions or returning for missing rows changes
the problem. The [count-based trim](gfn_family_four_prune_price.md)
prices substitutions separately. Axis powers are shared, so
even a smaller rectangle requires its own elapsed measurements.

## Reproduction

Use the [40-bit file and environment](gfn_family_four_even_census.md#replay).
The price order uses the published full primary step charges
with checkpoint credits. The SHA-256 of its zero-based ranks
in the sorted live file as little-endian 32-bit indices is
`ae1834d7bcc8e4101c18841e2f77bd9535d5763319545fd333534c5317bead8c`.

~~~sh
python -B gfn_family_four_forced.py live.bin
~~~

First count 6.25 CPU / 6.73 wall seconds. With the two exact
prefix constructions 6.92 CPU / 7.08 wall seconds, peak
556,220,416 resident bytes. One low-priority M4 thread. All
deeper screen and primality outcomes stayed sealed.
