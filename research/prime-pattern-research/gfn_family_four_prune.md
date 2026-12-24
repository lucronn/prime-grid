# Trimming the fourth-power grid while retaining distinct survivors

## Protocol before selection · December 23, 2026

Use only the [original axes](gfn_family_four_even.md) and
[sorted public 40-bit survivors](gfn_family_four_even_census.md).
All presentations of a product count as one survivor. Starting
with the full 2,675 by 2,675 grid, remove one left key and
then one right key per round. Minimize the number of survivors
lost on that deletion. Break ties by deleting the numerically
largest key. Stop before the count would fall below 3,640,000.
Take the smallest equal side divisible by 16 reached within
this budget. Keep ascending numerical order on both axes.
Select without sampled sign exposures or deeper results.

* Verify greedy deletions by fresh enumeration on small grids
  and the surviving mask by sorting the full trimmed product
  list independently. Compare at the chosen dimensions with
  deleting high values and with keeping each original product
  only at its first row-major address. Also optimize deletions
  on that single-address representation as a control.
* Count prime seeds on the trimmed axes, the original axes
  and each of the four additional [disjoint grids](gfn_family_four_square_lines.md).
  Use one low-priority thread and the existing offline packages.
  The aim is to reduce screening work at the required inventory.
  Survivor counts alone confer no discovery or runtime credit.

## Result

The [pruning replay](gfn_family_four_prune.py) retained
**3,672,287** distinct 40-bit survivors on **2,448 keys per
axis**. This exceeds the inventory threshold by 32,287.
Deleting the largest values on both sides would leave only
3,482,777, short by 157,223. A 40-bit survivor is an unresolved
candidate for $(4z^4)^{2^{21}}+1$, with $z=xy$.

| Quantity | Original | Trimmed | Relative change |
| --- | ---: | ---: | ---: |
| Keys on both sides | 5,350 | 4,896 | −8.4860% |
| Addresses | 7,155,625 | 5,992,704 | −16.2518% |
| Distinct 40-bit survivors | 4,093,353 | 3,672,287 | −10.2866% |
| Distinct survivors per address | .572047 | .612793 | +7.1229% |
| Distinct survivors per key | 765.11 | 750.06 | −1.9676% |

Product density rises while inventory per key falls. A saving
depends on having sufficient stock for the same delivery odds
after deeper screening. The [shared screen](gfn_family_four_roots.md)
builds the powered keys for the two lists and joins them. It
already avoids a separate power calculation per address. The
number of saved addresses cannot serve as a runtime estimate.

### Exact deletion losses

Assign an address $h=2675i+j$ to each occurrence of a live
product. Keep its original rank in the sorted census. For rank
$r$ maintain the number $c_r$ of active occurrences and the
bitwise XOR $u_r$ of their addresses. Each key's cost is the
number of live products with only one active occurrence on
that key. This is exactly the number of distinct products lost
when deleting the key. On a fixed row multiplication by its
positive factor is injective on columns, and likewise on any
column. Thus deleting one key can remove at most one occurrence
of a particular product.

For each live occurrence on the deleted key, decrease $c_r$
by one and XOR its address out of $u_r$. A transition to zero
subtracts one from the surviving opposite key's cost. A
transition to one leaves the sole surviving address in $u_r$.
Increase both of its keys' costs by one. Other multiplicities
have no effect. These updates maintain the exact costs by
induction. At each step choose the last minimizer in ascending
key order. Every deletion removes a subset of the active
addresses. Hence coverage cannot increase and a failed floor
rules out every subsequent width on this path. Other paths
may give different coverage.

After assigning the ranks, each address requires at most one
removal update. Linear scans for each minimum use quadratic
total work in the side, as does the initial count. The rank
table, counts and XORs take space proportional to the area
plus the number of survivors.

| Common side | Distinct retained |
| ---: | ---: |
| 2,672 | 4,090,731 |
| 2,624 | 4,022,423 |
| 2,560 | 3,907,113 |
| 2,496 | 3,776,577 |
| 2,480 | 3,742,314 |
| 2,464 | 3,707,552 |
| 2,448 | 3,672,287 |

The first rejected deletion was original left index 1,001
(zero-based). It left 3,639,901. The next aligned width,
2,432, therefore fails on this path.

### Why retain alternative addresses?

Use each product's first row-major location on the original
grid as a control. At equal width the following counts
distinguish the cost of assigning a product permanently to a
single location from the cost of choosing the axes that way.

| Selection at 2,448 | Original first address retained | Any active address retained |
| --- | ---: | ---: |
| Optimize using only first addresses | 3,598,987 | 3,643,214 |
| Optimize using all addresses | 3,544,713 | 3,672,287 |

The selected axes recover 127,574 products whose first address
was removed. The advantage after restoring alternatives to
both selections is 29,073 distinct survivors. Both policies
use the same alternating order and high-value tie break.

### Prime seeds

Count distinct prime factors of axis values, including two.
The additional grids use successive rank groups in the
[disjoint study](gfn_family_four_square_lines.md#fixed-pooled-test-before-further-screening).
The counts refer to the construction of their full key lists.

| Grid | Left | Right | Union | Largest prime |
| --- | ---: | ---: | ---: | ---: |
| 1, original | 77 | 82 | 82 | 431 |
| 1, trimmed | 77 | 82 | 82 | 431 |
| 2 | 192 | 215 | 215 | 1,321 |
| 3 | 373 | 438 | 482 | 3,947 |
| 4 | 751 | 1,132 | 1,255 | 13,903 |
| 5 | 1,953 | 2,451 | 3,236 | 58,067 |

Every trimmed seed set is a subset of the corresponding
original set. The equal cardinalities therefore certify
equality of those sets. The extra grids with higher product
density require more starting primes under this construction.
Their higher measured survivor counts do not give them the
original startup or power costs.

### Verification and reproduction

The replay compared every greedy decision on 128 small
rectangles with direct enumeration of every remaining choice,
including ties and the final empty rectangle. All 2,432
deletions matched. It separately sorted all 5,992,704 selected
products and searched for every original census member in
that sorted list. The resulting mask matched rank by rank.

Use `choose(live)` to obtain the two ascending dictionaries of
keys and their prime factors, followed by a Boolean mask aligned
to the original sorted `live` array. For the selected grid,
the following SHA-256 digests encode first the concatenated
left and right key lists and then the sorted retained z list.
Each integer uses eight little-endian bytes.

~~~text
3e29285b0624659c3a23e9a6191df4e533f3bd9e79e3be15039fba329f0e2bf7
2f7c81632ffd54051fbbb9b012f84cb2c98f7c029e6aa114b035261a17ab0531
~~~

Use the [40-bit census](gfn_family_four_even_census.md#replay)
to build `live.bin`. The full run including controls used
2.97 CPU / 3.14 elapsed seconds and 507,887,616 peak resident
bytes on one low-priority M4 thread. No device computation,
sign samples or new screening results entered this selection.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --python 3.12 python -B -u gfn_family_four_prune.py live.bin
~~~
