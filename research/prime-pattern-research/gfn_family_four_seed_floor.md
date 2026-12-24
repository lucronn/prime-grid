# How many seed powers can the current prime grid lose?

## Protocol before counting · December 23, 2026

Use the full [40-bit survivor census](gfn_family_four_even_census.md)
and the [existing row cutoff](gfn_family_four_prune.md) of
3,640,000 distinct products. The grid has 2,675 keys on each
axis. Compare deletion on the left only, right only and both
axes. Try every installed [inverse group](gfn_family_four_roots.md)
on the left and on both sides. Also allow arbitrary regrouping
of at most six odd primes per inverse start. Use no new
exposure ranks, terminal outcomes, device time or cloud jobs.

* For each seed, count products that would lose **all**
  presentations after its removal. Prove an upper bound on
  simultaneous removals by allocating disjoint losses to the
  seeds. Construct lower bounds using the cheapest singleton
  losses and recount unions with alternate presentations.
  Check witnesses directly by multiplication and compare
  against exhaustive small cases. Require the same supply
  before crediting any removal.
* Ask whether any such subset can use two 32-lane seed warps
  instead of three. Report the separate effect on scalar
  squares and recovery. A lane or operation count alone earns
  no reduction in measured time. Compare with deleting
  individual keys at the same cutoff.
* With the two published populations and pooled proposals,
  price an optimistic endpoint at each of 49 screen depths.
  First make timed late work free, then remove its batch fees
  too. Retain the full costs for the primary tests, verification,
  recovery, early work and planning. Compare to the best
  [combined CPU transfer scenario](gfn_family_four_prune_price.md)
  for each yield. Find the change in full-test arithmetic that
  would be sufficient to match these limits on the same tariff.
  Use the frozen probabilities and include both 1 and .99 yield.

Reject a warp saving if the minimum possible lane count
already exceeds 64. If the campaign limit is small, favor
reducing arithmetic in every full test over another screen
implementation. Use a single low-priority M4 thread.

### Wider price check before repricing

The seed test retained enough candidates with seven common
omissions. To avoid extrapolating from just two populations,
also relax the problem for **every** subset of the original
grid under the existing model. At each allowed depth give
every job the shortest height, ignore packing and shortages,
and let it use the cheapest distinct original price classes
even if their candidates would have failed later screening.
Remove all late charges and the sorting day. Keep the common
yield law, incident bound, terminal sign correction, per-class
charges, retries and final proof provision. Require this relaxation
to be cheaper than each fixed menu at each depth. Check the
optimistic quotas and bills independently. For the arithmetic
comparison, keep the combined plan and its quota fixed. Check
the class order, loss provision and rounding at the new price.

## Exact result for this grid

The [inventory replay](gfn_family_four_seed_floor.py) found an
overlap that changes the decision. Dropping the ten cheapest
right-side primes separately would leave 3,638,082 survivors,
1,918 short. Keep 421 and drop 347 instead. With the other nine
omissions fixed, four right keys containing 347 are already
gone (745703, 747785, 755419 and 760277), compared with one
for 421 (743065). Counting every alternate address, dropping
347 costs 43,601 additional products against 46,297 for 421.
That recovers **2,696 distinct candidates**, clearing the cutoff
by 778. This is a saving in inventory used to generate powers.
The data establish survival only to the 40-bit screen.

The exact limits below allow unequal axes and retain every
alternative presentation of a product. Each row has a separate
witness. The two one-sided optima cannot be combined.

| What counts as one omission | Most omissions | Minimum left in that count | Keys left × right in witness | Distinct survivors |
| --- | ---: | ---: | ---: | ---: |
| Left prime | 10 | 67 | 2,373 × 2,675 | 3,650,222 |
| Right prime | 10 | 72 | 2,675 × 2,367 | 3,640,778 |
| One prime on one specified side | 11 | 148 | 2,606 × 2,431 | 3,642,288 |
| One prime everywhere it occurs | 7 | 75 | 2,635 × 2,474 | 3,685,369 |

Of the 13 existing groups only the last quartet
$\{379,383,389,397\}$ fits. Removing it on the left alone
leaves 3,941,270 and removing it everywhere leaves 3,731,440.
The best of the other groups leaves 3,461,260 even with its
right powers retained. The best seven-prime deletion removes
$\{379,397,401,409,419,421,431\}$. It uses 5,109 terminal
keys against 4,896 for the [existing trim](gfn_family_four_prune_group.md),
which keeps 3,672,287 survivors. The two changes compete
for the same stock.

### Proof of the maxima

The grid constructs $P=(4z^4)^{2^{21}}+1$ for $z=xy$.
For any specified omissions, keeping every permitted key
maximizes the surviving stock. This lets the counting proof
apply to arbitrary subgrids of these axes. The loss budget is
$4,093,353-3,640,000=453,353$.

Write $A_i$ for the products necessarily lost when label i
alone is removed. For a labeled prime $(s,p)$ count all
addresses with a multiple of p on side s and compare with
each product's total multiplicity. Equality defines $A_i$.
For deletion on both sides, $A_p$ consists of exactly those
products divisible by p. For a set S of deletions, the union
of the $A_i$ is a lower bound on the losses. For common
deletions it is exact. On one side two different deletions can
jointly destroy all addresses even when each would leave one.

1. In order of increasing singleton loss, allocate each label
   still-unallocated members of $A_i$, taking the lowest product
   ranks first. Stop at 52,397 charges on the left or 48,625
   on the right per label. The eleven smallest disjoint charges
   sum to 485,614 and 491,764 respectively. Both exceed budget.
2. For the other two counts, discard every label already
   exceeding budget alone. Sort the rest by increasing
   $|A_i|$, breaking ties by label. For k omissions, charge
   products to the first omitted label covering them. Label i
   must pay at least $|A_i|$ less its largest $k-1$
   intersections with **earlier** labels, floored at zero.
   Even the k smallest such charges sum to 463,770 at k = 12
   for the two sides together, and 498,112 at k = 8 for
   common removals.
3. To enumerate the still-possible sets, fix the highest
   remaining index first. Deduct its incremental lower charge
   and subtract its intersections from the remaining counts.
   For each branch, bound the unchosen suffix in ascending
   order as above, using only the number still needed.
   This charges a disjoint part of each set. A product already
   lost cannot be charged again. At seven common deletions,
   856 branch visits leave 75 choices. All 75 pass the exact
   count. The best keeps 3,685,369.
4. These sevens already remove nine or ten side labels.
   Charge the exact union, then test each further label's
   necessary losses outside it. With ten gone no extra fits.
   With nine gone, 165 pairs of individually affordable extras
   need checking across all the sevens. Every pair exceeds
   budget by at least 32,272 products. Hence any grid using
   only 75 distinct primes must keep at least 149 side labels.

The four witnesses were checked by multiplying and sorting
the retained keys independently of the address table. Two
small grids exhaust all 126 nonempty selections of side
labels, including the branch bound and direct set comparisons.

### Why 89 parallel powers is the minimum

Count one initial power per distinct prime and a separate
inverse of two. Two is required on each side since omitting it
costs 2,044,000 or 1,997,493 products. In this recipe a group
of at most six shared odd primes uses one additional inverse
start. For an inverse-only prime without a positive power, an
inverse group containing it cannot yield another prime's pure
inverse by products alone. Its negative exponent cannot be
canceled. Such a prime still costs at least one start. Giving
it a positive power can only add shared demands.

For U distinct primes and S side labels, $S-U$ primes are
shared. The number of starts is therefore at least

$$U+1+\left\lceil (S-U-1)/6\right\rceil.
$$

This is nondecreasing in U at fixed S. At U = 75 use
$S\ge149$. At $U\ge76$ use $S\ge148$. Both give at least
**89**. This bound concerns the specified prime powers,
multiplicative recovery and group size. Other arithmetic
representations have different costs.

After the best seven deletions both sides use the same
75 primes. Distribute the 74 odd primes in increasing order
cyclically into 13 groups. Nine have six members and four
have five. The group products range from 42,391,362,241 to
11,846,084,113,321. Six times the maximum fits in 64 bits.
With m the minimum, $1/4+2/m+2^{55}/m^2<.251$, satisfying
the [initial square bound](gfn_family_four_roots.md). The
replay checks all 13,106 table entries and 86 unit starts.

This achieves $75+1+13=89$ starts and $75(20)+17+13(23)=1,816$
scalar squares against 1,956. The first two warps each take
20 rounds and the third takes 23, as before. Any set of at least 75 distinct starts
already requires three warps when grouped this way.

### Recovery scheduling without deleting a candidate

A separate calculation saves one scheduled 32-lane batch in
the original three-layer recovery. For six primes A through F
and $Z=1/(ABCDEF)$, compute $AB,AC,BC,DE,DF,EF,ZA,ZD$ in
the first layer. Then form $L=(ZA)(BC)$ and $R=(ZD)(EF)$.
The six inverses are $R(BC),R(AC),R(AB),L(EF),L(DF),L(DE)$.
This moves four products to the first layer. For five primes
start with $AB,CD,EZ$, multiply the three pairs of these
terms, then multiply each result by the required final
single factor. Exact rational labels verified each output.

| Plan | Products by layer | Products | 32-lane batches |
| --- | --- | ---: | ---: |
| Original | 50, 74, 76 | 200 | 8 |
| Original with three rearranged sextets | 62, 62, 76 | 200 | 7 |
| Seven omitted with one rearranged sextet | 52, 62, 74 | 188 | 7 |

These are counts for the three synchronized layers in the
[grouped implementation](gfn_family_four_roots.cuh). A
separate overlapped schedule can have different costs.
The counts give no device time or occupancy measurement.

## Campaign limits across all 49 depths

The [price replay](gfn_family_four_screen_limit.py) reconstructs
both pooled inventories. The reference for **incremental**
savings here is the grouped, trimmed plan using its synthetic
CPU time ratio $1,744,926/2,385,003$ as a hypothetical transfer
to timed late GPU work. At nominal yield this is 1,540,626 tests
at 84.8125 bits and 91,668.142876 conditional T4-years. At
.99 yield it is 1,556,197 tests and 92,578.064593 years.
Both use the delivery target .500089126765061.

| Optimistic change | Nominal tests | T4-years | Saved | .99 tests | .99 T4-years | Saved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full grid, free timed work | 1,537,093 | 90,003.741498 | 1.816% | 1,552,629 | 90,911.223836 | 1.800% |
| Trim, free timed work | 1,537,220 | 90,021.204012 | 1.797% | 1,552,756 | 90,929.068731 | 1.781% |
| Full, free late work and setup | 1,537,093 | 89,889.306320 | 1.941% | 1,552,629 | 90,796.788658 | 1.924% |
| Trim, free late work and setup | 1,537,220 | 89,906.768834 | 1.921% | 1,552,756 | 90,814.633554 | 1.905% |
| Relaxation for any original subset | 1,534,760 | 89,700.764107 | 2.146% | 1,550,263 | 90,605.310266 | 2.131% |

Every minimum above occurs at 85 bits. For the two fixed
menus, drop the timed charge first. The remaining late batch
fee is 114.435178 years at 85 bits. Remove it for the next
comparison. Each bill retains the original early work, primary
tests, retries, setup outside the late stage, independent
verification and proof.

### Extending the bound to all subsets under this model

For a cutoff with effective bits b, let r be the relative
yield times $(1-\mathrm{ppm}/10^6)$ for the prescribed-sign
correction. Setting $p=1.7810724179901979\,br/332193014$
gives every test the shortest height. With fixed debit D
and the [first incident term](gfn_family_join_height.md) f,
a necessary quota in this model is

$$
n=\left\lceil
\frac{\log(1-(.500089126765061+D)/(1-f))}{\log(1-p)}
\right\rceil.$$

The replay verifies both adjacent integers. Grant this quota
the cheapest n distinct jobs at the original 337 shallow class
charges, as if even later exclusions could be waived for supply.
No subset has more than that many cheap slots in a price
prefix. All primary prices are positive and retry grants are
nondecreasing. Waive sorting, packing and shortage penalties as
well as late screening. Combining the best possible scoring
height with the cheapest shallow slots can only lower this
funded bill. The replay checks the inequality at each cutoff
and recomputes the price in Decimal.

This limits the gain available by changing the selection and
late screen **within the 49 cutoffs, price classes, debit,
incident model and terminal yield law used here**. The price
floor is optimistic. A new predictive signal changing the
conditional prime probability, a different family, cheaper
arithmetic or an extension beyond 85 bits needs another test.
The seven-prime subset was never scored on the two proposal
streams and uses no additional exposure debit.

### Scale of an arithmetic change

At nominal yield the primary arithmetic accounts for
86,173.753170 years and the raw retry portion costs 587.237248
years. Together they account for **94.646829%** of the
hypothetical combined bill. A 1% cut in their time saves
867.609904 years at fixed depth and quota. The following
common reductions cover each comparison, rounded upward to
one part per million.

| Saving to match | Nominal | .99 yield |
| --- | ---: | ---: |
| Previous grouping plus trim gain | .5041% | .5041% |
| Free timed late work | 1.9184% | 1.9020% |
| Free late work including setup | 2.0503% | 2.0326% |
| Optimistic subset relaxation | 2.2676% | 2.2510% |

A **2.27%** primary and raw retry time reduction would bring
the nominal bill to 89,698.668393 years, saving 1,969.474482
years (2.148483%) and slightly beating the relaxed bound.
The .99 case would be 90,588.656134 years. These are
sufficient changes at the selected depth. The integer
crossing calculation holds all other fees constant, rounds
the primary total up to a whole second and includes raw
retry arithmetic at the new rate. It checks the charge,
class order and 22-job allowance at both sides of each
crossing and at the reported sufficient rates, including
rates outside the earlier range.

### What the 13-cell pattern would have to predict

The [three disjoint grids](gfn_family_four_square_lines.md)
left 19,101 of 21,130 selected centers at the shallow endpoint.
The relative improvement over matched screening was .339%
with 95% block interval −.021% to +.700%. The endpoint records
whether a small divisor was found. It gives no measured
advantage on terminal prime yield.

For scale, assume independent trials with a common baseline
prime probability p and let $h=-\log(1-p)$. Suppose all
19,101 positions were available after deep screening and
could replace an equal number of ordinary trials for free.
To save d more ordinary tests at the same gross probability,
the average h of those positions must increase by the factor
$1+d/19101$, since log failure probabilities add. Saving
7,880 tests requires 1.413 times the ordinary value. Saving
1% of 1,540,626 tests (15,407 tests) requires **1.807 times**
that value. This illustration gives the pattern every slot,
ignores incidents, and concerns only the existing three-grid
selection. It supplies no campaign credit.

## Replay

Use the [three archived inputs](gfn_family_four_even_census.md#replay)
and the [offline environment](gfn_family_four_prune_group.md#reproduction).
The first command uses the same imports as the grouped replay.
Assertions are required.

~~~sh
nice -n 19 python -B gfn_family_four_seed_floor.py live.bin
nice -n 19 python -B gfn_family_four_screen_limit.py live.bin ranks.bin check-ranks.bin
~~~

One low-priority M4 thread used 8.42 CPU / 8.72 elapsed seconds
and 567,214,080 peak resident bytes on the seed test. The price
run used 17.95 CPU / 18.10 elapsed seconds and 448,692,224
peak resident bytes. Development runs and repeats are extra.
No GPU or cloud time. The existing sign and field GRH assumptions,
conditional exposure model, terminal yield, incident rates
and device prices still govern the estimates. Keep 93,490.705158
conditional T4-years as the project reference.
