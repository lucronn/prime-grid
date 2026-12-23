# Gaussian product screens with arbitrarily unbalanced axes

## Protocol before counting · December 21, 2026

The [conjugate key test](gfn_gaussian_conjugate.md) controls
a maximum axis norm. Try removing that restriction. Allow
every integral Gaussian factor of norm up to U as an input,
including both orientations, its rational norm, and their
signed powers through eight. Give away factors of the free
primes below. Allow arbitrary re-use, products and quotients
in a formal multiplicative circuit. Require axis powers
to m or 2m up to factors with zero selected valuations.
At m permit the [sign-folded join](gfn_gaussian_conjugate.md).
No price for assignments, q-independent factorization or
the final join. This model demands literal multiplicative
identities. It excludes free precomputed high powers,
finite-field-specific relations and additive circuits.

Select Gaussian primes of norm greater than
\(\lfloor U^{1/3}\rfloor\). Every target contains at most
two selected factors with multiplicity. Project the span of
the usable product valuation vectors onto a nonsingular
set of coordinate columns. Bound dimension by growth of
minors under the circuit. Count projected supports with
zero, one and two factors. A single projected factor may
hide one additional large factor. For two distinct pivots
use the most favorable remaining neighbors separately
in each row. Include repetitions and zero projections.
Check small shells by enumerating coordinate subspaces
and hidden factors. Require a second count of the free
cofactor population at the target.

Charge the [13,246-product schedule](gfn_anchor_screen.md#matched-host-benchmark)
and compare with 10,144, and with 13,246 scaled by the
[6,409 and 5,735 affordable key limits](gfn_gaussian_clip.md#joint-price-results)
divided by 4,800. These are sensitivities in formal modular
products per passing position. Report the supply ceiling
and minimum survival fraction for 1,570,382 jobs. Test
whether even the generous scaled budget misses the quota
at survival .45 and .50. Count axes and diagonals as
useful in any upper bound. Check all four budgets for
both m and 2m. Keep distinct the assumptions on candidate
survival, operation pricing and primality.

## Follow-up after the first rank limits

The 17-products-per-dimension bound gave at most
2,561,627 raw labels at 17,686 products. This requires
61.304085% survival. Invert the bound for survival
1, .60, .50, .45, .40 and .35. Require adjacent integer
checks and nondecreasing bounds, including beyond the
explicit list of prime coordinates if necessary. Use the
conservative 17 or 18 products per dimension at m or
2m even if the determinant estimate can be refined.
Charge the entire old screening debit proportionally
to these scalar products per passing position, transferring
the other costs and the [128-bin arithmetic floors](gfn_gaussian_clip.md#joint-price-results).
Compute the reduction in seconds per product needed to
break even at both rates. This tests a pricing hypothesis.
It gives no hardware lower bound.

## Why pivot coordinates suffice

Here \(L=77137927,\ U=90999986,\ 449^3\le U<450^3\).
A Gaussian prime is large when its norm exceeds 449.
The first possible large norm is 457. Use one coordinate
for each large Gaussian prime up to units. Thus split
rational primes have two coordinates, inert primes one
of norm \(p^2\). No admissible oriented label has more
than two large factors with multiplicity. Each input
axis also has this property. Its rational norm can
have four, since it multiplies the axis by its conjugate.
For example the axis \(23^2\) already gives valuation
four at the inert Gaussian prime 23 in its rational norm.

Let d be the rational dimension of the span of the
large-prime exponent rows of the supported oriented
products. Choose d columns such that projection onto
these columns is injective on this span. No uncharged
join is needed to prove the following cost. After
projection, the unpowered **axes** span a space of
dimension d because every product row is a sum of
axis rows. Thus choose d independent powered axis
outputs on those same columns, reversing a sign for
inverted keys. Their determinant has absolute value
at least \(D^d\), where each output uses power
\(D=m\) or \(2m\) as specified for the schedule.
This follows by pulling out D per row and using the
nonzero integer determinant of the unpowered rows.

Each free input projected onto these coordinates has
one-norm at most \(4\cdot8=32\). Hence every initial
d-row minor is at most \(32^d\) in absolute value
by Hadamard. A product or quotient adds or subtracts
two rows. By multilinearity each new minor is at
most twice the previous maximum. The cost is therefore
at least \(d\log_2(D/32)\), giving 17d or 18d. It
allows arbitrary sharing, composite raw inputs, repeated
prime factors and both single and paired projections.
The quantities are exponents of formal products. The
argument does not impose independence on the actual
residues at a prime q.

## Counting the projected patterns

Write \(B(t)\) for the number of free cofactors of norm
in \([L/t,U/t]\), one per rotation. The 88 free generators
are the ramified prime above two, 42 split pairs, and
the three inert primes with norms 49, 121 and 361.
The code splits their list after twelve generators and
combines two sorted lists by interval counts for \(B(1)\).
For the other values a single list up to
\(\lfloor U/457\rfloor=199124\) suffices.

* The projected zero row can only represent the actual
  zero row, by injectivity. Allow all \(B(1)\) labels.
* A projected unit row at pivot i of norm p determines
  one actual large-factor vector. It contains either
  that factor alone or one additional nonpivot factor.
  Give it the maximum of \(B(p)\) and \(B(pq)\) over
  all other eligible coordinates of norm q, including
  the other split orientation at the same norm.
* Two projected occurrences exhaust the two-factor
  limit. The repeated row gets \(B(p^2)\). A pair of
  distinct coordinates of norms p,q gets \(B(pq)\).

Double the first two contributions within each pivot
row (the singleton and its repeated case). Add the
largest d−1 distinct-partner entries in that row,
excluding the pivot itself. Take the d highest row
totals, divide by two and round down, then add \(B(1)\).
Each actual pair would enter twice. This relaxation
lets every row choose its own most favorable partners.
It is nondecreasing with d. All classes on axes and
diagonals are allowed even though those give no eligible
pair of signs. Each eligible pair of signs needs both
oriented classes in the direct join.

There are 17,836 explicit coordinates through 199,124.
For any larger p, no other large factor is possible.
With \(b=\lfloor U/p\rfloor\) the free cofactor has
norm in \([\lceil bL/U\rceil,b]\). Maximizing the
count over all such b gives at most 53. Add d extra
rows with that singleton price. This permits a larger
tail than actually exists.

## Inventory checks

The [replay](gfn_gaussian_pivots.py) checked 1,509
independent small bases with exact integer ranks,
including 11 rank-one controls with hidden factors.
The zero term was **341,103**, with 43,513 and 304 free
classes through 199,124 and 435. An independent prime-power
recurrence gave 2,935,321 classes through \(L-1\) and
3,276,424 through U and agreed on both prefix counts.
A second row implementation used a least-factor sieve,
split exponents \(e+1\), even inert exponents and
undirected pair counts. It obtained 2,864 for the sum
of the repeat counts. The doubled top-row sums at
d=1,040, 1,775, 1,776, 2,493, 2,494 were 4,441,049,
5,598,340, 5,599,523, 6,296,691 and 6,297,510,
reproducing all five ceilings. In this annulus a hidden
second factor never strictly improved a singleton.

| Products | d at m | Signed ceiling at m | Required survival | Signed ceiling at 2m |
| ---: | ---: | ---: | ---: | ---: |
| 10,144 | 596 | 1,951,049 | 80.4891% | 1,894,703 |
| 13,246 | 779 | 2,240,521 | 70.0900% | 2,176,305 |
| 15,826 | 930 | 2,437,567 | 64.4242% | 2,374,694 |
| 17,686 | 1,040 | 2,561,627 | 61.3041% | 2,497,906 |

The most generous m schedule could fill at most 1,280,813
of the 1,570,382 jobs at .50 survival, or 1,152,732
at .45. The cost assumptions already give away every
other operation in the schedule. Allowing arbitrarily
unbalanced integral axes does not close these gaps.

## Inverse price test

Use the [earlier screen debit](gfn_quarter_band.md#cost-at-matched-probability)
of 1,953.673723792 T4-years times the required products
divided by 13,246. Transfer the two 128-bin arithmetic
floors and overheads including retries, proof and independent
verification as above. At each survival cap the table
reports the first dimension for which the relaxed
inventory can fill the quota, and the minimum reduction
in seconds per product needed to match the earlier /
slower full campaign at this proportional price.

| Survival | d | Ceilings at d−1 and d | m products | Required reduction |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 391 | 1,569,434 / 1,571,511 | 6,647 | 0 / 0 |
| .60 | 1,094 | 2,616,534 / 2,617,547 | 18,598 | 4.89% / 14.90% |
| .50 | 1,776 | 3,140,273 / 3,140,864 | 30,192 | 41.41% / 47.58% |
| .45 | 2,494 | 3,489,448 / 3,489,858 | 42,398 | 58.28% / 62.67% |
| .40 | 3,901 | 3,925,844 / 3,926,082 | 66,317 | 73.33% / 76.13% |
| .35 | 7,324 | 4,486,770 / 4,486,878 | 124,508 | 85.79% / 87.29% |

At .50 the m prices are at least 114,197.844 / 128,026.735
T4-years in this model, losses of 1.641443% / 1.682784%
(.983851× / .983451×). At .45 they are 115,998.126 /
129,827.017, losses of 3.243779% / 3.112624% (.968581× /
.969813×). At 2m the corresponding product minima are
31,968 and 44,892. No selected-inventory survival cap
has been measured here. Screening includes work other
than scalar products, so actual seconds need a matched
benchmark. The model assumes a fixed inventory with all
its keys required at a passing position. Adaptive pruning,
tests on the individual q and other failure oracles
require separate analysis.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_pivots.py
~~~

The initial and extended local runs used 1.66 M4 CPU /
1.70 wall seconds, peak RSS 71,008,256 bytes. The independent
recurrence and row checks used .51 CPU / .57 wall seconds,
peak RSS 47,759,360 bytes. No device work or prime tests
on the target candidates.
