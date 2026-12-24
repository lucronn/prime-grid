# Can reflected pixels identify cheaper prime searches?

## Protocol before the overlay calculation · December 24, 2026

The [address comparison](prime_thirteen_four_alias.md) averaged
the density on four 13-cell lines. Here a match requires two
bright cells at equal and opposite offsets. Moving one pixel
can change that count while preserving density. Work entirely
on the two disjoint, previously released reduced-power panels.
This is a retrospective test of prediction from the product
grid, where a bright pixel indicates survival through 36 bits
of screening of the large candidate.

* Rebuild every address and require every copy of the center
  to be interior. Use the first row-major address as the
  origin. Each of the four axes (horizontal, vertical and
  both diagonals) has radii 1 through 6. A pair counts if both
  cells are lit, neither represents the center and the two
  products differ. Allow a neighbor in several pairs, exactly
  as displayed in an overlay. Check against scalar coordinates.
  Freeze the ordered products and the 24 individual match bits
  before recovering either panel's prime labels.
* As in the address comparison, use reduced powers 2 and 4,
  the 16-bit direct screen, height blocks, power of two and
  center multiplicity for matching. Verify the two published
  prime digests. For a literal test prefer more matches out of
  24, taking nine tenths rounded down per stratum. Compare to
  a uniform order at identical quotas and use its priorities
  to break ties (PCG64 seed 20261224931 plus power). Use
  19,999 conditional random selections and 9,999 height-block
  resamples (seed 20261225031 plus power). Require a saving
  per prime of at least 1%, more primes than the uniform draw,
  a lower block endpoint above one and an upper tail below
  .025 in both panels to justify independent validation.
* Test a wider class even if this literal ranking fails.
  Pick any nonempty set of axes and any nonempty set of radii.
  For each of the 15 times 63 choices count the reflected
  pairs in that rectangle of the 24 bits. Give each count any
  common inclusion probability between zero and one. Require
  at least 90% of the panel in expectation. The policy may
  know every label when it chooses the probabilities. Compare
  its expected hits to matched random sampling at the same
  expected stratum sizes. Bound the best possible saving in
  tests per expected prime for each choice and count how many
  can reach 1% on each panel and on both.
* The common probabilities need not be monotone. They cannot
  vary with height or other features within count. The literal
  rule above has stratum-specific quotas and is evaluated
  separately. Give the oracle free features and charge every
  selected product one equal test. Report model limits on
  these panels only. Use one low-priority CPU thread. Keep
  later screens and confirmation samples sealed.

## Transfer check specified after the ceilings

With label access, four choices reached 1% at power 4 and
none at power 2. Take the best choice at each power, including
its fitted inclusion probabilities, to the other power.
Round the source matched expectation down by less than one
billionth per item. Keep unseen count categories, and in
ties omit the lower count first. Report actual expected
retention, hits and savings on the destination, using exact
stratum weights there. Allow retention to change. The
observable labels and the prior choice of winners make this
a diagnostic on old data. No refitting at the destination.

## Limit on every inclusion rule in a count category

For an axis and radius choice, bin the interior centers by
their match count. For bin i write $m_i$ for population,
$h_i$ for proved primes and $e_i$ for the sum of the
stratum prime rates of its members. Each distinct product
contributes once. With common inclusion probabilities $x_i$,
expected hits are $H=\sum_i x_i h_i$ and the matched
expectation is $E=\sum_i x_i e_i$. Both policies use the
same expected number of tests. Saving in tests per expected
prime is $1-E/H$. This ratio of totals differs from an
average of per-run ratios. The bins with positive hits
cover more than a tenth of the population in every case,
ensuring $H>0$.

Start with every item and set $r=E/H$. Test whether a
smaller ratio is possible by minimizing $E-rH$. Let
$y_i=10m_i(1-x_i)$ denote omissions in tenths of an item.
The removal budget is $M=\sum_i m_i$. With
$v_i=e_i-rh_i$, the minimization is equivalent to maximizing
$\sum_i y_i v_i/m_i$ with $0\le y_i\le10m_i$ and
$\sum_i y_i\le M$. Use positive $v_i/m_i$ in descending
order, with at most one partial bin. If the resulting ratio
falls, repeat at that ratio. The algorithm terminates since
only finitely many such vertices exist.

For any $\lambda\ge0$ the removal objective is bounded by

$$
 M\lambda+10\sum_i\max(0,v_i-m_i\lambda).
$$

The [replay](prime_thirteen_four_mirrors.py) checks that
this upper bound equals $10\sum_i v_i$ at the solution,
using the last included removal value per unit if the
budget binds and zero otherwise. That certifies that no
permitted policy can improve the final ratio. The arithmetic
uses rational numbers, scaling rates by a billion and
clearing the denominator of r. Bound each stratum rate
between its floor on this scale and one unit above.
All bin sums of the lower integers are below $2^{53}$.
Optimize both bounds separately. Every 1% classification
agrees and each winning mask is separated from all others.
This gives finite-sample bounds even though the same labels
were used to choose the masks. No sampling model is required
for the optimization.

## Measured results

The literal overlay lost 33 primes at power 2 and 13 at
power 4 compared with the respective seeded uniform draws.
Compared with the matched expectations, the differences
were −30.35 and +23.76. The power-2 panel had two centers
with 24 matches, the power-4 panel had none. The most
frequent count in each panel was 14.

| Power | Interior | Primes | Tests | Matched | Rule | Hits | Missed | Recall | Lift | 95% block interval | Upper p | Saving |
| ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 383,075 | 34,455 | 344,186 | 30,959.35 | Overlay | 30,929 | 3,526 | 89.77% | .999020 | .99530–1.00278 | .71595 | −.098% |
| 2 | 383,075 | 34,455 | 344,186 | 30,959.35 | Uniform | 30,962 | 3,493 | 89.86% | 1.000086 | .99651–1.00368 | .48045 | +.009% |
| 4 | 191,740 | 8,625 | 172,004 | 7,738.24 | Overlay | 7,762 | 863 | 89.99% | 1.003070 | .99752–1.00879 | .19955 | +.306% |
| 4 | 191,740 | 8,625 | 172,004 | 7,738.24 | Uniform | 7,775 | 850 | 90.14% | 1.004750 | .99807–1.01135 | .09225 | +.473% |

There were 1,123 and 1,040 strata respectively. Rounding
down puts both literal lists slightly below 90% overall.
The randomization tails assume exchangeability within strata.
The intervals use 48 height blocks. Products can share
coordinates across blocks. These diagnostics alone do not
establish transfer.

| Power | Masks reaching 1% of 945 | All 24 pairs, best saving | Best axes | Radii | Best saving across masks |
| ---: | ---: | ---: | --- | --- | ---: |
| 2 | 0 | .321982–.321985% | All four | 4, 5, 6 | .507655–.507657% |
| 4 | 4 | .484450–.484453% | Both diagonals | 2, 3, 5 | 1.155988–1.155991% |

These ranges enclose the arithmetic optima. Each mask has
access to a different set of probabilities at each power.
Even allowing that flexibility, no mask reached 1% on both.
Other image features, different coverage or individual
decisions within a bin fall outside this bound.

## Carrying the winners across

The stronger apparent saving, 1.156% at power 4, fell to
**.0474%** at power 2. This diagonal rule rejects match
counts 0, 1 and 6, and retains a fraction 25,377/27,754 at
count 2. The other winner drops counts 2 and 10 and keeps
17,419/27,344 at count 5. Both keep everything else.
The diagonal rule discards a center even when all six
selected pairs light up.

| From → to | Expected retention | Expected hits | Matched | Saving | Excess in permutation SDs |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 → 4 | 89.8504% | 7,788.60 | 7,750.49 | .4893% | 1.636 |
| 4 → 2 | 90.0384% | 31,042.49 | 31,027.76 | .0474% | .298 |

As a scale check added after transfer, hold the weights
fixed and randomly assign the h primes in each stratum
of size m. Its variance for weighted hits is
$h(m-h)\sum_j(x_j-\bar x)^2/[m(m-1)]$ for $m>1$,
zero otherwise, by sampling without replacement. Summing
over independent strata gives standard deviations 23.30
and 49.45 respectively. The two excesses are consistent
with ordinary sampling variation on this scale. These
smaller powers reuse public products from the target
family $(4z^4)^{2^{21}}+1$. The outcomes here refer to
$(4z^4)^2+1$ and $(4z^4)^4+1$ alone. Neither rule earns
a change in the large-candidate order or the cost model.

## Reproduction

Use the [public inventory](gfn_family_four_even_census.md#replay)
and [single-thread environment](prime_thirteen_four_gaps.md#price-and-replay).
The first call rebuilds the overlay. The second checks its
digest before recovering the archived prime labels.

~~~sh
nice -n 19 python -B prime_thirteen_four_mirrors.py live.bin
nice -n 19 python -B prime_thirteen_four_mirrors.py live.bin --labels
~~~

The two powers together gave ordered product and bit
digest `3b01a6e710361802d9075574fdacdc78cbabbafc69423f2a2cc0e18d47b2a573`.
The replay checked every 1,024th center by scalar offsets
plus a synthetic board with copied endpoints and a copied
center. Both reduced prime digests matched the published
lists. One low-priority M4 thread took 5.34 CPU / 5.64
elapsed seconds for the initial freeze and 28.34 / 29.59
seconds for the final labeled replay, with peak resident
sizes of 558,530,560 and 495,747,072 bytes respectively.
The final feature passes took .116 and .064 CPU seconds
after preparing the board. The two 945-mask calculations
took 2.38 and 1.08 CPU seconds. The earlier oracle and
transfer runs used another 26.25 and 30.13 CPU seconds.
