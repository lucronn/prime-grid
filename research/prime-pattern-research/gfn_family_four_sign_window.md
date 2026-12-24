# Do 13 aligned survivors predict the next screen?

## Protocol · December 23, 2026

Use the [independently counted](gfn_family_four_sign_recount.py)
quadratic grid with both signs and weights through two.
Freeze all features at the 36-bit cutoff. Predict each of
two new survival windows, from 36 to 37 and from 37 to 38
bits. Use survivors entering each window for its denominator.
Do not look past 38. These labels record survival of specific
small-prime checks. Eventual primality is unresolved.

* Along each primitive direction $(a,b)$ order rows by
  their common scalar s, using step 1 for even a and
  step 2 for odd a. At one sign, a 13-cell line has a
  live center and all six neighbors on each side live.
  Restrict this comparison to centers with 12 available
  positions on both sides. As a control require the
  same 12 hits at distances 7 through 12 on each side.
  Compare each rule to all eligible centers. Verify line
  membership independently on a subset.
* On the full population examine a surviving opposite
  sign, both orientations of the norm, primitive parity,
  the candidate sign, the first independent weight and
  the first coupled weight, including absence. Record
  both-sign retention among pairs intact entering each
  window and compare with the product of the two marginal
  rates in that cohort. Contrast total retention with
  the crude depth ratio used in the inventory model.
* Predeclare a minimum 1% relative lift over the relevant
  population in **both** windows for follow-up. For the
  individual masks require 10,000 or more picks each time.
  These are complete censuses on related entries, so use
  descriptive comparisons. Do not remove candidates by
  prediction. Test the whole grid against the original
  36-bit counts and a direct quadratic norm on samples
  at every later progression prime.
* Give a hypothetical ranking access to the answer within
  each window. Form cells from the full-population features
  above and the exact number of live immediate neighbors
  among the 12, with a separate boundary category for
  centers outside the line comparison. Add the control
  line flag. Allow fractional picks uniform inside each
  cell. Bound the best possible expected survival lift
  for the top half, using the pooled rate as baseline.
  Verify the bound with a second calculation. This
  in-sample ceiling applies only to this feature set.
* Use a single low-priority CPU thread offline. Retain
  no large data files. Reproduce the checks from formulas.

## Results

The [replay](gfn_family_four_sign_window.py) eliminated
**254,206** of 5,026,918 signed candidates by direct
screening, leaving **4,772,712** through 38 bits.
There were 153 new progression primes up to 37 bits
and another 308 up to 38. The two windows retained
97.45345% and 97.42406%. No frozen mask gained 1%
in either window. Even a choice made with knowledge of
the outcomes, restricted to these cells and half the
population, gained at most .17060% and .16632%.

For the 13-cell line, 35,678 of 37,593 centers survived
both windows (94.9060%). The matching population had
2,126,244 survivors among 2,239,228 centers (94.9543%).
The relative difference was **−.05094%**. This is a test
of alignment along the new quadratic grid. The earlier
[ordinary prime line](gfn_family_four_lines.md) and these
runs have different coordinates and outcomes.

| Frozen selection | Enter 37 | Pass 37 | Lift % | Pass 38 | Lift % at 38 |
| --- | ---: | ---: | ---: | ---: | ---: |
| All | 5,026,918 | 4,898,905 | 0 | 4,772,712 | 0 |
| Interior | 2,239,228 | 2,182,395 | 0 | 2,126,244 | 0 |
| Full 13 | 37,593 | 36,606 | −.08970 | 35,678 | +.03880 |
| Distant control | 37,508 | 36,528 | −.07666 | 35,590 | +.00515 |
| Negative norm | 2,511,465 | 2,447,590 | +.00330 | 2,384,773 | +.00971 |
| Positive norm | 2,515,453 | 2,451,315 | −.00329 | 2,387,939 | −.00969 |
| Odd a | 2,081,539 | 2,028,142 | −.01920 | 1,975,514 | −.01945 |
| Even a | 2,945,379 | 2,870,763 | +.01357 | 2,797,198 | +.01374 |
| Minus sign | 2,512,846 | 2,448,839 | −.00066 | 2,385,883 | +.00523 |
| Plus sign | 2,514,072 | 2,450,066 | +.00066 | 2,386,829 | −.00522 |
| Alone at 36 | 1,475,592 | 1,437,874 | −.00983 | 1,400,893 | +.00413 |
| Opposite at 36 | 3,551,326 | 3,461,031 | +.00408 | 3,371,819 | −.00171 |
| First independent 0 | 1,368,070 | 1,333,251 | +.00147 | 1,298,928 | +.00160 |
| First independent 1 | 1,829,363 | 1,782,992 | +.01204 | 1,737,056 | −.00041 |
| First independent 2 | 1,829,485 | 1,782,662 | −.01314 | 1,736,728 | −.00079 |
| First coupled 0 | 399,801 | 389,507 | −.02897 | 379,542 | +.01805 |
| First coupled 1 | 747,978 | 729,151 | +.03027 | 710,408 | +.00556 |
| First coupled 2 | 746,297 | 727,088 | −.02807 | 708,596 | +.03351 |
| Outside coupled | 3,132,842 | 3,053,159 | +.00316 | 2,974,166 | −.01161 |

Lift is the group's fraction passing that window divided by
its reference fraction, minus one. Full and distant lines
use the interior reference. The other features use all
entrants. Every 37-bit pass enters the 38-bit window,
with original features. The direct check recomputed
the signed quadratic norm on 79 fixed geometries at each
prime. All 72,838 cumulative within-window sign comparisons
agreed. A separate indexing check verified both masks on
4,093 positions including boundaries.

## How far could any combination of the features go?

For each nonempty cell j let $n_j$ enter and $h_j$ pass.
Choose the fraction $x_j\in[0,1]$ of the cell uniformly.
Fill $B=\lfloor\sum n_j/2\rfloor$ slots by decreasing
$h_j/n_j$. With r equal to the last chosen ratio, any
such rule satisfies

$$
\sum x_j h_j \le Br+\sum_j\max(0,h_j-rn_j).
$$

The two sides agreed in exact rational arithmetic for
the chosen rule. This upper bound grants an oracle the
actual hit rates. A new feature or a different quota
would require a different calculation.

| Window | Cells | Picks | Maximum expected passes | Lift over uniform |
| --- | ---: | ---: | ---: | ---: |
| 36 to 37 | 2,637 | 2,513,459 | 2,453,631.1687 | .170596% |
| 37 to 38 | 2,634 | 2,449,452 | 2,390,324.5003 | .166320% |

## Retention and price

| Window | Pairs entering | Pairs left | Fraction | Product of marginals |
| --- | ---: | ---: | ---: | ---: |
| 36 to 37 | 1,775,663 | 1,686,506 | .94978946 | .94979504 |
| 37 to 38 | 1,686,506 | 1,600,704 | .94912440 | .94913536 |

These are all two-sign survivors within the independent
guard. Each marginal uses that row's entering pairs.
Joint survival here closely follows the product for two
short steps. This gives little support for crediting
guaranteed joint retention in [coupled pricing](gfn_family_four_sign_host.md).

The observed two-step retention was .94943104 against
$36/38=.94736842$. The [86-bit scenario](gfn_family_four_sign_units.md)
now requires 31.905% of the remaining population to
supply 1,522,712 jobs. A further factor $38/86$ gives
2,108,872 projected entries. Forty-eight more bits of
screening, survival, actual prime density, device cost
and verification would all affect that scenario. This
experiment provides no direct measurement of prime yield.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_window.py
~~~

One low-priority M4 thread used 28.61 CPU / 29.18 wall
seconds, with 290,832,384 bytes peak resident memory.

The publication replay reproduced every count, lift and
fractional bound in 26.82 CPU / 26.89 wall seconds. The
two independent 36-bit inventories also repeated all
six cumulative rows, including heights.
