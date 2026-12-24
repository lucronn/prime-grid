# Do the 120 surrounding cells predict a proved prime?

## Protocol fixed before the new label join · December 23, 2026

The [earlier square study](gfn_family_four_square_lines.md) selected
complete lines and measured later screen survival. The [moving-line
study](prime_thirteen_four_grid.md) had certified prime labels and used
one-dimensional neighbors. Here the outcome is primality of
\((4z^4)^n+1\) at reduced powers 2 and 4. The feature uses the 2D
fourth-power product grid. The two powers share products, original axes
and prior analyses. Treat this as exploratory and report them separately.

* Use all sorted [physical 40-bit survivors](gfn_family_four_even_census.md#replay)
  for power 2 and every eighth starting at index zero for power 4.
  Match the [earlier reduced 11-, 12- and 14-bit screening lists](gfn_family_four_yield.md)
  by SHA-256. Keep every center with a complete 13 × 13 footprint.
  Require no particular pattern through its center. Count edge losses.
* Build the [canonical grid](gfn_family_four_lines.py) at 32 and 36
  bits. Each product occupies its earliest address once. Remove the
  row, column and both diagonals through the center. Among the remaining
  120 positions let b be the 32-bit survivor count and a the 36-bit count.
  Freeze the [earlier score](gfn_family_four_square_lines.py)
  \((a-pb)/\sqrt{\max(1,b)}\) rounded to millionths, with
  \(p=4542689/5051947\). Check it by direct enumeration in sampled windows.
  The 40-bit list only defines eligibility. Keep all reduced labels,
  deeper screens and later physical cuts out of the neighbor feature.
* Within each stratum of \((\lfloor z/2^{30}\rfloor,v_2(z))\), take
  the highest-scoring half rounded down. Use a shared random priority
  for ties and a uniform control, PCG64 seed 20261223970 + 100n + d
  at reduced depth d. At depth 12 also compare a direct control that
  prioritizes survivors of depth 14, breaking ties by that same priority.
  If a stratum has too few survivors, count its shortfall and fill the
  remaining slots from the known composites to preserve the quota.
* The primary comparison is the score versus matched uniform expectation
  **within depth 14**, after direct screening. Depth 12 diagnoses the
  effect before that extra screen. Print the selections' digests for
  both powers before reconstructing labels. Verify the recovered
  positive lists against the two previously certified SHA-256 values
  used by [the moving-line replay](prime_thirteen_four_rank.py). Report
  selected primes, missed primes, recall and yield at identical quotas.
* For each panel and depth use 19,999 stratified hypergeometric draws
  and 9,999 spatial bootstrap draws, with the priority seed plus 10,000.
  Resample occupied 128 × 128 tiles anchored at the grid origin. Assign
  each prime to its center's tile with weight one if selected and
  expected weight equal to its fixed stratum quota fraction. Use the
  2.5% and 97.5% percentiles of the resampled sum ratios. This preserves
  local clusters within tiles. Neighboring tiles can still share windows
  and distant tiles share axes. The shuffle assumes exchangeable labels
  within strata. Both diagnostics are conditional on this grid.
* Advance to fresh data only if both depth-14 ratios exceed one, both
  lower interval endpoints exceed one and both upper shuffle tails are
  below .025. The depth-12 diagnostic cannot advance the rule on its own.
  The same criterion must be replicated on disjoint data before claiming
  transferable yield. Every unselected candidate stays eligible.
* Use one low-priority CPU thread. Charge grid reconstruction including
  helper processes, feature computation, selection, data preparation,
  label recovery and statistics. For a reduced-scale cost comparison
  at depth 14, price a uniform and a ranked slot at the panel's measured
  average CPU per recovered label. Add common list loading, reduced
  screens, matched-pool preparation and each selection's CPU. Charge
  the full grid rebuild and feature evaluation to ranking in each
  stand-alone comparison. Report the original data and certificate costs
  separately. Award zero target-scale savings from this retrospective.

## Measured results

After direct screening the 120-cell score selected **0.334% fewer**
proved primes than matched expectation at power 2 and **0.546% more**
at power 4. Both tile intervals include a ratio of one. Both upper
shuffle tails exceed .025. Retire this ranking for the current campaign.

| Power | Depth | Interior centers | Strata | Slots | Uniform mean | Uniform draw | Square | Direct |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | **14** | 1,164,467 | 335 | 582,146 | 45,748.78 | 45,686 | 45,596 | Already screened |
| 4 | **14** | 218,851 | 331 | 109,344 | 4,314.45 | 4,227 | 4,338 | Already screened |
| 2 | 12 | 1,356,151 | 336 | 677,990 | 45,749.76 | 45,667 | 45,592 | 53,231 |
| 4 | 12 | 256,202 | 331 | 128,016 | 4,314.69 | 4,315 | 4,329 | 5,044 |

The last four columns count proved primes. Direct screening filled
every depth-12 quota with 14-bit survivors. It yielded 16.35% and
16.90% more proved primes per slot than matched uniform expectation.
Those percentages apply to this reduced screen transition. After
direct screening, the power-4 uniform draw fell 87.45 primes below
its expectation. Comparing the square to that draw alone would
overstate the evidence for enrichment.

| Power | Depth | Square misses | Recall | Prime fraction | Square / mean | 95% tile interval | Upper p |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | **14** | 45,915 | 49.826% | 7.832% | 0.996660 | 0.987745–1.005685 | .85265 |
| 4 | **14** | 4,297 | 50.237% | 3.967% | 1.005459 | 0.983251–1.027623 | .30690 |
| 2 | 12 | 45,919 | 49.821% | 6.725% | 0.996552 | 0.987469–1.005651 | .85825 |
| 4 | 12 | 4,306 | 50.133% | 3.382% | 1.003316 | 0.980900–1.025778 | .37915 |

All four comparisons covered 441 spatial tiles. A complete window
excluded 14,071 and 2,528 centers at depth 12 and 12,069 and 2,139
at depth 14. These edge losses included 959 of 92,470 and 78 of
8,713 certified primes respectively. The table counts misses only
among the 91,511 and 8,635 interior primes. The two depths in each
panel recovered identical interior prime lists. Power 4 reused a
systematic subsample of the power-2 inputs. The uniform comparison
conditions on the preselected product grid and earlier screens.
The observed changes provide no basis for revising the projected
100-million-digit search cost.

## Cost

The [replay](prime_thirteen_four_offline.py) used 37.28 CPU seconds
(37.02 user and 0.26 system), 37.74 seconds elapsed and 614,088,704
bytes peak resident memory on one low-priority Apple M4 thread.
The board rebuild used 3.015 CPU seconds including its helper programs.
Loading and verifying the input used 0.014 CPU seconds. The four
statistical comparisons used 1.820 CPU seconds in total. The full
run includes both panels, both depths, all controls and label recovery.
The small synthetic check used a further 1.01 CPU seconds. GPU usage
and cloud spend were zero.

| CPU seconds | Power 2 | Power 4 |
| --- | ---: | ---: |
| Reduced screens, address lookup and edge handling | 0.715 | 0.093 |
| Neighbor feature and direct window checks | 0.803 | 0.260 |
| Depth-14 strata and shared random priority | 0.078 | 0.014 |
| Depth-14 uniform selection | 0.00057 | 0.00017 |
| Depth-14 square selection | 0.0444 | 0.0068 |
| All depth-14 labels including edges | 15.915 | 13.301 |

For the stand-alone depth-14 price, multiply recovery time by slots
divided by all 1,176,536 or 220,990 depth-14 rows. Add list loading,
screening, address lookup, strata, priority and selection. Charge the
whole board and feature pass to the square, even though the experiment
reused its board across powers and scored all depth-12 centers. Divide
by the observed primes from the corresponding selection. This models
the cost to recover existing labels with each rule. Actual runtimes for
separately proving each selected set could differ.

| Power | Uniform ms / prime | Square ms / prime | Speedup | Extra time |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 0.1900 | 0.2751 | 0.691× | 44.8% |
| 4 | 1.5855 | 2.3014 | 0.689× | 45.2% |

Even with the board already cached, this model adds 10.0% and 1.3%
per recovered prime. The [original census](gfn_family_four_even_census.md#replay)
and its independent replay previously took 6.98 and 7.01 CPU seconds.
The [original reduced panels and independent certificates](gfn_family_four_yield.md#divisibility-and-certificates)
previously took 36.79 and 39.50 CPU seconds. These are shared historical
costs. The replay recovered the known prime lists by the base-3 Euler
condition and required an exact match to each earlier certified digest.

## Reproduction

Build the [archived 40-bit survivor file](gfn_family_four_even_census.md#replay).
From the project directory use the pinned [run13 environment](prime_thirteen_survival.md#reproduction).

~~~sh
run13 prime_thirteen_four_offline.py live.bin --labels
~~~

Omitting `--labels` stops after freezing both powers. Before the label
join the original run printed the hash of every sorted selection. The
four square-selection hashes are pinned in the script for replay.
The protocol ends after the paragraph on retrospective savings, with
one trailing newline. Its SHA-256 before adding these results was
`70e1fbef48f85e6b9e9295b0e344681e5dbe4e61155157c5d22925d5b44097fd`.
The synthetic check varied the four center lines on an otherwise
full 13 × 13 grid, left the score identical and then verified that a
single off-line change lowered it. Synthetic quotas and top-half
membership agreed with direct sorting on 120 rows.

## Second replay

The publication run used the independently constructed 40-bit file. All four square selection hashes, both certified positive lists and both negative decisions matched. Recovery cost rose by 43.4% and 38.8% per prime with grid rebuilding in this run. The two panels took 37.23 CPU / 37.42 wall seconds together. This repeats the same selection and labels. A new data set would be necessary to test transfer.
