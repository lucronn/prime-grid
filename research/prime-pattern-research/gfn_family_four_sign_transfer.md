# Does a 13-cell line predict survival as its neighbors disappear?

## Protocol · December 23, 2026

This is a retrospective transfer test on the
[known grid](gfn_family_four_sign_window.md). Previously the features
were frozen at depth 36. Here update the grid after each window and
include whether a line just lost neighbors. Learn from the 36 to 37
transition on one half of the directions. Rank 37-bit survivors in
the other half before scoring them at 38. Swap halves once. The
aggregate window counts have been published. Outcomes beyond 38
and actual primality labels stay closed.

* Use the squarefree part of $|a^2-2b^2|$ to assign whole groups to
  64 reproducible blocks, with 32 per half. All scales of a direction,
  both signs and all representations of one height stay together since
  $H=s^2|a^2-2b^2|$. Rebuild the previous window at 35 to start.
* At each live center count the 12 live neighbors at distances 1–6 on
  the same row and sign. Flag any loss among them since the previous
  bit. Flag a complete ring at distances 7–12. Require room for both
  rings or assign a boundary cell. Include the opposite sign's status
  (already absent, just lost or still present), primitive parity, norm
  orientation, sign and first independent weight. Use no result from
  the window being predicted.
* Rank cells by training survival with 1,024 pseudo-observations at
  the training average. Within each test half take the top
  $1522712/2108872$ of entrants, rounded down. This is the fraction
  required in the [projected pool](gfn_family_four_sign_rotate.md).
  Use uniform fractional allocation on the last tied score.
  Compare to uniform selection with the same budget. Also bound
  the best possible hindsight ranking of those cells by the
  fractional quota inequality, and report complete-line centers
  against eligible interiors as a descriptive check.
* Use 9,999 permutations of outcomes within blocks and a 95% interval
  from 9,999 resamples of whole test blocks with the score fixed.
  Require at least 1% relative survival lift, a positive lower
  endpoint and a one-sided permutation tail below .025 in both
  directions to justify a new study. These diagnostic intervals
  condition on training. Blocks can still share arithmetic structure.
  This tests survival only. Never discard a candidate on the score.
  Run on one low-priority CPU thread with no new search window.

## What transferred

Across **3,537,256** selections at the modeled quota,
updating the line and its neighbors gained the equivalent
of **7.87 additional survivors** over uniform selection
at equal counts in each half. The relative lift was
**.0002283%**. The direction of the effect reversed
between halves. Both intervals include zero. Even
granting knowledge of every cell's 38-bit survival rate
can yield at most .131532% extra passes at this quota.

| Train half | Train size | Test size | Cells in test | Picks | Expected passes | Uniform passes | Recall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 2,496,654 | 2,465,771 | 2,413 | 1,780,411 | 1,734,264.55 | 1,734,325.41 | 72.20251% |
| 1 | 2,530,264 | 2,433,134 | 2,403 | 1,756,845 | 1,711,881.63 | 1,711,812.89 | 72.20792% |

| Train half | Relative lift | 95% block interval | Shuffle tail | Hindsight limit |
| --- | ---: | ---: | ---: | ---: |
| 0 | −.0035094% | [−.0157462%, +.0099336%] | .71010 | .1319699% |
| 1 | +.0040152% | [−.0044270%, +.0126107%] | .27130 | .1310868% |

For a cell with n training entrants and h passes, use
$(h+1024p)/(n+1024)$, with p the training mean.
The [replay](gfn_family_four_sign_transfer.py) assigns
all tied cells the same fractional selection probability,
including cells missing from training. The permutation
control draws the exact counts in the selected and
tied groups without replacement under shuffling.
The block interval holds training scores and selection
weights fixed. It describes variation across test blocks.
The limit uses the [quota inequality](gfn_family_four_sign_window.md#how-far-could-any-combination-of-the-features-go)
on the realized test counts, ranking by true pass rate
and checking primal and dual totals in exact arithmetic.
It applies only to these cells and these outcomes.

### Following the 13-cell line

The original 37,593 lines had 36,606 centers left at
depth 37, a −.08970% lift against the eligible interior.
If all 12 neighbors must survive as well, only 26,856
centers qualify at 37. Of these, 26,187 passed the
next cutoff (97.509%) versus 26,165.02 expected at the
interior rate (97.427%). This +.08401% lift represents
about 22 extra survivors. The changing population
matters. The [earlier fixed-line comparison](gfn_family_four_sign_window.md)
followed centers even if they lost neighbors.

All 4,898,905 entrants to the last window contribute
to the two test folds. Direct screening removed 126,193
and left 4,772,712 with unresolved primality. Using a
prediction to discard the bottom group would lose
about 27.8% of those survivors. The observed gain
does not justify a deeper ranking study with these
features or any change to prime probabilities.

### Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_transfer.py
~~~

The first run used 32.46 CPU / 33.79 wall seconds
on a low-priority M4 thread, including census and
all four earlier windows. Timed feature construction,
tables, full-line verification and scoring took .7932
CPU seconds within this run. Peak RSS was 342,212,608
bytes. The direct screen checked both signs on 79
sampled geometries at each of 628 progression primes.

## Publication replay

A second run added direct checks of 16,372 individual
cell keys, including the requirement that the center
itself be present for a complete outer ring. Shifted
intersections checked all complete lines. All counts,
intervals and shuffle tails reproduced. The replay took
30.55 CPU / 30.76 wall seconds, with .7811 CPU seconds
inside the feature and analysis timers. Peak RSS was
351,027,200 bytes.
