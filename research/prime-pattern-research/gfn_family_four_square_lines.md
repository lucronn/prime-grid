# Does a complete 13-cell line predict more when its square is dense?

## Protocol before opening the endpoint · December 23, 2026

The [13-cell study](gfn_family_four_lines.md) tested the line
alone. The [corner study](gfn_family_four_corners.md) tested
products of three neighbors. Test the original combination
on the fourth-power candidate grid. A cell here is a candidate
that passed a screening cutoff. The original prime picture
used ordinary integers with known primalities.

* Rebuild the public 32-bit and 36-bit cuts with the line
  study's first address for each distinct product. Check the
  five archived line masks. Keep each center of at least one
  full 13-cell line once, requiring the whole 13 × 13 window
  to fit. Compare to other such centers in the same strata
  of height and power of two.
* Rank by raw number of 36-bit survivors in the window,
  taking the densest tenth in each stratum. Also record all
  centers attaining the maximum and their next-cut count
  descriptively. Separately exclude **all four** lines through
  the center, leaving 120 cells. If n were occupied at the
  32-bit cut and a survived to 36 bits, score these positions
  by $(a-pn)/\sqrt{\max(n,1)}$ with $p=4542689/5051947$.
  Rank by this score rounded to millionths. Test the best
  1%, 10% and 50%. Round quotas down in every stratum. Use
  PCG64 seed 20261223787 for tie breaks and a random tenth.
* Check counts by direct enumeration on a small grid and
  sampled real windows. Freeze the masks before loading
  the released 40-bit survivors. For the adjusted top tenth
  also compare with the entire 36-bit pool under the same
  stratum quotas. Compare with a direct screen as well.
  Use the [earlier randomization](gfn_family_four_lines.py)
  with 19,999 draws and 9,999 height-block resamples. Reuse
  identical draws for identical comparisons of quotas.
* Require 1% relative enrichment, a lower pointwise 95% block
  endpoint above one and upper p below .01 for each of the
  five directional comparisons to merit replication. The
  random tenth is a control. This is retrospective because
  the aggregate endpoint and earlier analyses are public.
  Keep later cuts and prime labels sealed. One low-priority
  CPU thread.

## Original grid

The [window replay](gfn_family_four_square_lines.py) recovered all
237,366 complete line centers. Requiring a full square left
236,268 centers in 332 strata and 48 height blocks. Of these,
212,841 passed the next screen. The maximum was 151 of 169
occupied by 36-bit survivors. Three centers tied and two passed.
The frozen center indices and masks have SHA-256
`853ae0bb5562eaeb708eb0bc14690802966a65223f30ab791a19aee981501082`.

| Rule | Selected | Passed | Matched | Ratio | 95% block interval | Upper p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Random 10% | 23,481 | 21,031 | 21,152.62 | .994251 | .989915–.998605 | .99800 |
| Full square 10% | 23,481 | 21,210 | 21,152.62 | 1.002713 | .998233–1.006974 | .09335 |
| Off-line 1% | 2,191 | 1,995 | 1,973.85 | 1.010714 | .997756–1.024040 | .06585 |
| Off-line 10% | 23,481 | 21,172 | 21,152.62 | 1.000916 | .996137–1.005666 | .33125 |
| Off-line 50% | 118,051 | 106,222 | 106,345.72 | .998837 | .997425–1.000257 | .95815 |
| Off-line 10% vs all | 23,481 | 21,172 | 21,157.37 | 1.000691 | .995952–1.005535 | .36930 |

The last row uses all 4,542,689 prior survivors, preserving
the selected counts per stratum. The other rows compare with
interior line centers only. The random tenth happened to do
poorly. All ratios use their matched means. At every quota
the direct screen can fill every slot with survivors.
The largest positive estimate exceeded 1% but failed both
uncertainty criteria. No forecast qualifies for use.

## Falsification protocol before computing a disjoint panel

Check the most optimistic point estimate once on a new grid.
Use the next 2,675 entries on each axis under the [original
ordering](gfn_family_four_even.md), with the same height and
odd-part conditions. Exclude every product on the old grid
before any screening. Keep parameters in increasing order.
Use the [direct census](gfn_family_four_even_census_check.py)
through 32 and 36 bits. Compute the same full-line and
off-line score with p set to this grid's observed transition
from 32 to 36 bits. Use the same increasing stratum order and
PCG64 seed 20261223798. Freeze the top 1% within each stratum
of interior line centers and a random 1% before computing
the 36 to 40 bit screen. Keep tiny strata with zero quota.
Check the selected mask against a second implementation of
the window counts using local slices. Compare within the
new panel's interior line centers using 19,999 draws and 9,999
block resamples at seed 20261223799. Require a relative gain
of 1%, lower endpoint above one and one-sided p below .05
for the single directional test. Treat this as a stress test
of a failed exploratory rule. Keep the original result visible.
The two panels share the screening primes and their axis
distributions can differ. Acquire no later or terminal labels.

## First disjoint result

The [disjoint replay](gfn_family_four_square_panel.py) removed
three original products. Of 6,781,919 eligible candidates,
5,807,654 survived to 32 bits, 5,221,859 to 36 bits and
4,704,145 to 40 bits. The endpoints have 100,000,124 and
100,300,481 digits. There were 520,426 interior centers with
at least one full line, 333 occupied strata and 48 height
blocks. Forty strata had fewer than 100 centers. Local slices
and the summed-area calculation gave the same rounded score
at every center.
The frozen digest for center parameters and both masks was
`246b46f9a4c0b99a0fd98d8d7c5d8288348b05f648961adb41b8e3e5587b4593`.

| Rule | Selected | Passed | Matched | Ratio | 95% block interval | Upper p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Random 1% | 5,045 | 4,539 | 4,541.02 | .999554 | .990951–1.007762 | .55245 |
| Off-line 1% | 5,045 | 4,583 | 4,541.02 | 1.009244 | 1.000482–1.018042 | .02370 |

The excess of 41.98 reached the statistical thresholds but
the relative gain of .9244% fell short of 1%. Direct screening
could again fill every slot. The forecast selected 462
subsequent removals.

## Fixed pooled test before further screening

Both point estimates were positive. For one final precision
check, use exactly the next three consecutive groups of
2,675 ranks on each axis, pairing equal group numbers. Call
the original grid 1 and the first disjoint grid 2. Exclude
every product appearing on any earlier grid, including products
outside their final selections. Apply the same geometry,
selection, local-window verification and screens separately.
Set the ranking seed to 20261223798 plus the grid number
minus two. Generate the next cut only after fixing each
selection. Do not tune on intermediate results.

Combine only grids 3, 4 and 5 in the decision. Keep the
strata specific to each grid, compute a ratio of summed
passes to summed matched means and use seed 20261223808
for 19,999 stratified draws and 9,999 resamples of common
height blocks across grids. Report the random control and
individual grids descriptively. Use one upper-tail test for
the same top 1% rule. Require a gain of 1%, a lower block
endpoint above one and p below .01 to advance. Stop after
these three grids regardless of outcome.

## Pooled result

Across the three new grids the selected centers passed at
**90.3975% versus 90.0922% matched**, a difference of .3053
percentage points. The relative increase was .3389%, with a
95% block interval of −.0211% to +.7005% and one-sided
p = .06780. All three point estimates were positive. The
pooled test missed all three decision thresholds.

| Grid | Interior line centers | Selected | Passed | Matched | Relative survival |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3 | 641,267 | 6,246 | 5,673 | 5,627.50 | 1.008086 |
| 4 | 717,690 | 7,010 | 6,319 | 6,317.12 | 1.000298 |
| 5 | 803,332 | 7,874 | 7,109 | 7,091.87 | 1.002416 |
| Pooled | 2,162,289 | 21,130 | 19,101 | 19,036.48 | 1.003389 |
| Random pooled | 2,162,289 | 21,130 | 18,974 | 19,036.48 | .996718 |

The selection had an excess of 64.52 survivors and still
included **2,029 confirmed composites**. The random control
gave a block interval of .992368–1.001029 and p = .92650.
The full screen could fill all 21,130 places with survivors
under the same quotas. The 19,101 selected survivors are
.131% of the 14,610,964 candidates left across these three
grids. The selection is too small to supply a campaign by
itself even at this early stage.

| Grid | Eligible disjoint products | 32 bits | 36 bits | 40 bits |
| --- | ---: | ---: | ---: | ---: |
| 3 | 6,947,148 | 5,949,451 | 5,348,835 | 4,820,686 |
| 4 | 7,018,782 | 6,010,061 | 5,405,260 | 4,871,210 |
| 5 | 7,089,144 | 6,071,314 | 5,459,093 | 4,919,068 |

The direct 36-to-40-bit screen removed 1,602,224 distinct
composites from grids 3–5 and 517,714 from grid 2. The
[existing census code](gfn_family_four_even_census_check.cpp)
checked each reported hit by an ordinary power evaluation
on the whole product. The [panel script](gfn_family_four_square_panel.py)
prints a digest at every cutoff. The fixed masks for grids
3, 4 and 5, including the corresponding center parameters,
had the following SHA-256 values in order.

~~~text
9cd3f7e34fbe3abe9299130d10ffa3deafe6b7d3c3525b3ff88311e8c107f1d6
a48b344b550589d9fec2466c3177985bd6a12563df4168937e2565006ddab67d
1c6099f77000451cad34a0e2b9c88514fd84a51ca1ded225ff0350789c62ea8e
~~~

The randomizations assume exchangeability within a stratum.
Height blocks can share coordinates and all five grids use
the same screening primes. A positive sign on each grid is
descriptive. Pooling the first two panels back into the final
test would reuse the observations that motivated it. These
results measure survival through 40 bits only. Retire this
selection rule for the current campaign. Keep every unresolved
candidate eligible for exact testing. The alternative grids
use different axes and need their own deep screening costs
and supply estimates before they could enter a funded plan.

## Replay

Build `live.bin` from the [released census](gfn_family_four_even_census.md#replay).
Use the pinned environment and run one script at a time.
Both disjoint runs reconstruct their own grids and screens.
The programs use the existing census compiler and GMP setup.

~~~sh
run_grid() {
  rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 \
    OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
    --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
    --python 3.12 python -B -u "$@"
}
run_grid gfn_family_four_square_lines.py live.bin
run_grid gfn_family_four_square_panel.py
run_grid gfn_family_four_square_panel.py --confirm
~~~

One low-priority M4 thread. The initial original-grid run
used 5.50 CPU / 5.81 elapsed seconds. Grid 2 used 10.12 /
10.58 seconds before the script was extended for pooling.
Grids 3–5 together used 43.08 / 44.29 seconds. The corresponding
maximum resident sizes reported by the timer were 476,692,480,
1,129,054,208 and 2,819,162,112 bytes. Replays are extra.
No GPU, deep-screen results or terminal prime labels were used.
