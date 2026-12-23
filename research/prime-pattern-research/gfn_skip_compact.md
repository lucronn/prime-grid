# Compact root tables and column arithmetic

## Protocol · December 21, 2026

Use [packed](gfn_skip_bank.md) as the incremental control.
Its 135,885,544 warp instruction visits cover one internal
square at first-poll success. Both column roles reach all
512 root sectors per field together. Each role touches 256
sectors, with a single contiguous 32-byte request per warp
per plane. A more compact table could help retain roots
through image loads, fences and tile handoffs.

* Compare eliminating the 16 copies of each base-two row
  against additionally sharing identical root pairs across
  directions. Keep all sixteen root loads in one sector
  apiece. Expect 272 and 222 distinct sectors respectively.
  Also try grouping one warp's planes contiguously and
  declaring the original immutable root pointer restricted.
  Preserve the bank size and the ordinary lookup formulas.
  Check signed values and the address footprints independently.
* Price corrected butterfly and 32-bit address alternatives
  separately before combining them. Four fewer visits per
  45,056 warps in each column direction would cut 360,448
  visits per internal step. Evaluate the effect across both
  multipliers on shift one. Retain spill-free variants with
  64 pipeline registers or fewer and the original occupancy.
  Prefer lower total visits, lower encoded distance and
  smaller paired loads together. Allow a compact layout
  within .1% on all three as a separate footprint experiment.
  Require no extra image transactions and report any change
  in root requests, masks or exit cost.
* On the selected combination repeat the count at shift four
  and check signed joins with both multipliers against the
  paired reference and GMP. Preserve the existing acquisition
  and release ordering. Keep selection artifacts, elapsed
  costs and measured device gains distinct. Charge actual
  GPU time only after the paired test and independent replay
  on the applicable budgets.

## Follow-up protocol after inspecting single costs

The minimum-visit build preserves the original packed root table.
Its aggregate issue distance is lower, but 98 paired placements
lose when charged only the encoded distances. At two extra units
per nonempty mask they all win. Before treating any schedule
as uniformly better, test every nonnegative common weighting of
warp instruction visits, encoded distance and wait mask count
with at least one positive weight. Take the worst ratio over
the 352 matched placements. Require a strict improvement on the
whole step and every matched placement for a robust fallback in
this model. Compare actual shift-one binaries, then consider
the same pipelines with the separately compiled original,
negative and biased middle bodies as a diagnostic. Leave the
timing selection fixed. A synthetic pairing would need an
integrated build, another shift and correctness checks.

## Sanity check · December 21, 2026

The [independent instruction count](gfn_skip_compact_path.md)
and [native audit](gfn_skip_compact_counts.py) agree. The selected
lane-negative build keeps the packed roots, changes the [word
offsets](gfn_skip_column_offsets.md) and uses the [negative reverse
product](gfn_skip_bias_scout.md). With immediate poll success a
step takes 134,402,568 warp instruction visits versus 135,885,544
for packed. The 1,482,976 saved visits equal 1.091342%. Counting
one ordinary exit of 150,309,573 visits per interval gives
212,909,574,717 visits over 1,584 mixed steps and 206,592,654,021
over 1,537 plain steps. The corresponding reductions against the
[packed intervals](gfn_skip_bank.md#two-different-comparisons)
are 1.090828% and 1.090813%.

The summed encoded issue distances fall 0.195388% and nonempty
wait masks fall 5.107212%. Under the distance-only model 98 of
352 possible sets of resident block pairs increase peak cost
by 0.158677%. These types have no measured frequency weights.
When comparing the two schedules the number of global loads
and the sum of their requested widths agree. Runtime also
depends on cache misses, polling, scheduling and synchronization.

### Exact check across weights

The [weight sweep](gfn_skip_compact_weights.py) inspects 28
spill-free shift-one alternatives, checking both multipliers
against the two disassemblies. Use any common nonnegative weights
on visits, encoded issue distances and nonempty wait masks, with
at least one positive weight. Give each resident pair a cost
vector equal to the middle plus 40 times the sum of its block
costs. For a placement, the largest dot product across resident
pairs sets the price. Each placement uses identical block
assignments before and after the change.

For the aggregate, the worst ratio occurs on a coordinate axis.
For each placement, fix a maximizing control pair. It stays
maximal on a cone bounded by coordinate planes and ties with
other control pairs. Normalize the control price to one.
Each candidate pair now has linear cost on a compact polygon,
so a maximum occurs at a vertex. Intersecting every two boundary
planes through the origin gives the required rays. A tie with
a componentwise dominated pair can only occur on coordinate
boundaries already included. Keep each feasible ray and the
smallest control price across placements admitting each candidate
pair there. This gives the exact worst ratio, including changes
of maximizer. All comparisons use integers and rational numbers.

| Compiled variant | Minimum aggregate saving | Minimum peak saving | Limiting pair | Weights in the order above |
| --- | ---: | ---: | --- | --- |
| lane-negative | 0.195388% | −0.208728% | Two forward | 11027, 85501, 0 |
| lane | 0.693454% | 0.091502% | Two carry | 5558, 21089, 0 |
| wide | 0.563674% | 0.000586% | Two carry | 5558, 21089, 0 |
| grouped-lane | 0.508428% | 0.262908% | Two inverse | 3796, 0, 80921 |

The last three rows are the only compiled alternatives passing
both strict tests. Combining wide-negative with the original
middle also passes synthetically at 0.762618% / 0.000586%.
The compiler may change either body in an integrated build.

A second calculation bounded each of 2,100 candidate pairs
within their placement by the claimed maximum ratio times a
convex combination of one or two control vectors from the same
placement, component by component. This supplies an upper bound
for every nonnegative weighting. The table's weight vectors
attain those bounds. For grouped-lane the ratio is
16957825386/17002526311 with 1,964 single and 136 two-vector
certificates. For lane-negative it is 37590071224/37511773607
with 1,628 single and 472 two-vector certificates.

### Correctness and device status

Each of lane-negative and grouped-lane passed the [host grid
replay](gfn_skip_signal_join.py) with the full-pitch reference
and GMP at shifts one and four, multipliers one and three.
Each variant matched 92,274,688 signed words and 8,388,608 parity
values across four grids. The [compiled scratch map](gfn_skip_bank_map.py)
passed for lane-negative on both shifts and grouped-lane on one.
Grouped-lane still needs a native shift-four comparison and
integrated worker checks.

For lane-negative, [worker replay](gfn_skip_compact_replay.py)
matched both 77-file source maps, all seven revised bodies,
11,568 original internal sites and 8,216 revised internal sites
per shift. The 23 kernels audited for timing and conversion had
zero spills. Per shift the host restored 48 inputs and 24 parity
images, detected seven restart faults, checked conversion and
refresh of 2,097,152 digits and passed 18 launch traces and seven
negative controls. The readers rejected 251 altered synthetic
reports per shift.

The free T4 request `18588a88c248456586b8ef7c294beb9d` ran from
21:07:35.651825 to 21:08:40.058490 UTC. The archived sources
match the shift-one pin. The closed record has no assignment
endpoint or timing report. Both meters and the later status
check showed zero assignments and zero hourly rate. Metered
cost was zero CU. The elapsed ceiling estimate was 0.023615777 CU.

The [worker](gfn_skip_compact_t4.py) compares the original
ring with lane-negative, measuring the cumulative changes. A
direct comparison with packed is required to isolate the 1.09%
instruction change in elapsed time. Keep the current timing
selection and use the [paired measurement and independent
replication protocol](gfn_skip_held.md#t4-timing-and-release).
The credited incremental elapsed saving is 0%, speedup 1×.

### Reproduction

Use the [single-thread host environment](gfn_direct_sass.md#reproduction)
and [packed control](gfn_skip_bank.md#reproduction). For each row
below run `gfn_skip_compact.py --stage DIR --point SHIFT ARMS`
with these directories, shifts and space-separated arm names.

~~~text
SINGLE one short common grouped aligned negative biased lower upper funnel reverse origin lane wide readonly
JOINED one origin-negative lane-negative wide-negative common-lane common-lane-negative common-wide-negative grouped-lane grouped-lane-negative grouped-wide-negative
JOINED four lane-negative common-wide-negative
EXTRA one clower cfunnel creverse aligned-lane-negative short-lane-negative short-wide-negative
~~~

Compile each tree with [compile_all](gfn_skip_scale_sass.py)
using its staged folder names as expected. Stage the workers
with `gfn_skip_compact_replay.py --stage WORKERS` and use the
[integrated compiler procedure](gfn_skip_interval.md#reproduction-and-resources).
After returning the trees run the following with the same
Python prefix.

~~~text
gfn_skip_compact_counts.py BANK JOINED SINGLE EXTRA
gfn_skip_compact_weights.py BANK SINGLE JOINED EXTRA
gfn_skip_compact.py --join --point one lane-negative grouped-lane
gfn_skip_compact.py --join --point four lane-negative grouped-lane
gfn_skip_bank_map.py JOINED/lane-negative_one JOINED/lane-negative_four JOINED/grouped-lane_one
gfn_skip_compact_replay.py --audit WORKERS JOINED
gfn_skip_compact_replay.py --replay WORKERS
gfn_skip_compact_replay.py --controls WORKERS
gfn_wave_grant_limit.py
~~~

The four fresh joins took 35.84 M4 CPU seconds, 37.24 elapsed
and 361,955,328 bytes peak RSS on one low-priority thread.
The final weight sweep used 2.74 CPU seconds, 2.86 elapsed and
86,458,368 bytes peak. The separate convex certificate check
used 1.11 CPU seconds, 1.12 elapsed and 83,902,464 bytes peak.
Worker audit, restart and synthetic controls used 11.48 CPU
seconds and 13.22 elapsed. Prior staging, compilation, exploratory
checks and the allocation request are additional.
