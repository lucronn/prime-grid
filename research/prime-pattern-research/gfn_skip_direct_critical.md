# Which blocks limit the direct carry?

## Matched placements · December 21, 2026

The [direct carry and folded middle](gfn_skip_direct.md) reduce
aggregate visits by **8.170%**, the busiest paired load by
**1.752–3.285%** and the independent-block path by **0.924%**
against the [inverse-aligned baseline](gfn_skip_weave_critical.md).
The forward pass now sets the steady period. The middle saving
is essential to winning across all 352 placement types.

| First successful poll, warp visits | Inverse-aligned | Direct |
|---|---:|---:|
| Ordinary inverse I | 9,077 | 9,093 |
| Ordinary forward F | 9,145 | 9,177 |
| Ordinary carry C | 9,247 | 6,831 |
| Full I block | 1,153,660 | 1,155,724 |
| Full F block | 1,180,576 | 1,184,720 |
| Full C block | 1,184,637 | 875,399 |
| Independent-block path | 1,203,295 | 1,192,181 |
| Middle | 66,891,776 | 63,893,504 |
| Internal step | 156,153,352 | 143,396,040 |
| Ordinary interval exit | 158,038,725 | 155,040,453 |

The [replay](gfn_skip_direct_critical.py) uses the
[compiled visit counts](gfn_skip_direct_counts.py) on both
shifts. Inverse setup takes 784 visits, forward setup 9,920
and carry bootstrap 1,045. The inverse prefix through the
reuse guard takes 4,320 and the forward prefix through slot
release takes 5,017. The held release precedes 192 visits of
forward setup. Full block totals include 160 common visits.
An interval with n squarings pays n−1 internal steps and one
ordinary exit. Only the middle saving applies at the exit.

As in the [fixed-owner replay](gfn_skip_relay_critical.md),
the path gives each block its own server and excludes common
dispatch and middle. The paired model adds middle to 40 times
the largest cumulative block load on one SM. Compare each
support to itself, with two blocks per SM at most. The 20,952
feasible role counts yield 352 distinct sets of SM configurations,
distinguishing empty SMs, single blocks and pairs. Ignoring empty
SMs gives 213 sets with the same extremes. The counts below carry
no probability weights.

| Change from inverse-aligned | Aggregate saved | Path saved | Paired saved | Wins / losses |
|---|---:|---:|---:|---:|
| C and bootstrap alone | 6.337% | 1.268% | 0.101 to 1.533% | 352 / 0 |
| Middle alone | 1.920% | 0% | 1.855 to 1.857% | 352 / 0 |
| Compiled pipeline with old middle | 6.250% | 0.924% | −0.105 to 1.431% | 134 / 218 |
| Compiled pipeline and folded middle | 8.170% | 0.924% | 1.752 to 3.285% | 352 / 0 |

Carry saves 9,895,616 visits. Recompilation adds 45,408
inverse and 91,168 forward visits. Previously 254 placements
peaked at CC and 98 at FC. Now 218 peak at FF, 94 at IF
and 40 at II. No further reduction in C can lower any of
these paired peaks at fixed column prices.

## Sensitivity

Direct forward work begins at 9,920 − 192 + 1,045 + 6,768
and continues without a gap through its 128 tiles. Making
all C tiles free, with bootstrap fixed, removes exactly the
first 6,768 visits from the path, at most **0.568%**. The
ordinary F price exceeds I by just 84. A 0.916% reduction
in F would already make I the steady bottleneck.

| Direct tile costs reduced by 5% | Aggregate saved | Path saved | Paired saved | Supports improved |
|---|---:|---:|---:|---:|
| C | 0.975% | 0.028% | 0% | 0 |
| I | 0.886% | 0% | 0 to 2.954% | 134 |
| F | 0.901% | 1.037% | 0 to 2.961% | 312 |
| I and F | 1.787% | 4.926% | 2.954 to 2.961% | 352 |

Under equal surcharges on both builds, the direct path
advantage is sensitive to how a visit is priced. Every
paired support improves in all six stresses.

| Tile surcharge on both builds | Path saved at +5% | Path saved at +25% |
|---|---:|---:|
| I | 0.015% | −0.015% |
| F | −0.156% | −0.186% |
| C | 5.540% | 20.363% |

One additional failed attempt at every wait adds 145,896
visits to either step. Charging ten such failures on both
builds gives a 1.519% shorter direct path. With the baseline
succeeding immediately, the direct path first loses at seven
failures per wait, the first 56 paired supports lose at
20 and all 352 lose at 60. Aggregate parity takes 87.441
extra failures per wait at the same mix. These stresses
charge retries as fully exposed work. Elapsed costs depend
on device scheduling, instruction mix, stalls and grid sync.

Run `python3 -B gfn_skip_direct_critical.py`. The M4 replay
used 0.10 CPU seconds, 0.13 elapsed and 22,396,928 bytes
peak RSS on one low-priority thread. Pilot and listing
checks were additional.
