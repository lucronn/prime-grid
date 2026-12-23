# Critical paths for the packed columns

## Matched placements · December 21, 2026

The [packed scalar build](gfn_skip_bank.md) saves **5.237590%**
of the [direct build's](gfn_skip_direct_critical.md) internal warp
instruction visits at first-poll success. Its independent-block
path shortens **10.874188%**. The largest assigned load with
middle included falls **7.088033–8.215434%** across all 352
matched placement types. These are three distinct work measures.
An elapsed saving requires a device trial.

| Warp instruction visits | Direct | Packed |
| --- | ---: | ---: |
| Ordinary inverse tile I | 9,093 | 8,181 |
| Ordinary forward tile F | 9,177 | 8,089 |
| Ordinary carry tile C | 6,831 | 6,815 |
| Full I block | 1,155,724 | 1,039,724 |
| Full F block including held inverse | 1,184,720 | 1,044,304 |
| Full C block | 875,399 | 873,302 |
| Independent-block path | 1,192,181 | 1,062,541 |
| Middle | 63,893,504 | 62,091,264 |
| Internal step | 143,396,040 | 135,885,544 |
| Ordinary interval exit | 155,040,453 | 150,850,245 |

The [checker](gfn_skip_bank_critical.py) compares both sm_75
disassemblies at shifts one and four for multipliers 1 and 3.
For each build it reconciles both role setup and a histogram
of every leader and nonleader tile against the PC walk.
Full blocks include 160 common visits at PCs 0–7 and 67–68.
The grid synchronization body at 8–66 is outside the model.

| Packed role | Setup per block | Loop start | Acquire PCs | Release PCs | Exit / back edge |
| --- | ---: | ---: | --- | --- | --- |
| C | 996 | 528 | 87, 124, 537 | 968 | 970 / 973 |
| F including held inverse | 8,768 | 1,522 | 1,526 | 1,507, 1,812 | 2,040 / 2,041 |
| I | 608 | 2,070 | 2,316 | 2,589 | 2,590 / 2,591 |

For C the ordinary price is 425 visits on each of 16 warps
plus 15 extra on the leader. Tiles 0 and 127 instead cost
422 and 419 per warp. Each F tile costs 505 per warp plus
nine on the leader. I costs 511 per warp plus five on the
leader from tile 3. The final F and I tiles each skip one
back edge per warp.

The ordinary exit uses its own forward and inverse columns,
the same middle and the separate paired carry. The packed
forward costs 611 visits for S and 582 for T. Inverse costs
623 for both. With 4,096 warps per field this gives 26,935,296
forward and 28,069,888 inverse. The carry contributes 33,753,797.
An interval of n squarings pays n−1 internal steps and one
exit, where the reduction is 2.702655%.

## Which dependency sets the pace?

The [fixed-owner replay](gfn_skip_relay_critical.py) gives
each block its own server and excludes common dispatch, middle
and interval exit from the path. Carry 0 needs both the held
inverse and I0. Later carries through 126 need their predecessor
and I at the same tile. Carry 127 needs its predecessor.
F waits for all 32 carry blocks. I at tile t ≥ 3 can proceed
through its reuse guard before waiting for F to release t−3.
The packed guard costs 3,920 visits and the F release prefix
costs 4,425. The held release leaves 224 setup visits.

The packed path equals the sum of I setup, all I tiles, carry
126 and the final two F tiles. These contribute 608 + 1,038,956 +
6,815 + 8,089 + 8,073. I sets the ordinary period by 92 visits.
The extra F setup still gives the F block the highest cumulative
demand. Both builds peak at FF on 218 supports, IF on 94 and
II on 40.

The [placement enumeration](gfn_floor_placement.py) allows up
to two blocks on each of 40 SMs. The 20,952 feasible histograms
of 22 I, 22 F and 32 C blocks reduce to 352 distinct sets of
resident combinations. For each set, charge the middle once
and 40 times the largest assigned SM load. Each build uses the
same placement in each comparison. The support counts have
no frequency weights.

| Repriced component | Aggregate saved | Path saved | Paired saved |
| --- | ---: | ---: | ---: |
| Pipeline only | 3.981% | 10.874% | 5.935 to 7.080% |
| Middle only | 1.257% | 0% | 1.136 to 1.153% |
| Joint | 5.238% | 10.874% | 7.088 to 8.215% |

## Sensitivity

Increase each role's regular tile costs on both builds while
holding setup fixed. All 352 paired comparisons still favor
the packed build in all six cases.

| Tile surcharge | Path saved at +5% | Path saved at +25% | Paired saved at +25% |
| --- | ---: | ---: | ---: |
| I | 10.011% | 10.014% | 6.094 to 7.818% |
| F | 11.789% | 11.800% | 5.628 to 8.685% |
| C | 10.871% | 7.210% | 4.447 to 7.030% |

Charging a 10% premium on packed I and F tiles alone leaves
2.024% path savings and 1.772–2.995% paired savings. The
independent path reaches equality at **12.287%**. At 14%
40 supports lose. At 16% all 352 lose, with aggregate work
still 0.146% lower. Aggregate equality occurs at 16.458%.
These premiums model exposure to a change in per-visit cost
while keeping setup, carry and middle fixed.

| Further packed tile reduction by 5% | Aggregate saved | Path saved | Paired saved | Supports improved |
| --- | ---: | ---: | ---: | ---: |
| I | 0.841% | 1.023% | 0 to 2.861% | 134 |
| F | 0.838% | 0.076% | 0 to 2.844% | 312 |
| C | 1.027% | 0.032% | 0% | 0 |
| I and F | 1.679% | 4.965% | 2.844 to 2.861% | 352 |

One failed poll at each of 9,640 waits adds **145,896** visits.
The five sites execute 32, 32, 4,032, 2,816 and 2,728 times.
An immediate retry costs 20, 20, 20, 14 and 9 visits respectively.
Each additional scheduler yield loop would add six more.
Charging ten uniform failures on both builds gives 11.261%
path savings and 7.048–8.142% paired savings.

With direct succeeding immediately and packed retries fully
exposed, the aggregate first loses at 52 failures per wait
and the independent path at 77. The first 218 placements
lose at 91, another 40 at 101 and the remaining 94 at 104.
The device's actual poll distribution and overlap are unknown.

## Reproduction

The first command runs the schedule alone. The second also
checks the compiled directories using the
[offline environment](gfn_skip_divide8_native.md#reproduction).

~~~sh
python3 -B gfn_skip_bank_critical.py
python -B gfn_skip_bank_critical.py --native DIRECT/tested BANK/native
~~~

On one low-priority M4 thread the schedule alone used 0.08 user
seconds, 0.01 system, 0.11 elapsed and 22,921,216 bytes peak RSS.
Including both native checks used 1.11 user seconds, 0.12 system,
1.40 elapsed and 84,951,040 bytes peak RSS. Pilot listings and
exploratory schedule checks were additional.
