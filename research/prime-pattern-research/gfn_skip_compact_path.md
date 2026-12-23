# Independent replay of compact column schedules

## Result · December 21, 2026

Against the [packed control](gfn_skip_bank.md), **lane-negative**
uses 1.091342% fewer warp instruction visits. It shortens the
independent-block path by 1.579610% and the matched placement
peaks by 1.076908–2.324882%. **Common-wide-negative** saves 16
additional visits on the path. It incurs 43,648 more visits
across the whole step and 224,928 more wide multiply-adds than
lane-negative. Both candidates passed the same checks at shifts
one and four with multipliers 1 and 3.

The [schedule checker](gfn_skip_compact_path.py) derives the loop
boundaries from each sm_75 binary, counts contiguous spans with
branch skips, and reconciles every leader and nonleader tile
histogram, setup and role total with the [PC walk](gfn_skip_signal_counts.py).
A separate [opcode walk](gfn_skip_direct_counts.py) tracks wide
multiply-adds. Cross-check the two disassemblies, middle branch,
native resources and absence of spills. The read-only pointer
trial fails the spill check.

### First-poll work

Each carry block has two bootstrap waits. Its first warp
bypasses the second wait and the fallback calls. Warp one
bypasses the first wait and initialization. The remaining
fourteen bypass both waits and initialization. Count successful
polls including the converged helper decisions. Active interior
carry tiles and all forward tiles issue one leader poll. Regular
inverse tiles wait for reuse starting at tile three. The last
iteration of each loop skips its back edge. Each block also pays
160 visits for initialization and dispatch outside the grid
barrier. Forward setup includes the held inverse.

| Per-block or per-step quantity | Packed | Lane-negative | Common-wide-negative |
| --- | ---: | ---: | ---: |
| Carry setup | 996 | 996 | 996 |
| Forward setup | 8768 | 8736 | 8720 |
| Inverse setup | 608 | 688 | 640 |
| Forward setup left after held release | 224 | 240 | 192 |
| Inverse prefix through reuse guard | 3920 | 3824 | 3776 |
| Forward prefix through release | 4425 | 4169 | 4249 |
| Interior carry tile | 6815 | 6815 | 6815 |
| Interior forward tile | 8089 | 7785 | 7801 |
| Interior inverse tile with wait | 8181 | 8053 | 8053 |
| Full carry block | 873302 | 873302 | 873302 |
| Full forward block | 1044304 | 1005360 | 1007392 |
| Full inverse block | 1039724 | 1023548 | 1023500 |
| Middle | 62091264 | 61820928 | 61820928 |
| Step including middle | 135885544 | 134402568 | 134446216 |
| Independent-block path | 1062541 | 1045757 | 1045741 |

The [fixed-owner recurrence](gfn_skip_relay_critical.py) advances
one server per block, giving the 22 inverse and 22 forward
blocks identical prices within their roles. The 32 carry blocks
wait for both initial inputs, then for their predecessor tile
and corresponding inverse tile. Forward waits for all carries.
Reuse of an inverse output slot requires an earlier forward
release. In all three builds the final path equals inverse
setup plus all regular inverse tiles, carry tile 126, and the
last two forward tiles. For lane-negative this is
688 + 1,022,700 + 6,815 + 7,785 + 7,769 = 1,045,757.
The model excludes common dispatch and middle from the path.
For matched placements add middle once to 40 times the largest
assigned SM load. The 352 feasible sets of resident pairs have
no frequency weights.

## Screening results

Use the [generator's arm names](gfn_skip_compact.py) on shift
one. Positive values are reductions against packed at equal
visit cost. Every positive aggregate result also improved all
352 placements. Biased improved 40 and lost 312. The other
negative aggregates lost all placements.

| Single change | Step % | Path % | Min/max matched % |
| --- | ---: | ---: | ---: |
| short | .307671 | .573719 | .326015 / .556348 |
| common | .307671 | .573719 | .326015 / .556348 |
| grouped | .306635 | .570707 | .324253 / .554590 |
| aligned | −.002072 | −.006023 | −.003524 / −.003516 |
| negative | .397888 | .018070 | .186093 / .860625 |
| biased | −.132629 | −.133171 | −.613125 / .062031 |
| lower | −6.697778 | −14.010848 | −12.611248 / −3.845925 |
| upper | −7.062508 | −15.167321 | −13.440935 / −4.281585 |
| funnel | −6.797250 | −14.396339 | −12.867185 / −3.931956 |
| reverse | −7.858284 | −17.480267 | −15.162185 / −5.330474 |
| origin | .166305 | .018070 | .001762 / .562500 |
| lane | .693454 | 1.561540 | .890815 / 1.464258 |
| wide | .563674 | .993844 | .560394 / 1.353515 |

| Combination | Step visits | Path | Step % | Path % | Min/max matched % |
| --- | ---: | ---: | ---: | ---: | ---: |
| origin-negative | 135118888 | 1062157 | .564192 | .036140 | .187855 / 1.423125 |
| lane-negative | 134402568 | 1045757 | 1.091342 | 1.579610 | 1.076908 / 2.324882 |
| wide-negative | 134578920 | 1051789 | .961562 | 1.011914 | .746487 / 2.214140 |
| common-lane | 135211816 | 1048077 | .495805 | 1.361265 | .782437 / .901758 |
| common-lane-negative | 134671144 | 1047885 | .893693 | 1.379335 | .968530 / 1.762382 |
| common-wide-negative | 134446216 | 1045741 | 1.059221 | 1.581115 | 1.079552 / 2.213261 |
| grouped-lane | 135194664 | 1050205 | .508428 | 1.160990 | .664367 / .900000 |
| grouped-lane-negative | 134653992 | 1050013 | .906316 | 1.179060 | .850460 / 1.760625 |
| grouped-wide-negative | 134650824 | 1057949 | .908647 | .432172 | .406374 / 2.211503 |

## Sensitivity to wide products

Let a normal visit cost one and a wide multiply-add cost
\(1+d\), where \(d\ge 0\). A resident combination has price
\(a+bd\), with a equal to middle plus 40 times the resident
blocks' visits and b calculated the same way for wide operations.
A revised combination reaches the control peak when its line
dominates every control line in that placement. Intersect those
linear inequalities with exact rational arithmetic and take the
earliest feasible premium among revised combinations. This
allows the controlling pair to change as the price changes.

| Wide operations | Packed | Lane-negative | Common-wide-negative |
| --- | ---: | ---: | ---: |
| Carry across 32 blocks | 7146528 | 7146528 | 7146528 |
| Forward across 22 blocks | 46816 | 92224 | 183040 |
| Inverse across 22 blocks | 45408 | 90112 | 224224 |
| Middle | 3874816 | 3874816 | 3874816 |
| Total | 11113568 | 11203680 | 11428608 |

For the 254 placements containing CC, both alternatives remain
cheaper at every finite nonnegative premium. The other 98 have
both IC and FC. The first matched equality for lane-negative is
at price \(1+(1044304-1023548+270336/40)/(4096-2128)\)
= **14.98089431**. For common-wide-negative the corresponding
price is **4.41795635**. At price five the latter loses those
98, with extremes −.098622% and .123486%. Lane-negative
still saves .123486–.412725%. At price ten it saves
.082514–.153864%. Aggregate equality against packed occurs at
17.45703125 / 5.56871508 respectively.

Comparing the two challengers directly at unit price,
common-wide-negative wins 218 placements by up to .002672%
and loses 134 by up to .114278%. Its 48-visit inverse block
advantage vanishes at \(1+48/6096=128/127\) units. Above that
price it has no matched placement win. These comparisons
give a sensitivity to instruction mix. Only device measurements
can establish cache behavior, occupancy in practice and elapsed cost.

## Extra failed polls

One extra immediate failure at each wait adds 145,896 visits.
The per-block increments for C, F and I are 2,560, 1,792 and
1,116 respectively. Charge only the candidate and keep the
packed control at first-poll success. Reuse the placement
line test with zero control slopes and the per-block increments
as trial slopes. Round the first equality up to an integer failure
count. Recompute the path at each count with the additional
time after each reuse guard and before each forward release.

| First loss at failures per wait | Lane-negative | Common-wide-negative |
| --- | ---: | ---: |
| Whole step | 11 | 10 |
| Independent path | 15 | 15 |
| First paired placement | 18 | 18 |
| All paired placements | 24 | 23 |

Lane-negative first loses 40 placements at 18, 48 at 20, 176
at 22, 48 at 23 and 40 at 24. Common-wide-negative first
loses 40 at 18, 48 at 20, 46 at 21, 130 at 22 and 88 at 23.
The model charges no additional scheduler yield loops.

## Reproduction

Use the [single-thread host environment](gfn_direct_sass.md#reproduction).
Supply the compiled packed, compact single and combined directories
as BANK, SINGLE and JOINED. The read-only build is excluded from
the clean list because the required zero-spill assertion fails.

~~~sh
python -B gfn_skip_compact_path.py BANK/packed_one SINGLE/{short,common,grouped,aligned,negative,biased,lower,upper,funnel,reverse,origin,lane,wide}_one JOINED/*_one
python -B gfn_skip_compact_path.py --price-reference BANK/packed_one JOINED/{lane-negative,common-wide-negative}_one
python -B gfn_skip_compact_path.py --price-reference JOINED/lane-negative_one JOINED/common-wide-negative_one
~~~

For the shift cross-check use the same Python prefix.

~~~python
from pathlib import Path
from gfn_skip_compact_path import audit

for root, name in (("BANK", "packed"), ("JOINED", "lane-negative"), ("JOINED", "common-wide-negative")):
    assert audit(Path(root)/(name+"_one")) == audit(Path(root)/(name+"_four"))
~~~

The M4 control and 22 spill-free shift-one alternatives took
1.91 CPU / 1.96 elapsed seconds and 84,934,656 bytes peak RSS.
Explicit paired shift checks used 1.28 CPU / 1.35 elapsed and
83,689,472 bytes peak. The two price runs used .97 / 1.08
and .89 / .90 seconds with peak 84,148,224 bytes. Development
and exploratory disassembly checks were additional.
