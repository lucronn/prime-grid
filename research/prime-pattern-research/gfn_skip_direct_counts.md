# Native counts for direct signed multiply-adds

The [selected build](gfn_skip_direct.md) saves **12,757,312 warp
instruction visits per internal step (8.169733%)** against the
[inverse permutation](gfn_skip_weave_counts.md). It executes
**2,032,096 more wide multiply-adds**. Both shifts and both
multipliers give the same counts. The [block replay](gfn_skip_direct_critical.md)
finds just 0.924% less work on the independent-block path with
equal instruction costs. GPU time remains unmeasured.

| Role | Previous visits | Selected visits | Previous wide | Selected wide |
| --- | ---: | ---: | ---: | ---: |
| Carry, 32 blocks | 37,908,384 | 28,012,768 | 4,393,536 | 7,146,528 |
| Forward including held, 22 blocks | 25,972,672 | 26,063,840 | 92,928 | 92,928 |
| Regular inverse, 22 blocks | 25,380,520 | 25,425,928 | 224,224 | 224,224 |
| Middle | 66,891,776 | 63,893,504 | 4,595,712 | 3,874,816 |
| Total | 156,153,352 | 143,396,040 | 9,306,400 | 11,338,496 |

The carry alone saves 9,895,616 visits. Its signed and unsigned
`IMAD.WIDE` counts change from 3,606,016 and 787,520 to 7,145,440
and 1,088. The forward and inverse passes together add 136,576
visits. The [middle](gfn_skip_middle_scout.md) saves 2,998,272
visits including 720,896 wide instructions.

## Compiled alternatives

The [checker](gfn_skip_direct_counts.py) reconciled both sm_75
disassemblies for each of 13 builds. The table covers shift one.
Shift four reproduced the selected row. Both selected source
trees matched the [generator](gfn_skip_direct.py) byte for byte.
Each selected build has 8,808 static sites across five kernels.

| Build | Visits ×1 | Visits ×3 | Wide, either multiplier |
| --- | ---: | ---: | ---: |
| inverse | 156,153,352 | 156,153,352 | 9,306,400 |
| adjust | 151,521,288 | 151,521,288 | 10,232,096 |
| linear | 146,801,448 | 146,801,448 | 12,329,728 |
| fused | 159,975,272 | 159,909,736 | 12,329,728 |
| mask | 159,582,056 | 159,319,912 | 12,329,728 |
| signed | 144,207,048 | 144,207,048 | 11,608,832 |
| joined | 156,850,024 | 156,588,392 | 11,608,832 |
| fold | 156,039,016 | 155,777,384 | 11,338,496 |
| address | 156,874,600 | 156,612,968 | 11,338,496 |
| runtime | 144,624,840 | 144,624,840 | 11,608,832 |
| finish | 143,879,368 | 143,879,368 | 11,338,496 |
| constant | **143,396,040** | **143,396,040** | 11,338,496 |

The pipeline uses 64 registers per thread and 32 KiB shared per
512-thread block, allowing two blocks and 32 warps per SM. The
selected middle uses 80 registers and 17,408 bytes shared per
block, allowing three blocks. Stack, spills and local memory
are zero in both.

## Sensitivity to wide arithmetic

Assign every signed or unsigned wide multiply-add a price w and
every other visit a price of one. The saving becomes
`12,757,312 − (w−1) × 2,032,096`, reaching zero at w = 7.277908.
Carry alone breaks even at 4.594495. On an ordinary tile, carry,
forward and inverse use 6,831, 9,177 and 9,093 visits per block,
including 109, 2 and 5 wide instructions per warp. Carry overtakes
forward at w = 1 + 2,346 / (107 × 16) = 2.370327.

For each of the 352 [placement types](gfn_skip_direct_critical.py)
use the same resident pairs before and after. Add the middle once
to 40 times the largest cumulative load of any resident pair. The
range is across placements with no probability weights. At w = 7
every placement loses despite a positive aggregate saving.

| w | Aggregate saved | Minimum paired saving | Maximum paired saving | Losing placements |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 12,757,312 | 1.751818% | 3.285428% | 0 |
| 2 | 10,725,216 | 5.166051% | 9.140419% | 0 |
| 3 | 8,693,120 | 5.362979% | 7.993982% | 0 |
| 4 | 6,661,024 | 3.662036% | 4.439778% | 0 |
| 5 | 4,628,928 | 1.380017% | 2.133376% | 0 |
| 6 | 2,596,832 | −1.281767% | 0.790752% | 254 |
| 7 | 564,736 | −3.618480% | −0.464124% | 352 |
| 8 | −1,467,360 | −5.686244% | −1.606380% | 352 |

## Control flow and handoffs

The opcode walk reconstructs warp multiplicities by instruction
address and agrees with the [signal replay](gfn_skip_signal_counts.py)
on each role. The [middle replay](gfn_skip_middle_scout_counts.py)
counts field-specific branches. Totals include predicated-off sites,
initialization at PCs 0–7 and 67–68, setup, held work and the loops
with immediate poll success. They exclude the grid synchronization
body at PCs 8–66, interval exit, retries, launches and memory stalls.

| Selected role | Setup per block | Ordinary warp zero | Other ordinary warp |
| --- | ---: | ---: | ---: |
| Carry | 1,045 | 441 | 426 |
| Forward including held | 9,920 | 582 | 573 |
| Regular inverse | 784 | 573 | 568 |

Add 160 initialization visits per block. The first and last carry
tiles cost 423 and 420 per warp. The first three inverse tiles save
five visits each on warp zero. The last forward and inverse tiles
omit one back edge per warp.

PCs index 16-byte instructions. The three loops start at 532,
1,599 and 2,226. The checker recovers the eleven held addresses
through register reuse, compares read and write offsets, and checks
generation predicates and release ordering. Removing each of five
acquire comparisons and four release fences separately across four
selected pipelines triggered all 36 expected failures.

| Stage | Acquire condition and PC | Data and barrier PCs | Publication and PC |
| --- | --- | --- | --- |
| Bootstrap | Held and tile zero nonzero, 88 and 126 | Held reads 171–299, barrier 511 | |
| Carry | For t = 1–126, I > t at 541 | Barrier 558, reads 570–589, parity 886, writes 956–966, barrier 970 | C = t+1 at 973 |
| Held inverse | | Wide reads 1,010–1,029, transpose 1,270, stores 1,552–1,579, barrier 1,580 | Generation 1 at 1,586 |
| Forward | C > t at 1,602 | Barrier 1,619, reads 1,633–1,648, transpose 1,923, wide stores 2,169–2,184 | F = t+2 for t < 124 at 1,926 |
| Regular inverse | For t ≥ 3, F ≥ t−1 at 2,497 | Wide reads 2,240–2,289, transpose 2,510, stores 2,780–2,797, barrier 2,798 | I = t+1 at 2,802 |

The step has 19,424 block barriers and 9,640 waits outside grid
synchronization. The five acquisition sites execute 32, 32, 4,032,
2,816 and 2,728 times. One failure costs 20, 20, 20, 14 or 9
extra visits respectively, plus six for each extra scheduler yield
loop. One failure everywhere adds 145,896 visits. At unit prices
88 excess rounds exhaust the aggregate saving. The independent
path loses earlier, at seven excess rounds.

## Reproduction

Use the [offline environment](gfn_skip_divide8_native.md#reproduction)
with the compiled inverse and direct directories.

```sh
python -B gfn_skip_direct_counts.py WEAVE/inverse_one \
  DIRECT/piloted/*_one DIRECT/tried/*_one \
  DIRECT/tested/finish_one DIRECT/tested/runtime_one \
  --selected DIRECT/tested/constant_one DIRECT/tested/constant_four
```

The December 21, 2026 M4 run on one low-priority thread used
2.22 user seconds, 0.13 system seconds, 2.46 elapsed seconds and
92,389,376 bytes peak RSS. Compilation, pilot checks and exploratory
listing inspections were additional.
