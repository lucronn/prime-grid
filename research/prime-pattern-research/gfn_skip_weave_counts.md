# Native counts with a common scratch-row permutation

The [replay](gfn_skip_weave_counts.py) matched both disassemblies
of all eight sm_75 pipelines. The [inverse permutation](gfn_skip_weave.py)
saves **1,608,608 direct warp instruction visits per internal step**
(1.01964%) against the [separate signal layout](gfn_skip_signal_counts.md).
The forward permutation saves 853,216 visits (0.54082%). Both use
64 registers per thread, 32 KiB shared memory per 512-thread block,
zero stack and zero spills. Neither listing uses local loads or stores.
The resource bounds allow two blocks per SM. Device time remains open.

| Visits with immediate poll success | Signal separate | Inverse permutation | Forward permutation |
| --- | ---: | ---: | ---: |
| 32 carry blocks | 37,904,480 | 37,908,384 | 37,908,384 |
| 22 forward blocks, including held | 26,069,472 | 25,972,672 | 25,659,744 |
| 22 regular inverse blocks | 26,896,232 | 25,380,520 | 26,448,840 |
| Middle | 66,891,776 | 66,891,776 | 66,891,776 |
| Step | 157,761,960 | **156,153,352** | 156,908,744 |

## Source of the visit reduction

The inverse permutation saves 34 sites on every regular inverse
pass. At 127 tiles × 22 pieces × 16 warps this removes 1,519,936
visits, exceeding the initial estimate based only on three fewer
base pointers. The forward pass also saves two sites per warp
for 90,112 more. Setup adds 1,440 visits overall. The forward
permutation saves ten sites on regular inverses, nine on forwards
and 672 visits in setup. The remapped carry row is computed above
the loop and adds no repeated visits in either design.

| Visits per block in setup, then warp zero / each other warp in the loop | Signal separate | Inverse permutation | Forward permutation |
| --- | ---: | ---: | ---: |
| Carry setup | 913 | 1,035 | 1,035 |
| Forward setup, including held | 10,176 | 9,872 | 9,984 |
| Inverse setup | 560 | 752 | 544 |
| Carry tiles 1–126 | 592 / 577 | 592 / 577 | 592 / 577 |
| Forward tile | 582 / 573 | 580 / 571 | 573 / 564 |
| Regular inverse tile after reuse starts | 606 / 601 | 572 / 567 | 596 / 591 |

Add ten common visits per warp for PCs 0–7 and 67–68. Carry tiles
0 and 127 cost 574 and 571 visits per warp. The first three
regular inverses save five visits on warp zero. The last forward
and inverse each omit one back edge. The shared signal replay counts
predicated-off sites, converged vote and shuffle routes and each
partial-lane body once. It excludes the initial grid synchronization
body at 8–66, launches and the ordinary interval exit. With one
common exit, an interval of n steps saves (n−1) times the step delta.

## Generated addresses and ordering

Each wide load or store uses one base and sixteen 524,288-byte
increments, with the held load starting at 127 × 128 bytes.
For the scratch transfers the native checker groups all sixteen
32-bit operations by base register and compares the complete byte
displacements. A single base has digits 0–15. A split pair each
has digits 0, 1, 4, 5, 8, 9, 12, 13. Multiply a digit by 4,096
bytes and add 0x210000 for the held stores.

| Scratch base registers | Inverse permutation | Forward permutation |
| --- | --- | --- |
| Held inverse stores | R4 | R4, R18 |
| Forward loads | R20, R22 | R20 |
| Regular inverse stores | R10 | R12, R14 |

Both carry paths implement the permutation twice. In bootstrap,
PCs 154–158 mix the two selected row bits before the eleven held
loads. The checker follows the OR constants and address registers
through reuse. Ten loads add the held displacement in the memory
operand and field zero adds it in the base. The recovered offsets
are 0x210000 plus the field times 65,536 bytes. Before regular
carry, PCs 558–566 use the same multipliers and XOR, then form the
local word offset. All eleven reads and writes use R20 with the
same field displacements. The [map check](gfn_skip_weave_map.md)
covers logical rows, ownership and sectors.

PCs below index 16-byte instructions within the pipeline. Ranges
give first and last access, including intervening arithmetic.

| Operation | Inverse permutation | Forward permutation |
| --- | --- | --- |
| Held and tile zero acquisitions | 87, 124 | 87, 124 |
| Held loads, startup barrier | 176–291, 547 | 176–291, 547 |
| Regular carry acquire, pre-read barrier | 576, 593 | 576, 593 |
| Carry reads, parity store, carry writes | 601–631, 942, 1,142–1,152 | 601–631, 942, 1,142–1,152 |
| Carry barrier, publication | 1,156, 1,160 | 1,156, 1,160 |
| Held transpose, held stores | 1,455, 1,737–1,762 | 1,457, 1,746–1,771 |
| Held barrier, fence, error barrier, publication | 1,763, 1,764, 1,767, 1,769 | 1,772, 1,773, 1,774, 1,775 |
| Forward acquire, pre-read barrier, scratch reads | 1,784, 1,801, 1,815–1,830 | 1,791, 1,808, 1,816–1,831 |
| Forward transpose, publication | 2,103, 2,106 | 2,103, 2,106 |
| Inverse reuse acquire, transpose | 2,677, 2,690 | 2,672, 2,685 |
| Inverse stores, barrier, publication | 2,960–2,976, 2,977, 2,981 | 2,968–2,985, 2,986, 2,990 |

Every acquire retains its generation comparison and CCTL.IVALL.
Every release retains the same leader guard on the GPU fence,
error barrier and store. The inverse layout schedules an integer
instruction between the held error barrier and publication. Both
designs have 9,640 waits and 19,424 block barriers outside the
initial grid synchronization. A failed partial, full or single-lane
poll adds 20, 14 or 9 visits respectively, with another six per
extra yield loop. One failure at every wait costs 145,896 visits.
At equal retry counts this term cancels against signal separate.
An excess of twelve such rounds in the inverse layout or six in
the forward layout would exhaust the respective advantage.

## Reproduction

Use the [offline environment](gfn_skip_divide8_native.md#reproduction)
and the two compiled directories. The existing signal replay now
accepts a layout-specific ordering checker while defaulting to its
original one. The signal regression reproduced both existing totals.

```sh
python -B gfn_skip_signal_counts.py SIGNAL_DIRECTORY
python -B gfn_skip_weave_counts.py WEAVE_DIRECTORY
```

| December 21, 2026 single-thread M4 run | User s | System s | Elapsed s | Peak RSS bytes |
| --- | ---: | ---: | ---: | ---: |
| Signal regression | 1.14 | 0.11 | 1.29 | 84,279,296 |
| Permutation replay | 1.73 | 0.22 | 2.14 | 83,705,856 |

Exploratory listing inspections were additional.
