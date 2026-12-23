# Native handoffs in the four-slot ring

The [instruction replay](gfn_skip_signal_counts.py) matched both
radices and both multipliers for each [signal placement](gfn_skip_signal.py).
With each poll succeeding on the first attempt, separate waits use
**157,761,960** direct warp instruction visits per internal step and
combined waits use **157,821,384**. The [flat baseline](gfn_skip_rotor.md#compiled-paths)
uses 161,537,696. This gives visit reductions of 2.33737% and 2.30058%.
Extra polls, yields and memory-ordering delays can consume that margin.
The visits assign no elapsed-time credit.

## Generated memory ordering

Each of the eight sm_75 pipelines has 64 registers per thread, 32 KiB
shared memory per block and zero stack, spill and local load/store
instructions. Two 512-thread blocks exactly fill 65,536 registers
and 64 KiB shared memory. The following indices count 16-byte
instructions from the start of the function. A range of accesses
gives the first and last indices, including any intervening arithmetic.

| Operation | Separate | Combined |
| --- | --- | --- |
| Clear 96 flags in block zero | 7 | 7 |
| Initial grid sync, direct block barriers | 16, 66 | 16, 66 |
| Acquire 11 held upper halves in carry warp zero | 87 | 88 |
| Acquire 22 first inverse pieces in carry warp one | 124 | 126 |
| Eleven predecessor loads | 167–257 | 170–270 |
| Initial carry block barrier | 519 | 524 |
| Regular inverse flag acquire by carry | 544 | 1,107 |
| Separate pre-carry barrier | 561 | — |
| Eleven carry input loads | 569–599 | 547–578 |
| Next parity store | 909 | 905 |
| Eleven carry output stores | 1,110–1,120 | 1,087–1,098 |
| Carry barrier, release fence, error barrier, flag store | 1,124 / 1,125 / 1,127 / 1,128 | 1,125 / 1,130 / 1,131 / 1,132 |
| Held inverse transpose | 1,423 | 1,429 |
| Sixteen held scratch stores | 1,718–1,749 | 1,725–1,756 |
| Held barrier, fence, error barrier, flag store | 1,750–1,753 | 1,757–1,760 |
| Acquire 32 carry groups, forward input barrier | 1,771 / 1,788 | 1,779 / 1,796 |
| Sixteen forward scratch loads | 1,802–1,817 | 1,810–1,825 |
| Forward transpose, fence, error barrier, flag store | 2,092–2,095 | 2,102–2,105 |
| Sixteen forward wide stores | 2,336–2,354 | 2,345–2,363 |
| Sixteen regular inverse wide loads | 2,396–2,417 | 2,406–2,427 |
| Acquire previous forward read, inverse transpose | 2,661 / 2,674 | 2,672 / 2,685 |
| Sixteen regular inverse scratch stores | 2,961–2,986 | 2,973–2,998 |
| Inverse barrier, fence, error barrier, flag store | 2,987 / 2,988 / 2,990 / 2,991 | 2,999 / 3,000 / 3,002 / 3,003 |

* The three arrays start at byte offsets 0x2c0000, 0x2c0080 and
  0x2c0100 from scratch for inverse, forward and carry flags. The
  startup clear selects threads 0–95 of block zero. The grid
  synchronization uses MEMBAR.ALL.GPU at 26, ERRBAR at 35, a
  strong GPU atomic at 42, a strong load at 50 and CCTL.IVALL at
  52 before the final block barrier on the converged route.
* Each of the five flag load sites uses LDG.E.STRONG.GPU, a
  generation comparison and CCTL.IVALL. A partial group predicates
  out the inactive lanes, defaults them to ready and reconverges
  before the warp vote. The held startup index is 0xb0021 plus twice
  the lane in 32-bit words. This selects only odd pieces. Both first
  waits accept nonzero generations.
* The separate wait checks I greater than t before reading carry
  tiles 1 through 126. The combined wait checks I at least t+2
  after output stores for tiles 0 through 125. The following block
  barrier gathers that acquisition before leader publication of
  C = t+1. The [ordering audit](gfn_skip_signal_order.md) accounts
  for the resulting delay in releasing the current carry.
* Each forward waits for C greater than t. Its input barrier
  precedes all 16 scratch loads through R16 and R18. The transpose
  barrier gathers the reads before F = t+2 for t below 124. Later
  global loads fetch roots. The held inverse publishes F = 1.
  Regular inverses acquire F at least t−1 for t from 3 to 126
  before their transpose and publish I = t+1 after their stores.
* Every flag publication follows a block barrier and the same
  leader predicate guards MEMBAR.ALL.GPU, ERRBAR and
  STG.E.STRONG.GPU. The checks found no data access crossing
  its required handoff. Runtime progress, actual cache behavior
  and end-to-end timing still require device testing.

## Direct route counts

Count a visited PC once for the warp, including a site whose
predicate disables its side effect. A split subset rejoins at the
common synchronization point. Count the subset's body once.
Take converged warp-vote and shuffle routes and immediate successful
polls. Include the flag clear, role selection, initialization,
held inverse, all loops and the middle. Exclude the grid.sync
bodies on both sides, including signal PCs 8–66. Exclude kernel
launch and the ordinary interval exit.

| Regular iteration, warp zero / each other warp | Separate | Combined |
| --- | ---: | ---: |
| Inverse after slot reuse starts | 606 / 601 | 608 / 603 |
| Forward | 582 / 573 | 584 / 575 |
| Carry with a regular inverse wait | 592 / 577 | 591 / 575 |

The first three inverses omit five visits on warp zero. The last
inverse and forward omit their one-site back edge. The separate
carry costs 574 per warp at tile 0 and 571 at tile 127. The
combined carry costs 575 at tile 126 and 573 at tile 127. The
carry startup uses 913 or 963 visits per block, including the
two concurrent acquisition warps. Forward setup including the
held inverse uses 10,176 or 10,224. Inverse setup uses 560 or
592. Add ten common visits per warp for PCs 0–7 and 67–68.

| Role including setup and common controls | Flat | Separate | Combined |
| --- | ---: | ---: | ---: |
| 22 inverse blocks | 27,755,904 | 26,896,232 | 26,986,344 |
| 22 forward blocks | 28,441,248 | 26,069,472 | 26,160,640 |
| 32 carry blocks | 38,448,768 | 37,904,480 | 37,782,624 |
| Middle | 66,891,776 | 66,891,776 | 66,891,776 |

Combining removes 4,032 of 19,424 block barriers outside the
grid initialization. It saves 121,856 carry visits. Extra inverse
and forward visits yield a net increase of 59,424 visits per step
relative to separate. Fence latency and blocked warps can reverse
the ordering of elapsed costs.

## Retries

There are 9,640 leader stores and 9,640 warp-level waits. One
poll of each wait reads 182,600 active words. For a failed poll
the minimum extra path includes the new comparison, invalidation,
applicable vote, control transfer and one scheduler yield. Each
additional trip around the yield loop costs another six visits.

| Wait type | Waits | Extra visits per failed poll | One failure at each wait |
| --- | ---: | ---: | ---: |
| Partial, 11 or 22 lanes | 4,096 | 20 | 81,920 |
| All 32 lanes | 2,816 | 14 | 39,424 |
| One inverse leader | 2,728 | 9 | 24,552 |
| Total | 9,640 | | 145,896 |

With one yield per failure and uniform retries, 25 failures per
wait retain a visit advantage in both variants. A 26th exhausts
it in both. Actual failures may concentrate on the slowest handoff.
The instruction count places no upper bound on elapsed waiting.

Run `python -B gfn_skip_signal_counts.py COMPILED_DIRECTORY` in
the [offline environment](gfn_skip_divide8_native.md#reproduction).
The December 21, 2026 single-thread M4 replay took 0.93 CPU
seconds and 0.95 elapsed seconds, peak RSS 82,214,912 bytes.
Exploratory listing inspections and controls are additional.
