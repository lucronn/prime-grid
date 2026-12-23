# Alternating column owners in sm_75 instructions

The [replay](gfn_skip_relay_counts.py) matched both native listings of
all eight [alternating pipelines](gfn_skip_relay.cuh). With every poll
succeeding immediately, the combined version costs **158,685,152**
direct warp instruction visits per internal step. This exceeds the
[fixed separate schedule](gfn_skip_signal_counts.md) by 923,192 visits
(0.58518%). The separate version costs 1,235,064 more (0.78287%).
Removing the reuse polls cuts retry sensitivity, with no measured
device timing credit.

| Direct visits, including setup | Fixed separate | Alternating separate | Alternating combined |
| --- | ---: | ---: | ---: |
| 32 carry blocks | 37,904,480 | 37,931,744 | 37,931,744 |
| 44 column blocks | 52,965,704 | 54,173,504 | 53,861,632 |
| Middle | 66,891,776 | 66,891,776 | 66,891,776 |
| Step | 157,761,960 | 158,997,024 | 158,685,152 |
| Block barriers outside the initial grid sync | 19,424 | 19,424 | 16,652 |
| Warp waits | 9,640 | 6,912 | 6,912 |
| Additional visits for one failure at every wait | 145,896 | 121,344 | 121,344 |

## Counting convention

Count a PC once when a warp visits it, including predicated-off
instructions. At a branch that only some lanes take, visit the active
subset's body and the common join once. Take the converged vote and
shuffle routes. Count PCs 0–7 and 67–69 for all warps, excluding
the grid synchronization body at 8–66. Omit launches and the interval
exit, as in the [flat baseline](gfn_skip_rotor.md#compiled-paths).
The separate and combined reductions against flat's 161,537,696
visits are 1.57280% and 1.76587%.

Each block has 16 warps. Setup beyond the 11 common visits per warp
costs 867 visits per carry block and 800 per column block. Both banks
use the same paths. The table shows warp zero / each other warp.

| Iteration | Separate | Combined |
| --- | ---: | ---: |
| Carry 0 | 574 / 574 | 574 / 574 |
| Carry 1–126 | 599 / 577 | 599 / 577 |
| Carry 127 | 571 / 571 | 571 / 571 |
| Column 0, inverse only | 626 / 616 | 624 / 614 |
| Column 1–63, inverse then forward | 1,219 / 1,200 | 1,212 / 1,193 |
| Column 64, forward only | 607 / 598 | 607 / 598 |

Combining saves two visits per warp at startup and seven in each
of the 63 paired passes. This gives 311,872 visits and 2,772 block
barriers saved. The separate loop includes a compulsory yield in
its back edge at 2,410–2,414 on every nonfinal iteration, or
45,056 yield instructions even with immediate success. Each extra
trip around that scheduler loop adds six visits.

## Emitted handoffs

The compiler reports 64 registers per thread, 32 KiB of shared
memory per block, zero stack and zero spill traffic for all eight
pipelines. The independent resource listing agrees. Two 512-thread
blocks use 65,536 registers and 64 KiB. The native checker also
rejects local load or store instructions. PCs below index 16-byte
instructions relative to the pipeline entry. Ranges give the first
and last access, including intervening arithmetic.

| Operation | Separate | Combined |
| --- | --- | --- |
| Clear 96 counters, first and last direct grid barriers | 7, 16, 66 | 7, 16, 66 |
| Held upper pieces and tile zero acquisitions | 88, 125 | 88, 125 |
| Eleven held loads, then initial carry barrier | 168–258, 525 | 168–258, 525 |
| Regular inverse acquire, carry pre-read barrier | 551, 568 | 551, 568 |
| Carry loads, parity store, carry stores | 576–590, 935, 1,117–1,127 | 576–590, 935, 1,117–1,127 |
| Carry gather, fence, error barrier, publication | 1,131, 1,132, 1,134, 1,135 | 1,131, 1,132, 1,134, 1,135 |
| Wide inverse loads, inverse transpose | 1,213–1,233, 1,477 | 1,214–1,233, 1,477 |
| Narrow inverse stores | 1,760–1,786 | 1,766–1,786 |
| Inverse gather, fence, error barrier, publication | 1,793, 1,802, 1,803, 1,804 | 1,807, 1,821, 1,822, 1,823 |
| Carry acquire, forward pre-read barrier | 1,810, 1,827 | 1,790, 1,807 |
| Narrow forward loads, forward transpose | 1,847–1,863, 2,146 | 1,847–1,868, 2,137 |
| Last shared read, wide forward stores | 2,259, 2,391–2,406 | 2,225, 2,389–2,404 |

Inverse flags start at scratch word 0xb0000 and 0xb0020 for the
two banks. Bootstrap warp zero acquires eleven odd indices from word
0xb0021 at stride two. Warp one acquires the 22 pieces of tile zero.
Carry tiles 1–126 select bank `t & 1` and generation `(t+3) >> 1`.
Both versions keep that wait before the carry loads. Carry publishes
generation `t+1` to flags beginning at word 0xb0040.

For a column block let `t = 2*i − bank`. Its forward warp zero
acquires all 32 carry groups at generation `t` for `i > 0`. Its
inverse leader publishes `i+1` for `i < 64`. A branch skips ten
sites for nonleader warps. Warp zero executes the release under a
one-lane mask and rejoins at BSYNC. In combined mode the common
barrier at 1,807 also protects the final forward-only pass.
The [schedule](gfn_skip_relay.md) covers address ownership and
logical progress separately.

## Retry sensitivity

There are 4,096 partial waits with 11 or 22 active lanes, plus
2,816 full waits. A single successful pass reads 179,872 active
words across 23,552 aligned 32-byte sectors at the instruction
level. The held stride-two pattern spans three sectors, as do
the contiguous 22-word waits. Each full wait spans four.

The shortest failed poll adds 20 visits for a partial warp or 14
for a full warp, including one yield. Each further yield loop
adds six. The fixed version also has 2,728 single-leader waits
at nine visits per failure. With equal aggregate failures on the
retained waits and equal extra yields, alternating combined saves
visits only after 102,577 failed single-leader polls in the fixed
version. The separate threshold is 137,230.

If every wait fails equally often across both schedules, combined
first beats fixed separate at 38 failures per wait and separate
at 51. Both have already lost the direct-visit advantage against
flat by then, at 24 and 21 failures respectively. Different retry
distributions, fence latencies and device scheduling can change
the elapsed ordering.

Run `python -B gfn_skip_relay_counts.py COMPILED_DIRECTORY` in the
[offline environment](gfn_skip_divide8_native.md#reproduction). The
December 21, 2026 single-thread M4 replay took 1.16 s user CPU,
0.12 s system and 1.36 s elapsed, with peak RSS 83,165,184 bytes.
Listing exploration and development checks were additional.
