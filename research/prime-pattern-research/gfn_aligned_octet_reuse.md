# Keeping short-lived column data in the work image

## Predictions before testing

Use the [minimum-scratch schedule](gfn_aligned_octet_placement.md#a-minimum-scratch-bound-for-a-run-of-carries)
with the same inverse, carry and forward counts. Keep **all**
22 field halves per tile at their final wide addresses at every
stage. A column half reads the whole input before it stores.
Each carry lane reads all fields for a single digit and its
exchange uses the shared predecessor. The carried result
replaces the inverse at the same index. Forward completes
in place. Keep the seam read in epoch two. Charge every
load and store including the two ends of the trace.

With a single address per task, a gap between two successive
visits that evicts all 1,024 sectors costs one extra dirty
drain and one extra fill, or 1/16 MiB. The first wide read
and last drain are compulsory. The held tile adds a separate
long gap. Even if all long gaps miss, a method avoiding all
but four delayed tasks per carry could add only about 32 MiB
to the streaming limit, small compared with the 79 MiB
allowance at run ten.

Test FIFO first to isolate the address change. A second arm
reserves up to 22 tasks of each carry tile for inverse in the
immediately preceding epoch, and independently up to 22 for
forward in the next epoch. Use the remaining capacity to
complete the earliest outstanding inverse deadlines and
oldest forward backlogs. This allows a few tasks to remain
idle for much longer. Count delayed tasks on each side and
prove whether the lower bound is attained. Check ownership
and grid dependencies, including the final tile. The
[compressed LRU](gfn_aligned_octet_lru.md) and direct sector
replays must agree for any preferred design.

Use runs seven through ten with the two-task preload.
Reproduce the increasing-stack control at 3.5 MiB phase.
Retain the earlier critical loads and test both new arms
first at that size and order. Advance positive margins to
all six cases and both bandwidth conversions. Require a
positive minimum at full conversion after the 122.9312 µs
charge before testing address-specific set mappings. Prefer
the largest minimum at full conversion. Disclose all misses.
A pass justifies further host work. Native prices require
measured validation. No candidate selection changes here.

## First panel and address test

For each tile with carry epoch e, at most the count of
inverses at e−1 can be adjacent, capped at 22. The analogous
forward cap is the count at e+1. The contributing epochs on
each side are distinct, so summing these deficiencies
bounds the total number of delayed tasks. Leave tile 127
out of the inverse count. Reserve the suffix of each
ordinary tile at e−1 and prefix of each tile at e+1, then
fill the remaining positions in task order. All precedence
checks passed, attaining both bounds at once. A larger
number of short delays can still be cheaper than fewer
long delays. In the FIFO arm every ordinary gap lasts
only one or two epochs.

| Run | Arm | Delayed I / F | Longest gap | 3.5 MiB phase traffic | Least margin at full conversion, µs |
| ---: | --- | ---: | ---: | ---: | ---: |
| 7 | FIFO | 350 / 348 | 2 | 357.391 | 182.169 |
| 7 | Reserved | 218 / 216 | 4 | 370.141 | 140.389 |
| 8 | FIFO | 416 / 414 | 2 | 361.137 | 213.157 |
| 8 | Reserved | 224 / 222 | 4 | 374.517 | 169.313 |
| 9 | FIFO | 454 / 452 | 2 | 370.889 | 195.622 |
| 9 | Reserved | 226 / 224 | 5 | 375.915 | 179.153 |
| 10 | FIFO | 530 / 528 | 2 | 378.766 | 198.655 |
| 10 | Reserved | 230 / 228 | 5 | 378.317 | 200.124 |

All 48 comparisons passed at both conversions under
fully associative LRU. Check the winning eight-run FIFO
with the [literal sector simulator](gfn_warp_ring.cpp).
Require independent construction of all roles, agreement
on separate fills and drains, and reproduction of all
18 [three-slot controls](gfn_ring_duplex.md#modeled-traffic).
Stress the physical order with 8,192 sets and 16, 14 and
12 ways under the previous low, XOR and multiplicative
maps. Compare like for like, both orders, full and
quarter conversion. Keep the original 176 MiB middle
charge and no root traffic in this panel.

Predict a problem with low indexing on the original
field-major placement. Each 32-word row within a tile
uses four sectors. Advancing a row by 512 sectors uses
only 16 distinct starting sets. Field offsets are
multiples of 8,192 sectors. Try a second bijection, with
a contiguous 32-word row and a stride of 16,384 words
between fields within one tile. The order from outer
to inner is tile, field, row, column. Put draws after
the work buffer in both designs. Each warp of the middle
transform stays within one 32-word group at each
register index. Require exact physical address coverage
and a positive minimum over all cases before advancing
a layout. Record every failure. A new memory order also
requires an audit of the middle transform and end slices.

## Physical result

The [literal replay](gfn_aligned_octet_reuse.h) reconstructed
the eight-run FIFO separately, rejected a late inverse,
covered each of the 3,014,656 sectors of work and draws
once in each address map and matched every original
control to rounding. Fills and drains both agreed exactly
with the compressed run at all three fully associative
capacities. Each trace covers 708.1875 MiB issued,
including the middle. The following are the smallest
margins above the screening charge in µs over the two
orders at full conversion.

| Index | Ways | Original wide | Tile first |
| --- | ---: | ---: | ---: |
| Fully associative equivalent | 16 | 225.433 | 225.433 |
| Fully associative equivalent | 14 | 213.157 | 213.157 |
| Fully associative equivalent | 12 | 415.487 | 415.487 |
| Low bits | 16 | −894.686 | 245.983 |
| Low bits | 14 | −893.954 | 246.385 |
| Low bits | 12 | −893.670 | 158.406 |
| XOR | 16 | 139.812 | 279.159 |
| XOR | 14 | −335.455 | 422.128 |
| XOR | 12 | 179.157 | 531.886 |
| Multiplicative | 16 | 235.445 | 241.548 |
| Multiplicative | 14 | 302.577 | 323.227 |
| Multiplicative | 12 | 458.684 | 496.143 |

The last multiplicative row uses a matched 12-way cache.
With tile first the phase count was 395.66406 MiB against
486.89218, and striped 360.53427 against 445.89859.
The seven
full-conversion misses in field-major order were all six
low-bit cases and XOR with 14 ways in phase order. All
six low-bit cases also missed at quarter conversion. The
tile-first placement passed all 24 required comparisons.
Its worst additional traffic at matching capacity was
17.70487 MiB with 12 ways and low-bit phase order, so
the remaining margin at quarter conversion was 201.918 µs.
The order of issue, replacement policy, table traffic
and address hash on a T4 remain uncertain.

The generated middle transform exchanges bits 3 and 5 of
the lane index. This corrects the initial prediction about
one group per warp above. A warp spans **two** 32-word
groups in both physical layouts. Check the exact sector
counts and access widths in the next test. The tile-first
buffer requires no copy if the first forward converts from
field order and the final two-halo carry converts back.
The last inverse must stay in tile order through that
carry. Changing order during an in-place column transform
could overwrite another block's live input.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_aligned_octet_reuse.py
~~~

The [driver](gfn_aligned_octet_reuse.py) took 12.95 CPU /
13.78 wall seconds, 128,188,416 bytes peak RSS, on one
low-priority M4 thread. Including the initial compressed
comparison gives 15.67 CPU / 16.54 wall. No device use.
