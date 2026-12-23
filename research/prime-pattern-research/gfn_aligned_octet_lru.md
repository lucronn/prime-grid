# Compressed check of the retimed carry traffic

## Independent construction · December 21, 2026

The [driver](gfn_aligned_octet_lru.py) checks the
[increasing-release stack](gfn_aligned_octet_placement.md#stack-assignment)
without importing the schedule generator or the sector simulator.
Use the same 128 tiles, 22 tasks per tile, 40 available column
blocks and 32 possible carry blocks. Assign a new scratch slot
from the top of the stack to each ordinary inverse. Release
the forward slots in increasing task order after allocation.
The last tile stays at its wide address through its carry.

For a run of k carries put \(b=18+2k\). Use
\((22-a,22-a)\) inverse and forward tasks in the gap,
\((b,a)\) at the start and \((a,b)\) at the end. Between
these endpoints use \(\lfloor(k-2)/2\rfloor\) copies of
\((18,22)\), one \((20,20)\) if k is odd, and the same
number of \((22,18)\) copies. For a maximum run r the
gap and ends require \(2\le a\le22-2r\).
The interior states are independent of a. The first
epoch preinverts a ordinary tasks and all of tile 127.
Clip forwards to availability. Epoch 2 is the first
carry after the initial gap and reads the held seam.
The checker verifies ownership, capacity and the load
for the complete fill and drain.

## One threshold for 512 rows

Use the fully associative, cold, 32-byte-sector model with
full-sector write allocation and a final dirty drain. One
tag denotes a sector position repeated across all R rows.
A 16-column field task has two tags. Every batch visits
its ordered tags once per row. In phase order each active
role is its own batch. In striped order concatenate roles
per row. All reads precede writes within each epoch.

For two consecutive batches A and B referencing tag p,
let X be the union of tags in the intervening batches.
For row j, its LRU stack distance, in sectors, is

\[
 R|X|+(R-1-j)|A\setminus X|+j|B\setminus X|
 +|(A_{>p}\cup B_{<p})\setminus X|.
\]

Here \(A_{>p}\) and \(B_{<p}\) refer to positions within
their ordered batches. The first term accounts for all rows
of intervening tags. Of the rest, the later rows in A and
earlier rows in B are disjoint. The suffix of A and prefix
of B on the current row need a union to count repeats once.
This affine function of j is below capacity on a prefix,
a suffix, all rows or none. One integer comparison or
division gives a bit mask of the hits.

The bootstrap reads one sector in each of eleven held
fields and one draw sector in the previous row. Through
the end of the initial gap only \(22+2a+2(22-a)=66\)
two-sector tasks have been touched at most, compared
with 96 fitting even at 3 MiB. The bootstrap's held
sectors all hit and its draw is cold. These tags are
then unused until well after eviction. Thus the rotated
order within this particular batch cannot change any
hit, including later reuse across the batch. The script
checks these conditions directly. A separate four-row
ordered dictionary replay retains the rotation.

Propagate a dirty mask on each tag by intersection with
the hit mask at its next visit. Charge a fill per missed
read and one drain per write to a row that lacks a
surviving dirty copy. That counts each dirty residency
once, including those still dirty when the trace ends.
Add 176 MiB for the common middle pass.

## Results

For r = 10, a = 2 at 4 MiB the independent method gives
4,104,704 fills and 4,261,888 drains in phase order,
3,877,588 fills and 5,652,472 drains striped. The totals
are 431.328125 and 466.834351 MiB. The schedule has
143 epochs, 78 peak slots and load 232,802. Both orders
agreed with explicit eviction at four rows and 224
sectors per row. At 512 rows the original a = 2
[capacity-stress minima](gfn_aligned_octet_placement.md#capacity-stress-and-next-prediction)
agree to .001 µs throughout runs seven to ten.

The additional counts use the same 3.5 MiB phase gate
with the prior 122.9312 µs requirement. The table reports
the net margin above that requirement in microseconds.
The r = 9, a = 4 case is an auxiliary check.

| Run | a = 2 | a = 4 | a = 6 | a = 8 |
| ---: | ---: | ---: | ---: | ---: |
| 7 | −10.580917 | −25.326517 | −40.072117 | −54.817717 |
| 8 | −16.162969 | −27.994969 | −39.934969 | |
| 9 | −32.271252 | −41.830052 | | |
| 10 | −61.933420 | | | |

No larger preload in this panel passes. The calculation
assumes full bandwidth conversion, the same instruction
weights, synchronization cost and empty-grid approximation
as the placement study. It grants no native speed credit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_aligned_octet_lru.py
~~~

The final single-thread M4 check took 2.73 CPU / 2.83 wall
seconds and 29,573,120 bytes peak RSS. The independent
ten-run pilot took .18 CPU / .19 wall seconds. No GPU
or cloud use.
