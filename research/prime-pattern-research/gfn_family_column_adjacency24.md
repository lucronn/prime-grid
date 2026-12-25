# How many global handoffs can retain immediate column reuse?

## Protocol before replay · December 24, 2026

The [column model](gfn_family_column_local.py) bounded retiming at
14 removed barriers with at most 467 delayed jobs. A preliminary
count and in-memory construction suggest that **six** is sharp when
all 32 upper groups carry one tile together. Check the exact count
and the proposed schedule against physical addresses. Compare to
the [49- and 61-cut schedules](gfn_family_column_waves.py) on the
same traffic model. Use the original 40 blocks with their 78
staged banks, 142 iterations and 128 carries. An inverse and
its carry, or a carry and its forward, must occupy different
groups of iterations separated by a global barrier. The first
carry needs all eleven odd halves of the last inverse as well.
Each column job is evaluated once. A delayed job has a distance
of at least two iterations from its carry.

1. Independently maximize immediate jobs over binary carry words
   and barrier subsets. Relax field placement and capacity for
   delayed jobs. Count the last-tile seed separately. Check the
   dynamic program by exhaustive smaller examples. Report lower
   bounds on delays at the first failed count, at both older
   counts and at an optimistic 1% saving threshold.
2. Build the seven carry runs of lengths 17, 19, 19, 19, 19, 19,
   16. Match all jobs to their original bank choices. Check
   actual address ownership, dependency order for arbitrary
   relative block progress, and the seed and wrap. Reject a wrong
   field, missing required cut and a duplicate. Cross-check the
   delayed edge count independently.
3. Apply both prior cache traces at 3, 3.5 and 4 MiB. Compare the
   six removed barriers to the two empty-grid probes with zero
   replacement cost. Require favorable modeled traffic in both
   orders at every capacity and a possible 1% mixed-step gain
   at the priced rate to justify a device experiment on this
   route. This is a screen for this scheduling idea. One low-
   priority CPU thread, no GPU or cloud jobs.

## Results · December 24, 2026

[Compare the two seven-barrier schedules](https://lucronn.github.io/prime-grid/schedule/).
The [replay](gfn_family_column_adjacency24.py) proves two different
limits under the protocol above. Keep the number of delayed jobs
at or below 467 and at least **135 barriers** are necessary. Allow
longer delays and **seven barriers** suffice. At seven, the least
possible peak of simultaneously live half-fields is **1,331**.
A half-field becomes live at inverse entry and is released at
forward completion. The count measures outstanding values in the
in-place data, independently of the size of any allocated buffer.

The delay argument applies to synchronized full-tile carries, in
order, with at most one carry per iteration and publication between
blocks only at global barriers. The lower bounds do not cover
recomputing columns, splitting a tile across iterations, adding
other inter-block signals or changing the arithmetic graph.

## Counting immediate jobs

Let $k$ be the number of omitted barriers, $B=141-k$, and $D$ the
number of delayed jobs among $128\cdot44=5632$. At most 40 jobs
can run in one iteration. A neighboring carry across a retained
barrier supplies at most 22 immediate jobs on its side. The 11
odd halves of the last inverse must already be ready when the
first carry starts, so the immediate input opportunity at the
last tile falls to 11. The exact lower bound in the relaxation is

$$
D \ge \max(463,\;415+8k,\;76+36k,\;44k-528).
$$

1. Count the omitted incidences at carry iterations as $L$, so a
   dropped boundary between two carries contributes two. Let $z$
   count iterations with no remaining immediate opportunities.
   The $256-L$ retained directions can contribute 18 jobs each
   plus four per distinct receiving iteration, since $18+4=22$
   and $2\cdot18+4=40$. Subtract from 5,632 to obtain
   $D\ge456+18L+4z$. If the incoming link at the last tile is
   present, add at least seven because its receiver can do at most
   11 or 33 jobs instead of 22 or 40. Otherwise $L\ge1$.
   In either case $D\ge463$.
2. The 14 blank iterations have 28 sides. Two face the outside
   and $2k-L$ face omitted boundaries. Hence at most
   $26-2k+L$ of those iterations can have an opportunity, giving
   $z\ge2k-L-12$. Substitution including the seed cost gives
   $D\ge415+8k$.
3. At least one barrier before the first carry and one after the
   last are required. These together supply at most 44 jobs.
   For each other boundary, allow 36 jobs. This covers a boundary
   touching a blank. For carry-to-carry boundaries add four more
   per distinct receiving iteration. At most 127 such iterations
   exist unless the last carry also receives, in which case the
   seed penalty of at least seven covers the extra four. Thus
   $5632-D\le44+36(B-2)+4\cdot127$. Also each of those $B-2$
   boundaries supplies at most 44, giving
   $5632-D\le44(B-1)$. These give the final two terms.

An independent dynamic program tracks carry count, the current
carry, the previous carry available across the last boundary and
the omission count. It agrees with the formula at all 140 counts
from 0 through 139. Exhaustive placement of carries and barriers
agrees for 4 through 9 iterations and every tested tile count
from 2 through the number of iterations minus two. This relaxes
placement of delayed jobs and bank constraints. Intermediate
counts can require more delays in a complete schedule.

| Omitted | Retained | Delay floor | Verified physical delays |
| ---: | ---: | ---: | ---: |
| 0 | 141 | 463 | 467 in the reference |
| 6 | 135 | 463 | 463 |
| 7 | 134 | 471 | |
| 26 | 115 | 1,012 | |
| 38 | 103 | 1,444 | |
| 49 | 92 | 1,840 | 3,055 in the earlier replay |
| 61 | 80 | 2,272 | 3,517 with the earlier 80-bank table |
| 134 | 7 | 5,368 | 5,368 in both orders |

For six omissions the construction places local boundaries before
zero-based iterations 19, 40, 61, 82, 103 and 124. It uses 78
banks and peaks at 108 live half-fields. Every physical address
and publication is checked. Three controls corrupt a bank, remove
a necessary barrier and duplicate a column. All are rejected.
The seventh omission already forces at least 471 delays.

## Why seven global barriers are necessary

The first and last groups must contain no carries. Assume at
most five groups contain carries, padding with empty groups
if necessary. For $b$ blank iterations available from one end,
the first $i$ groups of carries must have all their input jobs
issued by the end of the preceding group. Counting from the
opposite end gives the same inequality for outputs. If $x_i$
is the cumulative number of carries counted from one end, then
$x_0=0$ and $x_{i+1}\le r(x_i+b)$ for $r=40/22$.

Split the blanks before and after the middle carry group, granting
any unused blanks to either side so the total is 14. Bound the
first three groups from one side and two from the other, then
reverse sides and average. Both bounds can use all blanks on
their own side. With five groups this permits at most
$7(2r+2r^2+r^3)=113.809166\ldots$ carries. Applying integer
floors at each stage gives at most 108 after maximizing over
the 15 blank splits. There are 128 carries. Six nonempty carry
groups and two end groups therefore require at least seven barriers.

The construction has group lengths 7, 12, 22, 30, 30, 22, 12, 7.
Tile $t$ carries in iteration $t+7$ with indices starting at zero.
Reserve the first tile's 22 inputs and last tile's 22 outputs
next to each nonempty group's boundaries. The other jobs can
follow input-first order with the wrap seeds first. All 264
reserved jobs are immediate. The peak is 2,728 live half-fields.

## Why 1,331 is the minimum peak

For seven barriers write $c_1,\ldots,c_6$ for the numbers of
carries in the six interior groups. Before group 1 and after
group 6 there are at most 14 blank iterations in total. They
must supply all inputs to group 1, the 11 wrap seeds and all
outputs from group 6. Thus $22(c_1+c_6)+11\le40\cdot14$,
or $c_1+c_6\le24$. The next two deadline windows are disjoint
and add at most these 24 carry iterations. Hence
$22(c_1+c_2+c_5+c_6)+11\le40(14+24)$, allowing at most
68 outer carries. At the middle barrier all outputs of group
3 are pending, all inputs of group 4 are ready, and the 11
seeds belong to group 6. These are disjoint, requiring at
least $22(128-68)+11=1331$ live half-fields.

Use the same groups and reservations, issuing available forwards
before inverses inside each group. Each row below includes any
reserved work. The closing count is the previous count plus
inputs less outputs.

| Group length | Inputs | Outputs | Live at close |
| ---: | ---: | ---: | ---: |
| 7 | 279 | 0 | 279 |
| 12 | 480 | 0 | 759 |
| 22 | 660 | 220 | 1,199 |
| 30 | 660 | 528 | 1,331 |
| 30 | 505 | 660 | 1,176 |
| 22 | 232 | 648 | 760 |
| 12 | 0 | 480 | 280 |
| 7 | 0 | 280 | 0 |

The [group audit](gfn_family_column_waves.py) also sums each
block's maximum prefix increase within a group to allow arbitrary
relative progress. Even that upper bound reaches only 1,331.
A second independently constructed schedule with 280, 479, 660,
660, 517, 220, 0, 0 inputs and 0, 0, 220, 528, 660, 660, 480,
268 outputs also attained 1,331. Compared with the first seven-
barrier order, the reduction is 51.209677%. The 141-barrier
reference peaks at 89.

## Traffic and decision

The [LRU model](gfn_aligned_octet_lru.py) counts 32-byte sector
fills and dirty drains, including final eviction, for the
in-place data and draws. It assumes fully associative caches,
lockstep execution and two access orders. Parity traffic is
excluded. The seven-barrier construction reads the bootstrap
seeds after seven pure inverse iterations. For every rotated
tag the audit checks at least 256 distinct intervening tags
in either direction, proving both reuses cold for all three
capacities. A literal four-row replay with rotation agrees
with the compressed calculation. At 512 rows the two seven-
barrier orders both give $512(2816\cdot2\cdot6+128\cdot2+
12-264\cdot4)=16{,}898{,}048$ sectors. Each immediate job avoids
two fills and two dirty drains per row.

| Order and MiB | Reference sectors | 135 barriers | Extra µs | 7 barriers, extra µs |
| --- | ---: | ---: | ---: | ---: |
| Phase 3 | 6,698,724 | 6,846,348 | 14.7624 | 1,019.9324 |
| Phase 3.5 | 6,606,828 | 6,776,436 | 16.9608 | 1,029.1220 |
| Phase 4 | 6,330,880 | 6,712,984 | 38.2104 | 1,056.7168 |
| Striped 3 | 6,543,872 | 6,838,784 | 29.4912 | 1,035.4176 |
| Striped 3.5 | 6,330,880 | 6,735,708 | 40.4828 | 1,056.7168 |
| Striped 4 | 6,178,572 | 6,625,348 | 44.6776 | 1,071.9476 |

The times assume 320 GB/s and all differences exposed. The
[1.415535](gfn_ring_probe.md) and [2.055690](gfn_ring_split.md)
µs empty-grid probes give 8.49321–12.33414 µs for six barriers
and 189.68169–275.46246 µs for 134 if local replacements are
free. The [mixed step](gfn_family_join_pilot.md) costs an estimated
5,300.712881 µs. Even grossing 1% from synchronization alone
requires 38 or 26 omissions respectively. The constructions
fail the screen. Actual overlap and device behavior remain
unmeasured. The next candidate needs to lower traffic while
retaining enough short-range dependencies.

## Reproduction

In this directory run the checks with Python 3.12. The optional
viewer argument writes both ordered lists of physical input and
output iteration indices to the site checkout.

```sh
nice -n 19 uv run --no-project --python 3.12 --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 python -B gfn_family_column_adjacency24.py --viewer ../../schedule/paths.js
```

Final local replay took 3.59 CPU seconds, 3.66 elapsed and
88,064,000 bytes peak RSS on one low-priority M4 thread. No
device or cloud trial. The conditional campaign estimate gets
zero additional speed credit.
