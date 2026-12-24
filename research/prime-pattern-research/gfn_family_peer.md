# Which blocks actually have to wait for one another?

## Protocol · December 24, 2026

The [deployed staged pipeline](gfn_family_column_middle.md)
performs 141 grid barriers per mixed square. The
[ownership argument](gfn_family_column_local.py) needs every
cut when only grid barriers can communicate between blocks.
Test a different synchronization mechanism on exactly the
same 40 blocks and 142 epochs. The earlier [four-slot
signals](gfn_skip_signal.md) have different storage lifetimes.

* Use a node for both halves of a block's epoch. Keep block
  order. Derive the required edges from every inverse half
  through each carry group to each forward half. Include the
  first carry's two preceding digits, its shared state and
  the final tile's overwrite. Reconstruct all dependencies
  again using physical addresses and independent clocks.
* Compare the full grid, the direct edges, the transitive
  reduction and a schedule that waits only on the preceding
  epoch. Check every required edge. Count wait lanes, 32-byte
  sectors, issuing warps at one successful poll and nonempty
  publications. Try packing the predecessor masks into the
  five spare dispatch bits plus a constant table. Require a
  decodable plan within the 64 KiB constant budget and unchanged
  arithmetic, field slots and memory layout. Test missing,
  premature and stale signals, a broken bootstrap dependency
  and faster producers advancing past an exact-match wait.
* Check sensitivity to per-epoch work and signaling overhead.
  Charge both halves in a simple serial work model, with
  separate equal-cost, column-heavy and carry-heavy cases.
  Keep the final drain. Compare with the two [empty-grid
  rates](gfn_skip_rotor_critical.md#synchronization-sensitivity)
  and calculate the net time needed to save 1% on the
  [current reference](gfn_family_ordinal_t4.md) at fixed
  quota and fees. These are diagnostics. Require matched
  connected device timings with all checks before changing
  campaign prices.
* One low-priority local thread. Use only the public generator
  and existing schedule. No GPU, cloud or candidate labels.

## Device prototype protocol after checking the schedule

The preceding-epoch plan uses 26 encodings including a
publication flag. Put two mask words per entry in existing
dispatch padding and target a standalone staged kernel on
both multipliers. Give each launch its own 40-word progress
buffer and one cooperative initialization barrier. Keep a
separate publishing warp and consumer warps. Count the
remaining barrier and age checks in Clang virtual assembly.
Check both extremes of the alternative fourth-power layout
as well as the priced control. The generated kernels must
preserve the root, transpose, seed, parity and carry paths.
A successful frontend check qualifies a design for further
testing. The device compiler, occupancy, behavior under load
and protected runs are separate tests.

## Results

The [schedule generator](gfn_family_peer.py) encoded all
5,680 block jobs in **26 signal patterns**. The [prototype](gfn_family_peer_device.py)
uses one cooperative reset in place of 141 grid handoffs,
with two block barriers per internal boundary and explicit
peer signals. One successful poll per dependency costs
135,301 lane reads and 4,449 stores before resets and retries.
The measured quantity is the instruction and address trace
on the host. Actual device traffic and elapsed time are open.

The [critical path](gfn_family_peer_cost.py) has the same
arithmetic cost as the grid path whenever the forward job
cost is at most the inverse plus carry cost in the model
below. This includes both earlier native instruction proxies.
A practical saving in that range would have to come from
synchronization costs or effects outside this model. The
device test needs to recover **57.467 µs net** per internal
pipeline launch for a 1% reduction of the fixed reference
budget, holding all other fees fixed.

### Required order

The [original table](gfn_family_column_slots.md) and generated
24,320-byte remapping reproduce the padded digest
`add347b9ffb9317adbeddcc07f7905ef01284a13689814da9d65f10819e6a197`.
One node combines a block's column and carry work in one
epoch. Keep all local predecessor edges implicit. For every
one of the 128 tiles, the 22 inverse half-fields feed all
32 carry groups, which feed all 22 forward half-fields.
Each group advances in order through the tiles. Source,
destination and bootstrap positions follow the
[physical address analysis](gfn_discovery_shift_order.py).

Carry zero in group g also reads the two previous words of
each of its 16 rows across all eleven fields. The source is
the high half of the final tile, at the previous row modulo
512. Require all eleven high inverses first. Before writing
the last tile in group g, wait for carry zero of group
$(g+1)\bmod32$ to finish reading it. Local order already
protects reads inside the same group. This last edge is
redundant after transitive reduction. It remains a required
check on the resulting graph.

The [second checker](gfn_family_peer_check.py) uses an array
of 40 latest observed epochs per node. It decodes physical
word offsets, verifies the two root slots against their tags,
partitions the 23,068,672 words into 90,112 disjoint 16 by 16
regions and visits all 11,264 literal seed addresses. For
each region it checks inverse before carry before forward.
For each seed it checks inverse before read before overwrite.
Both the exact and the packed orders passed.

### How much synchronization is left?

For direct dependencies retain only the latest producer per
peer. All earlier producers on that block precede it. For the
exact reduction take the latest outstanding predecessor first,
adding its inclusive ancestor set to those already known via
local order. Continue in reverse node order. An unvisited
earlier node cannot imply a later node. This gives the cover
relations between blocks for this fixed partial order.

For the packed version, advance each outstanding predecessor
to the same block's job in the immediately preceding epoch.
Update the ancestor set before considering the next producer.
Later publication implies the required earlier publication by
local order. These edges go strictly forward in epoch. The
packed version can impose extra order, and sometimes a single
advanced edge now covers several old requirements.

| Order | Peer edges | Waiting jobs | Publishing jobs | Warp polls | 32 B sectors | Extra ordered pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full | 219,960 | 5,640 | 5,640 | 11,280 | 28,200 | 1,051,290 |
| Direct | 139,001 | 5,302 | 4,449 | 6,262 | 19,947 | 0 |
| Exact | 136,417 | 5,265 | 4,449 | 6,193 | 19,633 | 0 |
| Packed | 135,301 | 5,265 | 4,449 | 6,193 | 19,559 | 54,249 |

The full row shows an all-peer implementation of a grid
ordering for comparison. The installed cooperative grid
barrier uses a different protocol. All columns count logical
operations. A warp polls either IDs 8 through 39 or IDs 0
through 7. Count one 32-byte sector for each touched group
of eight adjacent flags per polling warp. The table assumes a
32-byte aligned array and one successful poll, with no spin
iterations, stores, fences or cache effects in the sector count.
The exact and direct rows would need additional age information.
All 148,772 raw cross-block dependencies were checked by
inclusion in the computed ancestor sets.

### Why 26 patterns suffice

A boundary needs a 40-bit mask of peers and one bit to
publish the current block's completed job. A block can
ignore its own mask bit. Every boundary therefore allows
two encodings differing by exactly one bit. Make each such
pair an edge. Even and odd population counts form the sides
of a bipartite graph. Find a maximum matching by augmenting
paths and a minimum vertex cover by following alternating
paths from unmatched left vertices. The script checks a
26-edge disjoint matching and a 26-vertex cover independently.
This proves optimality for the specified pairs.

The five spare bits 8 through 12 index the selected entry.
Words 144 and 145 of each of the first 26 block rows store
the two masks, with the publication bit in bit 8 of the
second word. The root tag stays at word 142. No extra
constant memory is required. The full packed digest is
`92c563be0d3662af0a6e2d5fa9f087f174d2ea994ff567a64788b179f904ca91`.
Removing the five index bits reconstructs every job exactly.

### Progress and memory visibility

A cooperative launch needs 40 resident blocks, fair progress
and a private 160-byte global buffer. Each block first clears
its own word and the grid synchronizes. Before epoch e, for
e from 1 to 141, gather the preceding job's reads and writes
at a block barrier. If required, lane 64 publishes e by a
device-scope release store. Lanes 0 through 39 poll the
selected peers with device-scope acquire loads until each
observes at least e. A second block barrier distributes
the resulting visibility before either half starts work.
The publication warp never polls. Every needed release is
enabled by completing an earlier epoch. Under the stated
progress conditions there is no cycle. A later release also
covers earlier writes through the intervening block barriers.
The final launch completion orders the last outputs before
the next consumer. A caller must keep the flag buffer exclusive
through completion and reset it on every new launch.

A randomized scheduler counted 72,825 overshoots. Equality
waits deadlocked on this trace. Stale high generations allowed
a premature read. The independent address check also rejected
a missing final-tile seed edge and a one-epoch premature
inverse signal. The instrumented C++ replay of the handoff
body checked all 5,816,320 lane visits with undefined-behavior
sanitization. It reproduced every publication and poll mask,
including self-bit suppression.

### Exact arithmetic work under fixed job costs

Give inverse, forward and carry jobs fixed nonnegative costs
$I,F,C$ and add the two halves within a block. Ignore
signaling, bootstrap surcharges and resource interference.
The grid cost is the sum of the largest cost in each epoch.
The peer cost is the longest path through mandatory edges,
including final completion of all blocks. Each triple below
gives coefficients multiplying $(I,F,C)$. Write $d=F-I$.

| Region | Grid | Exact and packed peer |
| --- | --- | --- |
| $d\le0$ | (140, 2, 128) | (140, 2, 128) |
| $0\le d\le C$ | (14, 128, 128) | (14, 128, 128) |
| $C\le d\le9C$ | (2, 140, 116) | (14, 128, 128) |
| $9C\le d\le10C$ | (2, 140, 116) | (12, 130, 110) |
| $10C\le d$ | (2, 140, 116) | (2, 140, 10) |

Each region is spanned by three nonnegative rays. For
example the fourth uses $(1,1,0),(0,9,1),(0,10,1)$. At
the sum of its three rays, dynamic programming finds a
mandatory path having the displayed counts. Its linear
cost matches the packed maximum on all three rays. Every
other packed path is linear and bounded there, so the same
inequalities hold throughout the cone. The grid proof takes
one maximizing node per epoch. The maximum possible fractional
decrease is therefore attained on a ray, **53/758** at
$(0,10,1)$. This extreme prices the inverse at zero. Equal
costs, doubled column costs and doubled carry costs give
270, 412 and 398 respectively on both schedules. The older
[visit and spacing counts](gfn_family_column_base.md)
give 140,576 and 281,508 respectively on both schedules.

### What would change the campaign estimate?

Reuse the [full interval count](gfn_family_four_handoff.md)
for the [1,582,313-job plan](gfn_family_intervals.md).
There are 661 protected intervals per eligible mixed span,
each with 1,583 internal pipeline launches. The capacity
lower bound is 490,650,619 eligible spans and the old
maximizer uses 491,049,068. One net microsecond at each
launch is worth between 16.268622 and 16.281833 conditional
T4-years. Holding the quota and fees fixed, a 1% saving
requires at least 57.4203 µs and 57.4669 µs suffices
to the displayed precision.

Removing 140 net grid synchronizations at the two empty
probe rates of 1.415535 and 2.055690 µs would recover 198.175
and 287.797 µs if fully exposed. This leaves 140.708 and
230.330 µs for replacement costs at the 1% goal, averaging
998 and 1,634 ns across the 141 boundaries. The probes
include amortized launch overhead and lack live traffic.

Clang produced 2,632 static pipeline sites against 2,589
on the control and 2,666 against 2,623 at each alternative
endpoint. Both multipliers agreed. The six comparisons
preserved the two column barriers, bootstrap barrier, warp
barrier and shuffle counts. The [frontend stub](gfn_ring_banks.py)
lowers cooperative synchronization to a block barrier.
Virtual assembly checks the instruction structure only.
Native resource limits, memory progress and elapsed savings
need a real device test. The prototype adds a kernel argument
for the buffer and has no connected host launcher yet.

## Reproduction

Use the [offline environment](gfn_family_four_even_census.md#replay)
including google-colab-cli 0.8.1 for the existing imports.
The local frontend uses Homebrew LLVM 22 and the host check
uses Apple clang++. Run separately with assertions enabled.

~~~sh
nice -n 19 python -B gfn_family_peer.py
nice -n 19 python -B gfn_family_peer_cost.py
nice -n 19 python -B gfn_family_peer_device.py
~~~

| Check | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Dependencies and controls | 2.23 | 2.25 | 178,044,928 |
| Cost proof | 1.24 | 1.27 | 121,864,192 |
| Lane replay and virtual builds | 7.92 | 8.56 | 187,203,584 |

One low-priority M4 thread per run. Pilots and replays extra.
No accelerator, cloud or new candidate results. Keep 93,490.705158
conditional T4-years at .500089126765061 modeled delivery.
