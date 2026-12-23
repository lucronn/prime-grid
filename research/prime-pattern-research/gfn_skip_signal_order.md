# Ordering of separate and combined carry waits

## Result · December 21, 2026

Both placements in the [cooperative dispatch](gfn_skip_signal.cuh)
passed 186,770 required access orders each. Combining the waits saves
126 block barriers per carry block, or 4,032 across the grid. It also
makes 88,704 pairs of operations dependent. Every one of the 22 inverse
pieces of tile `t+1` must finish before each of the 32 carry blocks
can publish tile `t`, for `0 ≤ t ≤ 125`. The separate schedule
permits either order in all those pairs. The net timing effect is open.

Run `nice -n 19 python3 -B gfn_skip_signal_order.py`. The
[checker](gfn_skip_signal_order.py) ran both schedules in one process
on Python 3.12 in 0.32 s user CPU, 0.02 s system CPU and 0.38 s elapsed,
with peak RSS 71,352,320 bytes.

## Model

The graph starts after the initialization grid barrier. The 96 flag
words are zero and private to this launch. Each live word has one publishing
leader. A device acquire observing at least the requested generation
covers the corresponding release and its predecessors. The model assumes
the [generated column helpers](gfn_skip_signal.py) use that ordering,
all participating warp lanes converge, and all block barriers fan out
the acquire or gather the stores as specified.

Each graph has 23,562 events. An event records the union of its immediate
predecessors and their ancestor sets. Construction only accepts edges
from existing events, which witnesses acyclicity. An ancestor precedes
the event in every topological ordering. The checker gives siblings no
order by construction. It tracks a column piece as a field and a
16-column half, and a carry group as 16 full rows across all fields.

* The 22 held writes and 32 bootstrap reads use the fourth slot.
  Warp zero acquires only the eleven high halves before reading
  columns 30 and 31. Warp one may acquire the first 22 regular
  inverse pieces concurrently. The final initialization barrier
  joins both before the first carry.
* Each of the 2,794 regular inverses has an early wide load and
  a narrow store. The matching forward read three tiles back
  precedes the store. The load may occur before that read, and the
  store may overlap the previous forward's wide output.
* Each of the 4,096 carries has a work event, a post-store barrier
  and a leader publication. In combined mode the next inverse
  acquisition feeds the current barrier. Other warps may start the
  next carry before the leader publishes. The leader must reach
  the following barrier. In separate mode the additional pre-read
  barrier also includes the leader. Both schedules omit the pre-read
  wait for tile 127.
* Each of the 2,816 forwards has an input read and a wide output.
  The read follows all 32 carry releases and the preceding shared
  transpose uses. The read barrier permits publication before the
  wide output, with the next input barrier protecting shared reuse.

| Required order | Checks per schedule |
| --- | ---: |
| Regular wide load before wide overwrite | 2,794 |
| Inverse stores before carry inputs, including held halves | 90,112 |
| Carry output before forward read | 90,112 |
| Prior forward read before regular slot reuse | 2,728 |
| Bootstrap reader before final carry in every group | 1,024 |
| Total | 186,770 |

The three regular slots end with tiles 126, 125 and 124. The fourth
slot stays private to 127. In both graphs the read of 124 and the
last carry are unordered in all 704 piece/group pairs. The
[four-slot map](gfn_skip_held_flags.md#four-slot-order-check)
also checks the per-lane carry offsets and the wrap from row zero
to the preceding row 511.

## Adverse schedules

For each of eight mutations the checker walks the modified dependencies
backward from the affected access. Losing the producer as an ancestor
means at least one schedule can execute that access first. Both variants
detected the wrong bootstrap half, loss of the row-wrap dependency,
a missing warp-one acquisition, early inverse, forward and carry
publications, a stale final reuse generation and a missing final row.

An extra wait for forward tile 2 by inverse tile 3 would deadlock
combined mode. Carry tile 2 already waits for inverse tile 3 before
publishing, and the forward read needs that publication. The actual
tile 3 wait targets forward tile 0. Waiting for forward tile 3 from
its own inverse creates a cycle in both schedules.

This is an independent phase model. Its scope excludes arithmetic,
emitted instruction order, spills, resident warp progress and
elapsed savings on hardware.
