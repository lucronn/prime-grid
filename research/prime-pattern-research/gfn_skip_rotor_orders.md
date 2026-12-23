# Delayed block handoffs on the four-slot ring

## Protocol · December 21, 2026

Replay the [flat tile layout](gfn_skip_rotor.md) under the proposed
[per-block generation protocol](gfn_skip_held_flags.md#four-slot-order-check).
Use a separate stream of operations for each of the 76 resident
blocks. Run each stream until a wait or a bounded scheduling quantum.
Derive slot reuse from the physical addresses and check live data
at the intersection of a 16-row group and a 16-column piece. Keep
the last such access separate from the rest of the block.

* Make each producer family outrun a consumer. Require an equality
  wait to strand the launch with every unfinished block blocked.
  Resume that same state with greater-or-equal waits and require
  correct final data and complete handoff counts.
* Delay the last access of a held inverse, regular inverse, carry
  and forward read. Include the last regular reuse and final
  carry. Publish early in a negative control and require a specific
  data conflict. Repeat with the publication after the whole block.
  Check premature consumer access and stale launch flags too.
* Delay a read of tile 124 until carry 127 finishes. Require that
  order to work using the separate fourth slot. Exercise reverse
  and shuffled schedules and require complete drains.

This host experiment tests ordering under coherent device-scope
acquire and release operations and progress of every resident
block. The measured worker uses grid synchronization. These tests
contribute zero timing or discovery credit.

## Execution model

The [replay](gfn_skip_rotor_orders.py) constructs the block streams
directly from the 128 tiles. It uses the low unsigned product by
`0xaad60000`, checks all slot indices and remembers the previous
occupant of each slot. For every later inverse using that slot, its
own forward block must have read that occupant. Forward blocks
publish only the reads with a future reuse. The startup inverse
shares the forward producer's word. Each launch starts at zero.

A positive tag t+1 identifies the inverse of tile t. Its owning
carry group converts it to −(t+1). The forward read consumes that
tag and frees the cell at the shared transpose. The wide output
has its own later operation. A bootstrap checks the previous and
current row groups of each upper half, including the wrap to group
31. The 32 row edges must each advance through all 128 carries.
Each handoff tests the flags together and counts a waited word once
on success. The model exposes a delayed group of accesses on the
producer side and can admit an early warp on the consumer side.
It abstracts lane arithmetic, cache behavior and polling costs.

## Missed generations

In ascending block order with up to 16 progress steps per turn,
requiring equality on any one family strands all 76 blocks. Each
row below lists the consumers whose requested generation had
already passed. The other blocks were waiting for future releases.

| Producer flag tested for equality | Consumers that missed it | Needed | Seen |
| --- | ---: | ---: | ---: |
| Inverse | 32 carry groups | 1 | 3 |
| Carry | 22 forward pieces | 1 | 3 |
| Forward | 22 inverse pieces | 2 | 4 |

All three launches drained after changing only the predicate to
`>=`. The simulator kept the suspended iterators, flags, live
scratch tags and partially completed outputs. Monotonic releases
by one block order the earlier contents before a later acquisition.
Each successful launch reached generations 127, 128 and 125 for
inverse, carry and forward respectively. All 2,816 wide pieces
finished, all scratch cells drained and the independent totals
matched the [static schedule](gfn_skip_held_flags.md#four-slot-order-check)
at 182,600 waited words and 9,640 publications.

## Delayed accesses

Delay the final access by 96 scheduling steps. With an early
publication the affected cell is piece 21, row group 31 in all
six cases. Delaying publication until every access completes
restores a clean drain on the same schedule.

| Producer delayed | First conflicting operation | Expected tag | Found |
| --- | --- | ---: | ---: |
| Held inverse 127 | Bootstrap of group 0 | 128 | 0 |
| Inverse 0 | Carry 0 | 1 | 0 |
| Carry 0 | Forward read 0 | −1 | 1 |
| Forward read 0 | Inverse 3 | 0 | −1 |
| Forward read 123 | Inverse 126 | 0 | −124 |
| Carry 127 | Forward read 127 | −128 | 128 |

Without the post-acquisition block barrier a non-polling warp in
carry group 31 can read the delayed inverse 0 before its flag is
ready. With stale flags from the preceding launch, reverse order
lets the first bootstrap read an empty cell in piece 1, group 30.
Resetting the words and enforcing the barrier pass both controls.

Under one step per turn, the last carry of group 31 completed
while the read of tile 124 in piece 21 was suspended between
its first 31 row groups and its final group. The pending tag
−125 in slot 2 survived carry 127 in slot 3.

Finally, shuffling the block order each sweep with seed 20261221
gave 87,400 / 111,361 / 120,780 successful word acquisitions above
their thresholds for quanta 1 / 4 / 16 on Python 3.14.6. These
counts describe the constructed interleavings. A physical test
must establish memory ordering, cooperative residency and progress.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3 -B gfn_skip_rotor_orders.py
~~~

The final M4 run used 0.50 CPU seconds, 0.51 seconds elapsed and
19,251,200 bytes peak RSS. Including two development runs, CPU
time was 1.55 seconds. The replay uses the standard library on
one CPU with zero GPU or cloud usage.
