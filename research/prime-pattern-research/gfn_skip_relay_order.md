# Alternating owners and shared transpose storage

## Result · December 21, 2026

Both [column schedules](gfn_skip_relay.cuh) passed the independent
[order checker](gfn_skip_relay_order.py). Each of the five acyclic
variants completed 32,032 modeled events and all 186,770
[physical access checks](gfn_skip_signal_order.md). Combining both
the column and carry waits would deadlock at the first carry.

Run `nice -n 19 python3 -B gfn_skip_relay_order.py`. One Python 3.12
process checked all eight combinations in 2.03 s user CPU, 0.07 s
system CPU and 2.27 s elapsed, with peak RSS 120,963,072 bytes.

## Exclusive ownership without a post-forward block barrier

The forward's last shared loads and the next inverse's first shared
stores both use stride 16. Write the logical lane as `16j+k`, with
`0 ≤ k < 16`. For digit d and a four-bit mask m the XOR of the two
slot expressions gives the physical address

```
r = 256*j + 16*(m XOR d) + k
address = r XOR (r >> 4) XOR ((r >> 12) << 4)
```

The three fields of r occupy disjoint bits. The digit XOR follows
from linearity of the shift and XOR in the slot function. The extra
term copies logical lane bit 8 into address bit 4. The transform
is triangular with unit diagonal. Recovering bits from 12 down to
0 uniquely recovers r. Each mask permutes just the digit field.
Consequently both operations give each thread the same 16 words
and give every word exactly one owner. Enumerating the two masks
and all 512 lanes verified all 8,192 words. Changing the inverse
stride to 256 changes 7,680 owners. Swapping adjacent logical lanes
changes all 8,192.

For every piece and every forward tile x from 0 through 123 the same
block next runs inverse x+3. The forward transpose barrier gathers
all global reads of that scratch slot before it can be reused. After
the barrier each thread finishes its own shared loads before writing
those same words in the next inverse. The inverse transpose gathers
all threads again before the narrow stores. The graph allows the
next wide load to overlap other threads' preceding forward outputs
for all 2,728 such transitions. The two wide tiles are distinct.

## Startup and drain

* Bank A starts with inverse 0, bank B with held inverse 127.
  Their first successors are inverses 2 and 1. A block barrier
  after each startup inverse protects shared storage on these
  inverse-to-inverse transitions.
* Warp zero in each carry group acquires generation 1 in bank B's
  eleven high halves, then synchronizes before reading columns
  30 and 31. Warp one acquires generation 1 of all A pieces.
  Initialization joins both. For tiles 1–126 the carry waits for
  bank `t & 1` at generation `(t+3)//2`. Each held writer and
  every bootstrap reader precedes every carry group at tile 3.
  The final overwrite therefore covers the low halves and the
  row-511 wrap, including cases where bootstrap read another
  group's words. Tile 127 uses slot 3 exclusively.
* Iteration 64 drains forwards 127 and 126 on A and B respectively.
  Each waits for all 32 carry groups and executes its input barrier.
  This barrier also separates consecutive forwards 125 and 127,
  and 124 and 126, whose shared layouts can have different owners.

## Progress and adverse schedules

The checker constructs the column and carry dependencies separately,
then runs all enabled events until completion or a stall. Only then
does it compute the ancestor sets. Early columns acquire C(t−1) at
the barrier before publishing I(t). Combined carry acquires I(t)
before publishing C(t−1). The live dispatch always uses separate
carry waits. The mixed-bank and combined-carry rows below test
other placements of those dependencies.

| Banks waiting early | Separate carry | Combined carry |
| --- | --- | --- |
| Neither | Pass | Pass |
| A | Pass | Blocks at C1, 44,352 short cycles |
| B | Pass | Blocks at C0, 44,352 short cycles |
| Both | Pass | Blocks at C0, 88,704 short cycles |

For each early bank there are 63 affected inverse tiles, 22 pieces
and 32 carry groups. Each combination gives one four-edge cycle
through the inverse barrier, inverse publication, carry barrier
and carry publication. Six further controls per passing schedule
detected the wrong boot half, wrong initial bank, stale odd generation,
lost startup or drain barrier ordering, and a missing last carry group.

The two implemented schedules both require 6,912 single-writer
publications, 6,912 poll groups, 179,872 individual flag observations
and 23,552 read sectors at one poll. This removes 2,728 of each
relative to [fixed roles](gfn_skip_held_flags.md#four-slot-order-check).
Early acquisition on both banks merges 63 block barriers in each
of 44 column blocks, reducing the total from 19,424 to 16,652,
excluding the common initialization grid barrier.

The proof assumes an initialized private flag array, device-scope
release and acquire operations, fair resident execution and the
specified block and warp barriers. Producers publish increasing
generations. A delayed forward poll may already see carry generation
2 when it needs 1, so every wait accepts later generations. Device
instruction ordering, arithmetic and elapsed time require separate
verification.
