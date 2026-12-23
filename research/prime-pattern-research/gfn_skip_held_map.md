# Bootstrap signs and fourth-slot lifetime

## Protocol · December 21, 2026

Check [the generated slot variant](gfn_skip_held.py) at both
benchmark bases. Reconstruct its final-root constants separately
and test all 1,024 predecessor lanes per launch. Include a
rounded high-product tie, the two crossings between halves,
orientation changes and wrong table choices. Trace all 76 block
roles over 130 epochs. Check the lifetime of every scratch and
wide tile, aliasing, the early bootstrap reads and the two
late uses of the held tile. Damage the slot rules. Compare
nominal memory references with the wide held layout. No GPU,
VM or transfer timing.

## Result · December 21, 2026

The [verifier](gfn_skip_held_map.py) matched all **9,760 port
records per timing base**. It pins both seven-file source sets
and compiles the emitted column and carry dispatch with a
recorder in place of each arithmetic call. An independent
state model compares the epoch, block, operation, whole-image
or row coordinate and scratch offset. Every block reached 129
grid synchronization points. The trace checks address selection
and lifetimes. [The signed inverse replay](gfn_skip_back_map.md)
checks individual physical outputs.

### Predecessors and signs

For carry block b from 0 to 31 and startup lane l from 0 to 31,
let \(p=(16b+\lfloor l/2\rfloor-1)\bmod512\). The compact input
is at field offset \(32p+30+(l\bmod2)\). The first six fields
use degree \(6+(l\bmod2)\), the last five degree zero. Select
the upper root when \(p\ge256\), with orientation bit
\(\lfloor p/16\rfloor\bmod2\). The lower root is independent
of that bit. This covers 11,264 distinct input words.

* 990 lanes can use the current block's roots.
* The first two lanes of blocks 17 through 31 need opposite
  upper roots. That accounts for 30 lanes.
* The first two lanes of blocks 0 and 16 cross arms. Their
  source rows are 511 and 255. Ignoring all 34 exceptions
  changes 374 root choices at either base.

A signed root is a pair \((w,t)\) with \(t\) the nearest
integer to \(2^{32}w/q\). The rounded result is
\(D(x)=xw-q\lfloor xt/2^{32}+1/2\rfloor\). If
\(xt\bmod2^{32}=2^{31}\), the results for the root and its
negative sum to \(-q\). Negating the already rounded word
would miss that correction. Among the 17 relevant upper roots,
the verifier constructed positive signed tie inputs for ten
at shift one and eight at shift four. At shift one, field
1,103,626,241 and degree six, \(x=2^{30}\) gives
−603,724,269 and −499,901,972. Both satisfy the signed cap.

### Slot and wide lifetimes

Each inverse or forward pass partitions every field into two
16-column groups. Each carry or bootstrap partitions the
512 rows into 32 groups of 16. Counts in the table are per
cooperative launch.

| Role | Epoch | Scratch operation | Block visits |
| --- | --- | --- | ---: |
| Regular inverse for t=0…126 | t | Write raw tile in t mod 3 | 2,794 |
| Held inverse for t=127 | 0 | Write raw tile in slot 3 | 22 |
| Bootstrap | 1 | Read last two columns of slot 3 | 32 |
| Carry | t+1 | Replace raw tile in its slot | 4,096 |
| Forward | t+2 | Read carried tile and release slot | 2,816 |

The wide array starts with the unconsumed input to each
inverse. A forward may publish a wide tile only after its
inverse has read it. Each epoch accesses distinct wide tiles
and distinct scratch slots across roles. In epoch one the
regular inverse, carry and bootstrap use slots 1, 0 and 3.
The held tile remains live from epoch zero through the
carry at 128 and the final forward at 129. The replay ended
with every output published once and every slot free.

Five mutations failed. They aliased the held output with slot
1, read slot 0 during bootstrap, used the periodic slot at the
last carry or last forward, or allocated only three slots.

### Memory accounting

The fourth slot adds 180,224 words, or 704 KiB. Allocate
720,896 32-bit scratch words in total. The comparison against
the raw wide variant moves the 704 KiB held inverse write,
704 KiB held carry read and 44 KiB of predecessor reads to
compact addresses. Both schedules have 553,693,184 bytes of
logical data references per launch, six complete eleven-field
images plus the extra predecessor reads. This excludes roots,
draws, parity and shared traffic. Packing changes the row
stride from 16 KiB to 128 bytes. Each predecessor pair still
occupies one 32-byte sector at either pitch. Cache behavior
requires device measurements.

## Reproduction

Use the [single-thread offline environment](gfn_skip_divide8_native.md#reproduction)
with gfn_skip_held_map.py. Both staged dispatches are regenerated
in memory. The final M4 replay including host compilation used
1.13 CPU seconds and 1.51 elapsed seconds, peak RSS 79,921,152
bytes. The earlier source inspections and model-only run are
additional.
