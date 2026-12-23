# Two persistent column-root banks for each K block

## Offline result · December 22, 2026

Two fields per block suffice, and some block must use at least two.
The [assignment replay](gfn_family_column_slots.py) reassigned 5,607
of the 5,632 column jobs within their own epochs. Every one of the
5,680 block and epoch positions retained its original action and its
exact upper carry byte. Each field has 512 jobs and a block has 142
positions. One field per block would require at least 44 blocks.
The cooperative grid has 40. Summing the eleven peak per-epoch field
demands gives a separate lower bound of 68 field and block incidences.
The construction uses 78. Optimality applies to the maximum of two.

### Assignment

Number blocks and fields from zero. Give each block the following
ordered choices. Each seven-element sequence runs twice in order.

| Blocks | Allowed fields |
| --- | --- |
| 0–1 | 0, 10 |
| 2–3 | 1 |
| 4–17 | r, then 9 for r < 5 or 10 otherwise, for r = 2 through 8 |
| 18–19 | 0, 9 |
| 20–21 | 1, 10 |
| 22–35 | r, then 0 for r < 6 or 1 otherwise, for r = 2 through 8 |
| 36–37 | 0, 9 |
| 38–39 | 0, 10 |

Read the [K table generator](gfn_discovery_direct_kernel.py)
through the [parity kernel](gfn_discovery_parity_kernel.py). Within
each epoch an augmenting path assigns each active low 24-bit word to
a block allowing its field and having the same original action.
The high byte stays with the block. Word 142 of each existing
152-word constant row stores the two field ids in low and high
nibbles, using 15 for a missing second choice. Bit 2 of each job
selects the local bank. K uses bits 0–1 for the action and bit 3
for the half. The offset mask excludes bit 2.

The verifier reconstructed physical fields from addresses, checked
every choice, stripped the selector for the original host decoder,
compared the exact job multisets per epoch and reran the independent
[ordering checks](gfn_discovery_shift_order.py), including both
wrap predecessors. It decoded the entire proposed 24,320-byte
table. The two hashes are for little-endian padded block rows.

| Table | SHA-256 |
| --- | --- |
| K | `f482ed80f45dc28a4e4e2e6bb91df15533256f639ef1db8fd3bf810246c91342` |
| Remapped with tags | `add347b9ffb9317adbeddcc07f7905ef01284a13689814da9d65f10819e6a197` |

All 5,680 flips of the selector bit failed. The checks also rejected
a changed field tag, carry byte, action, root id and half. There are
2,816 forward, 2,816 inverse and 48 idle slots. The 141 grid barriers,
per-block carry sequence and per-epoch peak for any cost function
of action and upper role are identical. The new staging prologue,
address calculation, cache locality and shared loads need their
own costs.

### Shared memory and staging

Use a compact column-only view with the original indexing into
the first 70 eight-byte Roots and 238 sixteen-byte RootTwins of
the generated K transform. These include the modulus pair, first
root, both directions of bases 2 and 32 and their common planes.
The original twin offset is 279,712 bytes within a 2,831,232-byte
field bank. Copy both spans separately. The compact twin offset
is 560. The existing full Bank pointer layout would address
the wrong span after staging.

| Per block | Bytes |
| --- | ---: |
| Column transpose | 32,768 |
| Upper carry, including seeds | 12,736 |
| Two banks of 560 + 3,808 bytes | 8,736 |
| Total occupied | 54,240 |
| Slack within the current 65,536-byte reservation | 11,296 |

Start the two 16-byte-aligned banks at offsets 45,504 and 49,872
in an explicit disjoint layout. In each block use ten warps per
present bank. The first two copy 35 vectors and the next eight
copy 238 vectors, masking tails. Read the block tag once per
staging warp and use one full-block barrier before epoch zero.
The worst block issues 20 vector loads and 20 stores at warp
granularity, plus tag reads and address work. Across the launch
78 banks require 780 vector load sites and 780 stores dynamically,
340,704 useful bytes and 10,686 global 32-byte sectors
(341,952 bytes before caching).

For an explicit comparison group q, −q and the base-one root
into one 16-byte read. Per base read one eight-byte root and
seven sixteen-byte twins. Each of these 17 reads per warp
touches one sector at the original addresses. Over 5,632 jobs
of 16 warps that models 1,531,904 direct sectors or 46.75 MiB.
The 14 twin reads agree with the existing
[wide-column counter](gfn_discovery_split_lanes.py).
Staging would move 704 MiB of logical lane reads to shared memory,
twice the logical column transpose traffic of 352 MiB. These are
source-model counts. Native instruction widths, cache misses and
elapsed time remain unmeasured.

The address replay checked both bank locations, both directions,
all 512 lanes, every copied word and the inverse mirror indices.
Within each 128-byte service group equal words can broadcast.
No bank received different words in one group. A synthetic pair
128 bytes apart failed the check. Vector instructions may require
multiple groups even with conflict-free reads.

### Decision and reproduction

Use the original K dispatch, the remapped dispatch with direct
global reads, and the same remapping with staged reads as three
controls. Keep both multipliers, redraws and all numerical checks.
Charge the prologue on every cooperative invocation, include the
initial barrier, and check native spill, register and residency
limits before considering a device trial. The evidence here
establishes schedule feasibility only. Campaign credit is zero.

Run on one low-priority thread in the project directory.

~~~sh
rtk proxy nice -n 19 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_family_column_slots.py
~~~

The final timed M4 replay took 1.05 CPU seconds and 1.18 wall
seconds with 79,740,928 peak resident bytes. This was an offline
Python replay using the generated public K schedule and addresses.
