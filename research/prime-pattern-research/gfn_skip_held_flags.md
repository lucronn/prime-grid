# Replacing grid barriers with tile readiness flags

## Offline schedule check · December 21, 2026

The [raw held-tile worker](gfn_skip_held.md) executes 129 grid
synchronizations per internal square. A forward column finishes
reading its scratch tile before its existing shared transpose
barrier. The next inverse using that storage could start at that
point while the forward block finishes its second butterfly run.
The [schedule checker](gfn_skip_held_flags.py) verified the proposed
handoffs under the ordering assumptions below. Device implementation,
hardware validation and timing are pending. Campaign credit is zero.

The [empty-grid probe](gfn_ring_probe.md#native-results) and the
[split pilot](gfn_ring_split.md#pilot-result) observed 1.415535 and
2.055690 microseconds per synchronization on the original grid,
including amortized launch time. Removing all 129 at zero replacement
cost would correspond to 0.182604–0.265184 ms per step, or 2.82–4.09%
at 6.48 ms per step. This optimistic sensitivity assumes the empty
costs are fully exposed. Actual synchronization costs under load and
the overlap with useful work are unknown. A 1% reduction at that
reference rate needs 64.8 microseconds net, about 0.502 microseconds
per former grid barrier.

## Data dependencies

Keep the [three-slot raw layout](gfn_skip_held.py), all transforms,
signed carry arithmetic, fresh draws, parity buffers and ordinary
boundaries. The cooperative grid has 22 inverse blocks I, 32 carry
blocks C and 22 forward blocks F. An inverse or forward piece owns
one field and one 16-column half. A carry block owns 16 rows over
all fields and both halves. Every block advances in increasing tile
order. Use three aligned arrays of 32 device-global 32-bit words,
384 bytes in total. Each live word has exactly one producer block.
The preceding middle launch initializes all words to zero in the
same stream. Give concurrent grids disjoint state.

| Producer | Publish after | Generation |
| --- | --- | ---: |
| F, startup | In-place inverse stores of held tile 127 in the wide image | 1 |
| I, tiles 0–126 | Raw inverse stores into scratch slot t mod 3 | t + 1 |
| C, tiles 0–127 | All carried outputs stored in scratch slot t mod 3 | t + 1 |
| F, tiles 0–127 | All input reads complete at the forward shared transpose barrier | t + 2 |

Wait for **at least** the requested generation. A later release by
the same producer covers its earlier publications. No counter wraps
within the launch.

| Consumer | Required acquisitions before proceeding |
| --- | --- |
| I, tiles 0–2 | None. Each scratch slot is unused. |
| I, tiles 3–126 | The matching F piece at generation t − 1, covering its last read of tile t − 3. |
| C, tile 0 | All 22 F words at 1 before reading the two held bootstrap predecessors, and all 22 I words at 1 before the first carry. |
| C, tiles 1–126 | All 22 I words at t + 1. Preserve the per-row edge from the previous carry. |
| C, tile 127 | All 22 F words at 126, covering every read of tile 124 from slot 1. The held inverse supplied the raw input in wide storage. |
| F, tiles 0–127 | All 32 C words at t + 1 before loading the scratch tile. |

The last carry needs its own reuse check because the held inverse
never writes scratch. The main forward stores return each tile to
the wide image only after the corresponding inverse has consumed it.
For tile 127 they follow all held carry reads. The forward read flag
releases scratch only. Kernel completion still orders the final wide
stores before the next middle launch.

## Ordering and cost

Use device-scope release stores and acquire loads. For each
publication every producer thread completes the relevant accesses
before a block barrier, then a single leader publishes. At the
forward transpose the existing barrier can serve this purpose if
the generated loads all precede it. For a many-producer wait the
first warp polls one flag per active lane, with unused lanes voting
ready. Keep the whole warp participating in each vote. A block
barrier after acquisition transmits those dependencies to every
reader. A single matching-piece wait needs only the leader to poll.
Protect shared scratch from reuse until all preceding shared reads
finish, including the transition from the held inverse to forward
work. Inspect the emitted ordering and cache instructions. Ordinary
volatile polls or read-only caching of mutable data would invalidate
the argument.

Assuming one poll per wait, a 32-byte sector model charges
\(32(127+2)3\) sectors to carry blocks, \(22\cdot128\cdot4\)
to forward blocks and \(124\cdot22\) to inverse blocks. That is
26,376 read sectors or 824.25 KiB. Publishing every generation,
including the final three forward tiles, takes 9,728 single-writer
stores or 304 KiB of sector requests. This excludes initialization,
retries, cache coherence, fences and the cost of the new block
barriers. Polling concentrated on twelve sectors may become a
bottleneck. Running ahead may also cause more dirty evictions in
the [three-slot cache model](gfn_warp_ring.md#traffic-results).

## Executable order proof

Run `nice -n 19 python3 -B gfn_skip_held_flags.py`. The Python 3.12 run
used 0.30 s of user CPU and 0.34 s elapsed at 44,466,176 bytes peak RSS.
The checker models one launch with private buffers, ordered stream
boundaries and immutable roots, parity and draws. Each block contributes
program-order edges. Each acquisition adds one edge from the required
publication. The old epoch order supplies a topological ordering without
adding grid edges. Each event's ancestor bitset is the union of its
direct predecessors and their ancestor sets. Membership therefore
proves the order for every interleaving of these phases.

All 76 blocks contributed to 15,392 events, 9,728 publications and
183,656 individual flag waits. Independently tracing conflicting
addresses found a required order across each of the 129 old boundaries.
Each wide or scratch check covers one field, 16 rows and 16 columns.
Bootstrap checks use individual words. Row-edge checks cover a whole
16-row group.

| Access | Read after write | Write after read | Write after write |
| --- | ---: | ---: | ---: |
| Wide tile | 704 | 90,816 | 704 |
| Scratch across phases | 179,520 | 88,000 | 177,408 |
| Scratch within a carry lane | 0 | 89,408 | 0 |
| Held bootstrap | 11,264 | 11,264 | 0 |
| Carry edge | 4,096 | 0 | 0 |

Each carry phase contracts a lane's input read and output store into one
event. The 512 lanes in each row group partition the 11 field planes
without overlap, using the same word offsets for regular reads and
writes. Each lane also owns one distinct output parity byte. Bootstrap
reads use only the 11 high halves of the held tile, including the
row-511 wrap. The startup wait conservatively covers all 22 pieces.
The final scratch users are tiles 126, 127 and 125 in slots 0, 1 and 2.
The model permits the next overwrite and the preceding forward output
in either order for all 2,728 regular piece reuses and 704 final
piece/group pairs. It orders every overwrite after the previous read.

For 181,544 waits the next publication can precede the consumer. For
example, inverse piece zero can publish tile 1 before the first carry
polls for tile 0. Exact equality could strand that carry. Every later
generation follows its predecessor in the producer block, so a
successful greater-or-equal acquire also covers all earlier releases.

Ten negative controls passed. Removing a required inverse half, held
bootstrap source or final carry group admits a stale read. Other checks
cover early inverse and forward releases, stale carry generations,
uncleared startup flags, waiting on the wrong forward half and allowing
slot 1 reuse before the last reader of tile 124. Each weakened dependency
admits a topological order where the conflicting consumer runs first.
Waiting for a tile's own forward read before its inverse creates a cycle.

## Four-slot order check

Run `gfn_skip_held_flags.py --flat` for the [four-slot layout](gfn_skip_rotor.md).
The final tile stays in slot 3 from the initial inverse through
the last forward read. Only the upper half of each field supplies
bootstrap columns 30 and 31. Wait for those eleven inverse pieces
at startup. Drop the last carry's 22 waits per block. The last
regular slot reuse is tile 126 consuming the space of 123. Omit
the forward read publications for tiles 124 through 127.

Two orders establish the safety of the final overwrite.

* For every piece p, the held inverse precedes the read of tile
  zero by the same forward block. This also covers the lower
  halves that the bootstrap never reads.
* Every bootstrap precedes its own carry zero. Every forward
  read of tile zero waits for all those carries. Each inverse
  piece of tile 3 waits for its corresponding read of zero.
  Each carry block at tile 3 waits for every such inverse, then
  continues in order through tile 127.

All 1,728 implied orders from 22 held writes and 32 bootstrap
groups to 32 carry groups at tile 3 passed. The port audit
checked 651,776 dependencies across all 129 boundaries, including
the bootstrap read before the **carry in the predecessor's
row group** overwrites its input. Independent tracing covered
180,224 held words, including 90,112 low-half words, and all
11,264 predecessor reads including 704 across groups. The read
of tile 124 and the last carry are unordered for all 704 pairs,
so falling back to a periodic last slot would be unsafe. All
ten fault tests passed in each layout.

| Per launch | Raw protocol | Flat protocol |
| --- | ---: | ---: |
| Waited words | 183,656 | 182,600 |
| Later publication can arrive first | 181,544 | 180,818 |
| Read sectors at one poll | 26,376 | 26,280 |
| Published words | 9,728 | 9,640 |

The shorter startup mask still touches three sectors per block.
The saving of 96 read and 88 write sectors is 5.75 KiB at one
poll. This includes dropping unused stores, some of which could
also be removed from the three-slot protocol. The first read
release must still follow the held inverse with a block barrier
for shared storage reuse. The last forward blocks still acquire
all final carry releases. The final one-thread M4 flat check took
1.15 CPU / 1.30 elapsed seconds, 101,597,184 bytes peak RSS.
The paired device test retains all grid synchronizations.

## Device acceptance criteria

The proof assumes complete producer and consumer block barriers, correct
device-scope memory ordering, fair resident progress and the modeled
address map. Validate those assumptions in emitted code and require
identical signed outputs to the synchronized worker.

Reject any live alias, stale read, unordered reuse, unbounded
dependency cycle, spill or loss of full cooperative residency.
Require two resident 512-thread blocks per SM on all 40 T4 SMs,
at most 64 registers per thread and 32 KiB shared per block. Check
both multipliers and both radices in the joined replay. Device
progress and actual latency require a later paired comparison
against raw, including flag initialization, polling and the full
middle pass. Apply the existing independent timing and price checks
before counting a saving.
