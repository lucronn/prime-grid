# Streaming four jobs through one writer

## Protocol before the replay · December 23, 2026

Test the [four-job proposal](gfn_family_packet.md#one-way-to-cross-the-bound)
on the archived B transform. First use a permissive model with
canonical 30-bit residues. In each pair of rows put 32 bytes
per row in private sectors and 16 per row in a common sector
at stage one. Retain 12 bytes per row. Each later stage writes
64 bytes per row and reduces the retained bytes by four.
Require exact decoding in 15 stores and 16 row reads and
a peak under the spare shared-memory capacity.

Then replay the actual column and middle warp addresses and
the 142-epoch dispatch. Charge every requested sector per
warp instruction. Check whether any grouping of four jobs can
retain a saving without a reader exchange, and whether a
shared sector survives arbitrary ordering of the two in-place
outputs. Require a net reduction after these tests before
considering arithmetic cost or any device trial. Verify against
the archived source only, on one low-priority CPU thread.

## Replay and decision

Retire four-job streaming with the existing reader warps. The
storage fits. A literal stream requests **45 sectors instead of 32**
per pair of rows and four half-columns. Even a different code
cannot cut the combined requests under the ownership conditions
below. The shared sector presents an additional in-place hazard.
This experiment yields zero timing credit.

The [replay](gfn_family_packet_stream.py) hashes six files of
[the B confirmation](gfn_family_column_middle.md#reproduction),
attempt `7d96d05952734a24b3580122d42ff0ba`. It decodes the
second dispatch table, with little-endian padded image
`add347b9ffb9317adbeddcc07f7905ef01284a13689814da9d65f10819e6a197`.
The following locations refer to that archive's source directory.

### Stores, scratch and the first shared sector

In `gfn_skipped_dispatch.cuh` lines 116–166 the low 512 threads
run one half-column per live epoch. In the forward output of
`gfn_skipped_pair_transform.cuh` lines 731–734 and 855–874,
one store by warp u at register i writes 16 consecutive words
in each of rows 32i + 2u and 32i + 2u + 1. Each instruction
covers four aligned sectors. The 2,816 forward jobs issue
2,816 × 16 × 16 × 4 = 2,883,584 store requests.

Each 16-word narrow contribution encodes to 60 bytes. For one
pair of rows emit the first 32 bytes from A and B separately,
then their next 16 bytes together. With the remainders prepended
to the next input, continue with 64 bytes per row and per stage.
The 15 sectors decode exactly in eight reads per row given one
reader per row. All 55 narrow moduli passed. Retention across the
512 rows after each stage is 6,144, 4,096, 2,048 and zero bytes.
Reserving space for variable fields 0–4 and greedily grouping
successive jobs of each block and field gives a peak of 6,144
bytes in 18 active blocks. The other 22 have no such groups.
The [staged layout](gfn_family_column_slots.md) leaves
65,536 − 54,240 = 11,296 bytes free. A shared-memory implementation
would also move 12,288 bytes in each direction per quartet for
these remainders, before any packing instructions.

### Why the reader loses

In `gfn_reuse_transform.cuh` lines 570–588, 817–822 and 852–878,
the middle block for a physical row uses eight warps. For warp w,
lane l within that warp and register i, its tile and column are

~~~
tile   = 8*(i xor mask) + 2*floor(w/2) + (floor(l/8) mod 2)
column = (l mod 8) + 8*(w mod 2) + 16*floor(l/16).
~~~

Each load covers four aligned sectors, one from each half of
two tiles. Both masks permute the register order while preserving
the set of addresses. This gives 512 × 11 × 8 × 16 × 4 =
2,883,584 loads, hence 5,767,168 combined requests. The current
layout already reaches the minimum for uncompressed 32-bit words.

All 1,408 pairs of halves of one tile and field execute in the
same epoch on distinct blocks. Of 704 aligned two-tile groups,
546 span two blocks and 158 span four. A single block cannot
jointly write all four contributions of a middle load.

Grant the writer four arbitrary half-columns instead. Each
30-byte group of eight residues in a row goes to one reader
warp. Successive groups alternate between even and odd warps.
The literal stream cuts a row at byte offsets 32, 48, 80, 112,
144, 176 and 208. The eight groups touch 1, 3, 2, 2, 2, 2, 2,
1 sectors. The sum is 15 even with reuse across all instructions
of each warp. This gives 15 writes and 30 reads. The address
replay checked 684 disjoint quartets across all fields, including
312 in the variable fields where narrow packing is possible.

For any code, keep [the fixed-address, independent-stream
assumptions](gfn_family_packet.md#why-the-present-transfer-loses-the-saving)
and take each reader **warp** as a destination with no exchange
of input data among them. Grant one writer joint coding over up
to four jobs in its field. A warp receives eight values from
each contributing job, so its intersection W with a writer can
only be 8, 16, 24 or 32 values. Every one of the 64 moduli q
satisfies

\[
 q^{3W} \ge 2^{256(3W/8-1)}.
\]

The deficient-pair bound therefore charges at least 2W/8
combined sectors for every intersection in aggregate. The
original count attains that bound. Combining still more jobs,
changing the reader mapping or charging an explicit exchange
would require a different analysis.

### In-place hazard

The launcher in `gfn_both_segment.cuh` lines 97–109 passes
the work buffer to the middle kernel. Each row block overwrites
all its original sectors. Place the common sector in A's second
original sector. A can finish before B even starts. A write
then destroys 16 bytes that B still needs. The replay marks
the overwritten bytes and detects the changed B input on all
55 controls. Switching the sector to B reverses the hazard.
The same issue applies wherever the mixed sector falls in the
original complete output partition. A separate output array
or a new ordering could address correctness, but the warp
request bound would still apply with these reader owners.

Run `python -B gfn_family_packet_stream.py` with the pinned
[single-thread environment](gfn_discovery_prefix42.md#reproduction)
and the local confirmation archive. The final M4 run took
.75 user seconds, .85 elapsed and 76,283,904 peak resident
bytes. These are source-level memory request counts. Cache
misses and device time were unmeasured. No GPU or new labels.
