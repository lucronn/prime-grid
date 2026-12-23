# Four consecutive words per shared access in the GFN middle kernel

## Protocol before full host testing · December 21, 2026

A pilot proposed changing only the shared transpose in the
[middle pass](gfn_warp_exchange.md) and permuting the outer
global loads and stores. In the pilot a full step used 2.67%
fewer virtual instructions with the four-term square and 2.85%
fewer with the eight-term square. At fixed throughput a 2% cut
on the nominal arithmetic exposure would save about 2,450 T4-years
at the [recent paired prices](gfn_warp_variants.md). The proposal
trades fewer issued instructions for wider shared requests and
less locality at the 128-byte global cache-line scale. The four
32-byte sectors in a warp can span two lines. This is a separate
candidate from the [calibration experiment](gfn_warp_calibrated.md).

* Test the physical mapping of all 4,096 positions for each
  transpose and all live orientation masks in both terminal
  versions. Require a permutation, valid alignment, the original
  logical register transfers, no shared bank conflicts per 128-byte
  transaction, full 32-byte global sectors and exactly the original
  barriers. Require safe scratch reuse and warp-local dependencies
  on both inner exchanges. Detect an omitted lane permutation.
* Reproduce a whole-step virtual instruction reduction above 2%
  including the unchanged carry, with zero virtual calls and local
  storage and no additional global data requests. Verify that
  the changed mapping is present in the host arithmetic check.
* For both surviving layouts require a full 11-field comparison
  against ordinary mathematical squares and all connected lift,
  wrap, carry and export comparisons on the two grid inputs with
  undefined-behavior checks. Run the host checks serially at
  low priority. Reject any discrepancy. Do not apply timing
  credit without a new hardware comparison on the same inputs
  including measured register, local, stack and spill counts,
  occupancy, both phases, timings by order and stability controls.
  No additional allocation for the vector experiment.

## Local follow-up on temporary storage

The [new scalar-device run](gfn_warp_calibrated.md) returned eight
bytes of local storage, frame, spill loads and spill stores on
the octet middle pass at 80 registers and three active blocks.
Quartet used 80 registers with none of those costs. Both local
virtual compiles had zero explicit local accesses.

Check whether peak live virtual words could guide a new layout
before seeking a native build. Use straight-line code only,
count a 64-bit register as two words and track predicates separately.
Compute the maximum at instruction boundaries by last use and by
a backwards scan. Inspect the live range of the terminal and
the largest load groups if identifiable. Require the old octet
to need strictly more words than quartet in the virtual code
before using this proxy to prioritize variants. Even on success
the virtual code cannot certify register allocation. Reject the
proxy for identifying the known spill if the ordering fails.

## Scratch layout and proof

Write the logical word as \(256g+16r+c\), with each of the three
digits in \([0,15]\). Transpose the last two nibbles by forming
\(v=256g+16c+r\). The [new layout](gfn_warp_vector.py) uses the address
\[
 F=v\oplus ((v\mathbin{\gg}3)\mathbin{\&}12)
      \oplus ((v\mathbin{\gg}4)\mathbin{\&}16).
\]
This is invertible from the high end, with bank bits, low first,
\[
 (r_0,r_1,r_2\oplus c_1,r_3\oplus c_2,c_0\oplus g_0).
\]
Bit zero is the least significant bit of each nibble. The
orientation masks permute register indices in a lane by XOR.
At stride 16, r is the register index after masking. Every mask
is a multiple of four. Each consecutive group of four words is
aligned and naturally ordered. Store the shared array as 1,024
objects each with four signed members, aligned to 16 bytes. The
scalar and aggregate transfers use those same objects.

* In a group of eight stride-16 lanes, the low three bits of c
  vary. They visit each group of four banks once, including
  when a mask changes between groups.
* At stride one, the logical lane is \(16g+r\) and c is the
  possibly masked digit. Its low two bits are fixed for each
  warp instruction. Recover \(r_0,r_1,g_0\) first from the bank.
  This determines the mask, hence \(c_2\), and leaves both
  remaining r bits recoverable. The two interior exchanges
  only move words within the sets of 16 lanes sharing g.
* At stride 256 exchange physical lane bits 3 and 5 on global
  and shared accesses. A warp varies \(c_0,c_1,c_2,r_0,r_1\).
  The bank map is one-to-one. Omitting the swap fixes \(r_1\)
  and produces a two-way conflict in all 128 outer scalar
  groups per direction. The swap leaves each eight-word sector
  intact and spreads four sectors across two 128-byte lines.

All four exchanges use the same F. A lane is the unique next
writer of its own previous reads, regardless of the mask. A
warp barrier suffices for the two inner exchanges and a block
barrier is still needed for each outer exchange. Enumeration
per terminal checked 16,384 transfers and 1,024 groups of 128
bytes. The cross-lane counts in order were 3,968, 3,840,
3,840 and 3,968. Cross-warp counts were 3,584, 0, 0 and
3,584. The independent bit reconstruction gave the same
conditions. In particular one aligned global line per warp
would fix \(r_1\) for *any* shared layout that preserves the
same intra-vector order at every lane. Aligned vectors with
lane-dependent element order are outside this restriction.

## Arithmetic and compiler results

The full Clang UBSan checks used the generated store and load
functions in the host replay. The original and vector transfers
were also compared using position tags. Both terminal versions
matched 23,068,672 signed output words each, four connected
boundaries at shift four and five at shift one. Altered roots
changed 2,097,152 and 1,835,008 words respectively.

| Measurement | Four-term | Eight-term |
| --- | ---: | ---: |
| Middle instructions before | 2,843 | 2,762 |
| Middle instructions after | 2,710 | 2,621 |
| Whole step before | 8,954,806,784 | 8,838,021,632 |
| Whole step after | 8,763,048,448 | 8,634,728,960 |
| Virtual reduction | 2.141401% | 2.300206% |
| Peak virtual words before | 54, 88, 122, 82, 61 | 54, 88, 124, 82, 61 |
| Peak virtual words after | 52, 76, 103, 73, 61 | 52, 76, 105, 73, 61 |

Each load and store direction in the middle used to execute 64
scalar shared instructions per thread. Now it issues 32 scalar
and eight four-word instructions. Both versions transfer the same
bytes at equal sector counts. The final counts include the cost
of explicit aggregate access. An exploratory two-word version
kept the original lane order with
\(v\oplus((v\mathbin{\gg}3)\mathbin{\&}30)
 \oplus((v\mathbin{\gg}4)\mathbin{\&}16)\).
It saved 1.529572% and 1.598724% virtually, below the local gate.

The [Clang output](gfn_dither_columns_ptx.py) was straight-line
with one definition per virtual name and at most one live predicate.
The five pressure intervals are separated by four barriers.
The central peak distinguishes the two old layouts in the right
direction. The new octet peak drops by 19 words. Clang virtual
liveness precedes native scheduling, elimination, allocation,
and spills. In particular both original layouts reported 80
physical registers on the T4. At three 256-thread blocks and
eight-register granularity this is the T4 allocation ceiling.
Use the eight-term vector version for a future native resource
check including the original eight-term kernel as control. The
test must measure whether fewer temporaries outweigh cache effects.

## Reproduction

The full serial checks used 41.42 M4 CPU / 44.41 wall seconds,
peak 369,393,664 bytes. The static rerun with all liveness checks
used 3.44 CPU / 3.74 wall seconds, peak 155,697,152 bytes.
These exclude the exploratory compiler checks. No cloud
allocation for this layout, no timing credit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_warp_vector.py
~~~
