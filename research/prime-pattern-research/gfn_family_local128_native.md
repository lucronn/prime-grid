# Native screen for the 128-row square

## Protocol · December 23, 2026

Take the [verified host split](gfn_family_local128.md) through
a resource and arithmetic screen using the compiler for sm_75.
An internal step has four fewer 88 MiB image transfers, costing
more shuffles, new root reads and a larger local transpose.
A single thread spill pair at every middle lane is 11 MiB.
The prior compact B code spilled 236 bytes per thread at 64
registers. Start with two versions of the 16,384-point middle.

1. Derive −q in K, as in the host replay. Use the current
   staged B arithmetic with root reuse as a separate timing
   candidate. Compare exact images at the outer boundaries.
   Keep the old signed floor and rounded products including ties.
   Compare moving the two sibling bits in stages with routing
   all four children in one forward exchange. Prefer constant
   register indices. Explore additional designs only if the
   named constraint or measurements warrant a change.
2. Use d = 484, eleven fields, one 1,024-thread block per
   prefix and field, 65,536 dynamic shared bytes in the middle.
   Check the exterior at 40 cooperative blocks with 1,024 threads
   and both multipliers, the true standalone passes and packed
   side arrays. Check storage including the two conversion
   directions. Detect races, test actual new arithmetic on the
   host, compare with materialized controls, include deliberate
   damage and independently check address and instruction counts.
3. Use the local single-core compiler guest, NVCC 13.0.88 at
   sm_75 and the verified archives. Record register, stack and
   spill counters. Require agreement of both disassemblies
   and the instruction bytes. Price issued instructions,
   encoded spacings and wait sites on the relevant paths
   including both loop tails. Include the real launch count,
   synchronization and any dead lanes when comparing to
   [B](gfn_family_square_link.md). Use the same public inputs,
   discovery odds, retry, verification and proof costs. Keep
   untouched populations sealed.
4. For timing priority require a clean resource fit, no spill
   traffic in steady state and better total visits and encoded
   spacing before paying for an end-to-end test. When a screen
   fails, measure the failure margin and isolate what could
   change the decision. Use host work only. Assign zero elapsed
   savings until independent paired T4 trials and repricing
   qualify the change. A static screening loss need not imply
   an elapsed-time loss.

## Decision

**The compiler spills in all four builds.** The least expensive
path by instruction count adds 33.69% across a whole interval.
Removing every spill instruction for free and giving this design
free endpoints still leaves that path 32.10% above the full
baseline. Stop this implementation before a T4 run. Its host
arithmetic passes. GPU elapsed time and cooperative execution
remain unmeasured.

### Implementation and checks

The [middle](gfn_family_local128_device.cuh) processes four
siblings of each seven-bit prefix in a 1,024-thread block. A
warp contains four groups of eight lanes. K12 and B12 send
three other forward children using XOR distances 8, 16 and
24 in each of four groups of registers. K16 and B16 send
the two inputs of the second pair first and finish that pair
in the receiving lane. Both use 16 reverse shuffles. For each
of eight digits the reverse pass gets the opposite last-stage
input at XOR 8 and sends just the weighted output at XOR 16.
The resulting stores touch two lines per warp while covering
four sectors. The extra packet occupies 11,264 bytes per field,
123,904 bytes in all. K derives the negative modulus locally.
B reuses more inverse roots in the inner arithmetic. Both
use the signed K boundary at levels seven and eight.

The [host check](gfn_family_local128_device_check.py) staged
both real headers and simulated each shuffle from the previous
pass's sends. On each of K and B, 44 blocks covering eleven
moduli and all four prefix orders matched the earlier scalar
oracle at all 720,896 outputs after each forward route, the
inner product and the reverse. It checked 23,068,672 addresses,
15,488 packet entries and 1,188 signed half ties per arithmetic.
Deliberately changing the address, forward root, inverse root,
port mask or tie sign changed 720,896, 720,896, 180,224, 65,536
or 1,188 outputs respectively. An early B oracle incorrectly
used the B outer sign rule. Using K at the boundary as in the
original host replay resolved the discrepancy.

Each of eight shared ports is a permutation of 16,384 words.
The four write-to-read exchanges cross warps on 15,872, 0,
0 and 15,872 words. All 49,152 read-to-next-write transitions
retain their thread owner. The source has two block fences and
two warp fences. Each native route contains both block barriers
and eight vector loads and eight vector stores of 128 bits.
There is no explicit WARPSYNC in the compiled middle. Each
warp follows one converged path through its two inner transfers.
Keep the warp synchronization in the source.

The [exterior](gfn_family_local128_exterior.cuh) uses a two-column
predecessor, a grid fence and then eight columns per iteration.
The [separate host check](gfn_family_local128_exterior_check.py)
enumerated 2,097,152 image positions with rotating field and the
entire packed side layout. It matched 2,794 roots, 74 signed half
ties, 67,584 standalone, 67,584 internal and 8,448 halo words.
It checked 1,024 seven-word seeds and 16,384 carry positions,
using both multipliers and strips 0, 7, 8 and 39. Omitting the
column swap, damaging the root, reversing a tie sign, omitting
one parity half and crossing shuffle subgroups produced 1,572,864,
33, 74, 523,625 and 5,886 mismatches. Both tests used UBSan.
They simulate the phases separated by fences on the CPU.

With two 88 MiB images, the first forward pass reads the input
and writes work. Internal middles can overwrite work because a
prefix owns all its input and output addresses and all initial
reads precede the first block barrier. The last middle reads work
and writes the original input buffer. The standalone inverse
reads that buffer and writes work. The materialized direct exit
reads work and restores the input. This avoids an in-place
standalone inverse, where block ownership changes. Draw and
parity conversions use disjoint buffers, including separate
old and next parity. This is a launch contract for the screen.

### Native cost

[Source staging and build](gfn_family_local128_native.py) ·
[Instruction audit](gfn_family_local128_sass.py)

NVCC 13.0.88, g++ 13.3.0 and sm_75. Both disassemblers agree
and the schedule bytes match the cubins. The full staged source
map SHA-256 is
`7257c5f394642c8e33759ffa00e5f5b712b11208f9c5fb083cb34c213a170abe`.
The [reference B](gfn_family_square_link.md) was checked from
its compiled archive. The following means count sixteen equally
frequent paths across prefix order and thread quarters. They
include the two correlated vector dispatches and the exit.

| Middle | Registers | Frame / spill stores / loads, bytes per lane | Visits | Spacing | Wait sites |
| --- | ---: | ---: | ---: | ---: | ---: |
| Reference B | 80 | 0 / 0 / 0 | 1,286 | 2,746 | 55 |
| K12 | 64 | 88 / 96 / 100 | 2,358.5 | 4,777.5 | 106.5 |
| K16 | 64 | 88 / 96 / 100 | 2,362.5 | 4,776.5 | 116 |
| B12 | 64 | 184 / 212 / 216 | 2,372.5 | 4,826.75 | 134.75 |
| B16 | 64 | 184 / 212 / 216 | 2,376.5 | 4,836 | 143.75 |

The middle uses 65,536 shared bytes, allowing at most one block
per SM, and 1,408 blocks or 36 waves on 40 SMs. The last wave
has eight blocks. Both cooperative kernels use 64 registers and
59,904 shared bytes with a 16-byte frame and 16 bytes each of
static spill stores and loads. There are 40 blocks. Per block
the setup takes 25,532 visits. The body takes 42,498 visits per
iteration with 64 more for every loop back. Thirty-two blocks
run 51 iterations and eight run 52. Total 88,185,696 visits,
197,188,272 or 198,761,136 spacing units at ×1 or ×3, and
5,997,480 waits. Counting each instruction by its issuing warp
population gave the same totals independently. That includes
240 halo warps, 40 of them half occupied, 320 seed warps and
40 grid leaders, with one successful poll each. Of 65,536 warp
iterations, 45,056 execute both transforms. All participate in
the carry and four loop barriers. Including setup and both block
fences inside the grid rendezvous gives 267,264 CTA barrier arrivals
by warps per boundary.

The standalone columns use 63/64 registers and 4,096 shared
bytes. The three conversions use 16–18 registers and 512 shared
bytes. All five have zero stack and spill counts. Charge 45,056
warps per column pass and 65,536 per conversion. There are
3,173 kernel launches over 1,584 squares, including 1,583
cooperative boundaries, the three conversions and the original
66,056-warp exit. The 4 MiB draw copy is charged as traffic
separately. Setup of root tables, host fees, cache effects,
occupancy delays and extra polling are outside the instruction
counts. Every mixed script lies between the multiplier corners.

| Interval relative to B | Visits | Spacing range | Wait sites |
| --- | ---: | ---: | ---: |
| K12 | +33.6911% | +33.5108 to +34.0196% | +29.3652% |
| K16 | +33.8150% | +33.4962 to +34.0050% | +34.4945% |
| B12 | +34.1247% | +34.2290 to +34.7378% | +44.6183% |
| B16 | +34.2486% | +34.3639 to +34.8727% | +49.4777% |

### Why fixing spills alone falls short

At each boundary the compiler stores four local words once per
thread. It reloads three per active transform lane and one per
carry lane per iteration. That costs 205,824 local warp
instructions or 25.125 MiB. The K middle adds 269.5 MiB and B
588.5 MiB per square. Adding those logical bytes to the earlier
[pre-cache estimate](gfn_family_local128_cost.py), including the
16 MiB of conversions, leaves an indicative **2.91%** reduction
for K and a **37.35% increase** for B. This sensitivity assumes
the old global root request model and full local transfers. Actual
shared root accesses and cache behavior can change it.
The earlier shared traffic of 719.855 MiB per boundary excludes
root operands. The native instructions read another 534.789 MiB
before broadcast. Count 192 bytes per halo lane and 388 per
active transform lane per iteration, including a load with an
already scaled address.

Fourteen K shared-address registers spilled across the middle
account for 154 MiB per grid. The stride-256 addresses reduce to
two bases plus 512 words times the digit pair index. At stride one
the first seven of every eight addresses differ by 36 words, with
a special eighth address. A rewrite could shorten register lives.
Even if all 45 K local sites per warp and all boundary local sites
had zero cost, the internal visit count would still be
307,921,045,152 − 45 × 45,056 × 1,584 − 205,824 × 1,583,
32.10% above all 230,414,886,974 reference visits.
A follow-up needs to cut arithmetic or address work across the
common path by roughly a quarter of total visits. Retire a
spill-only rewrite. Credit no elapsed savings. Retain 93,490.705158
conditional T4-years at modeled probability 0.500089126765061.

### Reproduction and resources

Use the [host environment](gfn_discovery_survival.md#reproduction-and-resources)
and the [pinned compiler](gfn_fourth_link.md). Use an empty
destination for staging. Run build on the generated directory in
the Linux guest, then copy the directory with its outputs back
to the host. Supply the compiled base subdirectory from the
[earlier control](gfn_family_square_link.md).

~~~sh
python -B gfn_family_local128_device_check.py
python -B gfn_family_local128_exterior_check.py
python -B gfn_family_local128_native.py virtual
python -B gfn_family_local128_native.py stage stage
python3 -B gfn_family_local128_native.py build stage --toolkit /var/tmp/gfn-cuda
python -B gfn_family_local128_sass.py stage "$reference/base"
~~~

| Principal run | CPU seconds | Peak resident bytes |
| --- | ---: | ---: |
| M4 middle, including compilation | 6.36 | 200,802,304 |
| M4 exterior, including compilation | 3.23 | 155,959,296 |
| M4 virtual compile | 4.58 | 177,012,736 |
| M4 instruction audit | 1.51 | 102,318,080 |
| Linux build and disassembly | 5.21 | 247,496,704 |

The table excludes development trials, setup, source staging,
separate cross-checks and guest startup. The temporary one-core,
1 GiB compiler guest has been deleted. No GPU or Colab time or
reserved outcomes were used.
