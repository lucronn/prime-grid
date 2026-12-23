# Fourth-power comparison on the device schedule

## Protocol fixed before device replay · December 23, 2026

The [first host test](gfn_fourth_partial.md) saved 35.95% CPU.
The actual implementation must preserve the graph while reusing
its storage under a 32 KiB limit per block. Check two alternatives
on identical data. Use the 2,048 packed heads with a bitmap
reconstructed after insertion, and a 1,024-head variant using a
direct bitmap and one extra dropped tag bit. The latter changes
the comparison interval from [r−10,r] to [r−12,r].

* Compile the exact eight-group ascent and descent, six deferred
  mark stores and all 4,800 terminal codes. Check the emitted
  operands against rational labels. Prove every level's lifetime
  and include a second barrier before overwriting any input.
* Generate sm_75 device PTX for both paths and the unmodified
  391-seed wave. Check shared storage, block geometry, unresolved
  helpers, local allocations and static operations. Inspect
  native resource evidence if available. Static counts give
  neither elapsed savings nor measured occupancy.
* Run the actual device routines serialized on one low-priority
  host thread, including checks for undefined behavior. Verify
  the mask and Euler results, every recovered key and actual hit
  on the eight [earlier panels](gfn_fourth_partial.py), the two
  composites and the lower-band private-seed regression. Check
  true positives, false tags, cyclic boundaries and malformed
  chains. An error or omitted hit fails acceptance. Keep reserved
  samples closed.
* A full hardware trial also needs evidence that arithmetic on
  the fourth-power family is competitive. Compare the maximum
  available saving with the cost of that port before committing
  resources. Keep all candidate, retry, proof and delivery costs.

## Device layout and exact replay

Both [lookup variants](gfn_fourth_wave.cuh) fit two blocks by
the T4 shared-memory and register limits. Both reproduce the
2,125 previously observed shallow hits. The arithmetic port
costs more instructions in the middle of the transform. Keep
**93,490.705158 conditional T4-years** at .500089126765061
modeled discovery and proof delivery. The [35.95% host saving](gfn_fourth_partial.md)
applies to a component. GPU elapsed time for both parts is open.

The [descriptor compiler](gfn_fourth_plan.py) starts with 314
labels and verifies each product as a rational number. The 13
widths are 416, 224, 55, 16, 16, 32, 64, 126, 254, 17, 318,
128 and 28. The 1,694 products include the two squares forming
the inverse scale from the half. Level 9 can write slots 1,024
through 1,029 because only the destinations need more than ten
bits. Neither input can exceed 1,023. Levels 5 through 8 replace
32, 62, 125 and 127 slots respectively that also supply inputs
at that level. All lanes load their operands before a barrier
on each of these four levels. Every level ends in a barrier.

Use exactly 416 × 1 × 1 threads per block and distinct passing
positions. Eight full warps form the balanced roots, reducing
five sums with five shuffle instructions each. Six of the 243
left transforms move to retired slots to keep their raw operands
available. The remaining 237 and all 256 right transforms work
in place. The right region starts 1,026 words into the left
scratch so even the longer bitmap has finished there. Four
words cache the inverse modulo 2¹²⁸, adding 16 bytes to the
[symbolic layout](gfn_fourth_slots.py). This leaves 172 bytes
within the 32 KiB budget before allocation rounding.

Direct uses 1,024 full heads and updates its bitmap atomically
at insertion. Packed first builds 2,048 heads. Each thread
reads up to three pairs before any overwrite. After packing,
one owner walks each chain to rebuild the bitmap. These choices
execute 22 and 25 whole-block synchronizations respectively.
The [six-product bound](gfn_discovery_fingerprint.md#modular-identity)
allows an error of nine. Clearing two or one tag bits adds at
most three or one, so the direct lookup checks 0 ≤ r−t ≤ 12
and packed checks 0 ≤ r−t ≤ 10 in unsigned 32-bit arithmetic.
Both run a full modular confirmation on every tag hit.

The [serialized kernel](gfn_fourth_replay.cpp) uses one virtual
lane, explicit sums in place of shuffles and full auditing on
every pass. The [driver](gfn_fourth_device.py) compiles the same
device header with undefined behavior checks. Both paths matched
all 14,121,600 complete keys per variant and another 14,400 on
the private-input regression and two composite controls. The
mask, Euler decisions, sorted hits and checked endpoint digests
agreed with the earlier oracles. Table size is 623,524 bytes,
SHA-256 d47b21e7a9faf09ef405e51509b9eb01184cbe8a3615e3bfef312433e45dee1d.

| Public widths | Passing positions | Full confirmations | Direct | Packed | True hits in each |
| --- | ---: | ---: | ---: | ---: | ---: |
| 73, 79, 84, 74, 80, 83 | 1,861 | 4 | 36 | 31 | 0 |
| 45 | 552 | 1,469 | 1,473 | 1,472 | 1,467 |
| 46 | 529 | 658 | 662 | 662 | 658 |

Planted double positives, a false tag, capacity overflow, cyclic
boundaries and malformed lists passed. A first negative control
counted two errors because r = 0 visited two buckets sharing the
damaged link. Using r equal to the span isolates the intended
single bucket. Separate tests retain the wrapped queries. The
serialized execution checks values. A live run must still check
the parallel schedule, synchronization and timings.

## Main arithmetic

For C = (16xy)⁴ and N = 2²¹ the candidate is P = Cᴺ+1.
All prime divisors of 16xy on these axes are at most 2,017.
The five S primes all exceed one billion. Thus C cannot vanish
on S as dS does. If P is prime, C has exact order 2N because
Cᴺ = −1 and N is a power of two. Its N odd powers give all
roots of Xᴺ = −1 modulo P. Their centered representatives are
±Cʲ for odd j from 1 through N−1, since Cᴺ⁻¹ < P/2. Only ±C
lie strictly inside (−C³, C³). Choosing another small root
therefore cannot supply the divisibility. The [existing rotated
carry](gfn_discovery_rotated_carry.py) uses k = J(J−C)⁻¹c on
each S plane and includes the local −Ch correction.

The [port](gfn_fourth_port.py) applies the signed middle joins
and fused inverse to the 142-epoch staged schedule. Idle preload
lanes 35–50 and 51–58 copy the two arrays of additional roots.
Each bank takes 4,752 bytes, the whole stage 55,008 of 65,536.
At both public radix extremes, a full replay through the staged
exterior passes checked all four arrays per bank and **46,137,344
dense coefficients** in total. Intentional damage changed
2,097,152 coefficients on each S plane and 1,835,008 on each T
plane. The cooperative carry, checkpoint and recovery still need
a linked device test.

## Offline T4 compilation

The [Clang frontend](gfn_fourth_codegen.py) generates PTX 7.5.
The [native audit](gfn_fourth_native.py) preserves the actual
launch bounds, assembles with NVIDIA ptxas 13.0.88 and checks
all 26 kernels in cuobjdump and nvdisasm 13.0.85. It verifies
the encoded instruction words against the cubins. Native static
counts in the following table include loop bodies once, both
branches and padding. PTX barrier sites also count each loop
body once. Earlier generated PTX left an out-of-line probe and
112 bytes of local storage. Inlining the probe and using fixed
per-thread ranks eliminated this allocation.

| Lookup | PTX sites | PTX multiply or mad | Barrier sites | Native static | Registers | Shared bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original 391 | 2,837 | 598 | 7 | 3,536 | 60 | 30,080 |
| Direct 314 | 2,304 | 465 | 8 | 3,056 | 64 | 32,596 |
| Packed 314 | 2,374 | 470 | 11 | 3,160 | 62 | 32,596 |
| Direct shallow | 2,329 | 465 | 8 | 3,928 | 62 | 32,596 |
| Packed shallow | 2,399 | 470 | 11 | 4,032 | 62 | 32,596 |

All five have zero stack, local and spill bytes. Register usage
rounds up to 64 per thread. Two 416-thread blocks then use
53,248 registers. The short shallow controls include a full
bitwise reduction. Device run time depends on loop trips, atomics,
barrier behavior and data distribution.

The standalone middle uses 80 registers and 17,408 shared bytes
at 256 threads with no stack or spills in all three modules.
The new branch jumps over 115 instructions on the six T planes.
The two radix extremes agree. The table counts the actual path
through EXIT per warp, including predicated sites.

| Middle | PTX | Visits | Encoded spacing | Wait sites | Loads | Logical load bytes per warp |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Current B | 1,962 | 1,384 | 2,840 | 69 | 50 | 16,256 |
| Fourth power S | 2,183 | 1,596 | 3,101 | 66 | 49 | 16,512 |
| Fourth power T | 1,984 | 1,481 | 2,857 | 65 | 48 | 16,256 |

Weighting five S and six T planes gives **+5.731628% PTX**,
**+10.785602% native visits**, **+4.503841% encoded spacing**,
−5.138340% wait sites, −3.090909% loads and +0.715820% logical
bytes. These quantities can move in different directions. The
Clang control itself differs from the [earlier NVCC baseline](gfn_family_ordinal.md)
of 1,286 visits and 2,746 spacing. The cooperative runtime stub
replaces grid synchronization with a block barrier. Its two staged
multipliers each use 2,589 PTX sites for B and 2,623 for the port.
Both versions in this frontend use 64 registers and report a
152-byte stack frame with 152 spill store bytes and 156 spill
load bytes. Treat those pipeline builds as diagnostics only.

## Sensitivity and decision

The [matched price](gfn_family_fourth.md) leaves 170.409 T4-years
before extra costs. The mixed steps cost 73,757.684 and the late
screen 2,322.592628. Even if the entire 35.954336% CPU saving
transfers, mixed steps can slow by only 1.363223% with everything
else fixed. In the following stress test estimate the B middle
share by subtracting the measured K−B difference across 9,504
[connected steps](gfn_family_column_middle.md) from the cost of
9,504 [isolated K middles](gfn_family_batch.md) at 1,105.456 to
1,112.999 µs each, then divide by the corresponding B clock.
These came from different allocations and imply 28.857406% to
33.445321%. They do not measure or bound the connected share.

| Assumed middle elapsed change | Late screen saving needed to tie |
| --- | ---: |
| Proportional to PTX | 45.19% to 53.54% |
| Proportional to native visits | 91.50% to 107.22% |
| Proportional to encoded spacing | 33.94% to 40.50% |

A saving above 100% is impossible in that scenario. Even the
spacing sensitivity straddles the host result. Give no GPU
credit for the host speedup. Before a live trial, build the
real NVCC linked baseline and port on the same tripling schedule
and trace the extra 97 visits on the T path. Test whether keeping
the ordinary T code separate avoids them. Require actual grid
synchronization, spill-free production paths and independent
state checks. A screen-only cloud allocation cannot settle the
combined cost. No cloud, GPU, or reserved outcomes used here.

## Reproduction

Use the [pinned offline Python environment](gfn_fourth_partial.md#reproduction)
on the M4, LLVM 22 for device-only Clang and an empty staging path.

~~~sh
python -B gfn_fourth_device.py
python -B gfn_fourth_port.py
python -B gfn_fourth_native.py stage inputs
~~~

Transfer only the native script and inputs directory to a
one-core Linux ARM64 guest. Verify cuda_nvcc, cuda_cuobjdump
and cuda_nvdisasm against the [pinned 13.0.2 release](gfn_direct_sass.md#reproduction).
Extract ptxas, cuobjdump and nvdisasm into compiler. Run the
first command in the guest and the second on the returned inputs
directory on the Mac.

~~~sh
nice -n 19 python3 -B gfn_fourth_native.py build inputs --bin compiler
python -B gfn_fourth_native.py audit inputs
~~~

| Final check | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Combined Clang and serialized lookup | 6.02 | 6.76 | 169,639,936 |
| Staged host arithmetic | 11.54 | 12.47 | 187,072,512 |
| PTX staging | 8.17 | 8.49 | 187,596,800 |
| Guest assembly and disassembly tools | 2.74 | 3.06 | 64,888,832 |
| Native audit | 1.03 | 1.04 | 108,953,600 |

One low-priority thread per run. The tool peak in the guest was
63,368 KiB. Setup, transfers, independent work and pilots are
additional. The 1 GiB Debian 13 guest was stopped and removed.
The temporary compiler results are under
`/private/tmp/gfn-fourth.JmSAtsed/outputs`.
