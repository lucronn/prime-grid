# Four-span CUDA submission and buffer isolation

## Protocol · December 23, 2026

Connect the [fixed scheduler](gfn_family_shared_rows.h) to actual
[CUDA launch expressions](gfn_family_shared_backend.cuh) in an
SDK-free Clang host recording. Check all launches on the real
d = 484 prefix, saturated and zero four-span corrections. Require
the exact grid, block, kernel, argument roles and multiplier at each
step. Check each image copy and the initialization of three. Force a
synchronization before the caller's exact equality check. Test both
comparison outcomes. Keep local, nonzero, linkage and input checks
with the caller.

Use synthetic addresses only. Validate the full allocation contract
of nine frozen images, six mutable images, two temporary transform
images and the root table. Reject bad counts, null addresses, sizes,
alignment, wrap, all pairwise aliases, partial overlaps, reads from
uninitialized storage and writes to protected slots. Accept adjacent
buffers and entire operand aliases after their final reads. Inject
launch and transfer errors, including the last synchronization. Require
immediate failure, no decision and a clean restart of each affected
scan using the same declared buffers.

Use a single low-priority host thread and the generated public plan.
Keep device qualification, memory accounting for other phases and
T4 prices open. No GPU, Colab or new outcome data.

## What the host submitted

The [adapter](gfn_family_shared_launch.cuh) takes 18 exact slices of
96 MiB each. Slots 0–8 hold the seed, endpoints and weighted records.
Slots 9–14 hold the running products and cached powers. Slots 15 and
16 receive the transformed factors and 17 holds the roots. This
phase therefore declares 1,728 MiB before primary state, protected
copies or host comparison buffers. Slots require four-byte alignment,
the root table eight. Validate each extent before sorting or taking
differences. Check every extra slice against all previous ones. The
default CUDA stream reads both factors into private work before carry
writes the destination. This permits an entire mutable input to serve
as output. Only a fresh attempt begins with all six mutable slots
unreadable.

The [driver](gfn_family_shared_launch.py) compiles the CUDA source
for SM75 host and device syntax and links a host-only
[recorder](gfn_family_shared_launch.cu). A second scheduler instance
expands expected calls at operation level. The recorder checks every
grid, block, stream, argument width, pointer, multiplier, copy size
and error poll. Both comparison outcomes propagated after the final
synchronization.

| Four-span input | Squares | Products | Arithmetic kernels | All events | Interrupted and replayed |
| --- | ---: | ---: | ---: | ---: | ---: |
| d = 484 prefix | 3,534 | 78 | 14,526 | 14,551 | 35 |
| Saturated | 3,534 | 78 | 14,526 | 14,551 | 35 |
| Zero | 3,123 | 77 | 12,877 | 12,890 | 23 |

The initial fixture expected eleven device copies and one initialization
on the public prefix. The [formal test](gfn_family_shared_rows.cpp)
includes initialization among its eleven assignments. The public
and saturated inputs actually use ten copies, one 96 MiB zero-fill
and twelve four-byte host writes, one per plane. Zero uses eleven
full copies. The event totals count these submissions, arithmetic
kernels, synchronization and comparison. CUDA runtime internals such
as an implementation kernel for memset are outside the trace.

The public scan's logical image traffic in MiB is
3,534 × 768.75 + 78 × 1,056.75 + 10 × 192 + 96 = **2,801,205**
plus the 48 host bytes. Zero gives **2,484,288 MiB**. At a hypothetical
320 GB/s these amounts alone take 9.179 and 8.141 seconds if every
byte crosses device memory once. Cache reuse, root loads, setup,
actual transfer granularity, arithmetic, spills, comparison and
protection all affect real time.

All 467 negative controls failed before submission. These include
153 isolated exact aliases and 153 isolated partial overlaps.
The recorder also accepted both operand aliases, a self-product,
contiguous slices and an extent ending exactly at the address limit.
At each of 93 simulated failures the scan stopped before a decision.
Repeating with a fresh engine on the same declared addresses regenerated
the entire expected trace. Failures covered every launch in the first
product and first square, each transfer or initialization, the final
carry, synchronization and the comparison itself.

The comparison callback receives device pointers. Real use must verify
the frozen inputs, root table and device ownership, transfer the
outputs for exact comparison, enforce local and linkage checks and
re-establish healthy device state after an error. This trace checks
host ordering and error handling with synthetic addresses. A device
trial still needs physical allocation, arithmetic, asynchronous error
and restart tests, followed by matched timings.

Run `gfn_family_shared_launch.py` in the project's
[offline Python environment](gfn_discovery_prefix42.md#reproduction).
The final replay took 4.71 CPU and 5.76 wall seconds with one
low-priority M4 thread. Peak resident size was 121,552,896 bytes.
