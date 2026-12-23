# Native feasibility of the three-slot GFN boundary

## Protocol before compilation · December 21, 2026

Test the [three-slot layout](gfn_warp_ring.md) on the
shift-four point \(D=55,826,137,939\) with the exact
[alternating floor octet](gfn_warp_thermal.md) and signed
paired carry for multipliers 1 and 3. This is one internal
boundary, from a completed middle pass to the next forward
image. The 32-column ring occupies 2,112 KiB. Keep tile
127 in the external work array until its last read. Use 76
blocks of 512 threads for 130 epochs with 129 cooperative
grid synchronizations. Keep each carry row with its warp.

* Check source generation, field indices and lifetimes
  separately. Reuse the actual column operations and signed
  carry formulas. Check full pitches, register addresses,
  original and local signs, held tile, predecessor banks and
  launch agreement. Include damaged layouts. Compile the
  generated unit locally for sm_75 with Clang, checking the
  kernel bodies for calls and local storage. Native register
  use and spills require NVCC.
* If local controls pass, use the existing supervised
  launcher for one idle zero-balance T4. Allow 150 seconds
  for compilation and a short diagnostic. Verify all file
  digests, T4 identity, architecture, compiler, resource
  reports, output, release and meter. Require 40 SMs and
  cooperative launch support. Even if placement fails, save
  both occupancy reports. Launch a boundary only when the
  cooperative grid fits. Require exact agreement with the
  ordinary inverse, paired carry and next forward over all
  23,068,672 words on each executable multiplier. Exercise
  a deterministic dense input, wrap and damage controls.
* Measure 129 empty grid synchronizations with a warmup
  and eight repeats. Include launch overhead in the diagnostic.
  Use the [work sensitivity](gfn_warp_ring.md#work-and-timing-sensitivity)
  thresholds of 3.09 and 5.26 microseconds as comparisons.
  Require both builds to use at most 64 registers, 32 KiB
  shared, zero stack, local bytes and spills, and two resident
  blocks per SM before any connected timing comparison.
  Require synchronization below the lower threshold to
  justify that extension on this schedule. This probe
  provides no discovery price credit. Preserve the previous
  proof, delivery, density and exposure assumptions.

## Local controls before the first allocation

The [column and carry generator](gfn_ring_t4.py) specializes
the signed named-register body to read and write using
different pitches. The [cooperative kernel](gfn_ring_kernel.cuh)
uses work pitch 4,096 inside the transforms and 32 outside
except at startup. Inverse tile 127 uses both pitches of
4,096 in place. Its last two positions per row feed the
initial records. Only the final emission uses a local store
offset. The sign still depends on the global position.

The last lanes publish their slope and quotient directly
to slot 512 + 16 times the tile parity + row within the
block. The initial slot is 528 + row. Column zero reads
the opposite bank and all other lanes read fresh positions
0 through 30 within their warp. A block barrier after the
lift and another after the quotient protect the shared
arrays. Their 32,640 bytes fit a 32 KiB union with the
column permutation. Every role visits all grid barriers.

The [independent schedule check](gfn_ring_indices.py) verified
1,441,792 field and half-row interfaces, 23,068,672 words
per stage, all 129 epoch boundaries, 2,097,152 signed carry
dependencies and nine mutations. Clang 22 passed the host
and device syntax checks, with runtime declarations and a
synchronization placeholder for local compilation only.
The two generated pipeline bodies each used 4,325 static
virtual instructions, seven block barriers including the
grid placeholder, one warp barrier and 24 shuffles. No
virtual calls or local accesses. The bodies include all
roles and loop paths. These counts do not measure work
per iteration. The driver uses real cooperative groups
and NVCC on the device.

Pin the nine source hashes in sorted JSON SHA256
`fa37f1f6d0c26386d98abf3136c86202df9f265f6f60d0051b32f154b596b135`.
The [probe](gfn_ring_probe.cu) uses fixed signed digits
of magnitude at most \(2^{151}\), hence unscaled square
coefficients of magnitude at most \(2^{323}\) even by a
sum of absolute values. Test the seam at nine locations
and four mutations per multiplier. Require the eight
129-barrier repeats and the comparison of both images.

## Native results

The free T4 accepted both grids. All 23,068,672 words
matched per multiplier, with nine seam positions and four
injected faults checked on each. NVCC 13.0.88 and g++-13
built native sm_75. Device and assembler agree on 64
registers, 32,768 bytes shared, zero local memory, no stack
frame and no spill traffic. Occupancy was two blocks per SM
or 80 places on 40 SMs for a 76-block grid. Eight launches
of 129 empty barriers took 1.460832 ms in total, 1.415535
microseconds per barrier including launch. At that rate
the empty synchronizations alone take 0.182604 ms per
internal boundary. This clears the threshold for a
[connected comparison](gfn_ring_chain.md). Work imbalance
between roles and realized cache hits remain unmeasured.

Run `gfn_ring_t4.py --verify b901f6819d9845ad8fd0ec0797ec827a`
for the archived report. SHA256
`470685344eaa0535ffdfa2668b2b6436895b021db2eab8e572b7b08f1d25b9df`.
An independent audit matched all nine source hashes,
report, compiler resources, gate and release. A separate
direct convolution checked all 15 needed coefficient
positions and 396 residues across both multipliers,
including wrap and stale predecessor controls. The probe
does not test an entire exponentiation.

## Resources and reproduction

Use the single-thread Python 3.12 environment with
gmpy2 2.3.2, python-flint 0.9.0, numpy 2.5.5 and
google-colab-cli 0.8.1. Run `gfn_ring_indices.py`
locally for the schedule. Use the payload generated by
`gfn_ring_t4.Trial.payload()` for the CUDA implementation.
The final Mac index replay took 1.67 CPU / 2.28 wall
seconds, peak 45,203,456 bytes. An earlier check took
1.13 / 1.91. Local Clang syntax and virtual code checks
took 6.08 / 7.91, peak 192,741,376 bytes. The first
5.02 / 7.50 run resolved a quoted include to an
ungenerated file when reading stdin. The rerun used
the generated directory for the include.

The assignment built in 9.687 s and ran in 1.669 s.
Receipt at 20.584 s, idle at 21.149 s. Five meter checks,
peak 1.32 CU/hour, elapsed equivalent 0.007755 CU and
zero metered. M4 controller 7.11 CPU / 24.99 wall seconds,
peak 120,356,864 bytes. Availability check 2.07 CPU,
offline verification 0.22 / 0.37. Independent audit and
precheck 0.06 and 1.24 CPU, direct arithmetic 2.85 / 4.66,
independent syntax 3.66 / 4.91, maximum independent peak
120,832,000 bytes. No full candidate tests or price credit.
