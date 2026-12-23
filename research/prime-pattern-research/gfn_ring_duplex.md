# Two scratch slots for the cooperative signed square

## Protocol before the first replay · December 21, 2026

At each steady epoch the [current ring](gfn_warp_ring.md) has an
inverse writing tile e, a carry on tile e−1 and a forward reading
tile e−2. Replace two column blocks working on the same field and
same 16 columns by one block of 1,024 lanes. Both 512-lane halves
load all inputs and store their own shared transpose before a single
common block barrier. Let the inverse overwrite the forward input
after that barrier. Retain the original carry, transforms, positions,
exponent path, proofs and charges. Try to cut the global scratch from
2,112 to 1,408 KiB with no additional grid barriers or global accesses.

* Check each of the 130 epochs including bootstrap and drain, both
  halves of every column, all carry groups, unique ownership and
  predecessor signs. Compare the mapping with the three-slot control.
  Require the original schedule with two slots to fail, and reject
  a different half, absent shared barrier, one slot or early overwrite
  of the held input. Use the actual two-sided generated column body
  to check in-place aliasing against disjoint buffers.
* Reuse the sector and LRU code with its two legal orders, fully
  associative caches at 4, 3.5 and 3 MiB and three set functions at 16
  and 12 ways. Require exact baseline reproduction. Report the range
  of changes at identical issued traffic. Include the cost of dirty
  eviction, final drain, draw traffic and held input. Keep the old
  root-table layout. Estimate the sensitivity to additional waits and
  the fraction of avoided bandwidth needed to cover the historical
  gap. Require positive potential over 43.36 microseconds per internal
  boundary in both striped cases at 4 and 3 MiB before a native test
  is considered. The phase case can already be close to the minimum.
* Test the generated sm_75 virtual assemblies with the same placeholder
  grid barrier as the previous probe. Require one common column barrier,
  zero local accesses and calls, matching global column data counts
  on executed paths and a schedule compatible with 64 KiB dynamic
  shared memory per block. Price no time from virtual counts. Require
  future native occupancy, spill checks and two independent matched
  devices before revising the [full projection](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds).
  Use one low-priority local CPU thread. No accelerator allocation.


## Lifetime and correctness

The [new kernel](gfn_ring_duplex.cuh) uses 22 column blocks and
16 carry blocks of 1,024 threads, replacing 76 blocks of 512 threads.
Each half has its own 32 KiB shared array. Global scratch falls from
2,112 to 1,408 KiB, a saving of **704 KiB (33.33%)**. The two work
images in the host comparison each contain 23,068,672 words.

* At epoch zero the two halves invert tiles 0 and 127. Tile 127
  stays in its wide location for the initial halo and the last carry.
  The upper half idles at epoch 1. The lower half idles at 127–129.
* In epochs 2–126 the lower half consumes the wide input for e.
  The upper half consumes the carried input for e−2. Their scratch
  addresses coincide because e and e−2 have the same parity. Both
  tasks belong to the same block for a given field and half row.
  Every active lane reads 16 inputs and writes its own transpose before
  the common block barrier. The inverse can then overwrite the slot
  while the forward works entirely from shared memory and roots.
  Idle lanes also reach this barrier.
* Carry e−1 uses the other parity throughout the overlap. A carry
  block owns two disjoint groups of 16 rows. The original in-place
  lift and quotient barriers apply to both groups. The 129 grid
  barriers order producers and consumers across the 130 epochs.
  At epoch 128 the last carry reads the held tile and writes slot 1.
  Epoch 129 forwards it.

The [address replay and generator](gfn_ring_duplex.py) checked
\(125\cdot22\cdot32\cdot16^2=22{,}528{,}000\) reused words.
It accepted the original three-slot layout and rejected one slot,
unpaired two-slot owners, a missing common barrier, swapped pieces
and premature reuse of the held tile. The existing column permutation
and signed predecessor checks passed. A separate ownership review
found the same safe ordering.

The [host replay](gfn_ring_duplex_test.h) permuted block order at
each epoch and executed the generated transpose, warp exchanges
and carry passes. Input digits were \(a2^{120}\) for signed 32-bit
a, represented at scale \(2^{-64}\) in each field. Each trial used
the same randomly seeded digits across the eleven fields and fresh
16-bit draws with extrema at the ends. Compare after the middle
transform against a separate inverse, a sequential natural-order
carry and a separate forward. **All 46,137,344 words matched** across
multipliers 1 and 3. Forcing a late forward read in the first paired
block at epoch 2 corrupted the shared transpose in both tests.
The two paths share arithmetic helpers, so this checks scheduling,
layout and composition. It establishes no primality label.

### Virtual assembly

The final kernel reads the modulus once per column lane before the
epoch loop. Compile a straight-line probe for each active path
(forward, inverse, held inverse) and both layouts. All six sm_75
probes had 16 scalar image loads and one modulus load before the
barrier, 16 image stores after it, 31 two-word root loads, 16 shared
stores, 16 shared loads, eight shuffles and one block barrier. The
probe rejects branches and predication. The complete pipeline
bodies had 4,325 and 3,655 virtual instructions, seven and five
static block barrier sites including the grid stub, one warp
barrier and 24 shuffles apiece for both multipliers. There were
zero virtual local accesses or calls. Those body sizes include
mutually exclusive paths. The stubs model neither native register
allocation nor grid synchronization latency.

## Modeled traffic

The [cache replay](gfn_ring_duplex_cache.py) compiled the
[original simulator](gfn_warp_ring.cpp) separately. All 18
three-slot fill and drain counts matched exactly. Both versions
issue 708.1875 MiB including draws, bootstrap and the 176 MiB
middle pass. The model counts 32-byte read misses, full-sector
write allocation with no old-data read, dirty eviction and final
drain. It omits root traffic, constants and grid coordination.
Both issue orders complete all reads before writes. Phase visits
every row of one role at a time. Striped interleaves roles by row.
The three synthetic set functions use 8,192 sets and 16 or 12 ways.

| Mapping and MiB | Phase MiB, three → two | Striped MiB, three → two |
| --- | ---: | ---: |
| Fully associative 4 | 360.141 → 358.766 | 445.391 → 358.766 |
| Fully associative 3.5 | 360.141 → 358.766 | 445.391 → 358.766 |
| Fully associative 3 | 445.391 → 358.766 | 445.391 → 359.256 |
| Low bits 4 | 369.104 → 366.326 | 369.737 → 366.705 |
| Low bits 3 | 369.414 → 366.752 | 370.406 → 367.723 |
| XOR 4 | 377.648 → 358.766 | 413.983 → 358.985 |
| XOR 3 | 585.095 → 581.833 | 463.132 → 415.665 |
| Multiplicative 4 | 365.134 → 358.788 | 405.985 → 358.773 |
| Multiplicative 3 | 486.892 → 423.707 | 445.899 → 359.282 |

An independent weighted LRU replay reproduced the fully associative
figures. One tile T is 22,528 sectors and its draws D use 1,024.
During steady operation, a same-epoch scratch reuse spans at most
two scratch slots, two wide tiles and the draws, or \(4T+D\)
distinct sectors. From a write to the next epoch's read the two
write/read phases cover at most \(4T+2D\), which fits 3 MiB.
The transition from epoch 127 to 128 can span both slots, wide
tiles 125–127 and two draw tiles, or \(5T+2D=3.5\) MiB. The 3 MiB
striped case incurred 16,060 extra dirty drains. At 4 MiB both
orders needed 3,037,696 fills and 2,951,168 drains, giving
358.765625 MiB with the middle pass.

## Timing and cost sensitivity

Use the [fixed placement model](gfn_warp_ring.md#work-and-timing-sensitivity)
with inverse, forward, carry and middle weights 1,022, 1,039, 770
and 2,382. The maximum per-epoch loads sum to 264,245 previously and
\(2I+\max(I,2C)+125(I+F)+2\max(F,2C)+F=265{,}328\) here.
Scaling the difference by \(40\cdot512/8{,}033{,}501{,}696\) times
4,999.562 µs gives a **13.803381 µs** penalty per internal boundary.
Other previous placements with sums 263,203 to 269,033 move that
penalty between +27.08 and −47.22 µs. This is a sensitivity to load
balance. Native waits, spills and occupancy remain unmeasured.

At 320 GB/s, 1 MiB takes 3.2768 µs. In the 4 MiB fully associative
model, phase saves 1.375 MiB or 4.5056 µs and striped saves 86.625
MiB or 283.8528 µs. The 3 MiB striped equivalent is 282.2468 µs.
Both striped cases clear the prespecified 43.36 µs plus the load
penalty at full conversion. Ten of the 18 modeled cases clear it.
These are alternative assumptions, with no probability attached.

The [two sustained T4 receipts](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
pass the existing checks again. Use their mixed and plain rates,
33 and 32 steps per slice, one ordinary exit per slice, the original
fees and the [joint exposure plan](gfn_joint_exposure.md).
At discovery and proof probabilities .500088250031 and .500088407582,
the historical reserve is 112,353.623 / 113,470.930 T4-years,
the slower matched control 125,907.976 / 127,163.444 and the
replicated cooperative implementation 113,261.547 / 114,389.054.
These totals charge screening, retries, proof and independent replay.
Supply through 44 bits is 3,271,642 measured survivors. Deeper supply,
prime density and full-run reliability are projections.

For an illustrative sensitivity, convert 25% of the 4 MiB striped
bandwidth equivalent into time, giving 70.9632 µs gross. The first
row subtracts a fixed net time per internal boundary on **both**
devices, then recalculates all half means, peaks and maximum control
transfers. The second subtracts the same absolute time from the
charged rates, adjusting for ordinary exits. The last also scales
the load penalty to 17.945151 µs using the charged pooled time.

| Assumption | Net µs needed, nominal / .99 | Gross conversion needed | T4-years at 25%, nominal / .99 |
| --- | ---: | ---: | ---: |
| Replay each slice | 43.233 / 43.280 | 20.094% / 20.110% | 112,061.149 / 113,176.485 |
| Apply to charged rates | 56.177 / 56.238 | 24.654% / 24.675% | 112,337.743 / 113,455.882 |
| Scale penalty too | 56.177 / 56.238 | 26.113% / 26.134% | 112,404.682 / 113,523.499 |

An independent calculation maximized the 16 affine alternatives
per phase and reproduced the repricing of all 288 scored slices.
At 57.159819 µs net it gave 6.408199299 ms mixed and 6.447374283 ms
plain. The shift-one second-half peak ratio for mixed and mean ratio
for plain remain binding throughout the tested 0–70 µs range.

Under the first assumption nominal savings would be 0.2603%
(1.002610×) against the historical reserve, 1.0598% (1.010712×)
against the cooperative implementation and 10.9976% (1.123565×)
against the slower control. Against the historical reserve the
other two assumptions give +15.880 and −51.059 T4-years saved.
No new speedup is credited.

## Next measurement and reproduction

A native comparison needs an explicit 65,536-byte dynamic shared
memory opt-in for each multiplier and an occupancy check at 1,024
threads and that byte count. Require at least one resident block
per SM and capacity for all 38 blocks. Verify zero local memory,
stack and spills, use a cooperative launch, compare every output
with the original 76×512 path and a separate reference, then time
matched slices on two independent devices. Reject a regression or
a failed correctness or resource check. No device was allocated
for these local experiments.

The final single-thread M4 host and cache runs took 10.87 CPU /
11.70 wall and 7.60 CPU / 8.51 wall seconds. Peak RSS was
288,309,248 and 105,185,280 bytes respectively. Including the
previews, two failed host-include checks and earlier replays, the
main experiments used 52.26 CPU seconds. The independent cache
and initial cost audits used another 3.07 and 2.05 CPU seconds.
The independent slice calculation used 3.82 CPU seconds including
one preliminary decimal conversion fix.
Use the two archived sustained receipts and the cached dependencies.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_duplex.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_duplex_cache.py
~~~
