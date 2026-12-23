# Retiming the cooperative square with streaming work images

## Protocol before assessing the column roots · December 21, 2026

The [earlier retimed schedule](gfn_warp_ring.md#retiming-protocol-after-the-three-slot-pilot)
uses 40 blocks, each with 512 column lanes and up to 512 carry lanes.
It reduces the estimated maximum load per epoch but lost on dirty
evictions with ordinary LRU. Test a distinct layout with the held
tile's final carry written to normal scratch and with streaming cache
hints on one-pass data. NVIDIA documents load and store `.cs` as
evict-first performance hints with ordinary memory consistency on
sm_20 and above. Treat strict priority as a hypothesis to falsify
on hardware. [PTX ISA cache operators](https://docs.nvidia.com/cuda/parallel-thread-execution/#cache-operators)

* Verify both original and revised held-tile access, all lifetimes,
  the first and last fields, the modulo-80 mapping, and damaged
  early reuse. Compare the work estimate with the three-slot fixed
  assignment at 4,999.562 µs and the two measured empty barrier
  rates. Include both the extra barriers and scratch drains.
* Assume evict-first for all wide image and draw accesses. Treat column
  roots as ordinary priority. At 8,192 sets with 16 and 12 ways, test
  the low, XOR and multiplicative [set maps](gfn_warp_ring.md#physical-address-stress).
  Require a spare way per set to absorb arbitrary streaming requests.
  Include a cold-cache upper bound for the mandatory data, dirty
  drains and the full column root footprint. Keep the middle pass
  separate. Compare the existing bank stride and a compact root copy.
  Report the ignored-hint risk using the ordinary LRU benchmark.
* Continue to kernel design only if at least the 16-way low and XOR
  maps can meet the reserve of one spare way and there is headroom
  above 43.36 µs after accounting for work, barriers and draining
  compared with a streaming three-slot control. Demand zero spills,
  correct signed outputs and measured timings in any future device
  experiment. This study uses a local CPU only.

## Design choice after the set check

The first 80-slot calculation gave 10 scratch sectors per set
under low bits and XOR. With a compact table of column roots both
maxima rose to 11. The existing bank stride gave a low-bit maximum
of 16. Retest with 88 slots, four ordinary complete tiles, to allow
constant pitch for all eleven carry planes. This adds 256 KiB and
at most 0.8192 µs of final drain at 320 GB/s. The 88-slot maximum
is 12 for both low and XOR with compact roots. Both widths pass
the 16-way test. The 88-slot version loses the spare way at 12 ways.

Next test the 88-slot mapping with 20 columns in each direction,
one column half per block and carry groups 0–31 in the upper
halves. Stage the first 512 forward and 112 inverse table entries
per field with 16 padding entries. Require equality against the
original table for every used coefficient. Use distinct unaligned
PTX `barrier.sync` resources with counts of 512 on sm_75. Require
the generated host scheduling functions to reproduce all 2,816
inverse and forward tasks and 128 whole carries, including bootstrap
and the final narrow destination. Check the actual streaming
operators, barrier scopes and ordinary carry path with Clang.
Keep native timing open.

Before simulating an ignored hint, test the same 88-slot native
addresses against the unmodified and retimed traces. Apply ordinary
fully associative LRU to every scratch sector. Vary the fraction of
streaming contacts that bypass allocation from zero through one in
quarters by address. Use the same rule on all roles and on both
schedules, including draws. Charge bypass reads and writes in full.
Reproduce the earlier 80-slot trace with the original wide carry.
The policy is a sensitivity to partial cache pollution. Actual T4 cache behavior
remains unmeasured. Keep column roots and grid
coordination outside the trace as in the earlier model.

## Scheduling and cache bound

Index a column task by \(j=22t+2f+h\) for tile t, field f and
half-row h. The [lifetime checker](gfn_ring_stream.py) uses inclusive
epochs, so a slot remains occupied for the whole epoch of its last
read. The 20 inverse roles start at \(\lfloor j/20\rfloor\)
and the 20 forward roles consume at \(3+\lfloor j/20\rfloor\).
The inverse for tile 127 uses the otherwise vacant forward roles
in epochs 0 and 1, in the wide array. The carry on t occurs at
\(e=2+\lfloor11t/10\rfloor\). Put \(u=e-2\). Skip the last
residue of each group of 11 and use \(t=u-\lfloor u/11\rfloor\)
until t reaches 128. This makes all 22 inputs available before
any carry on their tile and completes that carry before the first
forward. For tile 127, carry at 141 writes the ordinary ring,
then the forwards read at 142 and 143. This releases the held
location after its final lift. The 80-slot mapping last used the
relevant slots at 138 and 139. The 88-slot mapping has four
complete tiles, so a carry can use the original fixed stride.

Both slot counts and the original wide exit passed. A 78-slot
modulus on this exact schedule, a swapped half and a one-epoch
early forward were rejected. The [other schedule with a 78-slot bound](gfn_aligned_octet_placement.md#a-minimum-scratch-bound-for-a-run-of-carries)
moves work between epochs and uses a different assignment.

Each fresh 32-byte sector goes to one of 8,192 sets. A strict
evict-first rule expels streaming lines first. From a cold start,
if all distinct ordinary sectors per set fit in at most ways−1,
a normal sector can never be evicted. An eviction can only be
needed in a full set, which must still contain a streaming victim.
This bound permits any order of wide reads, writes and draws
in the model. It includes the live column roots. It omits
coordination data and treats the middle as two separate transfers.

The columns reference 410 early entries and 102 inverse entries
per field, including the modulus. The original bank occupies
6,501,248 bytes per field. Copying the first 512 and first 112
inverse entries, with 16 entries of padding, gives 5,120 bytes
per field or 56,320 bytes for the packed table. Both formats
use 130 distinct sectors per field. Place the table after the
88 MiB image, scratch and 4 MiB draws. These addresses and
set functions are explicit modeling choices.

| Half slots | Root layout | Maximum normal sectors per set, low / XOR / multiply | Excess sectors over 11 per set, summed |
| ---: | --- | ---: | ---: |
| 80 | Original | 16 / 13 / 14 | 738 / 268 / 730 |
| 80 | Compact | 11 / 11 / 14 | 0 / 0 / 1,014 |
| 88 | Original | 17 / 14 / 14 | 1,430 / 1,430 / 3,010 |
| 88 | Compact | 12 / 12 / 14 | 1,430 / 1,430 / 3,005 |

Both compact layouts fit all 16-way tests. At 12 ways the
88-slot layout fails the spare-way test in all three cases.
The low and XOR cases are exact for scratch because each
aligned run of 8,192 sectors is a permutation of the set indices.
Compact roots occupy a subinterval of one such run here.

Under the spare-way condition, the 88-slot model charges 352 MiB
for the wide image and middle, 4 MiB draws, 1.375 MiB held write
and reread, .1875 MiB halo, 2.75 MiB final scratch drain and
1,430 cold column root sectors. Total at most **360.356140 MiB**.
The 80-slot version saves .25 MiB. An optimistic three-slot
floor of 358.0625 MiB omits the halo, roots and extra held work,
charging only the image, middle, draws and minimum scratch drain.

## Timing sensitivity and a failed case

Use the [same work weights](gfn_warp_ring.md#work-and-timing-sensitivity)
and old fixed assignment. The 40 blocks handle one column apiece,
with 32 upper halves available for one carry each. The first
three epochs have an inverse and the remaining 141 have a
forward. Whenever a carry is active, its heaviest column
partner is available. The maximum load sum is
\(3I+141F+128C=248{,}125\), below 264,245. This excludes
bootstrap, address logic and differences in instruction cost.
At the observed 4,999.562 µs step the difference is 205.458 µs.
Charge 14 extra grid barriers at the [probe](gfn_ring_probe.md#native-results)
and [chain](gfn_ring_chain.md#connected-result) rates 1.415535
and 1.498264 µs, plus 7.516 µs for the excess over the optimistic
three-slot floor at 320 GB/s. This leaves 178.124 or 176.966 µs
in that model. The latter leaves .928 µs per epoch for other
penalties before losing the 43.36 µs margin. Varying old placement
gives **163.685 to 239.150 µs**. These sensitivities do not
measure device throughput.

The [partial bypass replay](gfn_ring_stream_cache.py) reproduced
the 80-slot ordinary LRU control, 529.953125 / 572.018188 MiB
at 4 MiB. Use the same 32-byte tag modulo four to choose whole
streaming sectors to bypass, with ordinary LRU on the rest.
Each listed number is the additional MiB of traffic for the
new four-tile version over the three-slot control at the same
setting. The two orders complete all loads before writes.

| Available capacity and order | None | 25% | 50% | 75% | 100% |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 MiB phase | 197.000 | 195.750 | 34.625 | .688 | .688 |
| 4 MiB striped | 127.315 | 34.438 | 34.875 | .688 | .688 |
| 3 MiB phase | 130.956 | 130.375 | 213.688 | 195.750 | .688 |
| 3 MiB striped | 129.824 | 128.660 | 128.096 | 34.953 | .688 |

With ignored hints even the smallest incremental traffic costs
417.186 µs at full bandwidth conversion, more than twice the
fixed-placement work saving. At 4 MiB and half bypass both
orders leave over 69 µs if all excess traffic costs time.
At 3 MiB the phase case needs full bypass among the tested choices.
The price model therefore depends strongly on actual hint behavior.
A separate strict-priority simulation for 80 slots with a normal
ring exit, excluding roots, gave 359.891–360.062 MiB at 4 MiB and
363.978–366.649 MiB for the 3 MiB multiplicative map. It found
no scratch refills in the low and XOR maps at either capacity.

## Local kernel result

The [generator](gfn_ring_stream_kernel.py) and [kernel](gfn_ring_stream.cuh)
use 40 blocks of 1,024 threads. The lower half exchanges the column
transpose at named barrier 1. The upper half uses barrier 2 for
the row state. Both use the unaligned-count form
`barrier.sync` with 512 threads and distinct 32 KiB buffers.
Every thread reaches all 143 grid barriers. The first and last
ordinary transforms and carry in a slice keep the same layout.
[PTX synchronization semantics](https://docs.nvidia.com/cuda/parallel-thread-execution/#parallel-synchronization-and-communication-instructions-bar)

The host replay checked every copied root and task address, 128
carry epochs, 2,816 inverses and 2,816 forwards per multiplier
in shuffled block order. All **46,137,344 output words** agreed
with separate transforms and natural-order carry. A separate
schedule audit agreed. For each multiplier Clang sm_75 gave
4,499 static virtual instructions, three sites each for the two
named barriers, 54 streaming word loads, 32 streaming word stores
and two streaming halfword loads. These include mutually exclusive
paths. Clang used local declarations for CUDA intrinsics and a
grid barrier stub. Native assembly, cache behavior, register use,
spills, occupancy and timing remain open.

A subsequent native probe should compare the same 88-slot arithmetic
with and without streaming hints and the original three-slot kernel.
Require bitwise equality, one resident cooperative block per SM
with 65,536 bytes dynamic shared, no stack or spills, and direct
elapsed timings before pursuing a campaign projection. No GPU
allocation for this design. The separate two-slot trial has its
own measured controls.

## Reproduction

The first and extended slot calculations took .07 and .22 M4 CPU
seconds. The host and virtual checks took 8.74 CPU / 9.62 wall
seconds, peak RSS 288,800,768 bytes. The LRU replay used 3.38 CPU /
4.04 wall seconds, peak 109,510,656 bytes. The independent 80-slot
replay used 4.26 CPU seconds. The tests use one low-priority thread.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_stream.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_stream_kernel.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_stream_cache.py
~~~
