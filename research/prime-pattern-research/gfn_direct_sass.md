# Native compiler check for the 100-million-digit prime search

## Protocol before compilation · December 21, 2026

Test the [direct sixteen-term square](gfn_direct_sixteen.md)
with the NVIDIA compiler offline before requesting any GPU
allocation. The Clang proxy drops launch bounds, cannot
see register spills introduced by the assembler and counts
address operations which may be folded away. A previous
[combined address experiment](gfn_ring_address.md#device-result)
lost time despite a lower virtual count.

Use NVIDIA CUDA 13.0.88 targeting sm_75 with g++-13, C++17,
-O3 and the original column and middle launch bounds. Create
a separate translation unit per variant with genuine CUDA
headers and an external call to the ordinary square. Compile
both column kernels and the middle to a cubin. Run one
compiler at a time at low priority in a disposable single-core
Linux ARM64 guest with 1 GiB RAM. No GPU is needed to build.

1. Compare against previously measured controls. Require
   the [rounded scalar middle](gfn_warp_cross.md) to reproduce
   the eight-byte frame and spill stores and loads, and the
   vector version to reproduce zero at 80 registers. Verify
   63, 80, 63 registers and zero spill bytes in the
   [alternating floor control](gfn_warp_thermal.md). Check
   the earlier row middle against its 79-register reading.
   Report discrepancies before interpreting new layouts.
2. Compare alternating octet and guarded direct with original,
   pitch-260 and prior row placement. Also compile the two
   other signed guard choices with row placement. Keep
   columns fixed. Inspect resource reports and machine code
   independently. Count executed instructions through EXIT
   on straight-line paths only, excluding the padding tail.
   Report integer multiply, addition and data movement costs.
   Check static shared bytes and barrier counts. Compare the
   archived T4 occupancy with register and shared limits.
3. Before a GPU trial require zero local bytes, stack or
   spills, at least three theoretical middle blocks and
   fewer native operations than the original control. Prefer
   fewer wide products and no extra memory instructions on a
   close count. If the direct approach fails, look at the
   dominant changes in the actual code before choosing a
   follow-up. Test a promising follow-up on full-width host
   inputs and independently check arithmetic before advancing.
   Give no campaign savings until a matched elapsed-time
   experiment and replication pass. All source staging and
   compiled binaries are temporary.

## Follow-up before compiling fixed indices

The four middle run calls with four levels each still
contain a conditional backward branch in every initial
NVIDIA build. Clang had expanded all four loops. The
archived scalar and vector spill controls, the alternating
control and the earlier row register count reproduced.
The unpadded direct kernel has a 72-byte frame and both
padded versions have zero. This makes actual compiler
feedback a better signal for which variants to time.

Reuse the [named column implementation](gfn_warp_scalar.py)
for the four middle runs. Keep the deep swap exception for
the direct case. Emit eight literal butterflies for the last
octet split, which needs the full fold. Test all three
placements on both the octet and guarded direct versions.
Keep the same columns, arithmetic, masks and recovery.
Prefer the simplest version eliminating all four branches
without spills. Evaluate counts on the full instruction path
of the previous version only if loop trips can be verified.
Also compare with the strict lower bound of one traversal
of each loop. Check the best surviving octet and direct
version at full host width. Do not extrapolate the relative
compiler improvement directly to a GPU speed.

## Native loop reconstruction

The [generator and reader](gfn_direct_sass.py) compile
each arm with genuine CUDA headers, no occupancy override,
and both original launch bounds. Each T4 instruction spans
16 bytes. Resolve labels from nvdisasm and literal addresses
from cuobjdump, require contiguous addresses, one EXIT and
the same instructions with identical operands through it.
Exclude the subsequent self-branch and padding NOPs.
The two decoders agreed across all 48 kernel bodies.

In the original alternating octet, four conditional branches
go to lower addresses. At instruction indices starting from
zero their inclusive intervals are 99–204, 509–615,
1656–1763 and 2005–2106. Each trip subtracts four from a
counter initialized at zero or eight. In the first case
the loop continues until the updated value is −8, in the
second until it is zero. No other counter write or exit
intervenes. Both trips are uniform across all lanes and
fields. A separate reader reconstructed all 20 back edges
on the original octet and direct, row octet and direct and
pitch-260 direct arms, checking the same branch targets and
counts against the second disassembly.

This gives \(2159+106+107+108+102=2582\) instruction
visits per original middle warp, including 512 predicated
moves and eight predicated branch sites. A visit counts
the instruction at a program counter even when its predicate
is false. Hardware issue, active lanes, replay and cycles
can differ. The standalone Clang PTX had no such branches.
The two block barriers survive in each NVIDIA middle. The
two warp synchronization sites remain in the source and the
NVIDIA output has two in-path NOPs. No extra synchronization
was inserted.

### Source equivalence

In a run at depth d put \(h=8/2^d\). The original pair
with group g and inner position i starts at \(2gh+i\)
and ends h words later. The named generator takes
\(k=gh+i\) for \(0\le k<8\) and obtains the same g and i
by division and remainder. For base B the forward index
is \(s+(2^d-1+g)B\), the mirror is
\((2^{d+1}+1-g)B-1-s\). This agrees with the array
formula after collecting the three B terms. The original
order, orientation, cheap-fold condition and inverse-root
selection therefore coincide on both four-level runs.
The direct arm keeps its special inverse swap exception.
The last single forward level of the octet requires the
full fold at depth zero, so that level is emitted explicitly.
Expanding this one level by a generic four-level rule would
use the wrong bound.

## Results

| Middle | Body through EXIT | Visits | Registers | Frame | Spill stores / loads |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rounded scalar octet | 2,233 | 2,701 | 80 | 8 | 8 / 8 |
| Rounded vector octet | 2,290 | 2,753 | 80 | 0 | 0 / 0 |
| Original alternating octet | 2,159 | 2,582 | 80 | 0 | 0 / 0 |
| Row octet | 1,968 | 2,385 | 79 | 0 | 0 / 0 |
| Pitch-260 octet | 1,999 | 2,416 | 79 | 0 | 0 / 0 |
| Unpadded direct | 2,068 | 2,491 | 80 | 72 | 72 / 72 |
| Row direct | 1,866 | 2,283 | 80 | 0 | 0 / 0 |
| Pitch-260 direct | 1,868 | 2,285 | 80 | 0 | 0 / 0 |
| Row direct, recentered weights | 1,877 | 2,294 | 79 | 0 | 0 / 0 |
| Row direct, wide fold | 1,855 | 2,272 | 80 | 0 | 0 / 0 |
| Fixed unpadded octet | 2,009 | 2,009 | 80 | 0 | 0 / 0 |
| Fixed row octet | 1,827 | 1,827 | 80 | 0 | 0 / 0 |
| Fixed pitch-260 octet | 1,861 | 1,861 | 80 | 0 | 0 / 0 |
| Fixed unpadded direct | 1,986 | 1,986 | 80 | 88 | 84 / 84 |
| Fixed row direct | 1,737 | 1,737 | 80 | 0 | 0 / 0 |
| Fixed pitch-260 direct | 1,739 | 1,739 | 80 | 0 | 0 / 0 |

The controls reproduced all targeted archival register and
spill counts. Frame and spill columns are bytes. The selected
row arms require 17 KiB shared per 256-thread block. At 80
registers, three such blocks require 61,440 registers and
52,224 shared bytes. The forward and inverse columns use
63 registers and 32 KiB with 512 threads, fitting two blocks.
These are allocation limits pending actual device queries.

| Visit class | Original octet | Fixed row octet | Fixed row direct |
| --- | ---: | ---: | ---: |
| MOV and IMAD.MOV | 547 | 28 | 19 |
| IMAD.WIDE | 97 | 100 | 164 |
| IMAD.HI | 171 | 171 | 153 |
| IADD3 | 366 | 427 | 420 |
| Global loads and stores | 96 | 96 | 94 |
| Shared loads and stores | 80 | 80 | 80 |
| Predicated visits across classes | 520 | 0 | 0 |

The fixed row octet removes 29.240899% of middle visits and
the guarded direct removes 32.726569%. Even charging the old
loops for a single trip gives reductions of 15.377490% and
19.546086%. Alternatively, giving the old code all 520
predicated visits for free leaves 2,062 versus 1,827 or
1,737, reductions of 11.396702% and 15.761397%. These two
stress cases use different assumptions. They do not bound
elapsed-time savings. The column bodies have 803 and 800
visits per warp. With 45,056 warps per pass the two selected
changes remove 34,017,280 and 38,072,320 middle instruction
visits per square. The cooperative boundary, memory stalls,
dependency chains, clock speeds and register allocation also
affect elapsed time.

### Check after removing disabled instructions

For the original control an extra pass reconstructed the
predicate masks at each instruction. The first and last
loops compare R22 and R36, initially zero and incremented
by 16. The second and third compare four times R26 and
UR4 respectively, initially zero and incremented by four.
Each loop therefore compares offsets 0 then 16 to
−32, −16, 0, 16, 32 and 48. The third loop copies five
uniform predicates with a three-way AND whose two other
inputs are true. Follow each predicate through its reuse
for the loop branch. In all eight traversals 16 of the
64 conditional moves are enabled. Four of eight branches
are taken. Removing all 384 disabled moves and the four
untaken branches gives **2,194 enabled sites**. On this
convention the fixed row octet removes **16.727438%**
and fixed row direct removes **20.829535%**. The mask
check took .07 M4 CPU / .07 elapsed seconds. Device
timing must resolve the cost of predication.

### Full-width arithmetic

Both fixed row arms passed Clang UBSan on all 23,068,672
words and nine connected boundaries each. The wrong root
changed 1,835,008 and 1,966,080 words respectively. The
[original wrap and scale controls](gfn_direct_sixteen.md#full-width-checks-and-price-sensitivity)
passed in both runs. Reject both unpadded direct builds for
spills. Select the [fixed row octet](gfn_fixed_interval.md)
first for the full-interval device comparison. Its smaller
change in wide products and shared normalization make its
cost easier to isolate.

## Reproduction

Generate sources from the project using the pinned Python
environment. Use an empty staging directory and transfer
only it and the script to a Linux compiler environment.
Here the temporary directory placeholder is /tmp/gfn-stage.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_direct_sass.py host
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_direct_sass.py stage /tmp/gfn-stage
~~~

The Linux ARM64 build used Debian 13, g++-13 13.3.0-16,
NVCC 13.0.88 and cuobjdump and nvdisasm 13.0.85. Unpack
linux-sbsa archives for cuda_nvcc, cuda_cudart, cuda_crt,
cuda_cccl, libnvvm, cuda_cuobjdump and cuda_nvdisasm into
one directory with one leading path component removed.
Check each archive against the [NVIDIA CUDA 13.0.2 manifest](https://developer.download.nvidia.com/compute/cuda/redist/redistrib_13.0.2.json).
The observed manifest SHA256 was
fce66717a81c510ffeb89ecc3e79849ab34af3b80139f750876d9033e31d71c2.

~~~sh
nice -n 19 python3 -B -u gfn_direct_sass.py build /tmp/gfn-stage /var/tmp/gfn-cuda
nice -n 19 python3 -B -u gfn_direct_sass.py audit /tmp/gfn-stage
~~~

Final 64-source map SHA256
288022941497736be0fcc6c5522ce4c9d070d737efe7cb97c55f3aef72896af8.
The original ten-arm map had digest
b88b80ab1033e821c045a761f6f813aa1f12f8b86ff5623a0337ae338130744a.
Root and CUDA input headers were generated on the M4.
The native builds used 14.29 and 8.07 guest CPU seconds,
14.46 and 8.43 wall, peak RSS 147,568 and 152,996 KiB.
The M4 audit took .31 CPU / .36 elapsed seconds, peak
29,786,112 bytes. The full host replays together took
55.38 CPU / 58.20 elapsed seconds, peak 371,425,280 bytes.
Setup, transfer and independent inspections are additional.
The temporary one-core Linux guest was shut down and removed
after the standalone and integrated builds.
