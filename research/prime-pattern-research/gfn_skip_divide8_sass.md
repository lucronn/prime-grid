# Native cost of the two-way transform

## Result · December 21, 2026

The [offline replay](gfn_skip_divide8_sass.py) counted **2,588,672
extra warp instruction visits** on the ordinary three-kernel
transform, or 2.127158% above the [wings control](gfn_skip_wings.md).
The [middle kernel](gfn_skip_divide8_native.md) alone adds
1,470,464 visits. That kernel also runs between the integrated
column and carry passes. Price the cooperative columns with
their own compiled code. Any gain on the complete square must
also pay for the transform.

The replay checked both timing radices. It matched the transform,
arithmetic and NTT headers to the two generators, compared both
disassemblies instruction by instruction and found each compiled
instruction stream once in its corresponding cubin. Both radices
gave the same counts. The hardware architecture was sm_75. The
replay used the already compiled data on the CPU.

## Direct paths

Every active warp handles 32 groups of 16 words. Each field
therefore contributes 4,096 warp traversals of each ordinary
kernel. Six fields take the S path and five take the T path.
The field is uniform across a block. Count through the executed
EXIT, including branch, address, load and synchronization sites.
The three kernels have no live backward edges. The self-loops
after EXIT are padding. The replay rejects extra branches,
predication and unrecognized paths.

| Kernel | Wings | Split S | Split T | Extra warp visits |
| --- | ---: | ---: | ---: | ---: |
| Forward | 614 | 648 | 619 | 937,984 |
| Middle | 1,452 | 1,501 | 1,465 | 1,470,464 |
| Inverse | 635 | 639 | 639 | 180,224 |
| Total per warp | 2,701 | 2,788 | 2,723 | 2,588,672 |

Program counters below count 16-byte instructions from the start
of each function. Both ordinary predicates test
\(q>\mathtt{0x41080000}\). The forward branch at 90 goes to
120 for T, skipping 29 sites. The middle branch at 875 goes to
903 for S. T traverses 876 through 902, including a jump to 966.
S traverses 903 through 965. Both reach the common join.

| All ordinary kernels | Wings | Split |
| --- | ---: | ---: |
| Warp instruction visits | 121,696,256 | 124,284,928 |
| Encoded issue distance sum | 248,303,616 | 255,283,200 |
| Sites with nonempty wait masks | 6,623,232 | 5,705,728 |
| Global load visits | 5,767,168 | 5,816,320 |
| Logical global read bytes | 1,787,822,080 | 1,794,637,824 |
| IMAD and unsigned form | 36,630,528 | 37,412,864 |
| IMAD.HI and unsigned form | 14,553,088 | 15,290,368 |
| IMAD.WIDE and unsigned form | 5,541,888 | 5,656,576 |

The product rows include address generation. The scheduler
figures use the [encoded distances and dependency masks](gfn_skip_root_stalls.py).
Other warps can fill issue gaps. The static masks give no
duration for memory or arithmetic waits. This comparison
provides no elapsed-time estimate.

## Root loads and residency

The S middle branch uses one extra 64-bit global load per
thread at PC 905, bank offset 0x2b3380. This adds 6 MiB of
logical reads per transform. Forward S adds another 6 MiB
for the plain arm. The ordinary wings forward code at PC 359
also fetches the fourth word at offset 0x80c after a full
128-bit load at offset 0x800 from the same register at PC 358.
That redundant scalar read disappears across all eleven fields,
saving 5.5 MiB. The net change across the three kernels is
+6.5 MiB and +49,152 warp load visits.

The outer roots span more distinct addresses. The old forward
64-bit and final 128-bit loads each touch one 32-byte sector
per warp. The new index \(8h+(\mathrm{lane}\bmod8)\), with h
the half-warp bit, selects 16 records at stride 16. Each new
64-bit arm load touches eight sectors. The two final loads at
306 and 310 read the same eight sectors. At the front, PC 31
loads the weighted arm and S alone visits 95 for the other arm.
The contiguous terminal correction pair uses eight sectors per
warp. Sector counts describe address coverage. Cache reuse and
actual DRAM traffic require measurement.

The middle register count rises from 78 to 80. Rounding per
warp to 256 registers gives 20,480 registers per 256-thread
block in both builds. With 17,408 shared bytes per block the
SM can accommodate three blocks or 24 warps. Columns use 64
registers per thread, 32,768 shared bytes per 512-thread block
and two resident blocks or 32 warps. All checked kernels
reported zero local, stack and spill bytes.

## Cooperative column cross-check

Both scaled multipliers and both radices use the following
column paths. Dispatch begins at 865. Its branches at 872,
875 and 877 target 2216, 1566 and 2881 respectively. The
forward role begins at 878 and compares q at 928 against
0x41080001 with a greater-or-equal test. The branch at 934
targets 961 for T only. The converged path falls through
the divergence test at 1029, whose helper target is 0xb4c0
in bytes. The inverse roles at 2095 and 2761 have always-false
branches to byte offsets 0xb850 and 0xbbc0. Both ordinary
role ends at 1565 and 2215 branch to the common join at 2881.
The regular inverse falls through. Direct lengths up to the
join are 688 for S forward, 662 for T forward, 650 for held
and 665 for regular inverse, before dispatch and common grid
work. These counts are separate from the ordinary totals.

## Reproduction

Use the four [native builds](gfn_skip_scale_native.md) in a
directory with children wings_one, wings_four, scaled_one and
scaled_four. Each child supplies the headers, cubin, two
disassemblies and compiler and resource reports.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_skip_divide8_sass.py /tmp/gfn-scaled.ZDVPN3Ot/compiled
~~~

Final replay used 1.41 CPU and 1.51 elapsed seconds on the M4,
with peak RSS 83,640,320 bytes. Exploratory inspection is
additional. No VM or GPU request was made.
