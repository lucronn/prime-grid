# Native cost of the paired 512-row square

## Protocol before native compilation · December 24, 2026

Test the [two-column proposal](gfn_family_local512_pair.md)
on the existing unrotated d=484 known composite. The exterior
has to fit in 64 registers per thread and 59,392 dynamic
shared bytes at 1,024 threads. Each middle thread keeps two
16-word rows and needs genuine aligned 64-bit accesses. Check
both the plain and permuted root variants, the ordinary B
middle, the ×1 and ×3 pipelines and all six conversion kernels.

Use the same pinned NVCC 13.0.88 and g++-13 13.3.0 cross-check
as the [128-row comparison](gfn_family_local128_native.md).
Compare the two disassemblers, scheduler fields and machine
bytes. Count native load widths, stack traffic, instructions,
encoded distances and dependency waits on the actual warp
paths, including both halo and loop. Assume a single successful
grid poll. Charge 1,584 middles, 1,583 internal boundaries,
field and parity entry and exit, and draw packing. Hold the
original standalone entry, exit and verification work fixed.

Require exact arithmetic on the public host control, resource
fit, paired load widths and a positive request margin after
spills. Require lower visits and encoded spacing against the
matched B interval on both multiplier endpoints before timing.
If the margin fails, check what removing all local-memory
instructions alone would buy. Keep all sealed observations
out of the experiment. Use a one-core 1 GiB compiler guest
and one low-priority host numerical thread. No cloud request
or elapsed credit in this study.

## Follow-up protocol after the address spills

The natural byte-pointer copy scalarized. Explicit 64-bit
PTX restored paired loads and stores. The original exterior
spills 399.875 MiB per boundary. Recomputing thread addresses
with a shuffle brings that down to 45.65625 MiB but increases
instruction visits. Both have higher encoded spacing even
with free local operations. Test a new additive transpose.

Write the raw row as 256y + 16z + x. Put it at 273y + 17z + x,
leaving 32 holes per column. This costs another 2,816 shared
bytes and absorbs each outer stride directly into the memory
instruction. Inner reads and writes keep the original mask on
x. Check all bank residues, the full connected calculation,
native spills and both interval endpoints against the same
screen. Keep the compiler artifacts local.

## Decision

The padded exterior with wide transfers and ordinary roots
uses **0.504% fewer warp instructions** over 1,584 squares.
Its encoded issue spacing rises **5.14–5.27%**. Permuting the
roots gets closer on spacing but adds visits. The largest
reduction in modeled requests, 13.575%, comes with 11.994%
more visits. All six wide combinations miss the timing screen.
Stop before spending T4 time on these variants.

### Connected arithmetic

The [exterior](gfn_family_local512_exterior.cuh) keeps eleven
field slabs and seven incoming words per row. Its 40 strips
read the prior two columns, seed the carry, synchronize the
grid and then work in place. The [generator](gfn_family_local512_exterior.py)
checks the two pipelines and six conversions in Clang and
restores every one of 23,068,672 field words and 2,097,152
parity and draw positions in the host conversion check.

The [staged checker](gfn_family_local512_exterior_check.py) uses
the generated middle, exterior and reference sources. The
[connected replay](gfn_family_local512_exterior_check.cpp)
matched 31,143,552 root bytes after a separate permutation
and every word of the first tiled middle. It used the full
2,097,152-digit ring and the public known composite at d = 484.
It ran two consecutive dense steps at ×1 then ×3, followed by
the sparse seam for draws 1212 and 1220. Per boundary it
checked the following in the ordinary and padded layouts.

* 46,137,344 inverse and emitted words, 2,097,152 parity values
  and 20,480 incoming records.
* 23,068,672 words of the subsequent forward transform.
* The padded address check traced all 6,144 shared accesses
  per field across both directions, including the unfenced
  handoff between iterations. The 1,024 used and 64 unused
  positions per field give 62,208 shared bytes. No warp
  bank collision occurred in the checked transpose and carry
  maps. The unpadded exterior uses 59,392 bytes.

The first two dense steps also have [integer formulas](gfn_discovery_parity_dense.py).
Each isolated slope-bit, lift, transfer-sign, slope-sign,
upper-parity or final-shuffle change altered output at both
multipliers. Changing all seven shuffle partners at once
altered 7,168 and 6,630 incoming words on the first pair,
but only the first test showed changed output residues
(11,264 versus zero). The [carry construction](gfn_family_local512_carry.md)
explains the cancellation and provides stronger controls.
Host execution serializes the barriers and uses aligned copies
for the explicit PTX loads. Actual cooperative execution and
elapsed GPU performance remain unmeasured.

### Native instructions

The [driver](gfn_family_local512_native.py) stages the linked
B control, ordinary B middle, four paired middles, original
exterior, refreshed thread indices, padded exterior and both
directions of each conversion. NVCC 13.0.88 rejected the
original word-pointer alignment intrinsic at the LLVM type
check. Casting the pointer to a byte pointer solved compilation
but emitted one load per byte. Requesting 64-bit transfers
explicitly in PTX restored all 16 paired loads and stores.
Both wide middles use 128 registers and 34,880 shared bytes.
That fits one block of 16 warps per SM. B fits three blocks
of eight warps, each with 80 registers and 17,408 shared bytes
per block. The paired exterior fits one 32-warp block with
64 registers per thread. Launch occupancy on a T4 still
requires runtime validation.

| Middle | Visits per warp | Spacing | Wait sites | Image loads / stores | Modeled MiB |
| --- | ---: | ---: | ---: | --- | ---: |
| B, one row | 1,286 | 2,746 | 55 | 16 / 16 words | 233.750 |
| Plain copy | 3,099 | 6,303 | 203 | 128 / 128 bytes | 1,513.875 |
| Permuted copy | 3,153 | 6,309 | 214 | 128 / 128 bytes | 1,464.375 |
| Wide | 2,677 | 5,328 | 100 | 16 / 16 pairs | 270.875 |
| Wide permuted | 2,712 | 5,228 | 110 | 16 / 16 pairs | 232.375 |

The paired middle runs 22,528 warps compared to 45,056 for B.
The 48 shallow twins and eight singles use two sectors apiece
or one after permutation. The six deeper reads add four each.
One shared header and one unit across both passes give 138
or 82 sectors. Only the plain byte copy spills, with one
64-bit local load and one store.

The [native audit](gfn_family_local512_sass.py) verifies
agreement of both disassemblers, the instruction bytes and
scheduler fields against the binaries. Its two counts follow
each warp and separately sum the issuing population at each
instruction. They agree on both multipliers in all exterior
builds. The direct paths take one successful poll. They charge
40 leaders, 880 transform warps on the halo, 45,056 on the
regular pairs and 65,536 regular carry warps. Eight blocks
execute 52 pairs and 32 execute 51. Each boundary includes
267,264 warp arrivals at block barriers and 64,256 loop backs.

| Exterior | Frame / spill stores / loads per thread, bytes | Local warp instructions | Local MiB | Visits per boundary |
| --- | --- | ---: | ---: | ---: |
| Original | 176 / 176 / 284 | 3,275,776 | 399.875 | 87,749,224 |
| Refreshed | 8 / 16 / 20 | 374,016 | 45.65625 | 101,766,344 |
| Padded | 64 / 64 / 64 | 761,856 | 93.000 | 84,364,848 |

Each local word instruction costs four sectors on the
unpredicated warp. The original stores 44 words once per
thread, then reloads 70 per transform thread and one per
carry thread. The padded version changes 44 to 16 and
70 to 15. The refreshed variant has three sites per setup
warp, one per active transform warp, three per carry warp
and two per loop back.

Field and side accesses add 6,155,008 sectors per boundary.
The native inverse uses 70 vector-root sectors plus three
header sectors. The forward uses two extra because one
128-bit instruction combines the header and first root.
This adds 6,597,360 sectors, for 389.171387 MiB before
spills. The model excludes the grid protocol and caches.
Charge 352 MiB for converting the field layout in both
directions, 16 MiB for the sides, and 59.40161 MiB for
reading and writing full permuted banks when used. Original
standalone entry and exit work is common. The five charged
conversion grids add 95,354,880 visits and 217,120,768
spacing units. The sixth conversion would unpack draws.

### Interval cost and limits

B uses 230,414,886,974 warp visits, 489,359,784,594 spacing
units and 13,218,040,491 wait sites, with 40,070,163,366
modeled 32-byte sectors on the changing part. The two
internal multiplier corners bound every mixed word because
the counts add linearly and both final exits cost the same.

| Exterior and wide middle | Visits | Encoded spacing | Wait sites | Sector requests |
| --- | ---: | ---: | ---: | ---: |
| Original, plain | +1.822% | +9.069 to +9.090% | +12.944 to +13.729% | +37.261% |
| Original, permuted | +2.364% | +8.339 to +8.361% | +15.644 to +16.429% | +32.279% |
| Refreshed, plain | +11.452% | +8.062 to +8.126% | +12.242 to +13.027% | −8.593% |
| Refreshed, permuted | +11.994% | +7.333 to +7.397% | +14.942 to +15.726% | −13.575% |
| Padded, plain | −0.504% | +5.140 to +5.267% | +6.566% | −2.464% |
| Padded, permuted | +0.038% | +4.411 to +4.538% | +9.266% | −7.446% |

Removing every local-memory instruction leaves spacing
3.807–3.934% higher for the padded permuted build. Grant
free setup, halo, loop backs, local operations, endpoints,
conversions and all 27 regular predecessor shuffle, move,
edge-read and edge-write sites. The same build still uses
496,562,786,304 to 497,496,477,696 spacing units, **1.472
to 1.663% above the entire control**. This sensitivity holds
the rest of the machine schedule fixed. New scheduling can
change the instruction mix. Target arithmetic in the shared
transform stages before revisiting this layout. Elapsed
credit is zero. The [campaign model](gfn_family_intervals.md#recount-of-the-existing-schedule)
remains 93,490.705158 conditional T4-years at probability
.500089126765061.

### Reproduction and resources

Use the [host environment](gfn_direct_sass.md#reproduction)
and the [NVIDIA toolchain](gfn_fourth_link.md). Stage in
an empty directory. Run build on Linux with the staged
directory and the three Python modules for the paired
driver, [kernel builder](gfn_family_local128_native.py)
and [linked builder](gfn_fourth_link.py). Return the
resulting tree for the host audit.

~~~sh
nice -n 19 python -B gfn_family_local512_exterior.py
nice -n 19 python -B gfn_family_local512_exterior_check.py
nice -n 19 python -B gfn_family_local512_exterior_check.py --skew
nice -n 19 python -B gfn_family_local512_native.py stage stage
nice -n 19 python3 -B gfn_family_local512_native.py build stage --toolkit /var/tmp/gfn-cuda
nice -n 19 python -B gfn_family_local512_sass.py stage
~~~

Source map SHA-256
`7116e2c8cede1339672c2b1066361352c4126a1e34b826b72f8229aeb3babdd3`.

| Principal run | CPU seconds | Peak RSS bytes |
| --- | ---: | ---: |
| M4 virtual exterior and conversions | 3.20 | 209,584,128 |
| M4 connected arithmetic | 20.68 | 510,001,152 |
| M4 padded replay with address tracing | 28.49 | 510,083,072 |
| Single-core Linux compilation and disassembly | 19.60 | 344,133,632 |
| M4 native audit | 1.58 | 96,305,152 |

The table excludes setup, development runs and separate
reproduction. The temporary 1 GiB compiler guest was removed.
No GPU, Colab or held-out outcomes were used.
