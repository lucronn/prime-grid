# Shorter addresses in the 11-field transform

**The compiled layout removes 0.602421% of the warp instruction
visits in a 1,584-step interval.** The encoded issue spacing drops
0.628290%, while the count of dependency wait sites rises 1.079826%.
These are static SM75 results for the archived d = 484 composite.
Elapsed time and its effect on the prize budget remain open.

## Address map

Number 128 tiles by t = 8i + g where 0 ≤ i < 16 and 0 ≤ g < 8.
The new storage order is T(t) = 16g + i. Each tile contains eleven
fields of 16,384 words. The middle warp's stride between consecutive
values of i drops from 5,767,168 to 720,896 bytes. Inside a tile the
address of each 128-byte line relative to the tile stays fixed.

The forward mask XORs a multiple of four with i. The inverse mask
XORs a multiple of eight. Thus each forward group of four values and
inverse group of eight can share one pointer, with displacement at
most 5,046,272 bytes. The [address audit](gfn_family_column_ordinal.py)
proves this across all rows and lane groups. Using the wrong mask
changes 17,301,504 of 23,068,672 positions per direction.

The [linked experiment](gfn_family_ordinal_link.py) keeps the
archived parity warm-up and an independent twelve-field reference.
B is the earlier middle. G expresses the addresses in groups with
the earlier storage order. R uses the same grouping with T.
The outer columns, continuous carry and final recovery all use
matching layouts. The dispatch module uses its two 24,320-byte
slots for the two resident tables. Bits 4 through 10 of the R
table carry the physical tile. The high byte retains the logical
tile for draw and parity lookup, bootstrap and direction reversal.
Physical parity would reverse 2,048 of 4,096 carry jobs. Tile 127
stays fixed, including its two wrapped predecessor digits.

## Native results · December 23, 2026

Representing the middle pointer as `data + pos + offset` removed
the eight pairs of extension instructions but introduced wide
arithmetic. Its first R build still visited 1,286 instructions
with 2,754 issue spacing and 59 wait sites. Computing the bounded
integer sum first, `data + (pos + offset)`, changed the machine
code. The largest word address is 23,068,671. Every middle uses
80 registers, 17,408 shared bytes, 42 root sectors per warp and
440 root bytes per lane.

| Middle per warp | Visits | Issue spacing | Wait sites | Pointer extensions |
| --- | ---: | ---: | ---: | ---: |
| B, original | 1,286 | 2,746 | 55 | 8 |
| G, grouped addresses | 1,284 | 2,736 | 59 | 8 |
| R, rotated storage | 1,268 | 2,713 | 57 | 0 |

The scaled carry computes an integer offset before adding the
pointer and uses the masked physical tile times 11,264 words.
The earlier table uses 16t as the corresponding operand. Both
address exactly the intended plane. For a regular carry this
reduces B from 409 to 407 visits and R from 411 to 408. The
two standalone columns in R each add two visits per warp. Exit
adds two visits for full and short warps. Both multipliers agree.

| Full 1,584 steps | Warp visits | Issue spacing | Wait sites |
| --- | ---: | ---: | ---: |
| B, archival carry | 230,414,886,974 | 489,359,784,594 | 13,218,040,491 |
| G, archival carry | 230,272,149,566 | 488,646,097,554 | 13,503,515,307 |
| R, separate tile extraction | 229,338,049,614 | 487,147,552,685 | 13,360,772,299 |
| B, scaled carry | 230,207,399,998 | 488,640,064,146 | 13,218,040,491 |
| G, scaled carry | 230,064,662,590 | 487,926,377,106 | 13,503,515,307 |
| R, scaled carry | 229,026,819,150 | 486,285,184,941 | 13,360,772,299 |

The [native recount](gfn_family_ordinal_native.py) charges 1,584
middles, 1,583 cooperative launches, standalone ingress, inverse
and final carry, including three short output warps. It assumes
one grid poll per synchronization. The two disassemblers agreed
on all 34 entries in each build. The instruction bytes and both
tables match the extracted ELF modules. The unscaled B control
reproduces the two previously measured resident instruction hashes
and the B middle hash. The checked kernels have zero spills and
local storage. The independently weighted visit count agrees with
the earlier [full-interval counter](gfn_family_column_base_audit.py).

Compared with scaled G, scaled R saves 0.451109% of visits, 0.336361%
of spacing and 1.057080% of waits. Compared with scaled B, it saves
0.512834% of visits and 0.481925% of spacing with more waits. In
a simple additive sensitivity, 16.50 extra spacing units per new
wait would consume the spacing advantage over scaled B. An encoded
wait can cost zero or stall a warp. Real cache and memory partition
traffic, scheduling and barrier spins require a device comparison.

## Check coverage and next test

The host compiled the standalone entry and carry expressions with
the actual exit layout, checking every logical digit in both layouts
and directions, all eleven fields and all wrapped seeds. Independent
table decoding verified 5,632 column jobs and 4,096 carry jobs and
caught changes in each of the selector, half, tile, field-plane and
logical carry bits. The CUDA host recorder checked 2,098,476 launches
for each arm in each build across 1,048,576 real exponent bits.
These checks cover addresses, launches and compilation. A full device
replay still needs to compare the signed outputs and parity planes,
live and restored states and independent reference digests.

The next test is a same-device B versus R comparison on the known
composite with scaled carry in **both** arms. Keep an archived B
control to price the carry change. Check the same step 28 through
6,364 digests as the [previous trial](gfn_family_column_middle.md),
and meter the full boundary work. No GPU, Colab or reserved outcomes
were used here. Retain 93,490.705158 conditional T4-years.

## Reproduction

From the ordinary [offline Python environment](gfn_family_link_control.md#reproduction)
run the following with fresh output folders.

~~~sh
python -B gfn_family_ordinal_link.py --unscaled --stage control
python -B gfn_family_ordinal_link.py --stage scaled
~~~

In each staged directory use the [one-core ARM64 compiler setup](gfn_direct_sass.md#reproduction)
with Debian 13, g++-13 13.3.0-16, libgmp-dev and NVCC 13.0.88.
The first ELF module supplies the runtime. Disassemble the two
modules containing the experiment.

~~~sh
nvcc -ccbin g++-13 -std=c++17 -O3 -arch=sm_75 -Xcompiler=-pthread -o check -I. -Xptxas=-v gfn_discovery_match_trial.cu gfn_family_column_link.cu -ldl -lgmpxx -lgmp > compiler.txt 2>&1
cuobjdump --dump-sass check > assembly.txt
cuobjdump --dump-resource-usage check > resource.txt
cuobjdump --extract-elf all check
nvdisasm --print-code check.2.sm_75.cubin > second.txt
nvdisasm --print-code check.3.sm_75.cubin >> second.txt
~~~

On the host run `python -B gfn_family_ordinal_native.py control scaled`.
The two final low-priority host preflights used 16.49 CPU /
18.52 wall seconds together, peak 230,031,360 bytes. The native
builds used 9.51 and 8.51 CPU seconds, 9.66 and 8.57 elapsed,
peak 409,900 KiB. The first wide-pointer pilot cost another 8.07
CPU seconds in the guest. The host audit took 1.37 CPU / 1.40
wall seconds with 130,416,640 peak resident bytes. Setup, transfers,
development checks and separate disassembly are additional. The
one-core, 1 GiB guest was shut down and removed. The reference
outputs are under `/private/tmp/gfn-ordinal.O5XCUra2/control` and
`/private/tmp/gfn-ordinal.O5XCUra2/scaled-out`.
