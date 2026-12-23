# Does the shared tensor product help in the resident prime test?

## Protocol · December 23, 2026

Compare the [six-instruction column](gfn_discovery_byte_fan.md)
with the actual [resident schedule](gfn_family_column_middle.md)
using staged S columns, B middle and the archived carry on the
public d = 484 composite. Use the isolated pairing as a hypothesis.
A smaller standalone kernel can still lose in the resident schedule
due to register limits, preload traffic, waits and barriers.

Keep the signed first forward, final inverse, checkpoint representation
and standalone exit. Use the new arithmetic only between successive
squares. Preload both directions for each active slot from unused
root-bank capacity. Account for bytes, warps, alignment, storage,
synchronization, sign choices and the parity-dependent carry. Require
exact integer reconstruction and legal producer ranges independently
of signed residue representatives. Compare the full physical square
path against the serial implementation and an independent arithmetic
oracle. Include multipliers one and three, a signed seam, checkpoint
publication, cold restoration, redraw and deliberate damage. Record
any differences in raw representative or checkpoint bytes. An
incorrect comparison or lost restart is grounds to stop or repair.

For an assembly comparison generate control and experimental bodies
with matching Clang device settings and cached NVIDIA CUDA 13.0.88
tools targeting sm_75. Keep the two directions, 142-epoch dispatch,
1024-thread cooperative blocks, B middle interfaces, carry and
barriers. Identify any simulated host or grid functions. Charge the
full staged preload. Require at most 64 registers, no spills and at
most 65,536 shared bytes. Compare executed paths by job, including
the high-multiply and IMMA prices of the isolated test where possible.
Check whether a change survives at the level of the complete mixed
step. Only end-to-end controlled device measurements can reduce the
conditional campaign time.

Use public constants and the known composite only, no new candidate
labels. Keep host computations offline, sequential, one low-priority
thread, and if needed one temporary offline compiler guest. No GPU
or Colab allocation. If linked resource or instruction costs exceed
the bounds, identify the missing change before proposing device time.

### After the first resident assembly

Both Clang builds move many lane-dependent addresses into the
prologue, retaining them over every grid synchronization. The S
control spills 156 bytes of stores and 160 of loads, versus 40
and 40 for the byte replacement. The published NVCC control has
no spills. Try matched per-epoch lane and block reads using
volatile PTX moves of the actual special registers. Recalculate
role-dependent addresses where consumed, preserving thread numbers,
dispatch, barriers and layout. Reject comparisons that use a
spilling control to claim savings. If the per-epoch change fails,
try a genuine NVIDIA device frontend on the same module before
drawing conclusions about register pressure on the deployed paths.

### After limiting the lifetime of per-thread indices

Reading lane and block IDs inside each epoch reduced S to 60
registers with no spills. The byte path retained one spilled
word, the grid update increment. Reading the block ID again
at its use inside the leader branch instead of hoisting the
decision removed the remaining spill. Keep all grid dimensions,
synchronization, traffic and loop structure in the model.

Test one arithmetically exact alternative in that same build.
For the two private chunks, replace the opposite signed table
by subtracting each packed private sum after decoding its two
bytes. This would use four matrix operations, four packs and
four extra additions per output pair, breaking even at price
two per matrix instruction before addressing and loads. Verify
the signed high and low recombination including low byte −128.
If this breaks the register limit, keep it only as a negative
result. Compare the unit, double-IMMA and double-high costs,
encoded spacing and waits, with both carry multipliers.

## Result

Both byte variants passed the three-square host check. The
six-product version issues 4.75–4.76% fewer warp instructions
in the mixed-call proxy. With matrix instructions charged twice,
the four-product version leads. Both have more encoded wait
sites than the matched scalar. The time saving remains unknown.

### Exactness

The [generator](gfn_discovery_byte_resident.py) retains the
signed first forward, final inverse, standalone exit, B middle,
transfer and parity paths. Only the internal boundary adds 2q
to the emitted value. This leaves parity unchanged and feeds
the unsigned operand. The [slot](gfn_discovery_byte_resident.cuh)
carries two 992-byte panels, 4,368 bytes of roots and 16 bytes of
alignment. Its 398 vector copies read the packed bank starting
at byte 139,904. The next live section starts at 279,712.
Two slots starting at shared byte 45,504 reach 58,240, leaving
7,296 bytes in the existing 65,536-byte allocation.

The four-product variant first combines each signed byte pair
as a + 256b, then adds or subtracts the private term. For
all 16,384 checked pairs across 64 fields and both directions,
the opposite coefficients reconstruct to exactly the negative.
In the 72 cases with a = −128 the low byte stays −128 and the
two high bytes sum to one. Twice 16 × 255 × 128 × 257 fits
signed 32 bits. Both variants use the same six-table preload.

The [host replay](gfn_discovery_byte_resident_chain.cpp) and
[staging driver](gfn_discovery_byte_resident_chain.py) ran the
public d = 484 composite at full size with undefined-behavior
checks. Each pass compared 23,068,672 inverse and carried words.
For ×1, 506,516 inverse and 222,084 carried representatives
differed from serial. For ×3 the counts were 507,643 and
253,820. All matched modulo their fields after removing the
2q bias. The second signed inverse and ×3 exit had zero raw
differences. Consuming the internal ×3 forward through a third
square also gave zero differences on the signed inverse and
×1 exit. The analytical oracle covered the first two squares.
Parity agreed throughout. A nearest-only rule missed 636,298
positions and all five injected transfer faults were detected.

Cold restoration of the signed second exit passed the independent
GMP check across 2,097,152 positions and 25,165,824 ordinary words.
Redraw changed 746,827 signed representatives while preserving
all residues. At the sparse negated seam with draws 1212 and
1220, the actual de-biased carry was used for publication.
One inverse representative changed, with zero changes in carry
or redraw. The seven checkpoint faults and three GMP parity
mutations failed as intended on each restart.

### Matched compilation

[Clang device generation](gfn_discovery_byte_resident_native.py)
models the CUDA 13 cooperative grid barrier with release and
acquire, the workspace test and two block barriers. All three
arms use the same signed wide-multiply override and register
lifetime controls. The final S, M, F resident entries used
60, 64 and 64 registers with zero stack and spills for both
carry multipliers. The separately callable folded control in
each module has identical instructions across arms and spills.
The resident count excludes that unused entry.

The [audit](gfn_discovery_byte_resident_audit.py) checks both
disassemblies, locates the instruction bytes in the images,
matches the exact 48,640 schedule bytes and counts converged
warp paths. The divergent fallbacks are outside these paths.
For 142 epochs over 40 blocks, pay one successful poll at
every grid barrier, all 78 live preloads, idle roles, and
one seed warp per bootstrap. The remaining 15 bootstrap
warps skip the seed and still advance. Each internal call
uses 45,056 forward and 45,056 inverse warp paths. Each path
has 16 global loads, 16 global stores and one 512-thread
barrier. Shared-product dependencies in M were checked by
register version. F issues each matrix product with zero
accumulator.

| Arm | Forward / inverse visits | Matrix instructions | High multiplies | Internal visits ×1 / ×3 |
| --- | ---: | ---: | ---: | ---: |
| S scalar | 635 / 683 | 0 / 0 | 72 / 72 | 92,758,994 / 92,496,722 |
| M six | 546 / 613 | 48 / 48 | 64 / 56 | 85,594,544 / 85,332,272 |
| F four | 560 / 619 | 32 / 32 | 64 / 56 | 86,495,600 / 86,233,328 |

Preload visits are 49,186 for S and 48,640 for M/F. For S
the 35 single entries use 18 sectors and 238 twins cover 119
more. The generated twin loads issue two 64-bit strided reads
per lane, each requesting the 119 sectors. At 32 bytes per
sector, the pre-cache request counts are therefore 256 per
slot for S and 199 for M/F, or 19,968 versus 15,522. Distinct
sectors summed per slot instead rise from 10,686 to 15,522.
These measures alone cannot determine cache traffic or latency.

Charge 1,583 internal calls, 1,584 fixed B middles and the
[fixed exterior](gfn_family_column_base_audit.py). Scalar proxy
totals are 238,700,277,314 and 238,285,100,738 unit visits
for ×1 and ×3. A December 23 correction replaced the older
1,327-visit K middle in the calculation with the deployed
1,286-visit B middle. This subtracts 2,926,116,864 visits
from each arm. Price differences are identical for both.

| Arm | Unit visits saved | Matrix ×2 savings | Matrix and high ×2 savings | Break-even matrix price, high at 1 / 2 |
| --- | ---: | ---: | ---: | ---: |
| M | 11,341,324,350 | 4,494,254,142 | 6,206,021,694 | 2.656 / 2.906 |
| F | 9,914,952,702 | 5,350,239,230 | 7,062,006,782 | 3.172 / 3.547 |

F saves 4.15–4.16% of unit visits. Relative to S, F reduces
encoded spacing totals by 16.63 / 13.58 billion but adds
0.732 / 0.660 billion visits with a nonzero wait mask for
×1 / ×3. M reduces spacing by 6.13 / 6.88 billion and adds
1.410 / 1.196 billion wait sites. These are static counts.
The [archived scalar columns](gfn_family_column_base.md) with
NVCC used only 591 / 641 visits compared with 635 / 683 here.
Extrapolating these Clang differences directly to the existing
campaign would mix compiler effects and arithmetic changes.

### Reproduction and decision

Run both host replays with Python 3.12, python-flint 0.9.0,
NumPy 2.5.5 and gmpy2 2.3.2. For the matched device model,
use Clang 22 and CUDA 13.0.88 ptxas for sm_75. Assemble the
three subdirectories separately.

```sh
python -B gfn_discovery_byte_resident_chain.py
python -B gfn_discovery_byte_resident_chain.py --four
python -B gfn_discovery_byte_resident_native.py prepare /tmp/resident
python -B gfn_discovery_byte_fan_native.py build /tmp/resident/S
python -B gfn_discovery_byte_fan_native.py build /tmp/resident/M
python -B gfn_discovery_byte_fan_native.py build /tmp/resident/F
python -B gfn_discovery_byte_resident_audit.py /tmp/resident
```

CUBIN SHA-256 in S, M, F order

```text
b171a14d733a1618d59e56db6844afe3fd29328b289b172c505082a43e4dc5db
e5a75f5532e941d0282083c7cd06f22d9a80211f44aa17aee9ee6d2f99da9973
88feb3cb8eb814975dddbfeff0a56123f7c471b80ec4fbe3f85b87bcf1abfdf4
```

The full launch and linked source units also passed host/device
Clang syntax with the parent's stubs for both variants. M and F
host runs took 29.57 and 26.90 CPU seconds, maximum 491,683,840
resident bytes, one low-priority M4 thread. The final syntax and
audit runs used 7.35 and 1.94 CPU seconds. Earlier replays,
preparation and the one-core offline compiler guest are additional.
The guest has been removed. No GPU, Colab or new campaign results.

Next compare the actual NVCC resident builds with production grid
synchronization. Keep separate S+B, M+B and F+B builds. Within
each generated trial the K/N/B middle alternatives all use the
same resident, so their internal comparisons cannot time this
change. Check canonical digits, parity, restart, spill status
and all bytes moved before any controlled device timing.
Keep 93,490.705158 conditional T4-years.
