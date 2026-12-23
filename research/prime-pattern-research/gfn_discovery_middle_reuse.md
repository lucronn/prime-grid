# Root reuse inside the 4,096-point middle transform

## Protocol before compilation · December 22, 2026

Use the current [K boundary](gfn_discovery_preheat.md) with
either K or the [shared-offset middle](gfn_discovery_signed_middle.md#offline-combinations).
Test the two physical field plans d = 484 and 538. The controls
already bring each short-root instruction down to a single
32-byte sector per warp. Compare the following ways of reusing
the surviving requests before spending GPU time.

* Check the binary load widths and enumerate all warp addresses.
  Price lane broadcasts and the best possible block-wide reuse
  of the existing addresses, ignoring cache reuse. Check the
  repeated negative modulus and common plane separately.
* Derive the negative modulus from q, tell the compiler only the
  roots are read-only and disjoint, and test the combination.
  Verify the bank invariant on all fields. The input and output
  image can alias each other. Compare both arithmetic choices.
* Pack the final base-512 inverse roots into one aligned record
  per row. Transfer that record once per block into the existing
  transpose padding. Check all physical addresses, every required
  coefficient, live intervals and barriers. Account for the shared
  requests, setup and any changes in the column code. Try the
  two arithmetic choices separately.
* Verify linked sm_75 builds with both disassemblers. Keep the
  40-block K cooperative boundary fixed. Require three 256-thread
  blocks per SM for the middle, zero stack and spills, and no new
  block barriers. Compare executed loads, per-lane bytes, issue
  spacing, instruction visits and wait sites. Charge every path
  including packet preparation. For a timing candidate require
  fewer global sector requests and improvements on all three
  static measures against K at both 1,537 and 1,584 steps on both
  inputs. Require at least one improvement in spacing or waits
  against the shared-offset middle. Verify physical arithmetic
  and damage controls on any qualifying layout. Reserve the 43-bit
  outcomes and allow zero campaign credit from static estimates.

## Results · December 22, 2026

Two replacements cleared every offline comparison. Both use the
shared-offset arithmetic and form −q from q. The first has the
fewest instruction visits. The second also declares the root bank
disjoint from the work image and removes four more root loads.
Neither has a T4 elapsed time.

The [driver](gfn_discovery_middle_reuse.py) regenerates the 16
trials and checks each linked sm_75 image against its pinned digest,
two disassemblies and the encoded control fields. The seven other
kernels match each variant's own parent byte for byte. All middle
kernels keep 17,408 shared bytes, two block barriers, three resident
blocks per SM and zero stack or spills. The table uses the K exterior
for all combinations, including the two shared-offset finalists.
The two field plans give the same counts.

| Middle | Registers | Visits | Spacing | Wait sites | Root sectors per warp | Root bytes per lane |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| K | 80 | 1327 | 2825 | 61 | 49 | 520 |
| Shared offset | 80 | 1279 | 2796 | 59 | 50 | 524 |
| K, derive −q | 80 | 1324 | 2812 | 60 | 46 | 504 |
| K, disjoint roots | 80 | 1337 | 2800 | 54 | 42 | 444 |
| K, both | 80 | 1335 | 2764 | 63 | 42 | 440 |
| K, packed | 80 | 1343 | 2867 | 63 | 41.5 | 396.5 |
| **Shared offset, derive −q** | 79 | 1275 | 2786 | 55 | 46 | 504 |
| Shared offset, disjoint roots | 80 | 1286 | 2736 | 63 | 42 | 444 |
| **Shared offset, both** | 80 | 1286 | 2746 | 55 | 42 | 440 |
| Shared offset, packed | 80 | 1296 | 2812 | 64 | 41.5 | 396.5 |

The [address enumeration](gfn_discovery_middle_sectors.py) counts
one 32-byte sector per short-root instruction and four per deep
plane. The totals include headers and the unit root. Each lane
also reads 64 data bytes. The byte counts sum logical consumers
before coalescing. Actual cache misses and DRAM traffic are unknown.
In K, the 45,056 warps request 67.375 MiB of root sectors per square.
Explicit warp broadcasts save zero sectors and add 5,406,720 shuffle
instructions. Even perfect reuse at the original addresses within a
block could save at most 29.906586 MiB. A separate reading of the
instructions confirmed the sector counts, widths and predicates.

Deriving −q removes three scalar rereads. The original shared-offset
code also reread a word at offset 0x2000c. All eight versions avoid
that read. Declaring just the root pointer restricted lets the compiler
reuse four 16-byte loads across directions and adds a uniform 64-bit
constant load of the root argument per warp. The existing GPU
launcher checks the entire work and root regions for overlap.
The two finalists request 63.25 and 57.75 MiB of root sectors per
square. The 14.29% saving for the latter applies only to those reads.

### Whole-interval checks

These are percentages saved against K with one exterior pair and
the existing 40-block cooperative schedule. The peak columns price
the longest scheduled boundary path. The encoded spacings and
dependency waits describe static scheduling.

| Middle | Steps | Sum visits | Sum spacing | Sum waits | Peak visits | Peak spacing | Peak waits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Shared offset, derive −q | 1537 | 1.607142 | .555814 | 3.834293 | 1.512905 | .530893 | 3.646549 |
| Shared offset, derive −q | 1584 | 1.607141 | .555813 | 3.834291 | 1.512903 | .530892 | 3.646544 |
| Shared offset, both | 1537 | 1.267169 | 1.125879 | 3.834293 | 1.192868 | 1.075399 | 3.646549 |
| Shared offset, both | 1584 | 1.267169 | 1.125878 | 3.834291 | 1.192866 | 1.075398 | 3.646544 |

K with −q passes against K alone, then fails against the shared-offset
control on both spacing and waits. Both packed versions increase waits.
The other three miss at least one K threshold.

### Packed-row check

The [packed version](gfn_discovery_middle_pad.py) fills 720,896
bytes in previously vacant bank slots. Threads 0 through 7 copy a
128-byte record to transpose pads 16 + 17i before the first block
barrier. Eight shared reads follow the second barrier. This adds
176 MiB of logical shared reads and .6875 MiB of shared writes per
square. Both native builds predicate the copy with a thread index
test and execute a straight-line schedule. The compiler splits
the initial q and −q read into two scalar loads. This costs a
sector per warp, reducing savings from the ideal 11.6875 to
10.3125 MiB per square. The packed versions already lose on the
instruction checks before charging setup.

The host initializer verified q and −q for all 64 field primes and
32,768 packet headers. Repacking warm banks on the M4 under UBSan
took about .04 ms per eleven fields. Across both arithmetic choices
and both plans, 92,274,688 signed inverse output words agreed and
22,528 valid stale packets all changed output. Every individual
word corruption was detected structurally before arithmetic.
Malformed encodings can overflow the signed arithmetic, so the
arithmetic damage test uses valid roots from another row.

### Physical checks and reproduction

The [independent coefficient check](gfn_discovery_signed_cross.py)
combines K columns with the selected middle. Each finalist matched
all **46,137,344** perturbed geometric coefficients across the two
field plans. A damaged scale changed all outputs and a corrupted
deep root changed 40,370,176. The minimum margin to the signed
output limit was 67,985,581. The K variant deriving −q passed the
same host check as an additional control. The host exercises the
arithmetic. The restricted pointer annotation takes effect in
device code only.

Follow the [prior build instructions](gfn_discovery_signed_branch.md#resources-and-reproduction)
for ARCHIVE with modes `skipped shared`. Use a new directory TRIALS.
Stage locally, copy TRIALS and the three scripts
`gfn_discovery_middle_reuse.py`, `gfn_discovery_parity_native.py` and
`gfn_direct_sass.py` for the guest build, then return the built
directory for the physical command, which includes the native audit.

~~~sh
python -B gfn_discovery_middle_sectors.py --archive ARCHIVE
python -B gfn_discovery_middle_pad.py host
python -B gfn_discovery_middle_pad.py device
python -B gfn_discovery_middle_reuse.py stage TRIALS
python -B gfn_discovery_middle_reuse.py build TRIALS --toolkit /var/tmp/gfn-cuda
python -B gfn_discovery_middle_reuse.py physical TRIALS --archive ARCHIVE
~~~

The disposable one-core Debian guest used CUDA 13.0.88 and g++ 13.3.0.
The 16 builds used 49.13 child CPU seconds, peak 353,000 KiB.
The guest was stopped and removed. The low-priority M4 physical
command took 14.49 CPU seconds with 187,465,728 peak resident bytes.
The earlier three-way replay took 19.44 CPU seconds. An intermediate
launcher check wrongly expected a GPU segment header in the host-only
input. Moving it to trial staging fixed the replay. Packet host
and PTX checks took 3.74 and 9.22 wall seconds. Setup, source
staging, independent inspections and development probes are additional.
All work here was offline. The 43-bit holdout remains reserved.

### Next measurement

Compare K against both finalists over identical live and restored
intervals on a known composite. Check actual code generation in
the combined timing executable, normalized references, setup and
checkpoint overhead. Use counterbalanced order, then an independent
device and second input for any apparent win. The [last GPU comparison](gfn_discovery_resident.md#matched-t4-result)
lost on time despite fewer requests. The current projection retains
the historical rate. A sustained 1% decrease in the time for eligible
mixed steps alone would save about 847 T4-years before overhead.

## Matched T4 protocol before launch · December 22, 2026

Use [one executable](gfn_discovery_middle_reuse_t4.py) on the
d = 484 known composite. K supplies the common columns, dispatch,
cooperative pipelines and bank. N derives −q with the shared offset.
B adds the disjoint root annotation. Each setup is measured, then
all three use the same root, input, work, draw and parity addresses.
Check the linked [instruction counts and bytes](gfn_discovery_middle_reuse_sass.py)
against the pinned sm_75 builds. Any discrepancy needs review.
The runtime checks occupancy before timing.

Sample two draws at each of four offsets. Warm up KBN, NBK.
Score KNB, BNK, NBK, KBN, BKN, NKB, each with 1,584 steps per arm.
This gives the six permutations once each with opposite order at each
depth. Check 23,068,672 words and 2,097,152 parity bytes on all live
and restored outputs. Require independent twelve-field reference
normalization through step 6,364 and check continuation from steps
1,612, 3,196 and 4,780.

Use the [previous timing and pricing rules](gfn_discovery_resident.md#matched-t4-result)
with the [new receipt reader](gfn_discovery_middle_reuse_receipt.py).
On each clock require at least five wins, .5% pooled time savings,
positive savings in both halves, both orders, all depth pairs and
all single omissions. Require at least 74 °C and at most 2% drift
between halves. Price the worst ratio and absolute peak against
historical and matched K for nominal, .99 and .95 yield including
setup, refresh and checkpoint costs. Examine B against N and
the elapsed-time balance as diagnostics. If both qualify, select
the lower worst elapsed ratio first. Independent confirmation
with a second input is required for any budget reduction.

The 40-file manifest is
`761e444e660abb69f8f9b1ee9284acf0c83aadff1b85e9fac8b147bdc74031d6`.
All 27 virtual device entries and the isolated worker imports
were checked. The receipt test rejected 31 faults. Use one
supervised zero-balance T4 with a 660-second work window and the
existing watchdog and release checks. Reserve the 43-bit holdout.

## Combined executable check · December 22, 2026

Both Colab attempts closed with zero metered CU, idle initial and
release meters and no timing report. The two archived sets of 40
source files agree byte for byte with the offline Linux build. The
attempt IDs are `986eb4be917f40dabb54dee48f340adb` and
`48af5b30d20246858b37dde3d6f14f5b`.

The [native audit](gfn_discovery_middle_reuse_native.py) checked all
27 entries with two disassemblers. The three middle kernels have
exactly the instruction and control bytes of the standalone builds
for both field plans. K, N and B use 80, 79 and 80 registers per
thread, respectively. Each uses 17,408 bytes of shared memory per
block, zero stack and zero spills. The paired cooperative kernels
use 64 registers per thread. A separate inspection of the named
ELF sections confirmed the instructions, constants and resources.

The original audit could accept a stale executable or a change to
a constant outside the instruction listings. It now checks for one
copy of the complete module in the executable and verifies the
module digest after normalizing the one compiler tag in 16 private
symbol names. The test accepted the original and a consistent tag
change. It rejected a stale executable, a duplicate image, one
inconsistent tag, a changed N constant and a changed scheduling bit.
The last two altered both the module and its copy in the executable.

A clean rebuild in another directory passed the same digest check.
The original and repeated builds issued NVCC warning 174-D at
`gfn_discovery_ordinary_ntt.cuh` lines 141 and 148. A diagnostic
copy added the explicit `template` disambiguator before `twist` and
`butterfly` on those two lines. The warnings disappeared and the
normalized device image matched again. Both repeat builds together
used 11.61 child CPU seconds with peak 409,628 KiB on one Linux
core. The guest was removed. The final M4 audit used 1.12 CPU
seconds with peak 131,284,992 bytes.

The [host replay](gfn_discovery_middle_reuse_chain.py) with undefined
behavior checks matched the two dense steps including multipliers
1 and 3, 92,274,688 inverse and carried words and 4,194,304 parity
bytes. The sparse wrap witness and both restart checks passed.
This exercises the arithmetic shared by N and B. The effect of B's
device pointer qualifier and elapsed times still need the T4 trial.

For reproduction, use the [pinned environment](gfn_direct_sass.md#reproduction)
and the [Linux toolkit layout](gfn_discovery_signed_branch.md#resources-and-reproduction).
Copy either attempt's `source` directory and the native script to
a fresh guest directory. Run the build there, then copy its
`compiled` directory back for the remaining commands in the project.

~~~sh
python3 -B gfn_discovery_middle_reuse_native.py build source
python -B gfn_discovery_middle_reuse_native.py audit compiled
python -B gfn_discovery_middle_reuse_chain.py
python -B gfn_discovery_middle_reuse_receipt.py
~~~
