# Resident byte arithmetic with the production compiler

## Plan before native compilation · December 23, 2026

Test the [two host-verified column variants](gfn_discovery_byte_resident.md)
against the priced scalar S with B middle. Use the public d = 484
composite, archived dispatch and unchanged signed ingress, egress
and checkpoint arithmetic. Use separate linked builds with CUDA
13.0.88 NVCC for sm_75 and real cooperative grid synchronization.
Reproduce the scalar S and reference K instruction digests, B
middle, ports, dispatch bytes and whole scalar 1,584-step
single-poll visit count of 230,414,886,974. Compare the complete
executable resource report, raw machine code and two disassemblers.
Each new resident must fit 64 registers and the 65,536-byte
allocation, avoid spills, and issue the expected warp matrix
operations. Check all ordinary paths, preloads and both carries.
If compilation fails, correct the shared source and repeat.
If a path spills, isolate which live values can be shortened,
with unchanged cooperative behavior and input/output ranges.

Count instructions, encoded spacing, wait sites, pre-cache
sector requests and grid synchronization. Compare at unit,
double matrix and double matrix plus double high-multiply
prices. Include the case of slow blocks holding up all other
blocks at every grid barrier. Compare against the actual
production B middle (1,286 visits). The earlier Clang estimate
used the older K count until the denominator correction.
Treat real GPU time as unknown. If both mixed proxies lose
with no offsetting scheduling advantage, retire these versions.
If a candidate is competitive, check whether it can run beside
the actual scalar on the same inputs, outputs, parity and roots.
Require independent validation before credit. No candidate
search, new labels or access to the 43-bit holdout.

Use one low-priority thread and one temporary 1 GiB ARM64
compiler guest. Use cached NVIDIA archives checked against
the pinned distribution manifest and standard Debian build
dependencies. Keep the computation local and remove the guest
after the checks. No GPU, paid compute or Colab allocation.

## NVCC result and decision to time the two designs

The [linked audit](gfn_discovery_byte_nvcc_audit.py) reproduces
230,414,886,974 scalar visits. M saves 8,567,306,810 and F saves
7,140,833,850 at unit price. When each matrix instruction costs two
visits, M saves 1,720,236,602 and F saves 2,576,120,378. F also
has fewer encoded waits than M, though both exceed S. Both remain
competitive when charging the slowest block at every grid barrier.

## T4 comparison protocol fixed before allocation · December 23, 2026

Run the [combined comparison](gfn_discovery_byte_compare.py) on the
known d = 484 composite with one free, supervised T4, 660 seconds
maximum work, including build and return. [Driver](gfn_discovery_byte_t4.py)
manifest `15c05847b2c261431615b50ab8fea9afa8d8f219239398a4799ceb8482d5e25b`,
seed 20261223013. Require the normalized full linked image and
all three middle kernels to match the offline audit. The three
methods use the same B middle and the same packed root address.
Warm up with SFM, MFS and measure SMF, FMS, MFS, SFM, FSM, MSF.
Each method gets 9,504 scored steps. Use one draw table per
triple, identical input and scratch addresses, and two draws per
endpoint. Verify all 18 canonical states and parity digests against
the earlier run. Recompute the ordinary twelve-field reference at
steps 28, 1,612, 3,196, 4,780 and 6,364. Live words must agree
modulo their fields within the legal range. Restored words must
agree exactly and be centered. Require binary parity throughout.

Use the [two timing recounts](gfn_discovery_byte_receipt.py) and the
[current price calculation](gfn_discovery_byte_price.py). Each
challenger must win at least five of six rounds and 0.5% pooled
on each clock at 74 °C or hotter throughout scoring. Require at
most 2% drift on each arm, positive savings in each consecutive
pair, half, relative order and single omission, and lower inclusive
elapsed cost with redraw, publication and cold restoration. Require
the worse of absolute peak and weakest transferred ratio to save
against both the current and fee-matched bills across all three
yield assumptions. A qualifying change needs an independent
reversed-order confirmation with a different seed before credit.
Keep 93,490.705158 conditional T4-years until confirmation.

## What the compiled programs actually do

NVCC 13.0.88 and G++ 13.3.0 built the four complete programs.
The audit matched cuobjdump and nvdisasm instruction by instruction
across 29 entries for each separate executable and 34 for the shared
trial. All 24 common named entries matched byte for byte. For the
linked module, each of its eight text sections in the joint build
matched the separate build including scheduling bits. The S module
also reproduced the [archived image](gfn_family_column_middle_t4.py)
after normalizing the path tag. The two dispatch tables comprise
48,640 bytes. S uses 60 registers per thread and M and F use 64.
All six timed entries use three barriers and zero spill bytes.
The two launch sizes are 40 blocks by 1,024 threads for resident
work and 256 threads per block for the B middle.

| Method | Forward visits / spacing / waits | Inverse | IMMA per direction | High products per direction | Boundary visits |
| --- | ---: | ---: | ---: | ---: | ---: |
| S scalar | 591 / 1,122 / 47 | 641 / 1,189 / 45 | 0 | 72 | 87,525,014 |
| M six products | 534 / 1,120 / 56 | 580 / 1,110 / 66 | 48 | 64 | 82,112,944 |
| F four products | 548 / 1,007 / 51 | 586 / 1,002 / 58 | 32 | 64 | 83,014,064 |

Both carry multipliers give the same table. Per boundary count
45,056 warp paths each way, 65,024 steady carry paths, 32 seeds,
480 corresponding nonseed paths, 768 idle column paths, 25,344
idle carry paths and 141 grid synchronizations. Each synchronization
charges one successful poll per block. The 1,584-step comparison
adds 1,583 boundaries, 1,584 B middles of 45,056 × 1,286 visits,
the signed primary transforms and the final carry. All 800 scalar
preload warps visiting the bank selector also pay a high multiply.

S uses two strided 64-bit loads on 35 single entries and one
128-bit load on 238 twins, requesting 2 × 18 + 119 sectors
per active slot. M and F each preload 398 aligned vectors at
139,904 bytes into each bank, requesting 199 sectors. Over 78
slots that adds 109,824 bytes of requests per boundary, or
173,851,392 bytes per interval before cache effects. The address
check verified all 16 immediate offsets and pointer lifetimes
on each image port. See the [physical lane check](gfn_discovery_byte_fan.md#addresses-and-traffic).

| Price of matrix / high product | M visits saved | F visits saved | M busiest-block savings per boundary | F busiest-block savings per boundary |
| --- | ---: | ---: | ---: | ---: |
| 1 / 1 | 8,567,306,810 | 7,140,833,850 | 5,632,622 | 5,077,102 |
| 2 / 1 | 1,720,236,602 | 2,576,120,378 | 1,270,382 | 2,168,942 |
| 2 / 2 | 2,862,681,370 | 3,718,565,146 | 1,998,222 | 2,896,782 |

The [barrier calculation](gfn_discovery_byte_barriers.py) prices each
block's paired jobs before selecting the maximum at every epoch.
Charge all 40 blocks that maximum, keeping one-poll overhead fixed.
At unit prices S rises to 96,732,742 per boundary. The total
instruction savings for M and F are 3.7182% and 3.0991%, or
3.6395% and 3.2806% under the busiest-block assumption. Pricing
matrix instructions twice reduces the summed savings to 0.7466%
and 1.1180% of scalar unit visits. The break-even matrix prices
with high products at one are 2.251 and 2.564. At price two,
charging 0.804 or 2.124 additional visits per extra wait site
respectively erases the savings. These are static sensitivities.
Encoded waits do not determine stall duration.

## Could mixing the two directions do much better?

Assume we can choose the M or F body independently in each
direction at the observed instruction costs. Treating every
visit as one unit, let m, h, s, w be nonnegative **additional**
charges for a matrix instruction, high product, unit of encoded
spacing and wait site respectively. The cost of F minus M is

    D_forward = 14 − 16m − 113s − 5w
    D_inverse =  6 − 16m − 108s − 8w.

The high-product and overhead counts cancel. A positive inverse
difference forces a positive forward difference since s < 6/108
and their difference is 8 − 5s + 3w. The only potentially useful
mix is M forward with F inverse. Its advantage per pair over the
cheaper complete method is at most min(D_forward, −D_inverse).
Weighting these arguments by 8/13 and 5/13 bounds the minimum by
(82 − 48m − 364s)/13. Equality at m = s = 0, w = 20/13 gives
a ceiling of **0.19526% of the original scalar unit count**.

For the busiest-block calculation there are 138 epochs with both
directions, two with inverse only and two with forward only.
When both appear, some inverse job is paired with a carry at
least as expensive as any forward job. There are no seeds in
these 138 epochs. Throughout the useful region D_forward ≥ 0,
s ≤ 14/113. The inverse costs more than the forward in both
methods by 46 − 10s + 10w for M and 38 − 5s + 7w for F.
Consequently the gain per boundary is bounded by
640 × min(2 D_forward, −140 D_inverse). Weights 112/113 and
1/113 cancel w and leave nonpositive coefficients of m and s.
The bound is 640 × 2,296/113, attained at m = s = 0, w = 434/565.
Over 1,583 boundaries this is **under 0.009% of scalar unit
visits**. The audit checks both equality cases by replaying every
epoch with rational costs. This bound is conditional on fixed
compiled bodies and the stated linear prices. A new layout or
different instruction scheduling would require another analysis.

## Reproduction

Use the [offline environment](gfn_discovery_prefix42.md#reproduction)
on the host and add google-colab-cli 0.8.1 for archived verification.
The temporary one-core Debian guest used the linux-sbsa toolkit
with cuda_cccl, cuda_crt, cuda_cudart, cuda_cuobjdump, cuda_nvcc,
cuda_nvdisasm and libnvvm checked against NVIDIA's distribution
manifest with SHA-256
`fce66717a81c510ffeb89ecc3e79849ab34af3b80139f750876d9033e31d71c2`.
The host stages the four subdirectories. Copy them and the
[build script](gfn_discovery_byte_nvcc.py) into the guest, build
there, and return the complete tree for the audit. The second
command requires the guest's G++ 13.3.0 and GMP development files.

~~~sh
python -B gfn_discovery_byte_nvcc.py stage /tmp/nvcc S M F combined
python3 -B gfn_discovery_byte_nvcc.py build /tmp/nvcc S M F combined --toolkit /var/tmp/gfn-cuda
python -B gfn_discovery_byte_nvcc_audit.py /tmp/nvcc
python -B gfn_discovery_byte_t4.py
~~~

The sorted eight text digests hashed together give
`eb2bc2b299ceb208936f5c6b57066144ab75175dfe12ec384c44675a07782eb9`.
The joint image with its eight path digits zeroed gives
`62f8b03ea60fb776abb310f002a716e6d1e59ad33e7a303ac4b6ad5e8fbe4926`.
The final combined build used 9.54 guest CPU seconds and 414,508 KiB
peak memory. The final host audit used 4.09 CPU seconds, 4.31 wall
seconds and 180,715,520 peak resident bytes. Initial builds, tests
and guest setup are additional. The temporary guest was removed.

## T4 failure and release · December 23, 2026

**Exclude the entire trial from performance estimates.** The
supervised T4 returned exit 1 with `signed live mismatch` on the
public d = 484 composite. The initial SFM and MFS triples matched
at step 1,612. After restart, S and M each passed protected export
and restoration at step 3,196. Comparing their live arrays raised
the alarm. This preempted the cold comparison, the F visit and
the independent endpoint checks. Five ordinary reference runs
through 6,364 had completed, but the final comparison and canonical
recording phase never ran. The partial readings favored S in both
warmups and the interrupted pair. Neither challenger earns credit.

The alarm combines a range check, a residue comparison and a binary
parity check. The receipt lacks the failing index, both images and
the random draws. The seed fixes the warm prefix. The later draws
come from fresh system randomness. The receipt cannot identify a
faulty arm or distinguish equivalent encodings from a wrong result.

| Archived item | Value |
| --- | --- |
| Attempt | `e1ea53607e5147a0981608d419b60df8` |
| SHA-256 of report.json | `0558323a713d011c9a55f45b0d86d3c89b8b0f6cccd1dd221e87d9cd534c0c99` |
| SHA-256 of trial output | `7f267916d7d1147f11b8d05811c405780adedb57e0915e2de51961ac3e79ec84` |
| Build / trial / receipt from assignment | 27.87 / 335.88 / 377.81 seconds |
| Confirmed release | 17:59:10 UTC, 553.85 seconds from assignment |
| Checks / elapsed rate estimate / billed | 125 / 0.203080 CU / 0 CU |

The provider's usage count lagged the stop request. The original
lease was reconciled under the run lock. Both the archived final
meter and a fresh status read showed zero assignments, zero hourly
rate and zero balance. The supervisor's verifier accepted the
lease and report identity and then rejected the recorded trial
error as required. An independent audit matched all 54 source
hashes against the regenerated payload and the fixed manifest,
the compile command, the normalized module, the B middle summaries,
the 6,365-bit prefix and 34 assembler entries after normalizing
compiler tags and timing lines. The GPU receipt retains summaries
of the disassembly. All 54 output lines up to failure were
consistent with the expected order and clocks.

### Reproducing a possible source of disagreement

The [CPU diagnostic](gfn_discovery_byte_mismatch.py) uses the
archived radix C = 484S and the public [parity oracle](gfn_discovery_parity_check.py).
It puts a single nonzero digit
`x = isqrt(S*(65536−draw)//(65536*a))` at position zero. Its
square has one nonzero coefficient. Construct two admissible
inverse arrays for that square by changing one representative
by exactly one modulus. Plane indices start at zero.

| Multiplier a | Draw | Plane | First word | Second word | Absolute bound |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 12 | 2 | −338,285,879 | 667,822,794 | 742,671,299 |
| 3 | 4 | 0 | 515,588,427 | −569,687,734 | 804,549,804 |

In both examples let H = 484ax². The carry emits (H, 0, …)
or (H−C, 1, …). The values are equal as ordinary integers.
The parity bit at index one changes, and the live comparison
rejects the pair. The two cold restorations coincide. A separate
temporary C++17 replay compiled the archived recover, project and
emit routines with undefined-behavior checks. Both signed and
2q-shifted paths matched all 352 field words after centering
and all 32 parity bits.

Cold encodings can differ as well. The diagnostic finds adjacent
values u and u+1 at which the boundary carry changes from 241
to 242. For H = floor(C(65536−49156)/65536), the live vectors
(H, u, 0, 0) and (H−C, u+1, 0, 0) meet the internal emission
bound. Restoration gives (H, u, 0, 0) and (H, u−C, 1, 0).
The two values are still H+uC. An extra boundary-only example at
H = 1 exercises the −484 guard. The archived host boundary code
confirmed all four encodings and rejected four parity mutations.

These constructed inputs show that the comparator can reject
equal values within the arithmetic bounds. Whether both transforms
produced such representatives during the failed run remains open.
Use `python -B gfn_discovery_byte_mismatch.py` from the offline
environment above with the local attempt archive present. The final
M4 diagnostic used 0.76 CPU seconds, 0.81 elapsed seconds and
77,103,104 peak resident bytes. Exploratory and C++ checks additional.

Keep the original failure gate and the scalar baseline. Given the
partial readings, retire these two versions from further timing.
For any future design with a substantive cost advantage, retain
the first failing index, check flags, per-arm snapshots and draw
state before aborting. Compare each protected lift independently
to the ordinary reference at that endpoint. Count a speedup only
after successful complete trials and independent confirmation.
