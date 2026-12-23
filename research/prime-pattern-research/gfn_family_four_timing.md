# Cost of the fourth-power arithmetic on a common script

## Protocol fixed before measuring · December 23, 2026

Compare the current staged d = 484 kernel (K) and the staged
C = 4z⁴ kernel (B) at z = 596,303,557,241. Both are public
composites. The latter is the [matched input](gfn_family_four_connected.md).
Both arms start from 3 with their own radix, field plans, scaled
images, roots, checkpoint tables and independent ordinary replay.
Use the same d = 484 bit prefix in both to isolate arithmetic cost.
The proposed input's real proof prefix agrees on tripling counts
and exit scalars but differs in order. This trial measures a
short arithmetic workload, with no new candidate labels.

| Pair | Order | First step | Length | Triplings | Use |
| ---: | --- | ---: | ---: | ---: | --- |
| 0, 1 | KB, BK | 29 | 1,584 | 800 | Warm-up |
| 2, 3 | BK, KB | 1,613 | 1,584 | 812 | Mixed |
| 4, 5, 6, 7 | KB, BK, BK, KB | 3,197 | 1,537 | 0 | Plain |

Begin after 28 initialization steps. Supply the same fresh draws
within each pair. Reuse the last verified cold state of each
preceding phase. All plain intervals restart from step 3,196.
Require all 24 deliberate corruptions per arm to fail verification,
parity tracking throughout, checkpoint verification and cold
restart on every interval, plus nine independent 12-field
comparisons per arm through step 4,733. Check the two isolated
dispatch arrays, launch resources and code for the timed kernels.
Retain the source manifest and verify the report and release.

Pool times separately for each scored phase. Use the larger
of elapsed GPU and host B/K ratios in each. Compare both to
1.00966778328 for a 1% projected saving and 1.0204383939 to
match the [reference cost](gfn_family_four_step_margin.md).
Report absolute step rates, order dependence, peak overheads,
setup and costs including publication, refresh and restoration.
Flag any scored sensor below 74 °C or absolute half-to-half
time drift above 2% in either phase on either clock or arm.
Price adverse cases as extra reserves on the 0.90% width
projection. Retain all pairs even on an unstable device.

Use one low-priority local thread and one supervised zero-balance
T4 pilot with an 840-second window. Stop on an incomplete receipt
or a failed check. Pilot timing alone earns zero campaign savings.
Any positive result still needs independent hardware replication,
a timed 82-seed screen and evidence for the assumed prime yield.

## Offline checks and allocation result

The [driver](gfn_family_four_timing.py) assembled both arms with
a common 6,365-bit prefix. The proposed radix's own 1,048,577-bit
proof prefix passed the independent bounds and matched counts
and exits at both intervals. On the common script, a short
unscaled replay of the proposed modulus passed 8,192 coefficient
checks and four independent power comparisons through 4,733
steps. The isolated worker imported both build configurations.
Clang accepted the three generated units and emitted 34 main
entries and two per dispatch for sm_75. The checks covered both
scalar paths, barriers, parity and checkpoint operations.
The [scorer](gfn_family_four_timing_score.py) rejected 40 damaged
receipts, including a mutation of every required endpoint.

The [device-image check](gfn_family_four_timing_elf.py) matched
28 kernels in the four prior linked builds. The linked table
occupies 48,640 bytes in each dispatch module. The digest of
the reconstructed bytes and the four prior copies agreed.
A synthetic merged receipt and ten damage controls exercised
the owner and resource checks. The gate fixes the text of
all seven K kernels and B's three invariant transforms.
It computes B's variable constants from C and records hashes
for B's two exits and two resident kernels. The live three-unit
NVCC build and timings await a device.

| Digest | SHA-256 |
| --- | --- |
| Source manifest | e81f8355725d683f593621ae88a14e5e283f9b12576c41b7b028ac48d0d39a7d |
| Linked dispatch bytes | dc9eea20550ff74e4e19e71147eed0dca1f3cf7282cf085ab289bb8d8b9e67c5 |

All three zero-balance requests returned Service Unavailable at
assignment. The retries followed verified idle meters. All three
archives match the manifest, have an empty active slot,
zero assignments and zero metered units on release. None
obtained a GPU or produced a trial report. The supervisor's
elapsed estimates include the assignment waits. A subsequent
account check returned zero balance, rate and assignments.

| Attempt | Request through release, seconds | Elapsed estimate, CU | Metered CU |
| --- | ---: | ---: | ---: |
| 898e48d4a82249ec934306785d2f44d6 | 64.413 | 0.023618 | 0 |
| 5cc3b7f1a6214bd7bd4806724e0df8e5 | 64.490 | 0.023646 | 0 |
| 814c681757c74e74bdf6d43656ccd02c | 64.470 | 0.023640 | 0 |

One low-priority M4 preflight took 6.85 CPU seconds and
203,669,504 peak resident bytes. The three supervised requests
including repeat preflights took 7.71, 7.74 and 9.37 CPU seconds.
About 12 additional CPU seconds went to development and
offline checks. Keep the baseline at 93,490.705158 conditional
T4-years. The 1.06% projection still depends on actual device
rates, screening costs and prime yield.

## Reproduction

Use the [pinned T4 environment](gfn_direct_sass.md#reproduction).
The first command only checks the payload locally. The second
requests one free pilot. A successful attempt can be replayed
offline using its archived identifier.

~~~sh
python -B gfn_family_four_timing.py
python -B gfn_family_four_timing.py --run e81f8355725d683f593621ae88a14e5e283f9b12576c41b7b028ac48d0d39a7d
python -B gfn_family_four_timing.py --verify "$attempt"
~~~
