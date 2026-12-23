# Measuring checked parity checkpoints

## Protocol before the first run · December 21, 2026

The [three parity trials](gfn_discovery_ordinary.md#combined-estimate-at-modeled-50-discovery-odds)
established slice timing. The unresolved cost here is preserving
work at transitions. At the nominal quota, each extra millisecond
per redraw and export is worth 22.185023 T4-years. A direct resident
refresh can skip a cold import after every publication. Keep one
checked cold import per span and price the complete path.

* Use the two measured plans d = 484 and 538 at physical width
  2²¹. Use the same eleven fields, scales, signed planes and
  parity bytes as the square. Compare a staged twelve-plane
  ordinary export and signed carry with a separate GMP oracle.
  Check each cold restoration and direct resident redraw against
  their own floor and wrap equations. Require every position and
  every plane to agree on a controlled full image and a fresh
  random image for each plan. Include digits near both signed
  limits, midpoint discontinuities, low ties and a nonzero seam.
* Check the equations from the last six ordinary planes before
  committing the export or restored state. Test both directions
  under isolated plane, parity and carry corruption. Test range,
  fractional and coherent edge failures locally. Use Clang
  undefined-behavior checking and host/device preflight before
  requesting a device. Any arithmetic failure disqualifies timing.
* Use one low-priority thread and a single free T4 if idle under
  the established zero-balance, watchdog and release guards with
  a 180-second work window. Use synchronized host wall time in
  milliseconds. Include zeroing and retrieving the sticky error
  flag in both checked conversions. Include generation, midpoint
  normalization and upload of 4 MiB of fresh random data and
  redraw into disjoint storage. Exclude independent test downloads
  and GMP audits. Preserve all storage and verification charges.
* Time 24 cycles per plan, alternating which plan runs first
  in groups of six. Report the mean, median and maximum across
  every cycle, including the first. Use the componentwise
  maxima across both plans for the cost decision. Record
  clock and temperature. Keep the historical transfer floors
  of 7.853344 ms for export, 23.203218 ms for redraw, both
  stress premiums of 1 and 5 ms and 160.2131 ms per import.
  Charge only positive excess over each applicable allowance.
  Keep both the pilot and distinct integration charges, compare
  their maximum with nominal V at each of the three [R yield
  assumptions](gfn_discovery_ordinary.md#yield-and-checkpoint-sensitivity-results).
  Require a net saving to keep the timing case. Also report
  whether a 10% reduction survives. A faster conversion earns
  zero rebate. Device data cover resident-memory processing.
  Durable storage and full-duration throughput remain open.

## Independent checks and exact redraw

The [device functions](gfn_discovery_boundary.cuh) use the
[scaled export](gfn_discovery_scale_bridge.md#export-to-twelve-ordinary-planes)
with the actual multiplier d, core S, radix C = dS and signed
negacyclic shift J. Let e be the resident digit, t the five
centered terms and k the correction giving
`e = Σ tⱼ S/qⱼ + kS`. The half-shift projection b has absolute
error below one relative to the unrounded sum by the
[grid bound](gfn_discovery_parity_grid.md#arithmetic-and-restart-checks).
Thus c = k + b satisfies |c| ≤ d, and the exported digit
`x = d e − C c + Jc` has |x| < C.

A cold restore extracts v as the centered residue of x modulo d
and constructs `e′ = (x − v)/d + S J⁻¹v`. The final position
uses the negative of the first centered residue, including the
tie −d/2. The producer uses the first six ordinary fields. The
reverse checks start independently from the last six. For each
basis of product P they center the six CRT terms and recover
the integer correction with reciprocals rounded to 46 fractional
bits. The [table generator](gfn_discovery_boundary.py) checks
that |x|/P < .01 on permitted inputs and that the accumulated
rounding error is below .001. Thus the nearest lift is exact.
For damaged data the verifier tests the reconstructed signed
integer against the bound and all remaining ordinary fields.

Write v = Jc, w = c for an export and w = J⁻¹v for a cold
restore, using the centered v in the latter. Both reverse checks
require the integer quotient `(x−v)/d`, the corresponding low
bit from x modulo 2d, and all eleven scaled congruences for
`(x−v)/d + S w`. At export the source digit bound follows
from integrality and |x| < C except at |w| = d, where a separate
sign test enforces w(x−v) ≤ 0. At cold import the independent
ordinary bound is |x| ≤ C + 2²⁴. The centered v and its signed
successor imply |e′| < C. Every cold low residue is validated
at its own index before acceptance of the complete image.

Only after a successful export may a fresh resident redraw read
the frozen source. For midpoint u use
`h = floor(e/C + u/65536)` and `e_new = e − C h + Jh`.
Instead of an approximate floor with a rare fallback, compute
both signs of `65536 e + u C` and `65536 e + (u−65536) C` by
six radix-2³⁰ columns. The five basis weights include the
factor 65536. The final weight S has coefficient
`65536 k + d u` or that value minus 65536 d. The generator
bounds the dot products and carries within signed 64-bit
arithmetic. The midpoint table is normalized before upload
and stays available for the subsequent square. A cold redraw
can choose a different digit at a discontinuity. Both shift
corrections telescope modulo Cⁿ+1.

The [separate GMP oracle](gfn_discovery_boundary_reference.h)
uses a 4,096-position bank with seed 20261221540 and a final
digit C/2. It obtains k by exact division and the redraw
threshold by ceiling division. It checks every ordinary word,
carry, signed input and output field and all three parity maps.
The [host test](gfn_discovery_boundary_host.cpp) covered
32, 4,095, 4,096, 4,097 and 65,536 positions per plan, including
the wrap and both sides of each digit limit. It rejected
coherent fractional and out-of-range cases and damaged planes,
carries, low residues and bits under undefined-behavior checks.

The [trial](gfn_discovery_boundary_t4.py) uses seven pinned
sources, manifest
`b3a200f309ea33b87aedff1b3d115a8abae3b356a558f6bd5a3d13af373b09b7`.
Clang compiled all five sm_75 entries without local storage
or calls in the inspected PTX. The [receipt verifier](gfn_discovery_boundary_receipt.py)
accepted a synthetic schedule and rejected eight altered logs.
The host test, preflight and synthetic check used 1.96,
2.54 and .74 CPU seconds on one low-priority M4 thread,
respectively, peak RSS 160,579,584 bytes.

## Physical T4 measurements

Both layouts passed all ten full-image audits, two with
controlled midpoint tables and eight with independent random
tables. The trial checked all 2,097,152 positions in each audit.
All 100 isolated fault checks rejected the damaged images.
Each of the 48 cycles performed both reverse checks, generated
and uploaded a new midpoint table and refreshed the original
frozen input. The controlled inputs repeat a bank of digits.
These timings cover the checkpoint code on synthetic inputs.

| d | Operation | Mean ms | Median ms | Maximum ms |
| ---: | --- | ---: | ---: | ---: |
| 484 | Export | 6.273457 | 6.272316 | 7.756028 |
| 484 | Import | 8.163511 | 8.167424 | 10.120664 |
| 484 | Redraw | 18.514617 | 20.489288 | 23.812536 |
| 538 | Export | 5.769097 | 5.330871 | 8.930090 |
| 538 | Import | 7.501075 | 6.861335 | 11.726976 |
| 538 | Redraw | 14.913354 | 14.543695 | 17.342148 |

The sensor snapshots ranged from 585 to 1,530 MHz and 52–54 °C.
The [earlier grouped test](gfn_discovery_ordinary.md#grouped-t4-result--december-21-2026)
reached 77 °C with clocks down to 450 MHz. These short-run
maxima give measured scenarios and can be exceeded in long runs.
CUDA 13.0.88 reported 44–64 registers per thread and zero stack
or spills across the five kernels.

### Cost at fixed nominal V

Let J be the primary quota, A the retry grants, E, I and D the
peak export, import and redraw times in ms, and r the stress
premium already paid in each rate (1 pilot, 5 integration).
With positive part denoted by brackets, add the following
T4-years to the corresponding prior charge.

~~~text
(318 J + 1.05 A) / 31557600000 ×
(684 [E − 7.853344 − r]₊ + 683 [D − 23.203218 − r]₊ + [I − 160.2131]₊)
~~~

The export and import maxima came from cycle 13 of d = 538,
and redraw from cycle 9 of d = 484, counting from zero.
The pilot export exceeded its allowance by .076746 ms.
Every other charged excess was zero. Keep the higher bill
per case, against 112,524.691365 T4-years for nominal V.

| R density | Additional T4-years | Pilot | Integration | Savings | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | .851929 | 99,185.889962 | 99,180.310625 | 11.854111% | 1.134483× |
| .99 | .860535 | 100,152.909303 | 100,146.981169 | 10.994727% | 1.123529× |
| .95 with larger supply | .897184 | 104,270.817340 | 104,263.369348 | 7.335167% | 1.079158× |

These conditional 50% budgets retain the [candidate, delivery
and cost assumptions](gfn_discovery_ordinary.md#yield-and-checkpoint-sensitivity-results),
including the higher 1,700,000 supply premise in the final row.
The independent reader initially tested zero excess and rejected
it. Repricing with decimal arithmetic matched all three increments.
Starting with the printed six-decimal baseline changes the last
digit of the nominal price to 3. The table uses the unrounded
production prices.

### Receipt and resources

The [report](<../experiments/short-transform-332268407/race/cuda-gfn-discovery-parity-boundary/ef423293384d4be7ba5c931836b16fc0/report.json>)
has SHA-256
`d14f11281f72d32dfc8e8909ef99e7e4aedffd3ffbe48ef2378ac13b0df897a7`.
Build and trial took 6.724 and 14.390 s. The report arrived at
33.967 s and release completed at 34.666 s. The meter (local file `budget.json`)
recorded ten checks, a 1.32 CU/hour peak, .012711 elapsed CU
equivalent and zero metered units. A fresh status read showed
zero assignments and zero rate.

The M4 controller with automatic verification used 9.50 CPU /
40.88 elapsed seconds and peak RSS 207,896,576 bytes. The
offline verification used 5.03 CPU / 5.41 elapsed seconds,
peak RSS 173,113,344 bytes. The two independent raw audits
used .07 CPU / .14 elapsed seconds combined, peak 24,199,168
bytes. Use the [offline low-priority prefix](gfn_discovery_survival.md#reproduction-and-resources)
for each command.

~~~text
gfn_discovery_boundary.py
gfn_discovery_boundary_t4.py
gfn_discovery_boundary_receipt.py
gfn_discovery_boundary_t4.py --verify ef423293384d4be7ba5c931836b16fc0
~~~
