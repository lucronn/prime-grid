# One tiled layout for the shifted squaring loop

## Protocol before integration · December 21, 2026

The [native resource build](gfn_discovery_direct_native.py) isolates
the cooperative boundary and standalone carry. Its internal columns
use a tiled 32-word pitch. Its general column and middle kernels
still address natural field planes. The [standalone tests](gfn_discovery_direct_exit.py)
used a separate layout. Directly connecting those two conventions
would feed the wrong coefficients into the next transform.

Build a single header for both endpoint radices with the original
142-epoch kernel, the [signed grouped middle](gfn_aligned_octet_tiles.py),
tiled column writes, a natural entry and natural exit. Compile all
seven kernels together for sm_75. Require unchanged cooperative
and exit paths, 2,340 virtual middle instructions, full column
coverage and the previous launch geometry. Reject any local access,
extra barrier, invalid shared ownership or word mismatch. Compare
both multipliers with the separate natural path. Exercise the
actual dispatch words through every epoch in randomized role order.
Include controls with stale strides, missing seed halves, bad
component offsets and incorrect simultaneous reuse.

Use the two dense trajectories of the [short reference](gfn_discovery_shift_dense.md)
as a source of signed inputs. Require byte equality with the
natural-column host replay through a connected run with both
internal multipliers and the standalone exit. Verify the final
scalar independently. No credit for timings from host simulation.
Use one low-priority M4 CPU thread per driver. The [device
comparison](gfn_discovery_direct_stress.md#next-check-and-reproduction)
still needs full matched timings including protection and exit costs.

## T4 pilot protocol before allocation

Use a single supervised free T4 at the high endpoint, a 180 s
work window and the existing zero-balance release checks. Require
a matching source manifest, receipt, successful release and zero
metered charge. Check the cooperative launch, opt-in, residency,
local bytes and native spill reports. Failure of a device or
arithmetic check ends the comparison. Reject a timing claim on
incomplete, unstable or one-sided measurements.

Run the [dense ramp](gfn_discovery_direct_chain.md#why-the-dense-outputs-are-fixed)
with multipliers 1,3 and check all 23,068,672 signed outputs
against its exact cubic. Separately initialize witness 3 in the
scaled representation with \(e_{n-1}=-3S\). Use the top 1,217
bits of \(S^{n-2}\) from integer enclosures. Check by independently
rounded high powers. Consume the first bit at initialization and
the next 28 to reach a dense prefix. For each of two fixed midpoint
tables run this prefix from scratch. Preserve each table while
advancing that phase. Require bytewise three-way agreement and
four deliberately damaged image controls.

Keep the [six-round schedule and decision](gfn_ring_chain.md#decision-rule).
C and D run separate inverse, carry and forward kernels at each
internal boundary. R uses the retimed cooperative kernel. Every
arm uses identical inputs, multipliers, draws, scaling, entry,
middle and final inverse and exit. Score the last four rounds
against the faster control on each slice. Require at least 1%
pooled saving, all phase, half and order checks, ≤2% drift and
duplicate gap, and both null controls to fail. A successful test
warrants replication. A clear loss retires this placement.
Compare absolute phase means and adverse round prices with the
[full late screen](gfn_discovery_direct_stress.md#decision-at-matched-odds)
as sensitivities. External checkpoint and verification costs
remain separate. Production proof and discovery odds receive
zero timing credit from this pilot.

Preflight produced 59,388 compressed payload characters for
[the supervised trial](gfn_discovery_shift_t4.py). Pin the SHA-256
of the sorted JSON file hash map before requesting the T4.

~~~text
d5e8c68e642985b0d2da3bca44ac606a04f0212b2b8e136348a6f897afee8eab
~~~

The leading 29 bits give 0x1AE8B74B, followed by 590 triples
in 1,188 mixed steps. The one-off independent MPFR and Arb
calculation agrees on the length and head. The [timing code](gfn_discovery_shift_trial.cu)
uses mt19937 with seed 20261221701 modulo \(2^{32}\).

## Schedule sanity check · December 21, 2026

The two archived attempts for the 142-round payload, bd1ab3d1 and
c47514b9, have the pinned manifest above. Both closed with zero
metered CU and idle release meters. Neither recorded a GPU endpoint
or a timing report. A fresh status read found zero assignments and
0 CU/hour. The 141-round schedules below ran locally.

The [scheduler](gfn_discovery_shift_schedule.py) has 40 column slots
per round. The 2,816 inverse and 2,816 forward jobs force at least
141 rounds. The [loop](gfn_aligned_octet_dispatch.cuh) skips the
initial barrier, leaving 140 grid waits. At the start of round 138
in a 141-round plan, the ordered carries require at least 2,783
inverses including the eleven bootstrap halves. At most 2,697
forwards can have completed. By the end of the round the inverse
count must reach 2,805. Counting a half-field through its forward
round therefore requires at least 108 live half-fields. This is a
bound for the specified dependencies and kernel geometry.

The [host replay](gfn_discovery_shift_slice.cpp) passed the 108 and
140 caps at both endpoints with three connected squares each.
The actual peaks were 108 and 115. Each schedule matched
276,824,064 inverse and carried words over the two endpoints,
including the two standalone exits. The scalar reference checked
the dense constructed inputs and each result. These checks use
serialized roles with shuffled order on the host.

### Matched cache sensitivity

Pair each alternative with the original 142-round table at the same
index map, issue order and capacity in the [traffic model](gfn_aligned_octet_rootsets.md).
For each case add the modeled work and wait saving to the difference
of traffic charges. The two schedules can reach their worst relative
performance away from either schedule's peak traffic charge.

| Cap | Peak live | Rounds | Work and wait saving µs | Saving at separate peaks µs | Matched range µs | Positive cases |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 89 | 89 | 142 | 5.914 | 4.594 | 3.826 to 6.443 | 18/18 |
| 98 | 91 | 142 | 11.165 | 10.415 | 0.281 to 10.415 | 18/18 |
| 108 | 108 | 141 | 12.994 | 11.726 | 1.930 to 11.726 | 18/18 |
| 140 | 115 | 141 | 12.994 | 14.431 | −1.350 to 14.431 | 16/18 |

Both shorter plans were weakest under low-bit indexing, striped
order and 14 ways. At cap 108 the largest additional traffic charge
is 11.064 µs at 320 GB/s. Holding other prices fixed, the weakest
case breaks even at 320 × 11.064 / 12.993820 = 272.47 GB/s.
The model compares conservative traffic charges. Its differences
give sensitivities, with no guaranteed lower bound on time saved.

At the [nominal exposure](gfn_discovery_direct_stress.md#native-error-budget)
of 16.466677045 T4-years per internal µs, the cap-108 range would
save 31.78–193.09 T4-years (0.029–0.175%) relative to the already
projected 110,522.648-year shifted implementation. The next decisive
comparison times full slices with both tables on the same GPU,
accounting for the standalone exits and protection costs.

Using the [single-thread prefix](gfn_direct_sass.md#reproduction)
through python -B -u, run gfn_discovery_shift_schedule.py with
--traffic, --replay 108 or --replay 140. On M4, the matched panel
used 20.40 CPU / 21.73 wall seconds and 124,059,648 bytes peak RSS.
The 108 replay used 35.61 / 37.53 seconds and 375,521,280 bytes.
The earlier invocation ending with the 140 replay used 53.54 /
73.67 seconds and 375,537,664 bytes.

## Matched four-arm pilot before allocation

Use [one supervised zero-balance T4](gfn_discovery_shift_pair.py)
with the same high endpoint, 180-second work limit, compiler,
sensor, release checks and original exponent. Pin the manifest
of the 78,960-character package before the request.

~~~text
a38bd5ff201fbaaf6d47f6b5b8d210c759a01bea3e42c54a21655175fa9da664
~~~

The [four-arm comparison](gfn_discovery_shift_pair.cu) uses C and D
as separate-kernel duplicates, R as the original 142-round table
and X as the 141-round table with 108 live half-fields. Require
both two-square oracles, both 28-step prefixes, five damaged-image
controls, clean stacks and spills across ten kernels and all 216
full image comparisons. Measure entire slices, including final
inverse and carry. Cycle the four image allocations by round.
Keep the six rounds, both phases, steps and draws of the first
pilot. Score the last four rounds. In each phase execute all
24 arm permutations once, adjacent reverse pairs, even permutations
in the first scored half and odd permutations in the second.

Apply the [published ordinary criteria](gfn_ring_chain.md#decision-rule)
to R and X separately. The [receipt checker](gfn_discovery_shift_pair_receipt.py)
requires both to pass before advancing the incremental comparison.
Require pooled 100 × (1 − X/R) greater than 200 × |C − D|/(C + D)
on total elapsed times. Also require a positive X gain within each
phase, each half of each phase, both relative execution orders
in each phase, every phase-round and every pooled comparison
omitting one phase-round. These correlated checks determine whether
to replicate. Keep timing sensitivity separate from production
costs and the recorded discovery budget.

Clang 22 compiled all four cooperative bodies with 2,777 virtual
instructions each. The order generator matched all 24 independent
entries. The receipt audit accepted a synthetic ten-kernel report
and rejected 26 damaged records, four directional failures and
one drift control. The synthetic data exercise the checker only.

### Allocation result

Colab returned Service Unavailable before assigning a T4.
Attempt `2df91582ec2a458a9d5fc7de2c5b1545` has all 19 source
hashes matching the pinned manifest above. The controller closed
the reservation after 64.287 seconds. Both meters showed zero
assignments, zero balance and zero rate, with zero units charged.
The archive contains only the budget and sources. The four-arm
time comparison is still open. The M4 preflight cost 2.79 CPU
and 3.00 elapsed seconds, peak 181,207,040 bytes. The controller
used 1.58 CPU and 66.36 elapsed seconds. Synthetic receipt
checks used about 1.88 CPU seconds.
