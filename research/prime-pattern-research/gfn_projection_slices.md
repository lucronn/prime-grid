# Matching the compact ring's setup and replay boundaries

## Protocol before the local check · December 21, 2026

Use the [sustained trial](gfn_ring_sustained.md) schedules at shifts
four and one. Compare the original cooperative ring O with a compact
cooperative ring V. P and Q are paired duplicates. Retain the original
octet carry at every slice exit as required by the
[signed range proof](gfn_scale_projection_exit.md). Each implementation
is checked against the same six-field reference during setup and its own
audited images at both ends of each replay. The two signed representations
can legitimately differ.

Predict that replacing six setup slices by twelve on block three alone
will align the compact and ordinary boundary positions in the recorded
reference and all 20 replays. Keep six setup timing rows by timing each
half in order and averaging their two equal-length rates. Expect 3,060
internal cooperative steps and 60 ordinary exits in setup per ring, then
15,120 internal steps and 480 exits in replay. The other three blocks
use the original six slices.

Exercise the generated host schedule using a local launch recorder.
Check both multipliers, constant and alternating streams at lengths 1,
2, 32, 33, 64 and 66, both phases and both shifts. Reject any wrong
launch order, multiplier, exit path, image identity, cumulative count
or setup and replay mismatch. Require the recorder to catch a missing
split, a wrong exit multiplier, a compact exit, a cross-arm snapshot
swap and an unsupported multiplier. Run with one CPU thread and no
device allocation. This test covers scheduling only. Keep the previous
price and require a connected arithmetic check and native timing before
assigning any speedup.

## Local result

The [generator and recorder](gfn_projection_slices.py) passed both
shifts. The original and compact kernels use different namespaces and
resource indices 10–11 and 12–13. They reuse one scratch allocation per
phase in serial, with a compile-time equality check on its size. The
private carry appears only inside the V pipeline. Both rings exit through
`oct_carry::launch<true>` with the final multiplier. A length-one slice
never launches either cooperative kernel.

The [previous trial](gfn_ring_sustained_t4.py) compared O and V by
swapping them on the duplicate image check. Here both calls compare
each ring against its own endpoint. Q is checked against P. During
setup each signed export must pass the original word, range and witness
tests and compare equal to the six-field result. The last setup block
starts from an already audited image. Its final audit precedes the
saved end image. A replay restores and matches the saved words for
each arm independently. The recorder uses deliberately distinct O and V
tags so an accidental swap fails.

For each shift the recorder passed 48 direct schedules and rejected two
empty slices and two schedules containing a 5 before any launch. All
eight reference blocks and 40 replay blocks passed the ordered event
comparison, including 48 setup timing rows and 480 replay timing rows.
Mixed triple counts were 197, 202, 196, 201 at shift four and 183, 208,
196, 197 at shift one. The plain stream used all ones. Four separate
source mutations per shift failed as predicted. Restoring six setup
slices on block three broke the boundary schedule. Taking the first
multiplier at the exit broke an alternating stream. Calling the short
carry at an exit tripped its sentinel. Swapping O and V broke the
duplicate comparison.

Each ring performs \(4(396+384)=3120\) setup steps. There are
\(2(3\cdot6+12)=60\) exits, leaving 3,060 cooperative launches.
The 12 additional exits compared with the historical setup replace
12 cooperative launches. The 20 replays use \(20(396+384)=15600\)
steps, of which \(20\cdot2\cdot12=480\) are ordinary exits. The
scored timing window still spans 4,680 steps per arm.

Clang 22 accepted both kernel headers and all four multiplier
specializations in one translation unit for each point, using the
existing CUDA declarations and grid barrier stub. Host callbacks
record launch order and image tags. Arithmetic, physical residency,
the actual grid barrier and native throughput require separate checks.
In particular, the sustained harness refreshes before setup. Test a
refresh on a compact trajectory after an ordinary exit in a connected
arithmetic check. Retain the [earlier and cooperative estimates](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
of 112,353.623 and 113,261.547 T4-years at modeled discovery and proof
probability .500088250031.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_projection_slices.py
~~~

The final integrated run took 4.14 M4 CPU / 4.76 wall seconds,
peak RSS 98,648,064 bytes. Four source inspections and the preliminary
host and syntax checks took another 9.14 CPU / 12.96 wall seconds,
peak 98,680,832 bytes. All generated files were temporary. No cloud
or GPU use, candidate tests or prime claims.
