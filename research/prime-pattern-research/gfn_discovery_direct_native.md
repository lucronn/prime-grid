# Native allocation for the retimed carry

## Protocol before the first NVIDIA build

Use the same [142-epoch comparison](gfn_discovery_direct_kernel.md)
at the smaller and larger 32-bit survivor endpoints. Compile
the forwarded control, direct seven-word carry and shift-based
square scales. Use both multipliers in each module. Include
the corresponding standalone direct and shift exits. Preserve
the real 1,024-lane launch bound, 64 KiB opt-in dynamic shared
memory, 24,320-byte dispatch table and cooperative grid sync.
The [matched Clang PTX paths](gfn_discovery_direct_kernel.py)
show a nominal saving at full screening fee. Reject a native
trial with a nonzero local frame or spills, unusable occupancy,
missing exchange or an incompatible barrier. Reconcile the two
native disassemblers, check encoded issue spacings and wait sites
against actual instruction bytes, and compare matched role lengths
on the physical schedule before interpreting any speed projection.

Use the [existing offline build method](gfn_direct_sass.md#reproduction)
and the seven CUDA archives verified against NVIDIA's SHA256
manifest. Build one arm at a time in a temporary Debian 13
ARM64 guest, one virtual CPU, 1 GiB memory, priority 19.
No accelerator execution, primality labels or search jobs.
Keep numerical validation separate from resource checks.

## Matched reference and mixed costs

The initial six builds found positive spills in the forwarded
control and zero in both alternatives. Compile the measured
cooperative V source at shifts one and four as the timing
reference. Include header, back edge and drain. Use the
historical wait charge outside the paths and exclude the
grid poll body in both. Count converged warp visits, the
sum of encoded issue distances, and instructions with a
nonempty wait mask. The first audit gave unequal weights
for V's two multipliers and for the trial endpoints.
Retain each. All three pure comparisons favored the trial.
The worst single-metric shift reduction was 14.657647%.

Before mixing costs, minimize the saving over **every**
nonnegative combination of the three prices, either
endpoint, both multipliers and all legal V placements.
Allow the busiest role to change at every epoch on each
arm. Report the minimum fraction of a 4,999.562 µs step
that would have to follow this proxy to meet the full-fee
[stress hurdle](gfn_discovery_direct_stress.md), including
the changed standalone shift inverse with no exit carry
credit. Test both common wait prices and an additional
.660279 µs for every new grid wait. Reject robustness if
any price combination loses, and withhold any elapsed
credit pending measured physical execution.

## Resource and synchronization result

The [stager and auditor](gfn_discovery_direct_native.py) compiled
both endpoint radices for the three retimed implementations.
For the reference it used the archived V payload and build
defines at shifts one and four. Both multipliers occur in
every pipeline build. NVCC 13.0.88 with g++-13 13.3.0 and
the real CUDA headers produced sm_75 binaries. cuobjdump
and nvdisasm agreed on 67,248 trial-module instructions
and 28,048 reference-module instructions, including other
emitted functions, helper paths and padding. The scheduler
reader also matched the raw bytes of every decoded function
to one occurrence in the corresponding binary. The audit
pins the generated headers, translation units and binaries.

| Function | Registers | Static / dynamic shared bytes | Stack | Spill stores / loads |
| --- | ---: | ---: | ---: | ---: |
| V, both shifts | 64 | 32,768 / 0 | 0 | 0 / 0 |
| Forwarded, a=1 | 64 | 0 / 65,536 | 40 | 84 / 64 |
| Forwarded, a=3 | 64 | 0 / 65,536 | 48 | 92 / 72 |
| Direct and shift | 64 | 0 / 65,536 | 0 | 0 / 0 |
| Direct and shift standalone carries | 42 | 7,168 / 0 | 0 | 0 / 0 |

Reject the forwarded retiming under the spill rule. Both
new pipelines require exactly \(1024\cdot64=65536\) registers
per block and the full opt-in shared allocation on T4.
A resident block on each of 40 SMs would cover the grid.
The launch needs the dynamic allocation opt-in and an
actual cooperative launch with the occupancy check. Device
residency remains unmeasured.

The dispatch word and the half-block decision are uniform
within a warp. The upper seed diverges on the odd lanes
only after six full-mask shuffles. BSYNC rejoins them
before the 512-participant named barrier 2. The lower
halves use barrier 1 with the same count in both column
directions. The third site using barrier 1 takes that
count in a register initialized to 512 in both helpers.
Barrier zero brackets the cooperative grid leader poll.
The native out-of-line helpers include warp synchronization
for divergent execution. The comparison below takes the
converged paths at the synchronized sites. Dynamic fallback,
memory latency, poll counts and inter-warp overlap are open.

## Native path reconstruction

Use the [full reader](gfn_discovery_direct_paths.py) on the
two source and binary trees. Follow the actual uniform branches
and count the issued odd-lane sites once in the initial warp.
The control's held inverse runs once. Count the common
prologue, epoch tests, increments and back edges once per
half. Exclude the grid implementation in both arms since the
wait price already includes synchronization. The operation
totals include predicated sites, even on inactive predicates.

| Arm | Common | I | Held | F | C | B | Idle column / carry |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| V | 1,315 | 816 | 802 | 823 | 686 | 720.875 | 17 / 5 |
| Direct | 1,426 | 812 | same as I | 816 | 474 | 501.9375 | 20 / 11 |
| Shift | 1,426 | 819 | same as I | 816 | 409 | 433 | 20 / 11 |

An independent walk found 756 and 485 visits in the direct
bootstrap's initial and remaining warps and 628 and 420
in shift. Averaging 1 and 15 of these gives the two B
entries. The 11 prologue sites, five sites in each of
142 iterations and five back-edge sites in 141 iterations
give 1,426. The fixed loop has 20, 130 and 129 in those
places. On the retimed grid a forward wins in the direct
case when both occur. The shifted inverse becomes more
expensive than the forward, winning in 140 epochs by
the visits metric. The earlier PTX dispatch comparison
had the opposite ordering.

### Common-price bound

For each warp count instruction visits, sum bits 105–108
of each issued 128-bit instruction as its encoded distance,
and count nonempty dependency masks in bits 116–121.
For each epoch take the busiest SM, then sum across epochs.
For V use every feasible placement encoded by [213 masks](gfn_discovery_direct_price.md#fixed-roles)
from 20,952 pair-count vectors. For the retimed alternatives
use the 142-epoch table and compare the first eight SMs
with the remaining 32 at each epoch. The table uses the
smaller V peak and the larger trial peak over the two
endpoints for each metric and multiplier.

| Metric | a | V | Direct | Shift |
| --- | ---: | ---: | ---: | ---: |
| Visits | 1 or 3 | 213,740 | 179,521.9375 | 171,674 |
| Distance | 1 | 433,252 | 379,472.5 | 360,704.75 |
| Distance | 3 | 433,305 | 379,472.5 | 360,704.75 |
| Wait sites | 1 | 9,844 | 8,539.6875 | 8,397.6875 |
| Wait sites | 3 | 9,840 | 8,539.6875 | 8,397.6875 |

For a fixed placement and a nonnegative price triple x,
the V denominator is a sum of maxima of linear forms.
Partition the price simplex by all planes equating possible
resident sums within each of the five V epoch types.
On every resulting cell the denominator is linear and
positive. The trial numerator remains convex, since its
own maxima can change independently. A bound on the
ratio at the vertices holds over that cell by taking the
same convex combination in the numerator and denominator.
The three coordinate planes and the price planes give 12
distinct nonnegative rays for each multiplier. Integer
weights in units of sixteenths suffice throughout.

The largest direct ratio is \(758945/866504\), attained
at the upper endpoint and a=1 using distance alone. The
largest shift ratio is \(134363/157440\), attained at a=3
using waits alone. Thus even allowing each busiest pair
to change with price gives minimum modeled reductions of
**12.412984% direct and 14.657647% shift**. By visits alone
the reductions are 16.009199% and 19.680921%. This envelope
applies to the specified schedule and static features on
the compiled endpoints. It gives no lower bound on elapsed
savings.

## Fraction of time required

Let f be the fraction of the shift-one 4,999.562 µs step
that follows this boundary price ratio, with the middle
uncredited. Use the least favorable shift saving r above.
The full-fee nominal test requires

\[
 4999.562fr > 209.664702+115.020900+12(1.395411)+141d .
\]

The [first term](gfn_discovery_direct_stress.md#decision-at-matched-odds)
includes the standalone shifted inverse without credit for
the shorter exit carry. The next terms cover the extra
traffic and common waits. Here d is a differential cost in
microseconds per new grid wait. For .99 density replace the
first term by 209.151021. At d=0 the required shares are
**46.59144% / 46.52134%**. At d=.660279 they become
**59.29573% / 59.22563%**. Additional setup, checkpoints
and verification use the same margin. Repeating individual
product cuts on top of the compiled gain would duplicate
changes to the same arithmetic.

The [conditional PTX sensitivity](gfn_discovery_direct_kernel.md#cost-at-matched-success-probabilities)
remains 110,522.648 / 111,611.204 T4-years before those
new charges. The measured V rate, fraction f, relative
synchronization and full arithmetic on candidate devices
still need a matched run. The next host gate is a connected
eleven-plane replay with the exact shifted final inverse,
two consecutive carries and a checked export and redraw.
Keep the [current campaign](gfn_skip_weave.md#campaign-sensitivity)
including both screens, supply risk, setup, recovery,
retries, proof, independent reproduction and audit at
112,524.879600 / 113,642.206628 T4-years. Credited
elapsed reduction 0%, 1×.

## Reproduction

Use fresh directories for the two inputs. The returned
trees here were /private/tmp/gfn-seven.F3FWAWlG/checked and
/private/tmp/gfn-seven.F3FWAWlG/reference. The pin covers the generated
artifacts. Only the stage trees and the native driver
and gfn_direct_sass.py are needed in the compiler guest.
The original toolkit and manifest are listed in the
[build recipe](gfn_direct_sass.md#reproduction).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_native.py stage /var/tmp/native
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_native.py stage --reference /var/tmp/ref
nice -n 19 python3 -B gfn_discovery_direct_native.py build /var/tmp/native
nice -n 19 python3 -B gfn_discovery_direct_native.py build --reference /var/tmp/ref
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_paths.py /var/tmp/native /var/tmp/ref
~~~

The M4 staging, audits, control-flow probes and mixed-price
replays used 15.78 CPU / 17.79 elapsed seconds, peak
110,379,008 bytes. The final replay alone used 1.54 CPU /
1.66 elapsed seconds. The two native builds used 12.59 and
4.97 guest CPU seconds, 12.70 and 5.01 wall seconds,
peak 256,268 KiB. Toolkit extraction took 2.44 guest
CPU / 2.46 elapsed seconds. Boot, compiler package setup
and transfer were additional. The guest was removed.
The independent pipeline check used .34 CPU / .50
elapsed seconds, peak 36,995,072 bytes. No GPU or
cloud allocation.

## Independent four-case certificate

A second reader reconstructed all twelve pipeline sections
with explicit PC intervals, verified the instruction byte
strings, decoded the packed actions, and checked the entry
and back-edge convention. It found a shorter proof for
every price triple. Let I, F and C label the three fixed
roles, regardless of activity. Use the five epoch types
startup, bootstrap, regular, inverse drain and final drain
with multiplicities \(1,1,125,2,1\). For each placement
select an occupied pair in each type from this list.

| Condition in order | Selected pairs |
| --- | --- |
| FF present | FF, FF, FF, FF, FF |
| Otherwise IF and CC present | IF, CC, IF, CC, IF |
| Otherwise IF present | IF, IC, IF, FC, IF |
| Otherwise | II, II, II, FC, FC |

In the third case the 32 carries, with at most four
singles and no CC, require partners of both types since
there are only 22 of each. In the last case some pair
of the 44 columns must occur, necessarily II. The 22 F
roles require at least one FC. Charge just the indicated
pairs and twice the common cost. In sixteenth units the
componentwise lower vectors over the four witnesses are
\(L_1=(3419840,6932032,157504)\) and
\(L_3=(3419840,6932880,157440)\), attained by the
last witness on the specified placement. Hence the V
peak at x is at least \(L_a\cdot x/16\). The trial peak
is at most the dot product of x with its pure-axis
maxima by subadditivity. Their upper triples are
\((2872351,6071560,136635)\) direct and
\((2746784,5771276,134363)\) shift. The two extremal
axis ratios agree exactly with the mixed-price result.
This separate check used .52 CPU / .63 elapsed seconds,
peak 45,203,456 bytes.
