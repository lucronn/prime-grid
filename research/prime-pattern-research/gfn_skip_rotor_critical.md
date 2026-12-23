# Dependence limits of local tile handoffs

At the fixed [flat instruction counts](gfn_skip_rotor.md#compiled-paths),
replacing the 129 epoch barriers with dependency edges shortens the
direct block path by **92 visits out of 1,270,688**, or **0.00724%**.
Waiting for the next inverse before publishing each carry consumes
those 92 visits. A persistent imbalance between the three roles
leaves the slowest role busy in either schedule. Larger gains from
overlap require costs that vary across tiles or a change in how
resident blocks share an SM. The cost of synchronization itself
is a separate question.

## Block paths

The [replay](gfn_skip_rotor_critical.py) pins both flat builds and
both multipliers through the [native audit](gfn_skip_rotor_sass.py).
It projects the [four-slot dependency graph](gfn_skip_held_flags.md#four-slot-order-check)
from 15,392 events to 641 phase and tile classes. Every event in a
class has the same set of predecessor classes. Assigning equal costs
within each class therefore gives identical earliest finish values
by induction. This model gives each resident block its own equally
fast execution resource. Count a block's 16 warps, with one warp
performing the additional bootstrap work.

| Work per block in warp instruction visits | Direct | Helpers |
| --- | ---: | ---: |
| Regular inverse I | 9,680 | 10,944 |
| Forward F | 9,776 | 11,056 |
| Initial held inverse H on forward block | 9,664 | 10,928 |
| Carry C | 9,136 | 9,328 |
| Additional bootstrap B | 468 | 468 |
| I through the point just before transpose | 4,608 | 4,608 |
| F through the transpose barrier | 5,424 | 6,704 |

The counts include active dispatch. The inverse first executes
278 body visits before the barrier. The forward executes 324 or
404 including its barrier. The [proposed code](gfn_skip_signal.py)
places the inverse wait immediately before that barrier and the
forward release immediately after it. The [held inverse](gfn_skip_signal.cuh)
has a private destination. These path calculations omit startup
control, common loop work, idle tests, the separate middle kernel
and all synchronization overhead beyond the flat arithmetic bodies.

For constant I, C, F let W be their maximum. Each role is
sequential, giving at least W per steady tile. After startup,
start inverse t at tW and carry t at tW+I. Start forward t at
tW+I+C. Forward t−3 finishes by tW because I+C+F ≤ 3W.
Even a release at completion and an inverse wait at entry sustain
this rate. For the combined carry wait, start forward t at
tW+I+W. Both carry t and inverse t+1 are ready then, and the
previous forward finishes before slot reuse since I+W+F ≤ 3W.
Thus both ideal periodic schedules attain W. The launch still
pays for filling and emptying the pipeline.

For the fixed direct and helper counts the synchronized length
is 2I+128F. The separate waits give H+B+C+128F. The combined
protocol delays publication of C(t) until I(t+1) completes on
tiles 0 through 125. Its first publication then occurs at 2I.
There are 126 fewer explicit pre-carry block barriers per carry
block. Their actual cost lies outside the visit proxy.

| Direct costs | Epoch path | Release at completion | Release after forward transpose | Also wait late on inverse | Also combine carry waits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fixed | 1,270,688 | 1,270,596 | 1,270,596 | 1,270,596 | 1,270,688 |
| I always 25% slower | 1,566,028 | 1,565,388 | 1,565,388 | 1,565,388 | 1,566,028 |
| C always 25% slower | 1,481,801 | 1,481,785 | 1,481,785 | 1,481,785 | 1,481,785 |
| F always 25% slower | 1,585,920 | 1,585,844 | 1,585,844 | 1,585,844 | 1,585,844 |
| Alternating I and C, 25% | 1,421,164 | 1,414,572 | 1,414,572 | 1,414,572 | 1,414,572 |
| Four-tile I and F bursts, 25% | 1,506,312 | 1,496,072 | 1,435,952 | 1,435,952 | 1,436,592 |
| Four-tile I and F bursts, 50% | 1,745,008 | 1,734,768 | 1,636,848 | 1,602,048 | 1,602,688 |

Constant slowdowns apply to the indicated blocks, including F's
held inverse or C's bootstrap. In the alternating case, increase
I on even tiles and C on odd tiles. In each eight-tile burst cycle,
increase I on the first four tiles and F on the last four. Retain
ordinary startup costs in the two variable tests. With 50% bursts,
early release and late acquisition together shorten the direct
path by 8.193%. This is a synthetic stress. The fixed helper path
falls from 1,437,056 to 1,435,892, or 0.0810%, with separate waits.

## Fixed SM placement

The second calculation models two blocks sharing an SM. For each
of the 352 placement types and each epoch, sum the visits of the
blocks resident on each SM. Summing the largest SM load in every
epoch reproduces all native synchronized peak proxies, including
the prologue, loop controls, idle tests, bootstrap and dispatch.
Removing epoch boundaries cannot reduce any SM's cumulative assigned
work at fixed instruction costs. Use the largest cumulative load
as an optimistic lower bound, ignoring stalls and dependency gaps.
Multiply both SM counts by 40 and add the common 66,891,776 middle
visits once to compare complete internal steps.

| Fixed work | Maximum step saving across placements | Uniform added visits per active warp at break-even |
| --- | ---: | ---: |
| Direct | 0.4383–1.0894% | 4.54–11.37 |
| Helpers | 0.4152–1.1043% | 4.63–12.41 |

Each range reports the minimum and maximum of the optimistic
ceiling over placements. For the surcharge, spread equal net
overhead across every active warp in 127 I, 129 F and 128 C
iterations. Divide each SM's remaining margin by its active warp
count and take the smallest quotient. This tests how quickly extra
instructions consume the opportunity to smooth imbalanced work.
The placement and block-path percentages use different resource
models and cannot be added.

## Synchronization sensitivity

The signal kernel retains a grid synchronization to initialize
the flags. Removing 128 net grid synchronizations at the two
[empty-grid](gfn_ring_probe.md#native-results) and [pilot](gfn_ring_split.md#pilot-result)
rates of 1.415535 and 2.055690 µs would free 181.188 and 263.128 µs
per step if fully exposed. For a 1% reduction at a hypothetical
6.48 ms step, 116.388 or 198.328 µs would remain for net replacement
costs including initialization, polls, fences and block barriers.
The empty probes include amortized launch time. Timing with live
data is required to price these costs. Elapsed-time credit is zero.

Run `python -B gfn_skip_rotor_critical.py COMPILED_DIRECTORY` in
the [offline environment](gfn_skip_divide8_native.md#reproduction).
The December 21, 2026 M4 replay used 1.12 CPU seconds, 1.29 elapsed
seconds and 101,842,944 bytes peak RSS on one low-priority thread.
Exploratory checks are additional.
