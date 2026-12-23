# Full centered transform on Turing

## Compiled cases · December 21, 2026

The combined centered transform uses 130,031,784 warp
instruction visits versus 134,402,568 in lane-negative.
The encoded scheduling distances increase to 321,721,512
from 307,902,952. All cases use the [compact count
convention](gfn_skip_compact_path.md) with immediate poll
success. The compiler trial covers both timing shifts,
both multipliers, both rounding forms on shift one and
both ordinary boundary choices. It measures device code
size and schedule characteristics offline.

The two returned trees for this session are
`/private/tmp/gfn-joined.dDqWWiFy/native` and
`/private/tmp/gfn-joined.dDqWWiFy/replica`. Their names use the
[generator](gfn_carry_mid_ptx.py) arm and optional
`-explicit` followed by `_one` or `_four`. The shift-one
control uses the same source as lane-negative. Both trees
include the exit binaries.

| Shift-one build | Warp visits | Encoded distance | Nonempty waits | Modeled path | Exit visits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Lane-negative | 134,402,568 | 307,902,952 | 6,209,488 | 1,045,757 | 150,309,573 |
| Forward middle | 133,141,000 | 311,077,352 | 6,209,488 | 1,045,757 | 149,048,005 |
| Both middle directions | 131,699,208 | 317,610,472 | 5,894,096 | 1,045,757 | 147,606,213 |
| Both middle and columns | 130,031,784 | 321,721,512 | 6,209,136 | 1,000,573 | 146,705,093 |
| Same with biased ordinary forward | 130,031,784 | 321,721,512 | 6,209,136 | 1,000,573 | 147,606,213 |
| Explicit control | 151,987,912 | 315,937,352 | 7,014,672 | 1,178,541 | 167,631,557 |
| Explicit middle | 158,475,976 | 321,114,696 | 7,194,896 | 1,178,541 | 174,119,621 |
| Explicit middle and columns | 164,511,720 | 326,203,528 | 7,329,712 | 1,322,845 | 177,003,205 |
| Explicit with biased ordinary forward | 164,511,720 | 326,203,528 | 7,329,712 | 1,322,845 | 174,119,621 |

Shift four repeats the first, third, fourth and fifth rows.
The ordinary exit inverse stays biased throughout. Select
the default centered middle and columns for timing. Including
one exit after 1,583 or 1,536 internal steps gives 3.251406%
and 3.251388% fewer visits. Explicit rounding costs 8.240003%
more internal visits than its own control.

### Scheduling sensitivity

For the selected build the [native comparison](gfn_carry_join_native.py)
and [independent instruction decoder](gfn_carry_mid_cost.md)
agree on 4,370,784 fewer visits and 13,818,560 more distance
units per internal square. Relative changes are −3.252009%
and +4.487960%. The modeled path falls 4.320698%.
Holding block placement fixed and pricing the busiest pair
plus the middle gives the following changes across 352 cases.

| Quantity | Minimum change | Maximum change | Cases with an increase |
| --- | ---: | ---: | ---: |
| Visits | −4.369848% | −3.648794% | 0 |
| Encoded distance | +3.715618% | +4.724609% | 352 |
| Nonempty waits | +1.468839% | +7.707332% | 352 |

The aggregate wait count falls by 352 even though every
peak increases. The [common-weight sweep](gfn_carry_mid.md#compiler-sensitivity)
and an independent check of the peak ratios give extrema
9629/10069 and 27572/25599 over all nonnegative relative
weights on the three metrics. The aggregate crossover in
the two-metric cost (1−t)V+tD is t = 0.240293658. Device
scheduling, contention, polling and actual latency determine
the elapsed result. The [first interleaving trial](gfn_carry_mid_interleave.md)
still costs 8,539,488 extra modeled units with producer delay four.

### Signed handoff and second square

The original comparison against biased columns exposed
different signed representatives of equal field residues.
The [full-pitch replay](gfn_carry_join_oracle.py) uses a
[wide scalar implementation](gfn_carry_join_oracle.h) of the
centered columns and [GMP](gfn_skip_scale_oracle.md) for the
affine square and both first carries. Both ordinary boundary
choices passed at both shifts and multipliers. For each choice
the first cooperative output matched 92,274,688 signed words
and 8,388,608 parities. Each pair of multipliers starts from
one shared initial square. The [separate exit test](gfn_carry_join_exit.md)
covers the ordinary 256-lane endpoint on this initial square.

The [chained check](gfn_carry_join_chain.h) feeds the actual
cooperative output and parity into the next middle and exit
for the selected build. It tests both multiplier orders,
1 then 3 and 3 then 1, and keeps one draw table per slice.
The comparison path advances the full-pitch biased image
through the same middle and ordinary inverse, then uses
scalar direct products for carry. The trial runs the generated
paired carry with 256 simulated lanes. Require exact signed
equality and equal parities at the exit.

| Shift | Order | First inverse differences | First post-forward differences | Second inverse differences | Exit differences |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | 1 then 3 | 819,113 | 16 | 0 | 0 |
| 1 | 3 then 1 | 819,113 | 10 | 0 | 0 |
| 4 | 1 then 3 | 836,097 | 6 | 0 | 0 |
| 4 | 3 then 1 | 836,097 | 4 | 0 | 0 |

For an independent check of the shared middle, compute the
negacyclic square directly at positions 0, 253, 254, n/2,
n−2 and n−1 of the GMP-checked first carry, before the next
forward transform. A signed 128-bit accumulator holds all
n = 2²¹ products of signed 32-bit words. Undo both input
encoding factors. For the first six fields the inverse
represents c divided by (C−X)Sⱼ, with a sign change on wrap.
For the last five use the inverse of the oracle's tail scale.
All 264 field comparisons passed and flipping the low bit
of the tested inverse word broke equality in all 264 cases.
The second inverse and exit each matched 92,274,688 words,
with 8,388,608 exit parities. These are four host sequences.
Both paths passed the signed bounds of 3q/4 at the second
inverse and strictly less than q in magnitude at the exit.
This run used sampled independent residue checks for the
second square. The [later staggered run](gfn_carry_stagger.md#exact-second-square)
adds exact GMP verification of every second coefficient
and output to the same chain harness. The timings below
predate that extra check. Long device chains remain open.

### Worker and free T4 request

The [integrated audit](gfn_carry_join_replay.py) verified two
78-file workers. Per shift it checked 11,568 control and 8,008
revised internal sites, 3,592 revised boundary sites, all
seven revised bodies against the standalone binaries and
zero spills for 23 kernels. The combined source and binary
pin is `650b9600f6b1e703b308f8759887a4e494bfd313534d44e7c128e31b4484885c`.
Host controls restored 96 input and 48 parity images,
detected 14 injected restart faults, checked 36 launch
traces and 14 negative launch controls and rejected 504
altered synthetic reports. Restarts use tagged states and
launch controls use stubs. The host scheduler also deliberately
withholds then publishes one flag on multiplier one.

Free shift-one attempt `8796ffdc49ed40c2a3585efc2c702ce0`
ran from 21:18:54.089673 to 21:19:58.545230 UTC on December
21. All 78 archived source hashes matched. The request closed
without an endpoint or timing report. Both saved meter readings
and the subsequent live check showed zero balance, assignments
and hourly rate. Metered cost was zero CU. Applying the ceiling
to the whole request window gives 0.0236337043 CU.

The [timing worker](gfn_carry_join_t4.py) measures cumulative
change against the original ring. Isolating the 3.252009%
instruction change needs a matched lane-negative control.
Require a successful shift-one timing and price comparison,
then an independent shift-four run. Elapsed credit is 0%.
The [bounded retry replay](gfn_wave_grant_limit.md#result)
gives 112,535.807783 nominal and 113,653.136004 lower-density
T4-years at roughly 50% modeled discovery and proof odds.

### Reproduction

Use the [one-thread offline prefix and compiler setup](gfn_direct_sass.md#reproduction).
Stage empty NATIVE, REPLICA and WORKERS directories.

~~~text
gfn_carry_join_native.py --stage NATIVE REPLICA
gfn_carry_join_replay.py --stage WORKERS
~~~

Compile the first two trees separately with
[compile_all](gfn_skip_scale_sass.py) passing the sorted
staged folder names as expected. Use NVCC 13.0.88, g++-13
13.3.0 and sm_75. Build the [two complete workers](gfn_skip_interval.md#reproduction-and-resources)
and return their compiler, assembly and resource reports.
COMBINED contains NATIVE/both_one and REPLICA/both_four
under their existing names. The returned worker directory
for this session is `/private/tmp/gfn-joined.dDqWWiFy/verified`.

~~~text
gfn_carry_join_native.py --compare NATIVE REPLICA
gfn_carry_mid_cost.py NATIVE REPLICA
gfn_carry_join_replay.py --audit WORKERS COMBINED
gfn_carry_join_replay.py --replay WORKERS
gfn_carry_join_replay.py --controls WORKERS
gfn_carry_join_oracle.py --point one --arm both --chain
gfn_carry_join_oracle.py --point four --arm both --chain
gfn_carry_join_oracle.py --point one --arm ordinary
gfn_carry_join_oracle.py --point four --arm ordinary
gfn_carry_join_exit.py
gfn_wave_grant_limit.py
~~~

| Selected single-thread M4 replays | CPU seconds | Elapsed seconds | Peak bytes |
| --- | ---: | ---: | ---: |
| Native and placement comparison | 2.66 | 2.74 | 92,258,304 |
| Integrated sources and assembly | 2.08 | 2.22 | 179,978,240 |
| Restores and restart faults | 6.25 | 7.29 | 308,822,016 |
| Synthetic reports and launch traces | 4.24 | 4.78 | 121,929,728 |
| Chained shift one with range checks | 17.43 | 18.15 | 462,815,232 |
| Chained shift four with range checks | 17.33 | 17.94 | 461,864,960 |
| Bounded retry replay | 3.43 | 3.51 | 93,634,560 |

Two earlier chain passes used 37.43 and 33.92 CPU seconds.
The first used a new draw table at the second carry. The
second used one table throughout. Both gave the same counts.
The final run adds explicit signed range checks to the
one-table test. The four original one-square comparisons
used 54.96 CPU seconds. The separate exit replay used
23.75 CPU seconds. The one-core compiler guest used 20.44,
9.38 and 20.79 CPU seconds for pilot, confirmation and
integrated builds. Setup, transfer and probes are additional.
