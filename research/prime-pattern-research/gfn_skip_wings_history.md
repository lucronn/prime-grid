# What the earlier T4 comparisons establish for the next paired run

## Decision · December 21, 2026

Time the [unconditional exchange against the original cooperative
ring](gfn_skip_wings.md#integrated-timing-protocol--december-21-2026)
on the complete intervals, starting at shift one. Retain the
independent shift-four test and the existing timing and price gates.
The 28.8% arithmetic issue reduction gives **zero elapsed credit**
until measured. The observed timings give no reliable conversion
from a percentage of instruction savings to a percentage of time.

## Matched implementation changes

The [offline replay](gfn_skip_wings_history.py) verified eight
historical receipts with their original readers, including failed
timing and resource checks. The four-engine trials have 4,680
scored steps per arm. The two-engine continuous trial has 24,968.
Each comparison uses the two implementations on the same device
and the same checked inputs for that trial. Positive means faster.

| Change | Static arithmetic visits saved per internal step | Shift four time saved | Shift one time saved |
| --- | ---: | ---: | ---: |
| [Scalar middle to vector middle](gfn_warp_cross.md) | −.985% to −.984% | .474613% | −.504168% |
| [Rounded vector to alternating floor](gfn_warp_thermal.md) | 2.999% to 3.001% | .623548% | No replication |
| [Ordinary floor to cooperative ring](gfn_ring_sustained.md) | −.652% to −.595% | 10.605356% | 5.900335% |
| [Ring to split, four engines](gfn_ring_campaign.md) | Placement change | 4.845997% | 2.858478% |
| [Ring to split, continuous](gfn_ring_interval.md) | Placement change | No replication | 1.720784% |

The first two rows compare transform changes at a fixed ordinary
carry. The third replaces an ordinary step with an internal
cooperative step. Each 32 or 33 step timed slice ends with one
ordinary boundary, so one step retains the old visit count.
The [original split placement estimate](gfn_floor_interval.md#placement-decision)
of 6.84–8.09% used a different metric, peak work over resident
blocks. On the long device comparison, the two phases saved
2.31% and 1.11%.

The scalar middle had eight bytes each of stack, local storage,
spill loads and spill stores. The vector eliminated these, and
both used 80 registers and three resident blocks. Its incremental
timing effect reversed between the two allocations. The floor
change missed the 1% timing requirement and a duplicate arm
exceeded the 2% drift cap. The cooperative schedule passed on both
devices, using 64 registers and two resident blocks. It preserves
the arithmetic while changing memory traffic and synchronization.
The short split test failed an execution order on shift one.
The long shift-one test passed on a different allocation. Its
changed duration, companion engines and clocks confound the
comparison to the short test. No multiplicative stacking applies.

### Static denominator

The replay checks the [three original transform sources and both
disassemblies](gfn_direct_sass.md#native-loop-reconstruction),
including all four repeated loops. One forward, middle and inverse
warp visit 4,293 / 4,345 / 4,185 instruction sites for scalar,
vector and alternating floor, respectively. Their corresponding
low, high and wide IMAD counts are 1,081 / 1,091 / 1,199.
Thus alternating floor uses 160 fewer visits and 108 more such
multiply instructions than rounded vector. The scalar case also
illustrates why virtual code can mislead. Clang's [2.30% virtual
reduction](gfn_warp_vector.md#arithmetic-and-compiler-results) for
vectorization changes sign after native compilation.

Each transform kernel has 45,056 warp visits. Use the [integrated
ordinary boundary and cooperative count](gfn_skip_wings_interval.py)
on both inputs. The ordinary boundary costs 233,014,544 / 233,146,650
visits at ×1 / ×3. The original cooperative internal step has
234,533,120 at both. For the first two rows fix the same ordinary
carry contribution by subtracting 45,056 × 4,185 from the ordinary
boundary. The original carry source gains only an extra helper
for ring use. These are static projections using matched sources
and a common carry. The archived reports preserve native resources
and times. The separate offline compilations supply the instruction
counts. Grid polling, realized latency and host overhead can all
change the relation to time.

## Clock and cutoff stress

For each of the five comparisons containing the original
cooperative ring, take its observed time per step. Group the
scored steps by the clock sampled at phase start. The 500 MHz
split is descriptive and was chosen after seeing the samples.
Every slice in one phase visit shares one clock reading.
The peak column includes warmups. Residual seconds are time
from request to receipt after subtracting all timed replay
slices or intervals of every arm, including warmups. It
includes startup, compilation, reference blocks, checks,
copying and report delivery.

| Trial | Scored MHz | Scored °C | Ring ms below 500 | Ring ms at least 500 | Peak ring ms | Residual s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Cooperative four | 360–630 | 77 | 5.86116 | 5.82355 | 6.5755076 | 213.252330 |
| Cooperative one | 450–735 | 71–72 | 5.00240 | 4.99110 | 5.4839730 | 184.219716 |
| Split four | 630–870 | 76–77 | — | 4.27818 | 5.0407333 | 209.983994 |
| Split one | 360–630 | 77 | 5.66053 | 5.62457 | 5.8888822 | 188.013020 |
| Continuous one | 660–720 | 76–78 | — | 4.63601 | 4.8181629 | 197.143966 |

Within any one of the three trials spanning the split the two
means differ by less than .7%. Across allocations the pooled
original-ring mean ranges from 4.27818 to 5.85180 ms. The
phase-start sensor cannot supply an average cycle count.

The [supervisor](prime_norm_window_wheel_quartict4.py) gives
the worker 780−12 = 768 s from the allocation request.
The planned paired repeats cost 2 × 12 × (1,584 + 1,537)
= 74,904 steps. Put the slowest original-ring observation
(6.5755076 ms over one warmup slice, 345 MHz phase start)
on every step of both arms. Include the largest of the five
residuals. That takes **705.784 s**, leaving **62.216 s**
under the worker cutoff. At fixed control and fixed residual,
an additional 25.26% on the revised steps uses that margin.
The residual includes receipt lag, which typically falls
outside the worker time. The new compiler workload, conversion
and checks can take longer. This stress supplies no guarantee
against a timeout.

### Timing pass versus budget pass

Stress the same 6.5755076 ms original rate uniformly over both
phases with constant proportional savings. Keep preparation and
export at their frozen floors, varying only the revised conversion
fee. Since this original exceeds both rate floors, the unmodified
frozen budget is the harder target in each tariff. Solve the
[individual affine constraints](gfn_skip_slope_price.py) for
equal revised step rates and take their minimum. Solve the
[other tariff](gfn_skip_slope_timing.py) directly on its equal-rate
line. Exact substitution recovers both price equalities.

| Conversion ms per draw | Density | Current limit ms | Earlier limit ms | Required decrease, % |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 6.48610190 | 6.48655940 | 1.35967749 |
| 0 | .99 | 6.48608333 | 6.48653826 | 1.35995997 |
| 30 | 1 | 6.46705634 | 6.46697310 | 1.65058745 |
| 30 | .99 | 6.46703795 | 6.46695214 | 1.65090610 |

Each equality is a break-even value. The revised cost must be
strictly lower. A uniform 1% timing win is insufficient in this
slow-device stress, even with free conversion. The actual gates
use both measured phases, all order groups and measured fees.
Keep the nominal 112,704.968230 and .99-density 113,828.111210
T4-year comparison, including discovery, proof and independent
replay. These retain the [current candidate supply and probability
assumptions](gfn_wave_dispatch.md#repricing-on-the-same-valuations).

## Reproduction

Use the [standalone native outputs](gfn_direct_sass.md#reproduction)
and the [integrated worker builds](gfn_skip_wings.md#worker-reproduction-and-resources).
Keep the eight original archived receipts. Use the project root.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_skip_wings_history.py /tmp/gfn-stage /tmp/wing-workers
~~~

The final single-thread M4 replay used 3.72 CPU / 4.17 wall
seconds with 168,378,368 bytes peak RSS. An earlier version
took 3.71 CPU / 4.56 wall seconds with 166,084,608 bytes peak.
Exploratory parsing and independent checks are additional.
This replay made zero GPU requests.
