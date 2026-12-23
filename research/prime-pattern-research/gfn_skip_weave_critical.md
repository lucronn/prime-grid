# Bottlenecks after scratch-row permutation

## Protocol · December 21, 2026

Compare both [row permutations](gfn_skip_weave.md) to
[fixed owners](gfn_skip_signal_counts.md) at identical
placement, first with successful initial waits. Replay the
block path, then vary each phase cost by +5% and +25%.
Expect the inverse-oriented design to become carry-limited
and the forward-oriented design to remain inverse-limited.
Count all 352 fixed placement supports with no frequency
assumption. Repeat with common poll delays and test additional
failures confined to the new layouts. A longer path or higher
load on any support rules out a uniform improvement in that
model. Elapsed savings require separate hardware measurements.

## Result

The inverse layout gives the shorter path and lower aggregate
at fixed costs. Both permutations reduce the busiest SM's
assigned work on all 352 supports under those conditions.

| Direct warp visits | Signal | Inverse layout | Forward layout |
| --- | ---: | ---: | ---: |
| Ordinary inverse I | 9,621 | 9,077 | 9,461 |
| Ordinary forward F | 9,177 | 9,145 | 9,033 |
| Ordinary carry C | 9,247 | 9,247 | 9,247 |
| Block path | 1,249,981 | 1,203,295 | 1,229,460 |
| Aggregate with middle | 157,761,960 | 156,153,352 | 156,908,744 |
| Aggregate saved | — | 1.01964% | 0.54082% |
| Paired load saved | — | 0.92654–1.94052% | 0.49552–0.98781% |

The [replay](gfn_skip_weave_critical.py) uses the
[same fixed-owner paths and placement supports](gfn_skip_relay_critical.md#fixed-costs).
Each block has its own server in the path model. The paired
model uses 40 times the largest cumulative SM load plus
66,891,776 middle visits. Compare each support to itself.
The path omits common dispatch and middle. All models omit
grid synchronization, interval exit and elapsed stall costs.
Their percentages measure different quantities.

In the [inverse and forward binaries](gfn_skip_weave_counts.py)
respectively, the first
reuse wait follows 4,320 and 4,480 inverse visits. The slot
release follows 4,969 and 4,857 forward visits. Carry startup
is 461 + 56 + 14×37 = 1,035 in both, up 122 from signal.

| Added work on all tiles, excluding setup | Inverse path saved | Forward path saved |
| --- | ---: | ---: |
| None | 3.735% | 1.642% |
| I +5% / +25% | 5.523% / 5.544% | 1.643% / 1.646% |
| F +5% / +25% | 0.354% / 0.353% | 1.547% / 1.551% |
| C +5% / +25% | 0.013% / 0.011% | 0.014% / 0.012% |

The [steady period](gfn_skip_rotor_critical.md#block-paths)
is max(I,F,C). The inverse layout shifts the bottleneck to C.
Raising F alone by more than 9,461/9,145 − 1 = 3.46% favors
the forward layout in steady state. Raising C alone by 4.05%
makes all three carry-limited. At +5% C, 254 supports lose
up to 0.00587% on either layout because of the startup charge.

## Retries

Retain all five [wait types](gfn_skip_signal_counts.md#retries).
Charging one failed attempt at every wait adds 145,896 visits
per step, with one yield per failure. Charge failed polls as
fully exposed work after each dependency for the path stress.
At ten common failures per wait, the path still shortens by
2.572% inverse or 1.635% forward. At 18 common failures the
first 18 supports lose on each layout.

If signal succeeds immediately, the first paired losses occur
at eight extra failures per wait for inverse and six for forward.
Aggregate savings disappear at 11.026 and 5.848 extra failures
on average with the same mix of waits. Actual retry counts
and GPU timings remain open.

Run `python3 -B gfn_skip_weave_critical.py`. One low-priority
M4 replay used 0.24 CPU seconds, 0.33 elapsed and 21,839,872
bytes peak RSS. Exploratory checks used 0.49 CPU seconds.
