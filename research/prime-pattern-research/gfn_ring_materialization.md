# How often the cooperative ring needs a signed exit

The [T4 benchmark](gfn_ring_sustained.md) wrote an ordinary signed image
every 33 mixed or 32 plain steps. The verification schedule permits much
longer runs. An additive model predicts **0.14–0.31%** lower nominal
campaign cost from joining those short slices. A larger signal in the
archive warrants a matched test. This replay credits **0%** new savings.

## Protected exits

For a span of size S and check spacing B, the opening transition has
length `(S−1) mod B + 1`, followed by `floor((S−1)/B)` full transitions.
The last column counts short slices if every transition ends a slice.
Each publication count includes the initial image. [Interval rule](gfn_discovery.py)

| Full span of 1,048,576 steps | B | Opening | Full transitions | Exits | Publications | Short slices |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Mixed | 1,584 | 1,552 | 661 | 662 | 663 | 31,776 |
| Plain | 1,537 | 342 | 682 | 683 | 684 | 33,429 |

Choose B from the phase at the start of the span. Rebalance a last
plain span of 1–1,537 steps with its predecessor. With T steps and
effective shift s the plain suffix has s·2²³−1 steps. Over the envelope
332,192,433 ≤ T ≤ 333,192,837 and 4 ≤ s ≤ 10 the result is 210,392–212,030
exits per initial job. Between changes at 317 full spans and at the
rebalancing cutoff the tail counts are nondecreasing. The two measured
inputs give 210,916 exits over 333,029,399 steps at shift four and
210,034 over 332,448,129 at shift one. [Phase rule](gfn_discovery_host.py)
· [Tail rule](gfn_checks.py) · [Input divisors](gfn_grid_t4.py)

Keep the ordinary two-word final square at each protected exit.
Freeze and verify the signed image in all eleven fields and retain
the fresh independent draw and refresh schedule. Some valid compact
outputs exceed the export range. Intermediate benchmark stops carry
no such verification obligation. [Exit counterexamples](gfn_scale_projection_exit.md)
· [Draw assumptions](gfn_scale_projection.md)

## What the two receipts can tell us

O uses ordinary steps and V uses the cooperative ring between steps
with the same transforms. P is the paired control. If replacing one
ordinary boundary always saves δ milliseconds, the q-step timing
means give δ = q(O−V)/(q−1). Doubling q predicts a relative saving of
δ/(2qV). The observed comparison against control C uses
`1 − (V/C)long / (V/C)short` with phase means over the same fourth block.

| Shift | q | δ ms | Predicted doubling | Observed vs O | Observed vs P |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 33 | .706625 | .1825% | 2.5204% | 3.5041% |
| 4 | 32 | .726224 | .1944% | 1.1197% | 1.0536% |
| 1 | 33 | .318718 | .0965% | 4.5644% | 3.0257% |
| 1 | 32 | .328314 | .1027% | 5.2153% | 5.3273% |

The six long reference slices ran first with three arms. The 72 short
slices per phase followed 14 warmup rounds with four arms. Order, clock,
temperature and the extra control can change relative rates. Test one
66/64-step run against two 33/32-step runs with the same kernel,
input, draws and multipliers. Use one timer per arm, keep both outer
transforms, avoid a host wait at the split, rotate order, compare
endpoints and repeat at both shifts. [Timer](gfn_ring_segment.cuh)

## Conditional cost at matched odds

Reprice V after subtracting δ(1/q−1/B) ms per step, charging up to one
extra δ per span and one per job for the phase crossing at the higher
δ. Preserve the [joint schedule](gfn_joint_exposure.md), screening,
retries, proof and independent checks. The retry premium is 1.05.
The protected cap charges 683 draws and 684 publications per span,
including 318 spans per initial job. Those fees already cost 337.995 /
341.426 T4-years. The short rate implies fractional counts of steps/q.
The cap removes 97.858% of those modeled exits at both densities.

| T4-years unless specified | Nominal | .99 density |
| --- | ---: | ---: |
| Modeled discovery and proof probability | .500088250031 | .500088407582 |
| Earlier paired | 112,353.623 | 113,470.930 |
| Cooperative V | 113,261.547 | 114,389.054 |
| Gap | 907.924 | 918.124 |
| Uniform ms per removed exit to close gap at cap | 1.826358 | 1.828349 |
| Conditional saving at shift-four δ | 353.287 | 356.865 |
| Conditional saving at shift-one δ | 159.417 | 161.032 |
| Conditional saving from separate O and V price envelopes | 215.458 | 217.644 |

The last row uses .438046 / .411750 ms derived from conservative prices.
Each row is a separate sensitivity. An independent arithmetic proxy for
[compact projection](gfn_scale_projection.py) discounts eligible steps by
12/1,048.5. Keeping ordinary exits at the protected cap costs at most
.812 / .820 years of that proxy, leaving 1,236.862 / 1,249.404 years
versus 1,199.955 / 1,212.124 at the short cadence. To match the earlier
total the eligible steps need .840119% / .841030% savings at the cap or
.865959% / .866897% with short slices. Operation counts alone cannot
establish a time saving. These estimates exclude any additive seam gain.

## Offline reproduction

Run the [replay](gfn_ring_materialization.py) with both local sustained
receipts. It checks the original gates and report hashes and recomputes
the two campaign schedules. The M4 used 2.84 CPU / 3.51 wall seconds,
peak RSS 82,444,288 bytes. Cloud cost was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_ring_materialization.py
~~~
