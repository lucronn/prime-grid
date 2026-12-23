# How much of a cheaper carry reaches the whole square?

## Matched comparison

Test the [seven-word carry](gfn_discovery_direct_raw.md) against
the [emitted loop paths](gfn_aligned_octet_dispatch.md#full-loop-comparison)
before assigning a timing gain. Take two extremes on the fixed
schedule, a reduction of 80 recurring instructions and completely
free active carry paths. On the [shortened ten-run schedule](gfn_aligned_octet_seam.md#matched-result)
seek the smallest common integer reduction in the regular and
bootstrap paths that beats each [current campaign price](gfn_discovery_scale_bridge.md#prices-at-matched-discovery-odds).
Require improvement at both densities. Report the full late
screen fee and the .62 sensitivity. Screening, job population,
candidate order and proof obligations are identical between
carry variants. No labels, feature selection, fitting or inference
enter the comparison.

## Fixed roles

On 40 SMs the 44 column roles force at least one pair of
columns during the 125 steady epochs. The aligned loop's
cheapest column pair costs 1,720. Its most expensive
forward with a carry costs 1,582. Even free active carries
leave those 125 maxima unchanged. Only the bootstrap and two
drain epochs can benefit. For the specific four II, ten IC,
22 FC and four single I placement the bootstrap also hits
the II limit. A cut of 80 on each carry path saves 160
units of peak load or **2.039281 µs** per internal update.

The [checker](gfn_discovery_direct_price.py) reduces the 20,952
legal pair-count vectors to 213 distinct presence masks.
Multiplicity cannot change a maximum. The same cut saves
at most 6.117842 µs on any fixed placement. Even free
regular and bootstrap paths save at most 26.337788 µs
against the aligned fixed version. Against the original V
at the same placement, the aligned code with free carries
saves at most 47.728727 µs. Allowing the worst V placement
and best trial placement independently raises that ceiling
to 120.327119 µs. Charge zero extra traffic and conversion
in this favorable case. At .62 the resulting lower prices
are **112,994.460352 / 114,117.933097 T4-years**, above the
112,524.879600 / 113,642.206628 targets. A carry-only cut
under the fixed column profiles fails this test.

## Retimed paths

Regenerate the 142 nonempty epochs and find each peak
independently in the first eight and remaining 32 blocks.
The first group has idle upper halves. The second group
exposes 127 regular carries plus one bootstrap. The mixed
and plain control loads are 208,917.4375 and 208,661.375.
With all other paths held fixed, a common cut d in these
carries and their bootstraps reduces each load H by 128d.
The checker verifies the two endpoint maxima at d = 0 and
80. The active peak and competing idle peak are affine
in d, so this holds throughout the interval. The cuts
are relative to **630 / 628** regular and **667.4375 /
665.375** bootstrap, in mixed / plain order.

Price the gain per internal boundary in microseconds as

~~~text
(225546.375 - H + 128d) × 4999.562 × 20480 / 8033501696
  − 12 × 1.395411 − 115.020900
~~~

Charge the twelve extra barriers and the full worst indexed
traffic difference. Apply the gain to 32 of 33 mixed and 31
of 32 plain steps. Charge the [endpoint work](gfn_aligned_octet_tile_price.py)
once per slice. Compare zero and five middle instructions
saved on every step. The 37 shared improvements cancel.

The same 5,312,089 cells had 4,301,440 survivors through
32 bits. The modeled mean floor at 81.773 bits is
1,632,829.50. The [supply and proof calculation](gfn_aligned_octet_moment.md#shortage-and-matched-prices)
with 1,600,003 / 1,616,167 jobs and 3,187,191 / 3,219,313
retry starts gives scores .5000883668069 / .5000887236915.
The adjacent smaller quotas miss the current comparison
scores. Retain setup, both screens, slower-phase retry
spans, recovery, terminal jobs, proof, independent replay
and audit. Each extra internal microsecond costs
16.466677 / 16.633029 T4-years. One unit of d saves
26.864141 / 27.135531 T4-years in this model.

| Late fee | Middle saved | Required d, nominal / .99 | T4-years at d = 80, nominal / .99 | Equal added ms per export and redraw, nominal / .99 |
| ---: | ---: | ---: | ---: | ---: |
| .62 | 0 | 43 / 43 | 111,512.659 / 112,621.162 | 45.626 / 45.564 |
| .62 | 5 | 40 / 40 | 111,436.469 / 112,544.203 | 49.061 / 48.998 |
| 1 | 0 | 79 / 79 | 112,497.178 / 113,605.681 | 1.249 / 1.630 |
| 1 | 5 | 77 / 76 | 112,420.989 / 113,528.722 | 4.683 / 5.064 |

At full fee, five matched instructions and d = 80, the
projected savings are .092327% / .099861% or 1.000924× /
1.001000× before new bridge costs. The last column spends
the entire margin over 684 exports and 683 redraws per span.
Any extra setup, verification, traffic or spill charge
uses that same margin. Prices at .62 depend on an unverified
transfer from a host screening study.

The cut of 80 is a sensitivity. Native instruction selection,
occupancy, overlap, field-specific rates, deep survivor supply
and hazard remain open. Credit **0% elapsed savings, 1×**.
Next reprice the complete retimed loop with its actual
compiled entry, idle, column, bootstrap and regular paths,
then check native spill and both bridge costs. The function
`study({3: mixed, 1: plain})` takes retimed path dictionaries
from the dispatch profiler and recomputes all maxima.
Synthetic 80-unit cuts through this interface reproduced
the table. Independent device validation is pending.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_price.py
~~~

Final priority-19 M4 replay used .87 CPU / .89 elapsed
seconds, peak 80,773,120 bytes. Including the first gate
and profile-interface check gives 2.76 CPU / 2.99 elapsed,
peak 80,936,960 bytes. No GPU, cloud or target primality run.
