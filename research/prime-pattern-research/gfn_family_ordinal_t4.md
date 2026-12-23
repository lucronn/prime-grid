# Time the rotated layout against the deployed prime test

## Protocol fixed before device measurements · December 23, 2026

Use a [three-arm comparison](gfn_family_ordinal_t4.py) on the known
d = 484 composite. The [offline builds](gfn_family_ordinal.md)
give 0.602421% fewer instruction visits and 1.079826% more wait
sites in R versus A. Compare complete 1,584-step intervals.

| Label | Middle | Carry | Physical tiles |
| --- | --- | --- | --- |
| A | Currently priced B | Archived | Original |
| B | Currently priced B | Scaled address | Original |
| R | Grouped addressing | Scaled address | Rotated |

The first two arms isolate the carry change. B to R measures
the combined change of grouping and rotation with the same
carry calculation. A is the cost control. The three launches
share the physical roots, draws, input, scratch and parity
addresses, output comparison, redraw and restoration. The
archived path uses constant slot one as in the original.
Verify all sixteen timed kernel instruction and constant
sections against the separately built references, including
both multipliers, the standalone steps and final carries.
Check the complete 48,640-byte dispatch image and resource
reports before running.

One free supervised T4, 570-second work window, first manifest
`e0f1675450e1cc4f29777aa435abfbfb696a2053a732bb965ed9c4b9d4c1a87d`,
seed 20261223137. Warm up with ARB and BRA. Score ABR, RBA,
BRA, ARB, RAB, BAR. Two redraws per interval. Each method
gets 9,504 scored steps. Require all 18 canonical residues and
parity digests, full live and restored equality and twelve-field
checks through step 3,196. The remaining canonical endpoints
at 4,780 and 6,364 come from the earlier independent reference.
The [two clock recounts](gfn_family_ordinal_score.py) use the
existing K/N/B reader with A, B, R mapped one to one, checking
the reverse mapping and timing chronology.

For either challenger against A, require every scored temperature
at least 74 °C, five wins in six, 0.5% or more saved on both
pooled clocks, drift at most 2%, and a strict saving in every
pair of rounds, half, visit order and single omission. Require
lower elapsed cost including actual redraw, publish and restore.
Price the worse of absolute peak and transferred least favorable
ratio on the current schedule, with maximum historical and observed
fees, recovery and proof. A positive first comparison that can
reduce the price across all three yield settings warrants a second
trial with every slot reversed, using seed 20261223161. Otherwise
stop at the first trial. Retain 93,490.705158 conditional T4-years
until independent confirmation and repricing. Use no reserved data.

Preflight tested 36 compiled kernels, three launch streams,
the original endpoint formulas, the six damaged ABR reports
and twelve earlier negative controls. The receipt adapter also
reproduced the previous reverse comparison on relabeled historical
data. These are validation checks. Hardware results follow below.

## Measured result · December 23, 2026

**Retain A.** B lost all six scored comparisons on both clocks.
R won three of six and lost on aggregate. Relative to B, R
saved 0.612490% GPU time. That comparison uses the slower
carry control. Neither challenger qualified for a second run.

| Method | GPU ms | Host ms | Host including redraw and recovery ms | GPU wins over A |
| --- | ---: | ---: | ---: | ---: |
| A | 39,661.030763 | 39,660.187241 | 39,895.404648 | — |
| B | 39,921.921876 | 39,921.066427 | 40,157.673842 | 0/6 |
| R | 39,677.404296 | 39,676.550156 | 39,910.971993 | 3/6 |

Pooled GPU time increased by 0.657802% in B and 0.041284%
in R. Inclusive host time increased by 0.657392% and 0.039020%,
respectively. Each arm completed 9,504 scored steps on the
same known d = 484 composite. The 24 scored sensors ranged
from 76 to 77 °C and 555 to 1,050 MHz. Early to late drift
was under 0.67% throughout. Timings include the same six orders.
The small difference between A and R changes sign under two
single-round omissions. This comparison gives no reason to
pay for R in the current schedule. It says little about a
rotated layout with the archived carry, which was absent.

The sixteen native kernels, dispatch image and all 18 digests
agreed. Both timing parsers reproduced the decision. The weakest
paired comparison was rounds 4 and 5 in both cases. The host
ratio for B was 13,267,873,139 / 13,096,126,817. R's GPU ratio
was 13,125,748,535 / 13,096,403,809. Applying those ratios to
5.269105334318 ms gives 5.338205876337 and 5.280911663335 ms
per eligible step. Both exceed the absolute peaks of 4.254681828283
and 4.228769321338 ms. The absolute times are specific to this
device and short experiment.

The [current price check](gfn_family_ordinal_price.py) charges
the maximum observed and historical fees by component. Each
primary has 298 to 315 eligible mixed spans with 1,047,024 steps
each. The current integration floors absorb the fee changes.
Under the conservative paired-rate rule every possible list
therefore costs more. At the nominal quota the increases range
from 1,081.04 to 1,142.72 modeled T4-years for B and 184.70 to
195.25 for R. The .99 and .95 yield checks also fail. Keep
**93,490.705158 conditional T4-years** at .500089126765061
modeled delivery with the existing schedule.

The offline control replay checked 3,603,715 public ranks, 14
nominal depths and three yields. It reproduced 491,049,068
eligible mixed spans and a .692947-year gap to 82.625 bits.
A synthetic 0.6% improvement with all fees raised exercised
the positive path, including the repeated-pilot hardware gate
and the separate distinct integration charge. These two host
runs took 12.07 and 16.29 wall seconds with peak resident sizes
462,110,720 and 458,096,640 bytes. The 43-bit and later reserved
outcomes stayed sealed.

Attempt `af0ef2759b534c88bd31100a1627f681`, receipt
`16b4e1c46c85de7404b778176c602c3105dd3ae7b4a041271fc5c3259fdaac4f`.
Build 28.390 seconds, trial 379.172, receipt at 419.635.
Use the pinned environment with google-colab-cli 0.8.1 and
run `python -B gfn_family_ordinal_price.py af0ef2759b534c88bd31100a1627f681`
to replay the archived hardware comparison offline.

The endpoint disappeared before the account meter settled.
After the initial release check timed out, the same locked
assignment was reconciled with the provider at 594.733 seconds.
The receipt records 134 allowance checks, final zero assignments,
zero hourly rate and zero balance. The ceiling estimate including
meter delay was 0.218069 CU. Actual billed units were zero.
The final offline replay took 1.22 CPU / 1.38 wall seconds
and 91,258,880 peak resident bytes.
