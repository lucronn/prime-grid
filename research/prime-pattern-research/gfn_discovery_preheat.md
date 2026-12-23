# Independent warm-start replication at d = 484

## Protocol before allocation · December 21, 2026

The [previous 484 run](gfn_discovery_joint.md#replication--d--484)
failed the temperature and drift checks. Its first four readings
were below 74 °C and both mixed elapsed times rose by more than
2% in the second half. The two original inputs suggest that the
combined transform and schedule could cut the modeled cost by
1,045 T4-years. Test whether the gain survives a fixed warmup
using the timed arithmetic. Spend at most one additional
zero-balance T4 assignment under the original 840-second work
limit, metering, watchdog and release checks. Reuse the same
input, with fresh draws. Keep the 42-bit sample sealed.

### Fixed unscored work

Execute exactly four passes in order S K K S on the real
exponent. In each pair share the initial image and three
independent draw tables. Start the first pair at warm image
0, the second at image 1. Advance three consecutive 1,584-step
intervals per pass from step 28. Read bits starting at 29, 1613
and 3197, with 800, 812 and 801 triples. Use the regular S and K
calls, redraw at each interval, publish every boundary and
restore the final one. This gives 19,008 unscored steps, about
75 s at 4 ms/step. Log the elapsed times and temperatures. Require
exact agreement between the two versions on all six live and two
restored pairs. After the timed comparisons extend the unscaled
reference at 1612 to steps 3196 and 4780 using the literal bits,
and verify each common live and restored image against that
independent reference with GMP. This adds eight comparisons.
The previously measured 538 prefix used different inputs and
arithmetic. This is the first such test of the combined method
on these later bits at 484.

### Decision

* Retain the full [original protocol](gfn_discovery_joint.md#before-device-results)
  for all 49,936 scored steps after the fixed warmup. Require
  all 48 scored temperatures at least 74 °C starting with the
  very first reading, maximum 2% early/late drift for each arm
  and phase on each clock, positive subgroup gains, and 1%
  pooled and minimum weighted group savings. Keep every round.
  The extra work tests correctness. Exclude its timings from
  hardware speed and charge it as experiment expense.
* Verify the original 538 and 484 receipts. Retain the failed
  484 result, including its adverse rates and charges. Require
  a timing and cost pass from the original 538 and the new 484,
  plus a cost pass for the two together and for the componentwise
  worst rates and charges from all three assignments. Use the
  last calculation with the original 299-span floor for any new
  conditional estimate. Require savings versus both historical
  and matched S at nominal, 99% and 95% density. Report the
  315-span coverage and absolute time transfer as sensitivities.
  Have a second reader independently reconstruct the timing and
  nominal bill before crediting any gain.
* A failure retains 98,766.185452 modeled T4-years. A second
  cold start or drift failure would end this short-interval
  replication campaign. The target is a reduction in total
  work at equal modeled odds. Timing cannot validate the
  assumed prime density, supply or long-run performance.

### Freeze and offline checks

The [driver](gfn_discovery_preheat_t4.py) checks the complete
previous 484 manifest before inserting the [connected work](gfn_discovery_preheat.cuh).
The new 37-file source manifest SHA-256 is
`7abb29d434cec79e03e76975ac2f61655468af75f67dbe4a76caed18dca9dd34`.
Both workers imported in isolation. The SM75 preflight
reproduced all 25 kernel entries and 2,606 versus 2,549
cooperative PTX instructions for each multiplier. An independent
review checked pointer and table ownership, offsets, and a peak
explicit device footprint of about 8.15 GiB. The
[reader](gfn_discovery_preheat_receipt.py) passed warm and
cold scoring controls and rejected 14 damaged reports.
Rechecking the two historical reports reproduced the failed
timing gate and 97,720.966577 conditional price. Preflight
used 3.93 CPU seconds, 4.48 elapsed seconds and 223,772,672
peak resident bytes. The synthetic controls used 2.42 CPU
seconds and 130,203,648 peak resident bytes.

## Warm-start result · December 22, 2026

The new 484 run passed all timing conditions. After the fixed
warmup, S and K each ran 12,672 mixed and 12,296 plain steps.
All 16 scored pairs favored K on both clocks.

| Measurement | S GPU ms | K GPU ms | GPU saving | Host saving |
| --- | ---: | ---: | ---: | ---: |
| Mixed | 53,168.173339 | 51,784.059082 | 2.603276% | 2.603375% |
| Plain | 51,545.822266 | 50,275.420410 | 2.464607% | 2.464591% |
| Combined | 104,713.995605 | 102,059.479492 | 2.535016% | 2.535058% |

The full workload weights give 2.602812% eligible GPU savings
and 2.602911% on the host. Among all 15 groups the smallest
weighted gains were 2.412867% and 2.412858%, in the second
half. The worst omission gave 2.507454% and 2.507571%.
Peak absolute half drift was .829899% mixed and .693216%
plain. The 48 scored readings ranged from 76 to 77 °C
and 600 to 1,050 MHz. The first warmup sensor was already
at 76 °C. The different GPU assignment prevents attributing
the difference from the earlier run to preheating alone.

The host recorded 104,712.794070 and 102,058.263550 ms for
arithmetic. Including generation, redraw, export and restore
gives 105,259.899340 and 102,603.876924 ms, a 2.523299%
saving. The extra root setup took 139.840949 ms. The new
export, restore and redraw peaks were 8.437430, 10.939962
and 16.576013 ms for S and 8.434935, 11.221416 and
16.576013 ms for K.

### Connected correctness and unscored times

The first 28 steps plus three actual mixed blocks reach
4,780 consecutive verified steps, **.00143757%** of the
332,504,890-step exponent on the second input. The unscaled
reference used 1,195.460659 ms warm, 67,186.863589 ms on
the first mixed block, 66,904.233356 ms on the 1,537 plain
squares from warm, and 69,122.803961 and 69,136.317419 ms
on the two later mixed blocks. The eight additional GMP
comparisons passed for both connected trajectories and
the final cold states. The 36 original comparisons passed.
All six extra live pairs, both extra cold pairs, 16 live
and 16 cold scored pairs agreed word for word.

The four fixed passes took 79,077.422909 ms for arithmetic.
They used a host clock with synchronization. They were
unscored and preceded every timed group. The very first
comparison favored S by 63.638297 ms. K won five of six
comparisons and saved 1.251567% across both complete pairs.
The smaller apparent benefit on connected input helps
quantify the uncertainty of extrapolating the scored result.

| Exponent positions | S ms, two passes | K ms, two passes | Unscored saving |
| --- | ---: | ---: | ---: |
| 29–1,612 | 13,167.161756 | 13,148.190389 | .144081% |
| 1,613–3,196 | 13,278.181091 | 13,114.912466 | 1.229601% |
| 3,197–4,780 | 13,342.353430 | 13,026.623777 | 2.366372% |
| All | 39,787.696277 | 39,289.726632 | 1.251567% |

Forcing all 164 independent confirmations to the slowest
measured ordinary rate of 43.646665 ms/step would add
67.934664 T4-years to the projected price under the
[existing verifier sensitivity](gfn_discovery_continuous.md#independent-verification-sensitivity).

## Cost decision

Adopt **97,720.966577 T4-years** for the modeled 50.008871%
delivery target. With the skipped transform and one call per
eligible interval, the saving against the previous
[98,766.185452 estimate](gfn_discovery_parity_depth.md#matched-cost-results)
is **1,045.218875 T4-years, 1.058276% or 1.010696×**. Including
the shared costs, the allowance per primary falls from 22.270674
to 22.034989 T4-days, a difference of 5.66 hours. Against the
older generalized Fermat budget of 112,524.691365 T4-years
the cumulative modeled saving is 13.155979% or 1.151490×.

The first 538 run and the new 484 run passed individually and
together. Keep the first 484 failure in the three-run calculation.
The largest K/S time ratios across the three runs are .988040996561
mixed (early 538) and .986454421873 plain (early original 484).
Charge the maximum 160.119797 ms of K setup and the historical
rate floors. Use K on 312,013,152 mixed and 1,048,234 plain steps
per primary. Retain S on other steps and retries. These inputs
reproduce the [earlier conditional price](gfn_discovery_joint.md#cost-and-decision).
An independent reconstruction from the three raw reports agreed
on the timings, gates and nominal total.

| Relative density | Primaries | Retry grants | Matched S years | K pilot years | K integration years |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,619,814 | 3,226,561 | 98,768.979133 | 97,720.966577 | 97,681.994805 |
| .99 | 1,636,177 | 3,259,078 | 99,748.236586 | 98,689.637240 | 98,649.975504 |
| .95 | 1,705,849 | 3,397,531 | 103,917.815461 | 102,814.138635 | 102,771.504048 |

Use the higher K cost in each row. Against S with the same measured
redraw charges, nominal savings are 1,048.012556 T4-years or
1.061075%. The totals include screening, checkpoint costs, retries,
proof, 164 independent replays and audit. Each T4-year represents
31,557,600 GPU-seconds. The comparison measures compute at a fixed
modeled probability. Publication time and competition for priority
lie outside this model.

### Checks on scale and transfer

* **Supply.** The [41-bit screen](gfn_discovery_parity_depth.md#evidence-for-the-common-supply)
  left 3,692,511 distinct candidates. At least 43.8675% must reach
  80.773 bits to fill the nominal quota. The assumed mean of
  1,740,000 survivors is 47.1224%, a margin of 120,186. Actual
  survival beyond 41 bits remains unmeasured.
* **Odds.** At the [assumed prime rate](gfn_discovery_skipped.md#sanity-check-of-the-reference-odds)
  of about one in 2,316,050, the independent gross chance is
  50.311005%. Delivery allowances reduce it to 50.008871%. A 5%
  decrease in density at the same quota gives 48.240565%. The .95
  row above pays for additional candidates. Timing supplies no
  evidence of improved prime odds.
* **Sustained performance.** Transferring the smallest measured
  absolute savings by phase gives 98,034.529094 years using groups
  and 98,461.815863 using individual pairs. Zero transfer gives
  98,769.004542 years including setup. These are [sensitivity
  cases](gfn_discovery_joint.md#what-if-only-the-measured-milliseconds-transfer).
  The [315-span alternative](gfn_discovery_joint.md#simultaneous-span-bound)
  gives 97,664.908326 years. The adopted estimate uses 299 spans.

The next useful timing test would start from independently checked
later checkpoints and advance through longer consecutive intervals
with live redraws and restores. Compare cumulative time with the
same baseline and verify the endpoints. All scored measurements
here reused short early blocks. The experiment completed a prefix
of a 100,094,048-digit input. A full test and proof remain open.

## Receipt and reproduction

The T4 used CUDA 13.0.88. Build and trial took 16.313336 and
726.156817 seconds. The controller received the
[report](<../experiments/short-transform-332268407/race/cuda-gfn-discovery-preheat-484/335d60e406e24de2b0915026aa6afd1e/report.json>)
at 753.351425 seconds. Its SHA-256 is
`7da4933073381ce27427d63d57340e9d7d8b97ff03d7e5324d63f633ab93b1e2`.
All 37 archived source digests matched the preflight manifest.
The controller timed out waiting for release accounting. Locked
reconciliation of the same assignment confirmed release at
1,078.714649 seconds from start. The receipt contains 217 meter
checks. The elapsed equivalent at 1.32 CU/hour was .395529 CU.
Metered charge was zero. A fresh account check showed zero balance,
zero assignments and zero CU/hour.

Local controller use was 83.10 CPU seconds with 133,120,000 peak
resident bytes. Reconciliation added .92 CPU seconds. The final
receipt replay used 3.59 CPU seconds and 131,088,384 peak resident
bytes. The 42-bit holdout stayed sealed.

Run from the project with the [same Python environment and archived
inputs](gfn_discovery_joint.md#receipts-and-reproduction). Both
commands operate offline.

```sh
python -B gfn_discovery_preheat_receipt.py
python -B gfn_discovery_preheat_t4.py --verify 335d60e406e24de2b0915026aa6afd1e
```

The synthetic checks rejected all 14 damaged reports. Read the
decision line to distinguish the original failed timing check
from the final adoption decision.

```text
Original timing 538/484, new timing, new pass, paired pass, all-price, adoption True False True True True True True
```
