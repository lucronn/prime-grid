# Switching recovery after observed grants

## Protocol · December 21, 2026

Fix the wider nominal serial schedule and compare the
[midpoint package](gfn_skip_signal_scale.md#combined-sensitivity-with-protected-recovery-records)
with its unsplit control at the same grant count. Test
switches after the first grant, the low-incident allowance,
and the full exception allowance. Switch only between
completed jobs, without changing candidate order, quota,
or the [13 delivery checkpoints](gfn_prefix_recovery.md#first-prime-distribution).
Keep all proof, terminal, storage and recovery charges.
Test the minimum saving across the zero and full grant
endpoints. Challenge it separately with an adversarial
intermediate grant count and with switching only between
checkpoint blocks. Require an explicit bound at every
checkpoint. This is a dispatch price calculation.

## Endpoint result

With 1,562,424 serial jobs, use the unsplit check until
**100,288 cumulative retry grants**. Finish that job with
the same check. Start the next job, if any, with midpoint
recovery and keep it for the remaining list. All attempts
of one job use the same controller. The counter persists
across blocks and restarts. Preserve the grant, slow,
terminal, quarantine, proof, replay and audit limits.

At zero grants no job uses the new package, avoiding the
202.801751 T4-year penalty of splitting throughout. At
3,112,512 grants the rule saves at least **87.668879
T4-years** in the same-grant model, including adverse
record prices. This improves the worse of the two
endpoints to zero, the maximum possible when a split
has a positive first cost. If reserving the extra scale
products for all 12,000 terminal retries even on an
inactive arm, subtract 416.58435 seconds at zero grants.
The full-grant rows already include this charge.

| Switch after grants | Most unsplit grants | Least split grants at cap | Full saving, billed mix | Full saving, worst mix |
| ---: | ---: | ---: | ---: | ---: |
| Always split | 0 | 3,112,512 | 98.600712 | 98.144866 |
| 1 | 2,226 | 3,110,286 | 98.373233 | 97.917387 |
| 100,288 | 102,513 | 3,009,999 | 88.124725 | 87.668879 |
| 155,001 | 157,226 | 2,955,286 | 82.533506 | 82.077661 |

The first-grant switch keeps more of the full allowance
saving. The 100,288 threshold protects the entire
[low-incident event](gfn_wave_bisect_price.md#extra-tail-allowances).
There are at most 100,000 affected attempts under that
event and at most 7×41 clean repeated rejections after
contamination. Each grant has a distinct rejecting attempt.
The 155,001 threshold keeps the unsplit schedule throughout
the range where the blanket exception charge gives no
short-attempt credit. Neither threshold estimates future
fault rates.

## Bounds

Write h for the threshold and J for grants. Before the
triggering job there were at most h−1 grants. Each of
318 spans can receive at most seven, so at most H=h+2,225
grants are unsplit. At least J−H grants are split. For
s split grants, charge the [same incremental seconds](gfn_skip_signal_scale.py)
including a **full** E=155,000 exceptions on the split
suffix, regardless of earlier grants. With
f=169.18107721265 and c=3394.108458480136 rounded for display,
the added grant cost is

\[
 fs-c(s-E)_+ \le fE-(c-f)(J-H-E)_+ .
\]

The right side can grow by at most 3,224.93 seconds
for each missing grant when backing off from the cap.
The unsplit [serial envelope](gfn_skip_slope_price.py)
already pays at least 4,625 seconds of setup per grant.
Thus padding usage up to the cap still bounds the total
bill, even with an adverse ordering of grants.

For a billed mix comparison, charge every job as split
using the full schedule's 419,016,200 mixed and 74,709,784
plain checks. This is a difference between budget ceilings.
For a uniform bound at each paired history, the
[per-job geometry](gfn_wave_dispatch.py) gives at most 286
mixed checks of 316. Even charging every job this maximum
costs at most 4,105.365467 extra seconds per job before
the fixed terminal charge. At every checkpoint k use
k jobs at that price. The worst bound at full grants is
at the final checkpoint. Keep the same 13 block boundaries.
No later block runs before its predecessors resolve.
The [replay](gfn_wave_retry_trigger.py) checks all 13
endpoints, the grant-price knots and both break-even
adjacent integers. This bound certifies positive full
savings for h through 958,173 under the worst mix.

## Adversarial histories

* A fixed switch after any completed checkpoint can miss
  **all** grants. In the first 762,424 jobs give four
  ordinary mixed spans one retry each and give 62,816 of
  those jobs a fifth such span. This uses exactly the
  full allowance without a repeated retry, terminal grant
  or slow grant. All later jobs pay split costs with no
  credits if a switch is required.
* For any deterministic rule, consider a history that first
  activates the split check before a job. Stop rejections
  at that point. The policy incurs a positive extra charge
  and earns zero credits on its split work. This rules out
  a strict improvement with no losses over **every** grant
  history. For h=100,288, one fast grant on each of the
  first h jobs and none thereafter leaves at least
  189.037795 years of additional checks on a complete
  campaign. These histories test exposure to ordering.
  They carry no empirical frequency estimate.

The conditional incident bounds must apply to each
controller given all earlier outcomes. This switch requires
serial job completion, a durable grant counter and both
implementations at the stated prices. Any transition cost
comes out of the margin. The score still uses the original
delivery assumptions and full caps. An expected-time
comparison needs the frequency and location of retries.

Run `gfn_wave_retry_trigger.py` with the
[single-thread offline prefix](gfn_wave_bisect_price.md#reproduction).
On December 21, 2026 the M4 used 0.12 CPU seconds,
0.18 elapsed and 45,744,128 bytes peak RSS. A preliminary
run took 0.13 CPU seconds. No device or cloud work.
