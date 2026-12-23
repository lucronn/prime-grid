# What the four-span saving depends on

## Protocol for the price replay · December 23, 2026

The [first bill](gfn_family_shared.md) used the square and product
rates of a [six-field T4 implementation](gfn_product.md). The
[twelve-field ordinary reference](gfn_discovery_ordinary.md)
uses a different radix and transform. The [42.486193](gfn_discovery_joint.md)
and [43.646665](gfn_discovery_preheat.md) ms sensitivities charged
complete independent replays. A short ordinary step supplies no
measurement of a full protected comparison or an unequal product.

Fix the nominal public quotas and conditional delivery assumptions.
Keep primary and retry powers, publication, draw, conversion, equality,
terminal copies and the independent replay tariff at their booked
values. Change the verifier square S and unequal product P on both
sides. Compute changes to the individual, four-span, retry, diagnosis,
vote and repeat reserves, bounding any reordering across all published
classes. Use integer operation fees and upward rounding of caps.
Reject a purported matched saving if the lower bound is nonpositive,
or if either paid reserve becomes insufficient without an extra charge.

Use the historical S = 6.885231 and P = 11.020750 ms. At 7, 9,
12, 42.486193 and 43.646665 ms per S examine P = 1.5 S and the
original P/S ratio, rounding P up to nanoseconds. At both slow
rates also vary S alone, and separately reprice just the independent
powers. Include a case where only the final shared scan is slower
and derive its break-even boundary. Calculate a conditional bandwidth
floor for 320 GB/s with no cache reuse across kernels, with and
without carry traffic. Ignore table loads and copies in this floor.

An exploratory calculation indicated a shift toward shorter intervals
at expensive arithmetic prices. Compare the fixed 3,102-step group
against all aligned widths in [1,536, 8,191] with a first interval
of at least 29, including extra primary steps. Report the best
aligned price as a sensitivity. A new spacing needs a separate
correctness and controller replay before use. No claim of an
unrestricted optimum, timing improvement, measured terminal rate
or qualification of an arithmetic backend. One low-priority CPU
thread, published counts only, no inventory, labels or GPU work.

First-pass prices put the four-span total below the original fixed
budget at 9 ms and above it at 12 ms when P = 1.5 S. Before refining
this boundary, keep the original group width and cache choices.
Bisect both total bounds on integer nanoseconds per square in that
range. Compute bounds by changing the grouped bill directly and
cross-check against the control-cost and difference calculations.
Use one microyear of extra rounding allowance on the published gain
for this comparison.

## Which rate matters?

At P = 1.5 S the 3,102-step four-span plan beats the original
**93,490.705158 T4-year** budget through **10.137508 ms per
verifier square**, and exceeds it from **10.169984 ms** upward.
The gap is the uncertainty from reordering prices across the
twelve candidate classes. At 9 ms the grouped campaign costs
93,384.586–93,386.530 years. At 42.486193 ms it would cost
96,421–96,455. In the latter case sharing still saves over
843 years relative to using that same slow engine individually.
All estimates retain the [original delivery assumptions](gfn_family_shared.md#recovery-and-matched-delivery)
at .500089126765061 individually and .500089133303254 grouped.

**Only the final shared scan changes.** With 117,111,882 groups,
each can spend 77.835153 s above the booked 25.192025 s. In
milliseconds this requires 3,534 S + 78 P below 103,027.178.
The break-even S is 28.909892 ms at the old P or 28.218893 ms
when P = 1.5 S. Any extra staging or diagnosis lowers the limit.

The [ordinary transform](gfn_discovery_ordinary_ntt.cuh) has 22
forward and 22 inverse passes including twists. A 96 MiB image
is read and written on each. Pointwise work reads one or two
images and writes one. Two forward transforms for a product
give 135 image transfers versus 90 for a square. At 320 GB/s,
if every transfer goes to device memory, the scan needs at least
103.365476 s even before carry. The [split and join](gfn_discovery_ordinary_carry.cuh)
each transfer one image and 208 MiB of scratch. Including that
traffic gives 30.3038464 ms per square, 44.4596224 per product
and 110.561644 s per scan, a 27.961-year loss on selective
replacement. Cache hits or fusing passes can change this limit.

**Only independent adjudication changes.** Replace the
[windowed replay](gfn_discovery_pair_tickets.py) by 332,824,911
ordinary steps at the slow tariff, dropping 27,564,743 separate
window products and retaining the 10% premium. At 42.486193 ms,
the 164 individual and 88 grouped powers add 65.727 and 35.268
years respectively. At 43.646665 ms they add 67.935 and 36.453.
The respective matched gains become 319.309 and 320.332 years.

## Matched verifier scenarios

Prices in ms, control and savings in T4-years. Bounds on savings
are rounded outward to .001 year. The last column shows additional
years saved by retuning both spacing and caches on the 33-step grid.

| S | P | Individual control | Savings at 3,102 | Best aligned width | Extra |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6.885231 | 11.020750 | 93,490.71 | 288.850–288.851 | 3,102 | 0 |
| 7 | 10.500000 | 93,487.32–93,487.41 | 284.131–284.132 | 3,036 | 0.260 |
| 7 | 11.204454 | 93,503.18–93,503.29 | 290.835–290.836 | 3,036 | 0.116 |
| 9 | 13.500000 | 93,700.22–93,702.17 | 315.636–315.637 | 2,772 | 5.670 |
| 9 | 14.405726 | 93,720.61–93,722.58 | 324.255–324.257 | 2,838 | 4.804 |
| 12 | 18.000000 | 94,019.58–94,024.30 | 362.944–362.946 | 2,574 | 20.597 |
| 12 | 19.207635 | 94,046.76–94,051.52 | 374.436–374.438 | 2,574 | 18.134 |
| 42.486193 | 63.729290 | 97,264.85–97,297.87 | 843.589–843.596 | 2,112 | 277.915 |
| 42.486193 | 68.004939 | 97,361.11–97,394.24 | 884.075–884.082 | 2,145 | 259.548 |
| 42.486193 | 11.020750 | 96,082.66–96,113.86 | 343.281–343.287 | 1,551 | 657.042 |
| 43.646665 | 65.469998 | 97,388.39–97,422.48 | 861.852–861.859 | 2,112 | 288.588 |
| 43.646665 | 69.862433 | 97,487.27–97,521.48 | 903.449–903.456 | 2,145 | 269.594 |
| 43.646665 | 11.020750 | 96,167.15–96,199.38 | 345.079–345.085 | 1,551 | 684.831 |

Four [incumbent checks](gfn_family_intervals.md) use 18,380
squares and 5,612 products. Four new prefixes with local checks
use 4 × (3,512 squares and 730 products). Add 3,534 squares and
78 products for the shared scan and 48 product charges for staging.
This saves **798 S + 2,566 P** per group. Each additional ms
on the affected primary power remains a separate cost. Retuning
charges any extra steps at the slower primary rate.

The [replay](gfn_family_shared_sensitivity.py) adjusts the
[preceding bill](gfn_family_shared_audit.py) by those operation
differences, debiting the following changes at the nominal quotas.

* Cover all 3,189,459 diagnoses at the larger of 120 seconds
  and 20 plus four individual weighted powers rounded up to
  seconds. At 43.646665 and 65.469998 this takes 648 seconds.
  [Five isolated votes](gfn_discovery_group.md) require 15
  products, ten conversions and five comparisons. Round up
  to whole seconds, reaching two at the slow historical ratio.
  At 65.469998 the one-second vote leaves only 4.76 ms for
  protection and control. Additional time needs its own fee.
* Charge 37,422 extra retry grants at 1.05 times the change
  in the larger of a mixed span and the full plain cap. Rebuild
  all 289 fresh-repeat ceilings with 316 mixed spans, two full
  plain caps and 21 premium-equivalent retries. The largest
  repeat takes 2,271,337 seconds within 2,400,000 reserved.
* Bound the 280 extra primary fees by the smallest and largest
  change across classes. The first 15 deadlines are identical.
  At each price threshold the number still available above it is
  the positive part of the previous excess plus newly admitted
  ranks above threshold less that block's quota. Thus every
  remaining order statistic is monotone in the initial prices.
  A constant shift moves each statistic by that shift, proving
  the bounds even when ranks move. The same extrema bound the
  entire individual bill after multiplying by 1,582,313.

The grouped bill increases with S at P = 1.5 S since all
operation counts are positive, including after subtracting the
group saving, and reserves are nondecreasing. For the absolute
budget crossing, the script checks both bounds directly on the
grouped list and by subtracting the matched difference. This
holds incident probabilities fixed although slower checks could
increase exposure. No repricing of terminal copies, the proof,
screening, staging bandwidth or durable storage is implicit.

Run `python -B gfn_family_shared_sensitivity.py` in the
[offline environment](gfn_discovery_prefix42.md#reproduction).
All 200 historical aligned credits and diagnoses matched the
prior scheduler. The final M4 run used 1.34 user and .16 system
seconds, 1.82 elapsed seconds and 86,802,432 peak resident bytes.
Evidence for device speed still requires measured squares and
unequal products, followed by timing the full protected path.
