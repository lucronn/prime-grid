# Four-span costs at measured operation rates

## Protocol before the device results · December 23, 2026

Use the [fixed four-span comparison](gfn_family_shared.md) and the
[matched repricing](gfn_family_shared_sensitivity.md). Read public
operation counts, class capacities and the reported maximizing mixed-span
count only. Hold the 82.6875-bit quotas, sampled deadlines, survival,
recovery and prime yield hypotheses, rates of primary and retry powers,
screening costs, terminal charges and independent proof costs fixed.
The original individual plan delivers .500089126765061 conditionally
and the grouped plan .500089133303254.

Accept positive integer nanoseconds per operation after independent
timing verification. Expect two plans, d = 484 and 538, each with six
timed blocks per arm of 32 operations each after warmup. The three
arms are plain square, tripled square and unequal product. Round the
per-operation prices up. For the typical scenario take the median
of each six, then the worst of the four square medians as S and the
larger product median as P. For the stress scenario substitute
the observed maxima. Charge every verifier square at S, including the
plain portions. Report the whole 1,584-step individual bill, the
3,102-step grouped bill, their matched difference, and the difference
against the historical 93,490.705158 T4-year total. Keep the original
cache choices and reserve charges. A nominal gain requires a positive
lower bound on both differences. Apply this test separately to the
observed maxima.

Independently reconstruct span and tail prices, diagnosis and
vote ceilings, retries, repeats, and four-span costs, and reproduce
the original sensitivity bounds. Tighten the class price range using
the published capacities and the historical maximizing count of
491,049,068 complete mixed spans. Include outward allowance for
the published six-place totals. Check the original prices, two
points on opposite sides of the historical cost crossing, slower
rates that change the recovery fees, a nonconstant synthetic timing
array and malformed inputs before interpreting any device measurements.

Calculate the remaining time per group to pay for omitted staging
and protection, over the booked three seconds plus 48 products.
As a separate sensitivity, change only the common eligible mixed
steps on the first 296 spans of the grouped primary jobs to S. Give
no credit elsewhere. Test this separately against the booked mixed
step rate. Report how much deployment or extra per-step overhead
would erase any saving. These scenarios are conditional arithmetic
comparisons. Actual protected execution, reliability and sustained
timing must qualify separately. Use one low-priority CPU thread,
no new assignment, no additional labels.

## Additional tests fixed before seeing timings

Find the two tighter whole-nanosecond price crossings for the original
P = 1.5 S example with P rounded up. Independently test them against
the endpoints from the published sensitivity run. For the observed
time of a complete final scan, including assignments, comparison and
any synchronization, charge all excess above 3,534 S + 78 P to every
group while retaining the entire staging allowance. Give no credit if
the scan is faster than the arithmetic estimate. Separately substitute
that time into the historical grouped bill in place of its booked
25.192024854-second final arithmetic. This second calculation holds
all other verifier costs at the old rates and isolates the earlier
103.027178-second threshold. Use integer nanoseconds for the full
scan as well.

## Bounds before using device times

At P = ⌈1.5 S⌉ in nanoseconds, the four-span plan falls below the
historical total through **10.141868 ms** per square. From
**10.150967 ms** it costs more. The interval between the two
boundaries shrank from 32,476 ns to 9,099 ns by using the class
counts and the known cost-maximizing selection. This calculation
keeps the fixed spacing and the historical delivery model. It
excludes additional charges from the [device trial](gfn_family_shared_device.md).

The table uses hypothetical arithmetic prices in ms and outward
rounding to .001 T4-year. Matched savings compare both plans at
the same prices. Historical savings subtract the grouped cost from
93,490.705158.

| S | P | Individual | Four spans | Matched savings | Historical savings |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6.885231 | 11.020750 | 93,490.705–93,490.706 | 93,201.854–93,201.855 | 288.850–288.851 | 288.850–288.851 |
| 9 | 13.5 | 93,701.385–93,701.913 | 93,385.748–93,386.277 | 315.636–315.637 | 104.429–104.957 |
| 12 | 18 | 94,022.395–94,023.683 | 93,659.450–93,660.738 | 362.944–362.946 | −170.033 to −168.744 |

At 9 and 13.5 ms the matched saving is at least 0.336851%
(1.003379×). After 3.648 seconds of staging the smaller of the
two savings leaves **28.140043 seconds per group** for additional
work. A hypothetical 35-second full scan exceeds its arithmetic
price by 2.141 seconds and costs another 7.945361 T4-years.
This leaves 307.691–307.692 years of matched savings and
96.483–97.012 years against the historical bill. Each excess
second applies once to all 117,111,882 groups. If only the final
scan changes, the last whole nanosecond giving a positive nominal
saving is **103,027,178,353**. That isolated scenario uses the
published gain before any rounding allowance.

Applying the new square price to primary jobs separately would
require it to beat **5.269105334318 ms** including extra work per
step. The affected volume is 1,582,593 × 296 × 1,047,024 mixed
steps. The table keeps primary execution at the original rate.

## How the bounds account for reordering

In class (b,s) let m = b − 2s. The first 316 charges comprise m + 1
mixed and 315 − m plain spans, with a tail determined by b. Let
ΔM and ΔP denote the changes in mixed and plain span costs. The
change for this job is (ΔM − ΔP)m plus a residual depending only
on b. The [historical maximizing list](gfn_family_intervals.md)
had 491,049,068 complete mixed spans over 1,582,313 jobs. Evaluate
the slope on that count and minimize the residual over every list
respecting the [twelve capacities](gfn_family_distinct.py). The
new maximum must be at least the value on that old list.

Independently, sorting all classes by change and taking the most
expensive available jobs bounds the increase from above. Taking
the cheapest supplies a second lower bound. Both relax all rank
deadlines. Apply the [same deadline argument](gfn_family_shared_sensitivity.md#matched-verifier-scenarios)
to the 280 extra jobs. Their change lies between 280 times the
smallest and largest class changes, since the first 15 deadlines
and final rank agree. For the grouped upper bound also take the
minimum with the direct capacity bound for 1,582,593 jobs.

All four-span substitutions leave positive square and product
counts in every class. The historical witness uses more mixed
spans than the minimum needed for 74 substitutions per job.
Along P = ⌈1.5 S⌉ the two cost bounds therefore increase with S,
including through changes of ordering. The remaining reserves
are nondecreasing. Integer bisection checks each crossing and
its adjacent price. Each published six-place amount receives
one microyear of outward allowance, two for the grouped total.

## Replay

Run the [price audit](gfn_family_shared_device_price.py) in the
[offline environment](gfn_discovery_prefix42.md#reproduction).

~~~sh
python -B gfn_family_shared_device_price.py
python -B gfn_family_shared_device_price.py --ns 9000000 13500000 --scan-ns 35000000000
~~~

The first command checked all endpoints against the prior
sensitivity calculations at five price pairs and during both
bisections. The 43.646665 and 69.862433 ms case raised the vote
reserve to two seconds. At 110 and 160 ms the fresh-repeat
charge exceeded 2,400,000 seconds and the audit charged all
289 overages. A synthetic six-block sample exercised the two
summaries and eight malformed sample sets were rejected. The
second command reproduced the scan example above. The final
two runs took 1.86 CPU and 1.89 elapsed seconds together, with
79,970,304 peak resident bytes on one low-priority M4 thread.
This audit used no GPU or Colab time. All savings here are
conditional projections pending protected device measurements.
