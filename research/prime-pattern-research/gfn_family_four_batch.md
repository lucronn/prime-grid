# How much is shared setup worth at prize size?

## Protocol before repricing · December 24, 2026

In the first [small-power trial](gfn_family_four_axis.md), repeating
screen setup eight times consumed the n = 2 saving. At prize size
the budget already charges one setup per 64 windows. Test paying
it once for 2, 4, 8 or 16 such groups. Keep the individual windows,
their checks, two 25% reserves and completion records. Assume an
interruption can resume at the last completed group. Measure the
allowance for any extra recovery, persistence or timing cost.
The small-power time ratio supplies no input to these projections.

1. At the exact [working schedule](gfn_family_intervals.md)
   hold all 1,582,313 jobs, 3,152,037 grants, the depth and
   modeled success probability fixed. Reprice only late setups.
   Report the upper limit if all these setups were free.
2. On the [alternative fourth-power grid](gfn_family_four_roots.md)
   reprice all 49 depths for nominal and .99 relative yield at
   the original timed rate. Check the adjacent delivery scores,
   all prices with independent decimal accounting, and the original
   minima. Keep the same supply, candidate and retry schedules,
   arithmetic and width assumptions, incident, proof and independent
   verification charges. Reoptimize the cutoff with each grouping.
3. Count the final partial groups exactly. Find the first integer
   group size at most 16 that makes a deeper setting cheaper at
   full setup reuse. For eight groups, solve for the extra charge
   per late window at which the cheapest extended schedule loses
   its advantage over the original depth with identical grouping.
   Also bound the extra cost that erases the entire saving versus
   64 windows. Check the thresholds on both sides by repricing.
   Stress the eight-group plan by making half of the saved setup
   fees recur.

Run on one low-priority thread with the public census and two
archived exposure samples. This is a cost sensitivity at matched
delivery within each scenario. Adoption requires measured
throughput and recovery costs at the new group size.

## Results

An eightfold increase from 64 to 512 windows per setup would
release **67.867347 conditional T4-years** on the current
schedule if the same work could be completed for the grouped
charge. This is **0.072593%** of the 93,490.705158 reference
or 1.000726×. The entire late setup charge accounts for only
77.562682 years. Even perfect reuse offers limited upside.

The historical [two T4 trials](gfn_discovery_grid_t4.md#t4-measurements)
reported .327260772 and .353919623 seconds for setup. The
[screening tariff](gfn_discovery_fingerprint.md) uses the larger
charge for every 64 windows started. For L late windows, g
consecutive groups per setup and charge A in milliseconds, the
available saving before extra costs is

$$
 A\left(\left\lceil L/64\right\rceil
   -\left\lceil L/(64g)\right\rceil\right).
$$

For the incumbent L = 442,621,102,736 and A = 353.919623.
The proposed 512-window lifetime would reduce the number of
setups from 6,915,954,731 to 864,494,342. The timed work has
two reserves, giving 109.9594984375 ms per window. At the
current cutoff, any extra costs must total less than
**4.838745 ms per window** on this fully charged basis.
This allows only 3.096797 ms of additional raw time per window
if both reserves apply to the entire increase.

| Windows per setup | Modeled T4-years | Saving | Extra cost allowed, ms per window |
| ---: | ---: | ---: | ---: |
| 64 | 93,490.705158 | 0 | 0 |
| 128 | 93,451.923817 | 38.781341 | 2.764997 |
| 256 | 93,432.533147 | 58.172011 | 4.147496 |
| 512 | 93,422.837811 | 67.867347 | 4.838745 |
| 1,024 | 93,417.990144 | 72.715014 | 5.184369 |

This subtraction uses the published rounded total at 82.6875
bits. It saves zero primary jobs at fixed cutoff. The identical
schedule has modeled delivery .500089126765061.

### Reoptimizing the fourth-power grid

For the [fourth-power alternative](gfn_family_join_height.md)
each width charge includes a factor of 1.1880153, including
setup. Use the terminal model with the existing sign and
height adjustments. The [first extension](gfn_family_four_marginal.md)
from 84.375 to 84.4375 bits initially costs an extra 1.495399
T4-years at nominal yield. Under full setup reuse, even
128 windows would make that extension cheaper by .147404
years against 84.375 at the same group size. These results
compare schedules within the fourth-power family.

| Relative yield | Windows | Reuse of avoided fees | Bits | Jobs | Retry grants | T4-years | Saved |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 64 | 0 | 84.375 | 1,548,532 | 3,084,904 | 92,111.947095 | 0 |
| 1 | 128 | Full | 84.4375 | 1,547,383 | 3,082,621 | 92,074.701132 | 37.245964 |
| 1 | 256 | Full | 84.4375 | 1,547,383 | 3,082,621 | 92,055.330450 | 56.616645 |
| 1 | 512 | Full | 84.4375 | 1,547,383 | 3,082,621 | 92,045.645109 | 66.301986 |
| 1 | 512 | Half | 84.375 | 1,548,532 | 3,084,904 | 92,079.485855 | 32.461240 |
| 1 | 1,024 | Full | 84.4375 | 1,547,383 | 3,082,621 | 92,040.802439 | 71.144657 |
| .99 | 64 | 0 | 84.375 | 1,564,182 | 3,116,006 | 93,026.201518 | 0 |
| .99 | 128 | Full | 84.4375 | 1,563,021 | 3,113,698 | 92,988.251832 | 37.949686 |
| .99 | 256 | Full | 84.4375 | 1,563,021 | 3,113,698 | 92,968.881150 | 57.320368 |
| .99 | 512 | Full | 84.4375 | 1,563,021 | 3,113,698 | 92,959.195809 | 67.005709 |
| .99 | 512 | Half | 84.4375 | 1,563,021 | 3,113,698 | 92,993.094502 | 33.107016 |
| .99 | 1,024 | Full | 84.4375 | 1,563,021 | 3,113,698 | 92,954.353139 | 71.848379 |

At 512 the nominal saving splits into 64.922481 years from
reuse at fixed depth plus 1.379506 years from avoiding 1,149
primary tests and 2,283 retry grants after paying for the
extra windows. The total is 0.071980% or 1.000720×. The
preceding and funded scores are .5000890872536215 and
.5000893117373977. At .99 yield those two scores are
.5000889730098621 and .5000891951933662. Free setup at
all 49 depths could save at most 75.987327 years nominally
and 76.691050 years at .99 yield.

Let $C_i$ be grouped cost at depth i, $L_i$ the late
window count and 0 the original depth. With uniform extra
cost x per window, a deeper setting beats the grouped
original depth if

$$
 x < \max_{i>0}(C_0-C_i)/(L_i-L_0).
$$

This gives 2.758384 ms nominally and 4.165510 ms at .99
yield. Against the original 64-window bill B, use
$\max_i (B-C_i)/L_i$ over the complete menu. Both yields
give 5.748503 ms. Rational comparisons $10^{-12}$ ms
to either side reversed all four decisions.

### Verification and scope

The [replay](gfn_family_four_batch.py) recovered both 64-window
minima. It checked adjacent scores at all 98 quotas, counted
started groups in two ways, and rebuilt each revised screen
charge with Decimal arithmetic. Common costs include retries,
proof and independent replay. The timing, interrupted-work
and prime-yield assumptions still need validation. A decisive
test would time the same 512 windows as eight short groups
and one long group on matched hardware, preserving each
64-window recovery boundary and charging for any extra
restarts. Keep the working reference at 93,490.705158
conditional T4-years.

Use the [three archived inputs](gfn_family_four_even_census.md#replay)
and the [one-thread environment](gfn_family_four_marginal.md#checks-and-reproduction).

~~~sh
python -B gfn_family_four_batch.py live.bin ranks.bin check-ranks.bin
~~~

One low-priority M4 thread used 11.07 CPU and 11.72 elapsed
seconds with 258,670,592 bytes peak resident memory. No
cloud or GPU time.
