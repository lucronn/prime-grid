# Does the deferred query still help after repeated screening?

## Protocol fixed before the first sustained run · December 24, 2026

Use the [paired T4 trial](gfn_family_four_deferred.md) as the
control. Freeze the two payload hashes and change only the host
schedule and its supervisor. Keep the 42 controls and three
initial warm-up calls. Then repeat the 16-window schedule 24
times without a pause. Preserve the mirrored triple order,
synthetic multiplier 20, common three-bit lookup, all archived
counts, output digests, exact checks and kernel resource rows.
Retain every time, both sensors around each window, setup, wall
time and the outer trial clock. Require the sum of all separately
timed calls and setup to fit inside those clocks. Check the
isolated worker, compile for sm_75, replay serialized controls
and deliberately corrupt receipts before requesting a device.

Score **only passes 20 through 23**, numbered from zero.
Require each pass to show at least 24 of 32 paired wins,
at least 1% lower paired elapsed time and positive savings in
each half and in each relative order. Require at least two
active blocks, zero local bytes on both paired arms and every
scored sensor at or above 74 °C for the high-temperature claim.
Compare with pass zero. Count a window once when reporting
distinct starts. Repeats measure timing variation. They add
no candidate observations. A separate parser must reproduce
the pooled nanoseconds, wins and temperature bounds.

For each successful comparison sum nanoseconds before taking
ratios within the 14 price bands. Separately stress each arm
with its worst pooled width ratio, pooled total ratio, single
scored peak relative to the control price and setup ratio.
Apply the [published accounting](gfn_family_four_deferred_price.py)
at all 49 depths and both yields with the same proof, replay,
setup, retry and delivery rules. Show preparation and validation
overheads separately. The 20 passes are measurement overhead.
Price production at the repeated observed rates, including the
usual charge per started batch. Keep projected work conditional
on transfer to real windows, stock, hazard and hardware assumptions.

Use one low-priority local numerical thread. Use a supervised
free T4 with a 390-second work limit, meter checks and automatic
release, only on an idle account with zero balance. If the
timing criterion passes on panel 8, repeat once on the disjoint
panel 9 under the same checks. Preserve the physical holdouts.

## Measurements

The [supervised driver](gfn_family_four_deferred_warm.py)
ran two synthetic multiplier-20 schedules. Each sweep put
the same 16 windows through both relative orders. Every
scored pass won all 32 pairs, and both halves and both
orders favored deferral. The last four sweeps together
took **17.169853898 versus 19.115060407 seconds** across
both panels. That saves **10.17630%** of paired screening
time, or 1.113292× throughput. The comparison has **32**
distinct windows. All 256 visits are timing pairs.

| Device result | [Panel 8](gfn_family_four_deferred_warm.txt) | [Panel 9](gfn_family_four_deferred_warm_repeat.txt) |
| --- | ---: | ---: |
| Scored sensor range, °C | 77–78 | 70–71 |
| Scored clocks, MHz | 1,245–1,380 | 1,305–1,470 |
| Immediate seconds | 9.769882645 | 9.345177762 |
| Deferred seconds | 8.788529322 | 8.381324576 |
| Time saved, pass zero | 10.416% | 10.401% |
| Time saved, passes 20–23 | 10.045% | 10.314% |
| By half | 10.013%, 10.076% | 10.223%, 10.405% |
| Immediate first | 9.184% | 9.164% |
| Deferred first | 10.895% | 11.448% |
| Drop one start at a time | 9.944–10.129% | 10.238–10.389% |

Panel 8 passes the high-temperature rule. Panel 9 reproduces
the timing result under sustained operation at a lower
temperature. Both used 74 registers, 32,388 shared bytes,
zero local bytes and two active blocks per paired kernel.
Temperatures are samples bracketing each six-launch window.

The [scorer](gfn_family_four_deferred_warm_score.py) and
[integer checker](gfn_family_four_deferred_warm_check.py)
verified all 2,349 trial rows per device, including 42 controls,
three initial calls and 24 × 96 timed rows. Each agreed with
the pinned outcomes on counters, hashes, windows and order.
Both reconstructions agreed on the nanoseconds and every win.
The preflight also rejected damaged receipts and vetoed a
synthetic losing sweep despite a favorable pooled score.

The synthetic full windows returned zero hits. Charging
both arms equal extra work would reduce the screen saving
below 1% at an extra 690.355 or 680.001 ms per visit.
Charging only the deferred arm would erase its pooled lead
at just 7.598 ms per visit. The two sensitivities cover
different overhead assumptions. Production with multiplier
4 needs its own measurement of confirmed hits, host work,
capacity and any replay. No reserved physical results were
read and no new prime status was learned.

## Conditional search cost

The [price replay](gfn_family_four_deferred_warm_price.py)
independently reconstitutes the single-pass tariffs before
pooling the four scored sweeps. It calibrates within each
band relative to the common control. Production prices
include a 25/16 timing reserve, a setup charge for each
started batch, arithmetic, retries, proof and independent
replay. Each row selects its own least expensive of 49
depths with the adjacent job quotas bracketing the same
modeled delivery probability .500089126765061.

| Panel | Relative yield | Rates | Immediate T4-years | Deferred T4-years | Jobs avoided | Saving |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| 8 | 1 | By band | 92,058.168 | 91,903.985 | 2,293 | .16748% |
| 9 | 1 | By band | 92,062.948 | 91,902.479 | 2,293 | .17430% |
| 8 | 1 | Uniform stress | 92,130.590 | 91,971.748 | 2,297 | .17241% |
| 9 | 1 | Uniform stress | 92,090.412 | 91,971.912 | 2,297 | .12868% |
| 8 | .99 | By band | 92,971.719 | 92,816.188 | 2,316 | .16729% |
| 9 | .99 | By band | 92,976.499 | 92,814.556 | 3,472 | .17418% |
| 8 | .99 | Uniform stress | 93,044.845 | 92,884.654 | 2,320 | .17217% |
| 9 | .99 | Uniform stress | 93,004.503 | 92,884.818 | 1,159 | .12869% |

At nominal yield by band, keeping 84.4375 bits saves
147.992 or 152.878 T4-years with identical candidate
counts. Extending to 84.5625 bits adds 6.191 or 7.591
years of savings. This changes 372,254,930,210 windows to
405,946,879,917 and 1,547,383 primary tests to 1,545,090.
Retry allowances fall from 3,082,621 to 3,078,064. The first
depth change requires 30.02% or 27.19% of the measured
price difference to persist. Half the difference gives
84.5 bits, 1,148 fewer tests and 75.300 or 78.084 years saved.

The two census implementations reproduced the 4,093,353
distinct live products through 40 bits byte for byte.
Projected inventory, terminal yield, independence assumptions
and transfer to field runs remain conditional. The earlier
cold and current sustained comparisons price the same method,
so the savings overlap. The [other working family](gfn_family_intervals.md#recount-of-the-existing-schedule)
has its own projected budget of 93,490.705158 T4-years.
The 10.18% measurement applies only to screening.

## Resources and reproduction

| Seconds | Panel 8 | Panel 9 |
| --- | ---: | ---: |
| Device build | 11.543 | 10.489 |
| Setup | .359206 | .384098 |
| Setup, controls and initial calls | .706702 | .720149 |
| First 20 sweeps, timed work | 132.540212 | 125.155531 |
| Four scored sweeps, all three arms | 27.020261 | 25.825322 |
| Trial including audit and process overhead | 180.083 | 170.252 |
| From assignment request to result | 201.609 | 205.161 |
| From request to confirmed idle | 202.122 | 402.343 |

Panel 9 returned the complete report before the 390-second
work cutoff. Its runtime disappeared from the list while the
account meter still counted one assignment. The first release
check timed out. The saved ledger reconciled when the meter
returned to idle, before the release allowance expired. The
original receipt then passed offline verification. Both runs
started and ended with a zero balance and idle account, with
61 and 56 in-run meter checks and zero billed compute units.

The standalone preflights used 10.91 and 13.35 CPU seconds.
The supervised launches including repeated preflights used
39.02 and 39.61 host CPU seconds. The second receipt check
took 6.41 CPU seconds. Independent census reconstruction
took 7.32 and 7.41 CPU seconds. The price calculation took
21.91 CPU / 23.92 wall seconds. Peak census RSS was
426,065,920 bytes. Use the [offline environment](gfn_direct_sass.md#reproduction)
and the [two census streams](gfn_family_four_even_census.md#replay).

~~~sh
nice -n 19 python -B gfn_family_four_deferred_warm.py
nice -n 19 python -B gfn_family_four_deferred_warm.py --replication
nice -n 19 python -B gfn_family_four_deferred_warm_check.py
nice -n 19 python -B gfn_family_four_deferred_warm_price.py live.bin ranks.bin check-ranks.bin
~~~

The preflight manifests for panels 8 and 9 respectively are

~~~
1e8357a2d9c68b79a70f425b22ddf6b3b3f7b4b90a9a194db983641593ac709e
77e230fe4eb4eacdc7c41a1e0fe675083804e1923ae0467056f47f45011df4a4
~~~
