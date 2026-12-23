# How much yield can the fourth-power price afford to lose?

## Test before repricing · December 23, 2026

Use only the [40-bit census](gfn_family_four_even_census.md) and
the two archived sign samples with their existing weights. Preserve
all proof requirements, incident probabilities, recovery grants,
independent replays and the .500089126765061 delivery target.
Compare conditional cost to 93,490.705158 T4-years. No GPU,
Colab, reserved outcomes or new labels. One low-priority M4 thread.

1. Replay the published mixed-only premium and its extension to
   all plain steps. Use the same exact prices, packing proof,
   nominal yield and panel ratio 1.1120471. Test applying the
   spacing premium to all charged steps including raw mixed and
   the 1.05 retry reserve. Keep the separate 2 ms exit and the
   existing fees on setup, checking, recovery and verification.
   Stress the worst width ratio 1.1465964 as well. The premium
   is a sensitivity derived from a compiled interval.
2. Use the [incumbent's class counts](gfn_family_intervals.md) on
   this inventory. Adapt the retimed charges to the larger tail
   and seven valuations and retain a maximum across possible
   span counts at every ambiguous boundary. Check the generator
   over every short split and all extrema. Apply the cap reduction
   only to primaries. Freeze and re-sort each finite price order.
   Charge all CDF bounds together against the existing sampling
   allowance. Quantify how much more could conceivably be saved
   on the same class prices by assuming every cheap job survives.
3. For all 49 sixteenth-bit depths from 82 to 85, find the largest
   whole quota the reference budget funds and show that the next
   quota exceeds the budget. Solve for the yield multiplier on
   that plan by the actual block-risk calculation. Include rounding
   of primary seconds and the extra selection day. Recheck the
   crossing and the best depth independently. Stress the whole
   phase premium at both screen ratios and report the tolerance
   to a further uniform increase in step price at the nominal
   optimum. Compute the cost of a 1% yield loss in the retimed case.
   A reduced budget for fixed work earns zero device-time credit.
4. If the margin is below half a percent even after tightening
   checkpoint charges, prioritize the dominant arithmetic or a
   new screening algorithm. Further ordering research must first
   clear its maximum savings bound. Do not assign a new device
   rate or actual prime frequency from these computations.

## Prices and yield tolerance

The [primary calculation](gfn_family_four_even_margin.py) and
[Decimal replay](gfn_family_four_even_margin_check.py) agree.
The most conservative step transfer in this test with updated
checkpoint counts gives **93,321.254984 conditional T4-years**
at the panel ratio, saving **169.450174**, or 0.18125%
(1.001816×). The width stress gives 93,369.065998, a saving
of 121.639160 or 0.13011% (1.001303×). A loss of 1% in prime
yield on this family alone costs 94,246.915248 at the panel rate.

Each row below chooses among 49 depths. The yield loss is the
largest reduction that the most favorable fully funded quota
among those depths can absorb at the reference budget. The best
depth for cost and for yield tolerance coincides in each case.

| Premium and screen | Best bits | T4-years | Maximum funded jobs | Absorbable yield loss |
| --- | ---: | ---: | ---: | ---: |
| Eligible mixed, panel | 84.5 | 93,231.024607 | 1,552,775 | 0.282870% |
| Eligible mixed and all plain, panel | 84.5 | 93,333.711378 | 1,551,037 | 0.171041% |
| Every step, panel | 84.5 | 93,341.167901 | 1,550,911 | 0.162931% |
| Every step, width | 84.4375 | 93,388.995280 | 1,551,249 | 0.110801% |
| Every step and recount, panel | 84.5 | 93,321.254984 | 1,551,248 | 0.184620% |
| Every step and recount, width | 84.4375 | 93,369.065998 | 1,551,586 | 0.132497% |

### Retry correction

Write \(R=498989671330/489359784594\) for the static
[interval spacing ratio](gfn_fourth_link.md). A restart can
require the more expensive of either raw rate. Applying R to
plain arithmetic raises it from 5.423939 to 5.530674 ms, above
the original 5.451384 ms raw mixed charge. The old combined
stress held retry arithmetic at the original mixed rate.
At the ordered 40-bit optimum the missing reserve was
8.533109 T4-years, correcting 93,325.178269 to 93,333.711378.
The [32-bit calculation](gfn_family_four_even_cost.py) and
both [40-bit](gfn_family_four_even_order.py) [implementations](gfn_family_four_even_order_check.py)
now pay the greater rate. The mixed-only case prices exactly
as before. With both raw rates multiplied by R, pay 5.558659 ms
per restart step, a total retry increase of 11.544774 T4-years
relative to the original at 3,084,612 grants. The arithmetic
reserve covers \(1.05\,g\,2^{20}\) steps for g grants.
No extra multiplication of boundary, incident or verification
charges enters this step-price test.

### Counting the primary checkpoints

Use the [unchanged schedule](gfn_family_intervals.md) and
\(A=2^{20}\). For an actual length \(\beta A+r\) and
\(s=v_2(4z^4)\), let \(h=\beta-2s+1\). The first h spans start
mixed. There are 316 or 317 full spans before tail splitting.
The 317-span case can now end with as many as 792,343 extra
steps, requiring 516 draws. At lengths with \(1\le r\le1537\)
replace the last full span and short tail by two nearly equal
spans. Both are plain. All 1,537 split sizes fit 684 draws in
total, and the larger bound below also covers an exact multiple.
The counts are bounded by
\[
 U=683(317-h)+516(\beta-316),\quad
 D=662h+U,\quad E=D+\beta+1,\quad X=h-1+663+U
\]
for plain draws, total draws, publications and additional exits.
Charge D, E, \(\beta+1\) imports and X at 34.324597, 12.853344,
160.2131 and 2 ms respectively.

The first 316 checks cost \(57710212359h+51766796169(316-h)\)
ns. At \(\beta=316\) add 58,055,970,836 ns. At 317 add the
larger of \(51766796169+51845070552\) and \(2(45373833130)\)
ns, hence 103,611,866,721 ns. The second implementation
reconstructed the short charges from individual row weights.
Of 337 histogram keys, 14 have a lower span count b and upper
length T with \(b<\lfloor T/A\rfloor\). Charge the larger
complete checkpoint bill across possible counts for each key.
Relative to the original common fees and excess exits, each
job releases between 352.306134 and 605.968771 seconds.
This tightens a reserve for an identical sequence of operations.

The new price order gives packing charge 3.407695 jobs. The
expected shortage cap is still ten including rounding. Union
bounding the two Chernoff events and two CDF events per order
over five orders costs \(22e^{-27}<10^{-10}\). The order and
price caps use the same shallow data and sign samples.

### Funding and inversion

The cost is increasing in the whole quota because all job prices
are positive and the retry capacity is nondecreasing. At each
depth search the integer budget interval. For the recounted
panel optimum the nominal quota is 1,548,385, with 3,084,612
grants. The reference can pay 1,551,248 jobs plus 3,090,302
grants at 93,490.699973 T4-years. The next whole job requires
93,490.759162. At the width optimum the corresponding values
are 1,549,531 jobs and 3,086,890 grants nominally, or 1,551,586
and 3,090,974 at the budget boundary. The adjacent bills are
93,490.689974 and 93,490.749163.

For the [prefix recovery rule](gfn_prefix_recovery.md), let
\(f=1-\mathrm{shortage}/n\), \(p\) the per-job probability and
\(p'\ge p\) the short-job bound. The suffix expression cannot
exceed the chord because for any gap k
\[
 \frac{1-f+f(1-p)^n}{(1-p')^k}\ge 1-f+f(1-p)^{n-k}.
\]
So at fixed quota the delivered probability before debits is a
sum of the increasing terms \(f(1-(1-p)^{n-k})\) with nonnegative
weights given by differences of consecutive pressure bounds.
Invert this monotone expression and check both sides with the
original score. The two best multipliers are 0.998153804298760
and 0.998675031358387. The sensitivity is conditional on the
original sign, survival, recovery and terminal success models.

Both implementations gave identical hashes across every depth
for the tick, nominal jobs, nominal funded seconds, maximum
jobs and maximum funded seconds as five little-endian unsigned
64-bit words. Seconds here exclude the extra day for selection.

~~~text
panel 55b52e1a85a1fcc5e8d51eaf1c67e4df2d1a027269763b42f53ecc5620112bc6
width d02c021a12bf443acc1b63c3f319d1b3b930cfa151cb412360fa8efccd267971
~~~

Charge an additional uniform step premium to any execution
within the nominal quota by reserving at most
\((333190935n+1.05gA)\cdot5.451383687508R\) ms per unit of
additional premium and a rounding second. This guarantees
headroom of 0.18524% at the panel plan and 0.13288% at the
width plan. The allowed loss in yield and the headroom in
prices are separate sensitivities.

Even giving every job access to the cheapest distinct shallow
classes before the deep screen, removing rounding and giving
free selection would reduce the same full-quota primary bill
by only 58.873265 or 58.955650 years at most. This bounds
reordering under these prices at a fixed count. Concentrate
on reducing the dominant repeated computation. Retain the
reference estimate pending matched throughput and yield evidence.

### Reproduction

First prepare the four files from the [40-bit replay](gfn_family_four_even_census.md#replay).
Run on one low-priority thread with the same packages.

~~~sh
python -B gfn_family_four_even_margin.py live.bin ranks.bin check-ranks.bin
python -B gfn_family_four_even_margin_check.py check-live.bin ranks.bin check-ranks.bin
~~~

M4 runs took 9.28 and 2.17 CPU seconds, 9.60 and 2.24 wall
seconds. Peak resident sizes were 187,088,896 and 140,902,400
bytes. Regressions of the original 32-bit cost and two 40-bit
orders took another 9.26, 12.65 and 1.84 CPU seconds. Development
runs were additional. No GPU or Colab use.
