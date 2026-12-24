# Cost of detecting and replaying a bad quarter prediction

## Protocol · December 23, 2026

Apply the [104.65625 packed estimate](gfn_discovery_lift_traffic.md#pass-budget)
to the [298-span check](gfn_discovery_lift_blocks.md#when-the-arithmetic-could-win).
Keep its endpoint, terminal and retry fees fixed in nanoseconds.
Cross the [pooled B timing and transferred rate](gfn_family_column_middle.md#independent-subtraction-and-sensitivity)
with the [steady B denominator](gfn_discovery_trit_dispatch.md#launch-and-instruction-limits)
and the older compact count. Reproduce the old break-even as a control.

* Price B folded widths 2,048 and 64 and a standalone two-operation
  residual trigger. Count the local alarms as proposals under the same
  independent endpoint check. Price one ordinary step, one q field,
  or just the omitted branches per trigger. Include a sensitivity to
  losing part of the assumed exterior saving.
* Compare the warp-sector counts with the time left for all new work
  and a hypothetical 320 GB/s. Include partial traffic on the folded
  paths. Report dependence on off-chip traffic and omitted costs.
  One low-priority CPU thread, no new labels, GPU work or repricing.

## Result

At the pooled B rate the packed core and width-2,048 check
leave **11.596 µs per eligible update** under the steady
instruction model. Serving the counted requests from DRAM alone
would take 416.41 GB/s. Even at 320 GB/s, at least **23.15%**
of these bytes must avoid DRAM. The arithmetic saving depends
on reuse, occupancy and the cost of exact recovery.

The [replay](gfn_discovery_lift_alarm_price.py) uses
$65{,}679.455566/19{,}008=3.455358563$ measured GPU ms per
step on one known composite or the transferred 5.269105334 ms.
For a step of T ns with D visits, a lane operation costs
$u=65536T/D$ ns. The steady D is $87525014+45056(1286)$.
The compact alternative uses 137,338,550. Deducting fixed
checks, terminal work and restaging over $298(1047024)$
eligible steps costs 6,527.062 ns each. Thus the break-even
time for all new work is $118.03125u-6527.062$ ns.

Subtract 104.65625 operations and either the [B fold](gfn_discovery_lift_folded.md#price-and-remaining-gap)
at $51/32+285.375/w$ or two operations for an unsigned
residual shift and comparison without folding. The latter
still needs a global decision. Both retain the endpoint check.
The compact transferred control reproduces the prior
113.702224-operation ceiling after the 2,048 fold.

| Rate and denominator | Time µs | Spare ops 2,048 | Spare ops 64 | Spare ops residual | GB/s fold | GB/s residual |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Pooled steady | 177.214 | 7.449 | 3.129 | 7.182 | 416.41 | 404.58 |
| Pooled compact | 188.089 | 7.683 | 3.364 | 7.416 | 392.33 | 381.18 |
| Transferred steady | 273.661 | 8.892 | 4.573 | 8.625 | 269.65 | 261.99 |
| Transferred compact | 290.244 | 9.046 | 4.726 | 8.779 | 254.25 | 247.02 |

Bandwidth divides [68.375 MiB of warp requests](gfn_discovery_lift_traffic.md#pass-budget)
plus 2 MiB of fold partials where applicable by the entire
time allowance. The small projected square, 96 MiB of shared
traffic, spills and synchronization must also fit. The table
uses nominal request bytes and hypothetical service rates.

## Recovery limits at the pooled steady rate

Spend the entire spare amount on **one** column. Charge one
ordinary step at $D/65536$ operations, one field at 157.375
or three omitted quarters at 118.03125. Each trigger needs
one exact restoration with the original input and draws.
Extra copies, barriers or alarm handling reduce these limits.

| Alarm | Step replay | Field replay | Three quarters | Exterior saving lost |
| --- | ---: | ---: | ---: | ---: |
| B 2,048 | 0.33560% | 4.7333% | 6.3111% | 12.8988% |
| B 64 | 0.14099% | 1.9885% | 2.6513% | 5.4189% |
| Residual | 0.32357% | 4.5637% | 6.0850% | 12.4366% |

The exterior columns contribute $3(641+591)/64=57.75$
of the deleted operations. Losing one eighth of that credit
leaves 0.230 operations with the 2,048 fold, −4.089 at 64
and −0.037 with the residual trigger. The [physical alarm
tests](gfn_discovery_lift_alarm.md) use controlled inputs.
Campaign credit requires sustained device measurements and
a recovery rate on actual trajectories.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_alarm_price.py
~~~

One low-priority M4 thread used 0.90 CPU / 1.09 wall
seconds and 79,020,032 peak resident bytes.
