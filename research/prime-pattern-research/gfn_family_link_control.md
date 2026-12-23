# Comparing four spans with a retuned individual verifier

At median prices the four-span plan saves **145.448 T4-years
(0.155923%)** over the best individual schedule tested. Retuning
individual checkpoints alone accounts for 109.882 of the earlier
255.331 projected years. Both estimates use the same modeled
discovery and proof target.

| Nominal yield and incidents | Individual width | Individual T4-years | Grouped T4-years | Saving | Grouped with full reserve |
| --- | ---: | ---: | ---: | ---: | ---: |
| Median prices | 2,574 | 93,282.145182 | 93,136.696955 | 145.448228 | 93,143.718056 |
| Maximum prices | 2,574 | 93,290.177397 | 93,142.143090 | 148.034307 | 93,149.164191 |
| Booked price floor | 2,442 | 93,387.283089 | 93,208.675512 | 178.607577 | 93,215.696613 |

All 18 combinations of relative yield (100%, 99%, 95%), grouped
incidents (nominal, 5% higher) and prices save time in the model
with all independent powers retained. Median prices and nominal
yield leave 37.301321 seconds per group at nominal incidents.
At higher incidents this falls to **20.860955 seconds**, the
smallest margin, equivalent to 77.418232 T4-years. A slowdown of
0.094401% on the 4,193,904 affected primary steps per group would
use that entire allowance. Staging and recovery overhead draw
from the same budget. Sustained protected timing remains open.

## Scope · December 23, 2026

The earlier comparison changed both checkpoint spacing and the way
four weighted checks are combined. Here the individual verifier gets
its own choice of spacing and both cached powers at each price.
The four-span design stays fixed at 3,102 steps, including its measured
final scan. [Trial rates and original estimate](gfn_family_link.md)

Each individual primary has at least 298 full mixed spans. Only
the first 298 get the new spacing. The per-job credit is
constant across every class, so it preserves the repriced order at
all 16 rank deadlines. Paid attempts, the phase transition and tails
use the original intervals. The individual bill includes both direct
checks, the zero test, transfers, proof and recovery. The grouped
schedule uses 74 groups of four spans per primary.

## Which costs change the result?

The two individual optima start with 958 steps. At width 2,574,
the caches fit exactly. The local row uses 39 runs of 66 ones and
the weighted row uses 31 runs of 83. Compared with width 2,442,
this adds 242 squares and saves 52 products, 22 redraws and 22
publications with conversion. That saves 30.233146 ms per span
at median prices and 25.096060 ms at maxima. The higher booked
price floor makes the extra squares costlier, so width 2,442
wins by 17.065522 ms.

## Two checks on the minimum

The [offline pricing script](gfn_family_link_control.py) considers
every integer width w with at most 683 draws and a first interval
of at least 29 steps. This leaves 6,592 widths below 8,192. Larger
widths already lose at all three prices on ten seconds of fixed work
and at least 2(w − 1) squares per row pair. Each extra exit from a
33-step slice costs 2 ms. The model charges the slower primary rate
for any extension of the original 1,552-step first interval and
gives zero credit for shortening it.

Write n for the number of interior checkpoints. At saturation both
corrections initialize the scan and both seeds need a product. For
each row select the cheapest cached power from the
[product-count frontier](gfn_warp_checks.py). A separate check
rebuilds both corrections from all-one chunks and every cache cost
by binary doubling and extension. To skip widths that cannot win,
it uses the lower bounds n × 2ʷ and 2^(w+n−1) on the corrections.
For cache length r, square price S and product price P, the build
and injections alone cost at least 2√((w−1)SP) − S − P per row.
This follows from at least r−1 squares and floor((w−1)/r) products.

## Reproduction

Run from the project directory with the two closed [local trial
archives](gfn_family_link.md) available. The replay checks both
receipts, reprices the 3,603,715 public ranks and checks the four-span
charges against the [separate decimal bill](gfn_family_shared_audit.py).
The final offline M4 run took 12.43 CPU and 13.75 elapsed seconds
on one low-priority thread with 430,882,816 bytes peak resident
memory. Rate and minimizer preflights took another 2.69 CPU seconds.
No GPU, remote runtime or reserved candidate outcomes were used.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_family_link_control.py
~~~
