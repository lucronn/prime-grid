# Middle transform with the 142-round staged dispatch

## Protocol before allocation · December 22, 2026

Compare three methods on the same known d = 484 composite. K uses
the currently priced mixed steps. N reuses indexing and computes
the negative modulus from q. B also declares the disjoint root
bank read-only. Both use the exact same initial state, draws, bank
address, staged columns, restart chain, setup and validation as K.
The [earlier physical audit](gfn_discovery_middle_reuse.md) gives
1,327, 1,275 and 1,286 native instructions and 49, 46 and 42 root
sectors per warp in the three middle routines. The combined
interval's static improvement was around one percent with the
previous exterior. Elapsed time on the new exterior is unknown.

Use the [combined source](gfn_family_column_middle.py) with
[driver](gfn_family_column_middle_t4.py) manifest
`b960c5703d841ba44dcb6f567d649a08617279db4725eb76554c1ca6e8e04801`,
50 files. One free supervised T4 allocation, 570 s work limit,
seed 20261223013. Require the four linked instruction digests,
both dispatch tables, the whole column image including the
path-dependent symbol and the three middle instruction digests.
Check register, spill and shared storage counts. Recompute
the 12-field reference through step 3,196 and require all 18
canonical digests to agree with the independently checked
[original run](gfn_family_column_review.py) through step 6,364.

Run KBN, NBK as warmups followed by KNB, BNK, NBK, KBN, BKN, NKB.
Each scored order has 1,584 steps per arm. Require at least 74 °C
on all 24 scored readings, five wins in six and at least 0.5%
pooled saving on both GPU and elapsed clocks, at most 2% drift for
either arm, and positive savings in both halves, both relative
orders, all three pairs and every single omission. Require a
positive elapsed saving with redraw, export and cold restore.
Reconcile the decimal and [integer](gfn_family_column_middle_recount.py)
scores. Require a strict saving at all three yield assumptions
with the worse of the absolute and transferred time, charging
paired peak fees against both old and matched
[prices](gfn_family_column_forty_price.py).

Only a qualifying challenger warrants independent reverse-order
confirmation under a different seed. If both pass, test both
together and prefer the smaller worst-case nominal bill after
confirmation. Keep the conditional 93,923.732479 T4-years until
that confirmation and repricing at the same discovery odds.
Leave the 43-bit and later reserved populations sealed.

Use the pinned single-thread environment, `python -B
gfn_family_column_middle_t4.py` for offline checks and
`--verify ATTEMPT` for archived replay. The preflight on the M4
took 5.62 user seconds, 6.26 s elapsed and 226,508,800 peak
resident bytes. Clang checked 29 entries and the timing tests
rejected twelve damaged records.

## First sustained comparison and repeat protocol · December 23, 2026

The B routine qualifies for confirmation. N failed the pooled
0.5% threshold on both clocks and lost one two-round block.
It remains in the executable solely to hold the three slots,
memory layout, thermal load and order balance fixed for the B
replication. The table covers 9,504 scored steps per method.

| Method | GPU ms | Elapsed ms | Elapsed with draw and recovery ms | GPU wins over K |
| --- | ---: | ---: | ---: | ---: |
| K | 35,844.505372 | 35,843.725547 | 36,069.359592 | — |
| N | 35,773.085449 | 35,772.288371 | 35,997.415601 | 5/6 |
| B | 35,616.147949 | 35,615.366995 | 35,843.095016 | 6/6 |

B saved 0.637078% on the GPU and 0.627304% on elapsed time
with draw, export and cold restore. GPU savings by round were
1.20760%, 0.21525%, 0.42635%, 0.50477%, 0.87656% and 0.58030%.
The least favorable group was rounds 4 and 5 on the GPU,
ratio 5902312256/5929925049, implying 5.269105334318 ms per
eligible mixed step under proportional transfer. Absolute
peak time was 3.776375202020 ms per step. The setup allowance
rises to 204.122262 ms. Under the [bounded model](gfn_family_column_forty_price.py)
the forward observation alone would save 385.64–386.21
conditional T4-years. The weakest absolute group saving
is 17.432319 microseconds per step. No price change from a
single comparison.

Use the [confirmation](gfn_family_column_middle_confirm.py)
with manifest
`9a5f1550018e6adaf37a3a4cd61bcc72373e242afd2ddc921c7c5dd52dca735a`
at seed 20261223047. Reverse all slots in each order, including
the unscored visits. Require the identical forward gates on
B, the same independently checked reference endpoints and
the same device instruction bytes. Require separate and
componentwise least-favorable price passes including the
higher of the observed fees and historical allowances. Recheck
the 14 depth options on the full public inventory only if the
replication qualifies. If B fails, keep the original method.
One supervised zero-balance T4 with 570 s work window.

Forward attempt `d57db366ab12432d821840880b0121a7`,
report `e4e460723cb6574e9d9c806d883b2a5fca699be404d7761ff8cfcf3e4756de35`.
All 18 states and both timing recounts agreed. Temperatures
were 76–77 °C. Build 27.893 s, trial 364.637 s and 406.928 s
to receipt. The endpoint was deleted before the account
meter cleared. Reconciled the same record at 618.335 s with
135 checks, 0.226723 estimated and zero billed compute units.

## Reverse-order confirmation and price · December 23, 2026

**Use B on eligible mixed steps with the 142-round staged
columns.** The revised nominal estimate is **93,537.531109
T4-years** for a modeled 0.500089126765061 chance of discovery
and proof. This saves 386.201370 T4-years, 0.411186% or
1.004129× against the same prior schedule. Both trials used a
known d = 484 composite. The gain concerns arithmetic. The
prime rate, deeper survivor supply and timing transfer to other
inputs and entire tests remain assumptions.

| Method | GPU ms | Elapsed ms | Elapsed with draw and recovery ms | GPU wins over K |
| --- | ---: | ---: | ---: | ---: |
| K | 30,586.480469 | 30,585.942400 | 30,776.678815 | — |
| N | 30,372.222168 | 30,371.668158 | 30,561.069452 | 6/6 |
| B | 30,063.307617 | 30,062.796467 | 30,254.185925 | 6/6 |

B won every reverse comparison, saving 1.710471% GPU,
1.710413% elapsed and 1.697691% elapsed including the boundaries.
All 24 scored temperature samples were 77 °C. Clock readings
ranged from 750 to 1,185 MHz. The GPU savings were 1.900433%
and 1.519535% in the two halves. Every omission retained at
least 1.644506% GPU and 1.644435% host savings. The 0.700500%
GPU result for N in the second comparison does not meet the
requirement to pass both runs.

Together K and B took 66,430.985841 and 65,679.455566 GPU ms
over 19,008 scored steps per method. The pooled savings were
1.131295% on the GPU and 1.120122% elapsed including boundaries.
Each of the six matched intervals had both relative orders
across runs. Their geometric mean GPU time ratios saved 0.994749%
to 1.624220%. The different clocks and observed effect sizes
motivate using the weakest predefined group at either clock.

The [field check](gfn_family_column_middle_fields.py) isolated
both changes to the trial inputs, the order and the warmup seed.
It reproduced the K, N and B virtual instruction bodies exactly
at d = 484, at two [d = 512 controls](gfn_family_column_coverage.md#two-physical-controls-near-the-d--512-transition)
and with all field primes unavailable as compile-time constants.
Changing the modulus slot in N and B broke exactly those two
digests. The two native T4 runs agreed on all seven timed or
reference code hashes, both dispatch tables and all 36 saved
states against the original canonical digests. The full
linked column images agreed after the path adjustment. This
supports reuse of the middle routine across field banks.
The controls supply no additional hardware timings.

### Independent subtraction and sensitivity

Apply the maximum ratio 5902312256/5929925049 to the prior
5.293755794779 ms mixed price. The result, 5.269105334318 ms,
exceeds either observed peak. Setup is 204.122262 ms and the
prior fees of 8.930090, 11.726976 and 34.324597 ms cover all
publication, restore and redraw observations respectively.

The [14-depth replay](gfn_family_column_forty_cutoffs.py) recovered
all 3,603,715 public cells. The repeated cost exceeds the distinct
ceiling by at least 19.263740 T4-years across the 14 plans. At
82.6875 bits the new cost is the lower endpoint of the forward
bound. An independent subtraction prices
(298 × 900,000 + 299 × 682,313) × 1,047,024 = 494,416,864,667,088
eligible mixed steps. Subtract their saving and add
3.068091 × (1,582,313 + 1.05 × 3,152,037) milliseconds for
setup. With 31,557,600,000 ms per T4-year the additional setup
costs 0.000475605 years and the result agrees to 12 places.
The 82.625-bit alternative costs 93,538.274901 T4-years, 0.743793
more. With these fees a further 1.188768% saving on the new
mixed price would bring those depths to a tie.

| Relative yield | Old T4-years | New T4-years | Minimum saving |
| --- | ---: | ---: | ---: |
| 1 | 93,923.732479 | 93,537.531109 | 386.201370 |
| .99 | 94,854.922639 | 94,463.526525–94,465.383907 | 389.538731 |
| .95 | 98,775.171389 | 98,366.436865–98,369.229972 | 405.941416 |

The stressed costs are outward bounds for their existing quotas
and depths. Transferring the weakest **absolute** group saving,
17.432319 µs per eligible step, saves 272.71–273.12 T4-years
at nominal yield using the same price bounds. The weakest single
observation, 8.090961 µs, still saves 126.57–126.77. At half the
chosen proportional saving the nominal decrease is 192.82–193.11.
With no per-step gain, setup alone raises the bill.

### Reproduction

Reverse attempt `7d96d05952734a24b3580122d42ff0ba`,
report `fb6ae22852674c0a9fb197dfd308702b744bbcc05aa7216ea7fd22ac65eaf906`.
Build 22.930 s, trial 334.080 s, 372.444 s to receipt and
584.237 s to reconciled release. The meter continued reporting
one assignment after deletion. Both supervisors exhausted the
first release polling window. Reconciliation used the same
archive, report digest and run lock each time. Both trials ended with an idle meter. The second trial
had 100 checks, 0.214220 estimated and zero billed compute
units. A fresh meter check found zero assignments and zero rate.
No search candidates were tested on Colab.

Run with the [single-thread environment](gfn_discovery_prefix42.md#reproduction)
and google-colab-cli 0.8.1. The field check took 6.14 user seconds,
6.58 s elapsed and 176,422,912 peak bytes. Full offline verification
and repricing took 9.88 user seconds, 10.82 s elapsed and
374,046,720 peak bytes on the M4.

~~~sh
python -B gfn_family_column_middle_fields.py
python -B gfn_family_column_middle_t4.py --verify d57db366ab12432d821840880b0121a7
python -B gfn_family_column_middle_confirm.py --verify 7d96d05952734a24b3580122d42ff0ba --reprice
~~~
