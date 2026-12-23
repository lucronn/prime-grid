# One staged field per block in a 130-epoch square

## Protocol · December 22, 2026

The existing [142-epoch assignment](gfn_family_column_slots.md)
requires up to two fields per block, 78 in all. The earlier
[130-epoch split](gfn_discovery_split.md) used global roots and
missed the timing threshold. Test a different field assignment
with one fixed staged field on each of 40 blocks. Start with the
deployed signed S code and its fixed external and scratch layout.
Change ownership of 8-column packets, preserving the step and
the carry function on every tile. A saving of 1% in sustained
mixed arithmetic with all other charges fixed would be worth
roughly 828–830 T4-years at the current nominal odds.

1. Derive minimum field ownership, check all 128 tiles and every
   eight-column packet and carry, including the wrap. Price
   maximum live storage. Test changes that swap a field, break a
   deadline or use the wrong eight columns. Confirm an independent
   construction against the previous split at packet level.
2. Use a 32 KiB scratch array for the lower 512 threads. The
   upper role needs either a 16 KiB narrow array or 12,736 bytes
   of carry storage. Require one staged root bank shared by both
   roles, disjoint barrier memberships, perfect word coverage,
   unchanged partner masks and conflict-free data and root reads.
   Check a broken map, a missing owner and a changed partner.
3. Compare ideal steady costs against the actual S dispatch using
   both aggregate work and 40 times the maximum block per epoch.
   Include idle lanes, the shortened grid loop, the middle and
   the standalone end. Count typed preload sectors. Estimate how
   much added work can erase the apparent saving. Require lower
   peak and aggregate visits before a native build. For any later
   timing trial require no spills, exact signed arithmetic, verified
   addresses, launch limits and independent native comparisons.
   Do not credit time savings from modeled or compiled counts.

## Assignment and transpose

Number individual 8-column packets within a field from 0 to 3.
Each half spans two consecutive packets. In a steady epoch every
block performs one wide job. Blocks 0–7 additionally invert one
packet, while 8–39 carry their assigned groups of sixteen rows.

| Block b | Field f | Wide half | Main role | Additional column |
| --- | --- | --- | --- | --- |
| 0–3 | b | 0 | inverse | inverse packet 2 |
| 4–7 | b−4 | 0 | forward | inverse packet 3 |
| 8–11 | b−8 | 1 | forward | — |
| 12–39 | 1 + floor(b/4) | b mod 2 | inverse if bit 1 is clear, forward otherwise | — |

Thus fields 0–3 use three blocks and the other seven use four.
For each small field the three blocks supply 3 + 3 + 2 packets
per steady epoch. All four inverse packets and all four forward
packets have a unique owner. Since each block needs its own field
and cannot share another block's shared memory, **40 staged banks
are minimal** in this fixed assignment model. This construction
uses all 40. The two-field bound for the old schedule applies to
142 epochs with 16-column tasks only. The 130-epoch construction
needs two different barrier IDs for the wide and narrow groups.
All upper groups in blocks 0–7 only read the common root bank.

At epoch e = 0 through 126 invert tile e on inverse owners.
All forward owners invert their own half of tile 127 at epoch
zero, wait at epoch 1 and forward tile e−2 at epochs 2 through
129. Carry tile e−1 at epochs 1 through 128. The [enumeration](gfn_family_column_forty.py)
checks 15,360 events against the earlier split by tile and packet.
It covers every row, including both wrap inputs, and finds a
peak of 88 live half-fields and a cumulative 11,242. It detects
eight changed narrow packets, eight wrong fields, eight deletions
and 32 early carry changes.

For physical narrow lane p in [0,256), use the [existing lane
permutation](gfn_discovery_split_lanes.py) u = p XOR (53 × (p AND 8)).
It preserves the XOR-16 partner and enumerates the wide lanes
with column c < 8. Let r be the logical transpose word index and
s = r XOR (r >> 4) XOR ((r >> 8) AND 16) be its shared address.
The XOR of bits 3, 7 and 11 of s equals bit 3 of r, which is
zero on this subset. Drop bit 11 and move bit 12 to that
position. The original bit 11 is recoverable. The low five
bits are untouched, so bank numbers are preserved. On both
strides, bit 12 is lane bit 8 and the digit displacement has
a zero there. The high bit can therefore be set once at the
base. The displacement only needs its low eleven bits.

The upper array fits 4,096 words and may share its region with
12,736 bytes of carry storage because the block role is fixed.
The lower array takes 32,768 bytes and one compact bank 4,368
bytes. Total used per block is 53,520 bytes. Verification matched
all 12,288 transfers, at both strides and in both directions, and
1,536 complete bank groups. Keeping the low twelve bits alone
collides on half the upper words. Typed single loads request 36
sectors and twin loads request 119. The preload drops from
12,090 to 6,200 sector requests per boundary before cache effects.

## Cost test before compilation

Keep the original S cost of every active and idle warp. Charge
an inverse warp for each active narrow warp and a carry-idle warp
for each inactive upper warp. Retain the original grid cost at
one successful poll, shorten the loop, and price one bank with
the old preload path. Both totals include the d = 484 standalone
ends and middle. The peak charges 40 times the largest block
per epoch on each individual axis.

| Metric | Whole 1,584-step sum saving | Whole peak saving |
| --- | ---: | ---: |
| Instruction visits | .390598% | 3.355930% |
| Encoded spacing | .835664% | 3.367947% |
| Wait sites | .759817% | −1.038440% |

Only 3.46 extra visits per warp per epoch would erase the sum
gain. Both visit counts justify a native resource screen. Try
fixed closed-form block and tile addresses with separate inverse
bodies. Check at d = 484 first, rejecting any spills, stack or
register overrun. If that passes, compare aggregate and peak
visits, spacing and waits, including any new branch cost. Require
savings in visits and spacing on both measures, plus no increase
in peak waits, before investing in full signed device validation.

## First native test and paired follow-up

At d = 484 the fixed S layout uses 64 registers and no spills.
An independent native instruction trace agrees that the ordinary
narrow pass jumps from instruction 1,058 to 1,365, skipping 306
fallback sites. Even so, the aggregate visits rise .106343%
and the encoded spacing rises .580074%. Reject the fixed S build
despite reductions in the three peak metrics. With wait sites
already down 5.01% at peak, a second bank on four blocks to
rebalance peak waits cannot address the aggregate deficit.

The [previous paired BP layout](gfn_family_column_base.md) reduced
the visits of a wide pair by 82, but did not pass the timing test
alone. Applying it just to the 5,124 wide jobs per square gives
a possible ~3.36 million fewer visits per square before
accounting for changes in code generation. There are enough of
these visits to cover the 156,754 excess per square. Test this
combination with the original 64-bit pointer expression and
with a single word offset before pointer addition. All offsets
are below 128 × 11 × 16,384. Retain the verified narrow layout.
Keep the same S comparison, resource and cost gates. Select the
smallest aggregate spacing among survivors, breaking any tie
by peak spacing. Before GPU use require separate signed replay,
native address verification, endpoint controls and independent
review. Compile for a known composite only.

## Results of the linked T4 builds

The [generator](gfn_family_column_forty_native.py) preserves the
reference K and the two constant dispatch tables. The [audit](gfn_family_column_forty_audit.py)
matches each native listing against the other disassembler,
the linked text image, its constants and the control fields.
It follows converged paths including the odd seed sites. Two
independent reconstructions agree at both multipliers, counting
one successful grid poll. The last instruction of the loop runs
129 times. Each additional polling iteration takes 12 visits,
50 encoded spacing units and one wait site. Each count below
includes 1,583 cooperative boundaries, 1,584 middle passes and
the ordinary standalone ends at the d = 484 control prices.

| Ordinary total | Visits | Encoded spacing | Wait sites |
| --- | ---: | ---: | ---: |
| S, 142 rounds | 233,341,003,838 | 494,997,912,210 | 13,646,252,715 |
| Fixed, 130 | 233,589,145,420 | 497,869,268,420 | 12,525,495,047 |
| Paired, 130 | 228,323,656,844 | 493,430,536,420 | 11,824,821,255 |
| Offset, 130 | 227,895,714,956 | 489,394,772,900 | 12,066,349,063 |

| Peak total | Visits | Encoded spacing | Wait sites |
| --- | ---: | ---: | ---: |
| S, 142 rounds | 247,917,308,996 | 522,479,004,332 | 14,231,817,079 |
| Fixed, 130 | 240,678,946,516 | 511,900,828,452 | 13,518,707,239 |
| Paired, 130 | 234,780,561,876 | 508,192,555,972 | 12,855,113,639 |
| Offset, 130 | 234,383,925,396 | 499,064,851,332 | 12,990,871,719 |

Select offset under the declared rule. It saves 2.333619%,
1.131952% and 11.577564% on the three aggregate counts. The
corresponding peak savings are 5.458830%, 4.481358% and
8.719515%. Paired uses 62 registers and offset uses 64.
Each fits one 1,024-thread block with a 65,536-byte reservation.
Both are free of stack, spill and local storage in the compiled
kernels. The two d = 512 boundary cases on either side of the
317th span reproduce every offset role count, including the
two waits per final loop branch sequence. K matches its own
control at each endpoint. Native address tracing verifies 196,608
physical scratch starts across three plans and both multipliers.

The [host replay](gfn_family_column_forty_host.py) uses the
[generated lane decisions](gfn_family_column_forty_host.cpp)
at d = 484, copies all 40 compact banks and executes the paired
wide and compressed narrow phases under UBSan. The two
multipliers matched 46,137,344 signed words each, including
8,323,072 narrow words in total, against the direct column
control. All 96 signed root mutations were detected. Synthetic
segments start with cleared predecessor state. Cross-tile
carry propagation, hardware synchronization and execution time
need a separate device test.

**Memory cost.** An aligned 128-byte line holds a row of 32
words. Each eight-column packet has at most eight words on
any one line. A warp requesting 32 distinct words therefore
needs at least four such lines per instruction on that packet.
The chosen mapping attains four, versus two on the wide role.
Both request four 32-byte sectors per instruction. The extra
1,016 × 8 × 32 × 2 = 520,192 line touches per square bring the
two column passes to 6,287,360 (+9.019886%) with 11,534,336
sector touches. Independent counting agrees. Cache merging,
actual poll counts and sustained operation still matter.
Retain the current estimate until a matched timing supports a
change.

## Reproduction

Use the [pinned environment](gfn_discovery_survival.md#reproduction-and-resources),
the [control and endpoint builds](gfn_family_column_base.md#reproduction)
and the same CUDA guest and compiler. The host commands are

~~~sh
python -B gfn_family_column_forty_native.py stage forty
python -B gfn_family_column_forty_native.py stage forty2 --mode paired
python -B gfn_family_column_forty_native.py stage forty2 --mode offset
python -B gfn_family_column_forty_native.py stage forty3 --mode offset --case below
python -B gfn_family_column_forty_native.py stage forty3 --mode offset --case above
python -B gfn_family_column_forty_host.py
~~~

Transfer the three directories and the build helpers from the
control protocol. In the guest run the following with Python 3.

~~~python
from pathlib import Path
from gfn_family_column_pairs import build
toolkit = Path("/var/tmp/gfn-cuda")
build(Path("forty"), toolkit, cases=("484",), modes=("fixed",))
build(Path("forty2"), toolkit, cases=("484",), modes=("paired","offset"))
build(Path("forty3"), toolkit, cases=("below","above"), modes=("offset",))
~~~

Copy the outputs back with the suffix -native. In the host
environment run the audit on the five paths in this order.

~~~sh
python -B gfn_family_column_forty_audit.py trial-native/484_S forty-native forty2-native forty3-native endpoints-native
~~~

The original artifacts are under /tmp/gfn-column-base.5o9y6dx4.
The final audit used 3.07 user seconds and 129,761,280 bytes
peak RSS. Host replay took 4.55 user seconds and 197,427,200
bytes peak RSS. The one-core build guest has been removed.
No GPU allocation for this experiment.

## Preregistered device test · December 22, 2026

Use the already selected offset schedule in the third slot of
the [three-way comparison](gfn_family_column_pairs_t4.py). Keep
the d = 484 composite, 28-step start, six orders, rotating
allocations, warm cycle and two scored cycles. Fresh data seed
20261222971. K denotes global roots, D the current 142-round
staged method, S the proposed offset schedule. Check linked
code against the independent native builds before Colab use,
including constant tables, zero spill and kernel occupancy
requirements. Retain the supervised 115-second free T4 window,
zero balance and prompt release. Require matching sources,
full state comparisons including parity, four oracle checks,
both wrap witnesses and seven damaged inputs.

Apply the same thresholds as in the preceding trial. On **each**
of the GPU and host clocks, **both** mixed and plain phases
must save at least 15 µs per step against D and win at least
nine of the twelve pairs. Require positive mean savings on both
six-pair cycles and on both relative orders. Require a positive
mixed advantage over K on each clock. Check the raw measurements
independently with integer sums and reciprocal orders. A pass
earns a longer independent test with recovery. A short test
alone earns no change to the search budget.

## Short T4 result · December 22, 2026

The [driver](gfn_family_column_forty_t4.py) reproduced the six
expected kernel images and their constants. The 36 state
comparisons, four oracle checks, two wrap cases with parity
and seven rejection tests passed on the known d = 484 composite.

| Phase and clock | K µs/step | D µs/step | S µs/step | S saving vs D | S wins vs D |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed GPU | 3267.031 | 3149.540 | 3032.011 | 3.731628% | 10/12 |
| Plain GPU | 3242.480 | 3140.159 | 3028.005 | 3.571603% | 10/12 |
| Mixed host | 3267.992 | 3150.408 | 3032.929 | 3.728991% | 10/12 |
| Plain host | 3243.540 | 3141.105 | 3029.038 | 3.567747% | 10/12 |

The [independent recount](gfn_family_column_recount.py) found
positive savings in each of six reciprocal order pairs in both
phases on both clocks. Mixed GPU savings averaged 69.647 µs
with D first and 165.411 µs with S first. Plain savings were
64.241 and 160.067 µs respectively. S won every comparison
against K in both phases. Both cycles passed separately.

One supervised free T4 grant lasted 45.597778 seconds. Build
and trial took 14.236 and 18.463 seconds. Ten meter checks
recorded zero billed units, with 0.016719 equivalent units
by elapsed time. Release and idle status were verified.
Sensor samples ranged from 735 to 1275 MHz and 53 to 59 °C.
The short test passed the preregistered threshold. A sustained
comparison with checkpoints, restarts and reversed order must
establish the rates for repricing.

Reproduce locally with the archived report and the pinned Python
environment. The verifier reads the existing receipt.

~~~sh
attempt=3b87a138f7e948c38ec72f8ba65c2cf4
archive=~/Library/Application\ Support/eff-prime-search/short-transform-332268407/race/cuda-gfn-family-column-forty
python -B gfn_family_column_forty_t4.py --verify "$attempt"
python -B gfn_family_column_recount.py "$archive/$attempt/report.json"
~~~

SHA-256 digests

- Report `8fd12476b9585bd8d5f5b624ef5d55b4ac51e33280ecfc10196f1a5cb8c09c18`
- Sources `ab46094c347f7e3d06156ac7f52b15283e5ce8f284cf2c17043f5bc590bfcd71`
- T4 image `021fb1504e72e5cd29da8c6181b7113e12d93fcbf1c996a79a6348ccff804cfc`

## Sustained mixed trial protocol · December 22, 2026

The [comparison](gfn_family_column_forty_connected.py) uses the
known d = 484 composite. K here is the old 142-round staged
kernel and R is the 130-round offset version. Both use the same
roots and boundary arithmetic. Use the verified [confirmation
protocol](gfn_family_column_confirm.py) with a free T4, 510 s
work limit, existing watchdog and zero balance throughout.
First seed 20261222991 and second seed 20261222993. Warm up KR,
RK. Score KR, RK, RK, KR, KR, RK. If the first passes arithmetic,
timing, inclusive and price checks, use a separate grant with
every order reversed. Reject changes in instruction bytes or
constants. Require 60 and 64 registers respectively, no stack
or spills, 65,536 dynamic bytes, one 1,024-thread block per SM.

Recompute the independent 12-field arithmetic from 3 through
step 3,196. Check both warm states and the live and cold states
from each draw in each interval, 18 in all, against the original
full reference verified through 6,364. Require exact canonical
half digests at steps 28, 1,612, 3,196, 4,780 and 6,364 and
the three internal cold restarts. The [reference receipt](gfn_family_column_review.py)
is ce09f2d6eb1cab254d01dc3eef394052c0cd4d1ac605495a80c77613f201aee6.
Check 23,068,672 words and 2,097,152 parity bytes per endpoint.

Use the same timing gates for both runs. For each clock require
5/6 or more wins, at least 0.5% pooled savings over 9,504 mixed
steps per arm, at most 2% drift per arm, positive savings in each
half, order, paired group and single-omission comparison. Require
every scored temperature at least 74 °C and lower inclusive host
time after redraw, export and restoration. Independently recount
every result with integer nanoseconds and exact fractions.

Use the [price bounds](gfn_family_column_forty_price.py) at the
existing 82.6875-bit cutoff. Apply the least favorable ratio on
either clock to the deployed staged rate in eligible mixed spans
only. Floor it at the slowest measured absolute challenger rate.
Charge componentwise peak costs including existing reserves for
setup, publication, restoration and redraw. Require a reduction
relative to historical and equally charged controls for each of
the 1, .99 and .95 relative yields. Require both grants and
independent price verification before updating the projection.
Report sensitivity to an additive transfer of per-step savings.

The one-core offline build in /var/tmp/long/484_offset with
NVCC 13.0.88 and g++-13 produced a 265,184-byte module. Both
disassemblers and all four kernel digests matched the short
test. Require the entire image to match d64fdc3952c01f4d0a882ba53edd6471ea29d3ba213866996c8b98dd31c45f87
after verifying the path CRC32 and replacing its eight
unallocated string bytes with ASCII zero as in the previous
[image audit](gfn_family_column_review.py). Independent Clang
compilation found 2,606 PTX instructions per warm parity kernel
on both the archived and revised builds, with identical body
digests. The timed routines have 2,590 and 3,396 respectively.

## Sustained result · December 22, 2026

**Retire the 130-round replacement.** The four linked code sections
matched the short test, including both scalar values. The module
matched the offline image at every byte after the verified path
tag. The verifier rejected eight damaged modules. A synthetic
trial at the exact 0.5% threshold passed while 28 controls failed,
including mutations at all 18 saved states and a charge reversing
inclusive savings. The [endpoint check](gfn_family_column_extrema.py)
at two d = 512 composites on opposite sides of the 317th span
found the same differences on both scalars as the d = 484 trial.
The two new PTX sizes were 3,400 and 3,399. The one-core build
guest was stopped and deleted.

All 18 states in the live trial matched the archived reference,
including both halves of each recovered image after canonical
reconstruction. The two clocks agreed on every scored loss and
both warm pairs also favored the deployed schedule. Scored
sensor readings were 630–1,140 MHz at 76–78 °C. The shorter
experiment used another allocation and lower temperatures.
The experiments changed multiple conditions, so these readings
do not identify the cause of the reversal.

| Over 9,504 mixed steps per arm | 142-round ms | 130-round ms | Increase |
| --- | ---: | ---: | ---: |
| GPU | 33,948.066406 | 34,324.702148 | 1.109447% |
| Host | 33,947.544915 | 34,324.176995 | 1.109453% |
| Host with redraw and recovery | 34,158.668592 | 34,544.460634 | 1.129412% |

| Scored pair | First method | GPU penalty in µs per step |
| ---: | --- | ---: |
| 1 | 142 | 52.706 |
| 2 | 130 | 51.774 |
| 3 | 130 | 39.286 |
| 4 | 142 | 33.091 |
| 5 | 142 | 35.805 |
| 6 | 130 | 25.114 |

Each reversed pair of visits to the same interval favored the
142-round method, with GPU penalties of 1.452558%, 1.014963%
and .857033%. Omitting any one scored visit pair leaves a GPU
penalty between 1.038253% and 1.189736%. Maximum drift was
1.388582%. The [independent integer audit](gfn_family_column_connected_recount.py)
agreed with the decimal audit on every gate, timing ratio and fee.

Using the weakest group across clocks gives ratio 3852913311/3797746457
and a hypothetical mixed price of 5.370653991209 ms versus
5.293755794779. All four historical fee floors dominate. The
nominal fixed-depth counterfactual lies in [95,148.444488,
95,195.394713] T4-years from the [interval model](gfn_family_column_forty_price.py).
Applying the weakest absolute group difference of 52.241339 µs
instead gives [94,752.590126, 94,787.645301]. Both higher-cost
checks fail. Keep the earlier projected **93,923.732479 T4-years**
and stop after one grant. The plain phase has only the earlier
short timing. The next experiment should address a separate
cost such as the middle transform using the retained 142-round
schedule.

One free T4 assignment. Compilation took 22.363 s and the
trial 303.248 s. Receipt at 337.872 s. Colab removed the
endpoint while the account meter still reported one assignment.
After the supervisor's first release loop expired, the same
record was reconciled under its run lock. Verified idle at
468.173402 s, 85 checks, .171664 elapsed CU equivalent, zero
billed units. A fresh meter also read zero. The initial host
controller used 34.00 user and 7.05 system seconds, with
211,959,808 bytes peak RSS.

- Receipt `6089cc43ed395c749685e862853a2ba1afef5e1afa11b7a4168a3bfa3edd4f5e`
- Source manifest `11908f8f68709cf73e63d690f051d69652ce64687124e1fb09e60560a45354fa`
- Device image `148165c67f412aedf28db1e69fdf4614fa55fd67087d0b6076ab0620ec8b8616`

Use the pinned single-thread environment. The offline build
artifacts are in /tmp/gfn-forty.w8I1vfQm/long-native/484_offset.
The verifier returns the arithmetic and timing results of the
existing grant.

~~~sh
attempt=dd2a3f0af0a34bf4a5dd7d40bcb65870
archive=~/Library/Application\ Support/eff-prime-search/short-transform-332268407/race/cuda-gfn-family-column-forty-connected
python -B gfn_family_column_forty_connected.py --verify "$attempt"
python -B gfn_family_column_connected_recount.py "$archive/$attempt/report.json"
python -B gfn_family_column_extrema.py --offset --boundary
~~~
