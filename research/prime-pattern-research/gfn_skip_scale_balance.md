# Isolate the slow forwards in eight blocks

The [full-column layout](gfn_skip_scale_native.md#why-the-columns-dominate)
assigns 44 column blocks and 32 carry blocks to 40 T4 multiprocessors.
The [earlier spatial split](gfn_ring_split.md) divides the final field
in both directions. On the new scaled loop that puts all twelve long
forward paths beside carry work. Instead **split only the forward
direction of fields 4 and 5**. The [source generator](gfn_skip_scale_packed.py)
applies the same mapping to the scaled square and its unscaled control.

The [schedule check](gfn_skip_scale_balance.py) gives 3.75–3.82% less
modeled peak work on scaled versus unscaled with this mapping. On
scaled arithmetic alone this mapping reduces the earlier split
geometry's peak cost by 1.23%. This sensitivity uses compiled **512-thread**
path lengths from before the rearrangement. The new 1,024-thread
kernel has different address, control, barrier and register costs.
The estimate gives no elapsed credit.

## Launch and dataflow

Use a cooperative launch with 40 blocks of 1,024 threads and 65,536
dynamic shared bytes per block. Opt in to the shared size and check
the actual limit and occupancy. Require one resident block per SM,
64 registers per thread or fewer, and no spills. Within a block the
lower 512 threads have one 32 KiB region. The upper 512 have a
separate region, including on the blocks using only 256 of these
lanes for arithmetic. Every lane reaches each of 129 grid barriers.

| Blocks | Lower 512 | Upper work |
| --- | --- | --- |
| 0–21 | Inverse, all 11 fields | 512 lanes, 16 carry rows per block |
| 22–31 | Forward, fields 6–10 | 512 lanes, 16 carry rows per block |
| 32–39 | Forward, fields 0–3 | 256 lanes, forward fields 4–5 |

All field and block indices are zero-based. A lower column spans
16 adjacent offsets. The upper forward on block \(b\ge32\) takes
field \(4+\lfloor(b-32)/4\rfloor\) and eight offsets starting at
\(8(b\bmod4)\). Counted barriers 1, 2 and 3 have 512, 512 and 256
participants respectively for lower columns, upper initialization
and upper columns. The standard grid barrier separates epochs.

In epoch zero every forward role inverts its own part of tile 127
in place. Regular inverse tasks in epochs 0–126 write slot \(t\bmod3\).
Carry consumes tile t in epoch \(t+1\), sourcing the final tile from
its held wide location. Forward consumes the slot in epoch \(t+2\).
The next write to that slot is in epoch \(t+3\) at earliest. The
check covers 90,112 directional tile, field and column assignments.
The two carry variants retain their own bootstrap and predecessor
representation. The upper halves use lane indices modulo 512.

Use the [old narrow-lane mapping](gfn_ring_split.cuh) with virtual
bit three zero and bit four preserved for the XOR-16 shuffle.
All starting offsets are multiples of eight, preserving the
scaled first-stage table index based on the low three lane bits.
For logical word r use the shared address
\[
 r\oplus(r\gg4)\oplus((r\gg8)\mathbin{\&}24).
\]
The extra bit 11 to bit 3 fold comes from register bit three at
stride 256 and lane bit seven at stride 16. The column transpose
requires the existing [wing correction](gfn_skip_wings_address.md).
The replay traced both directions and both strides against the
expected logical tag. Every tested global warp request used four
32-byte sectors at the prescribed pitches. All 1,024 full and 512
narrow shared requests used all 32 banks. Omitting the new bit
caused conflicts in 256 narrow requests. A full block also passes
with the added bit, allowing one formula for both sizes.

## Matched arithmetic model

Use the existing direct and helper path lengths, dispatch, bootstrap
and ordinary exits from the [native replay](gfn_skip_scale_sass.py).
For a steady epoch let I, S and T be the regular inverse and the
two forward costs including dispatch, and C the carry cost. Give
all 32 warps the original three common sites, including the eight
idle upper warps on a partial block. The largest SM sum in units
of 16 warps is
\[
 6+\max(I+C,T+C,1.5S).
\]
Use the actual held, idle and edge paths at the other five epochs.
Charge one extra common site on every warp in epoch zero and the
additional carry bootstrap only in epoch one. Multiply the sum
over epochs by \(40\cdot16\), then add the unchanged middle of
the corresponding arithmetic engine.

| Direct price | Unscaled ×1 | Unscaled ×3 | Scaled ×1 or ×3 |
| --- | ---: | ---: | ---: |
| I / S / T / C | 666 / 638 / 638 / 644 | 666 / 638 / 638 / 647 | 673 / 701 / 675 / 536 |
| Epoch 0 | 987.5 | 987.5 | 999.5 |
| Epoch 1 | 1,347.6875 | 1,350.875 | 1,233.6875 |
| Epochs 2–126 | 1,316 | 1,319 | 1,217 |
| Epochs 127–128 | 1,288 | 1,291 | 1,217 |
| Epoch 129 | 963 | 963 | 1,057.5 |
| Middle | 65,421,312 | 65,421,312 | 66,891,776 |
| Internal total | 174,460,792 | 174,706,672 | 167,915,576 |
| Former split geometry | 174,464,952 | 174,710,832 | 170,007,736 |

Price one ordinary exit at the last bit. Mixed shift one has 784
triples in 1,584 steps and ends in a triple. Shift four has 796 and
ends in a plain square. The plain case has 1,537 ordinary squares.
Only the multiplicities and final bit enter these totals.

| Interval | Unscaled | Scaled | Direct reduction | Both helpers | Scaled helpers only |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed one | 276,527,797,148 | 265,968,395,533 | 3.818568% | 3.660223% | −.557561% |
| Mixed four | 276,530,795,420 | 265,968,395,533 | 3.819611% | 3.660868% | −.556470% |
| Plain | 268,135,417,716 | 258,076,363,461 | 3.751483% | 3.617284% | −.627618% |

## Sharp steady floor under eight-column packing

Use the [four-scheduler relaxation](gfn_ring_split.md#limit-on-further-rearrangement-in-the-steady-workload-model).
Each eight-column packet uses two warp slots on each of four
schedulers. Allow arbitrary carry assignment, free routing and no
charge for inactive warps. Include three common sites per active
warp. There are 44 I, 24 S and 20 T packets and 512 carry warps.
There are only 64 spare slots. At least 24 SMs have a scheduler
using all eight slots, since leaving a slot free on every scheduler
of an SM costs four spare slots.

For scaled, the cheapest column costs 676 and C costs 539 with the
common sites. Below \(4(676)+4(539)=4860\), an SM with a full
scheduler can use at most one packet. Every other SM can use at most
three packets. This covers only \(24+16\cdot3=72<88\). For unscaled
a forward costs 641, a carry 647 or 650, and an inverse 669. Below
\(2(641)+6C\) each SM with a full scheduler must have at least two
forward packets. There are only 44 such packets and at least 48 would
be required.

The following witnesses attain the respective steady thresholds.
Each tuple lists I, S, T packets per SM and carry warps per scheduler.

- Scaled 4,860 uses \(22(2,0,0,4),8(0,3,0,1),2(0,0,3,1),6(0,0,2,3),2(0,0,1,6)\).
- Unscaled 5,164 / 5,182 uses \(14(3,0,0,1),1(2,0,0,3),1(0,2,0,3),11(0,2,0,4),7(0,0,2,4),6(0,0,1,6)\).

The proposed scaled steady price is 4,868 per scheduler. To bound the
control optimistically use its optimal steady floor on all 160
schedulers for 125 epochs and perfectly balanced work in every
transient. Charge the scaled bootstrap warp to all four schedulers
on its SM, since only one must actually run the whole bootstrap.
This conservative scheduler comparison gives the following margins.

| Interval | Unscaled lower bound | Scaled | Reduction | Extra uniform sites per scaled warp per epoch to equality |
| --- | ---: | ---: | ---: | ---: |
| Mixed one | 271,331,957,356 | 266,009,996,773 | 1.961421% | 20.2040 |
| Mixed four | 271,336,500,340 | 266,009,996,773 | 1.963062% | 20.2213 |
| Plain | 263,003,567,988 | 258,116,729,541 | 1.858088% | 19.1198 |

This bound holds within the prescribed packet and instruction model.
Different warp costs, helper routing, compiler changes and memory
latencies require fresh evidence.

## Reproduction

From the project root run the standard-library replay. The optional
compiled input uses the original four 512-thread builds and the
[matching environment](gfn_skip_scale_native.md#reproduction-and-resources).
For new 1,024-thread sources call `gfn_skip_scale_packed.sources(point)`
or use `scaled=False` for the corresponding unscaled engine.

~~~sh
rtk proxy nice -n 19 python3 -B gfn_skip_scale_balance.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --offline --no-project --python 3.12 --with gmpy2==2.3.2 --with python-flint==0.9.0 \
  --with numpy==2.5.5 --with google-colab-cli==0.8.1 \
  python -B -u gfn_skip_scale_balance.py --compiled /tmp/gfn-scaled.ZDVPN3Ot/native
~~~

The archived source and binary checks and arithmetic replay used
1.99 M4 CPU and 2.46 elapsed seconds, peak RSS 100,368,384 bytes.
The final scheduler adjustment and full-size skew check used .11
CPU and .13 elapsed seconds in the standalone replay. Generating all
four packed source sets and Clang virtual sm_75 checks on shift one
used 4.55 CPU and 5.50 elapsed seconds, peak RSS 207,831,040 bytes.
The two multiplier bodies had 3,531 / 3,529 virtual sites for scaled
and 3,933 / 3,932 for unscaled, including mutually exclusive paths.
Each had seven counted barrier sites, a grid stub, two warp syncs,
one indexed shuffle and 24 XOR shuffles. Native resource and device
measurements require separate runs.
