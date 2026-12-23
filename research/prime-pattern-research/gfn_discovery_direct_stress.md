# Timing thresholds for the retimed seven-word square

## Decision at matched odds

For the [shift-corrected kernel](gfn_discovery_direct_kernel.md)
with the full late screening fee and zero middle credit,
the price model needs **209.664702 µs** of improvement per
internal call at nominal density and **209.151021 µs** at
.99 density. Include the 16 extra standalone inverse sites
and credit zero savings for the shorter standalone carry.
The modeled cut is 331.257625 µs. Test the same grids, sieve,
fourth-moment quotas, retries, setup, proof, independent replay
and audit as in the [matched price calculation](gfn_discovery_direct_price.md).
Reject this price if either campaign exceeds its respective
112,524.879600 or 113,642.206628 T4-year target. For measured
phase rates, include complete slices and charge incremental
bridge, generation and verification costs only once.

## What the two T4 receipts measure

The [replay](gfn_discovery_direct_stress.py) verifies the two
archived report hashes, reads the 288 scored slices and
rebuilds the [sustained comparison](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds).
The two prior shapes used separate allocations and different
moduli. Both used the original three-slot ring V. The transfer
to the five-factor grid is an assumption.

| Shape | Mixed ms/step | Plain ms/step | Pooled µs/step |
| --- | ---: | ---: | ---: |
| Shift four | 5.865718387 | 5.837451988 | 5851.802621 |
| Shift one | 5.002835603 | 4.996186801 | 4999.562347 |

For each slice use the faster of the two paired timings.
Compute three-round half means and the separate maxima of
round means for V and paired. Per phase, maximize both the
absolute V value and the V-to-paired ratio times the prior
paired price. Those price floors exceed all observed paired
half means and peaks. The resulting 16 alternatives per phase
give **6.480088699308 / 6.519932731608 ms**. Both bind on
shift one in rounds 17–19, mixed on the peak and plain on
the mean. The pooled shift-one timing supplied the 4,999.562
µs normalization for the instruction model. A shift in the
candidate's last inverse sum is a separate arithmetic choice.

Injecting the same absolute improvement into each observed
slice before taking the timing maxima would require only
161.786676 / 161.390877 µs per internal call, including the
32.956050 µs endpoint adjustment once per slice. The active
price choices at zero and 331.257625 µs agree, so the same
affine lines maximize throughout. This injection would price
the trial at 108,903.117 / 109,975.311 T4-years. The higher
hurdle above applies the change directly to the charged
rates and gives **110,522.648 / 111,611.204 T4-years**.
These are projections at the same conditional scores,
.5000883668069 / .5000887236915. The 1.779368% / 1.787190%
reductions (1.018116× / 1.018197×) have no elapsed credit.

## Native error budget

The modeled peak load falls from 225,546.375 to 189,218
units. The gross equivalent is 463.023457 µs. Deduct
115.020900 µs for the worst indexed traffic sensitivity
and 12 extra grid waits at 1.395411 µs each. The remaining
allowances are **121.592923 / 122.106604 µs** per internal
call. At nominal density a joint test in microseconds is

~~~text
2411.678817 r + 141 d + 12 b + t
    + (0.515626770 e + 22.185008959 a + z) / 16.466677045 < 121.592923
~~~

Here r is a fractional excess on the trial's peak work alone,
d an extra delay per new grid wait relative to the old grid,
b a shared increase over the empty-wait price, t any other
net internal delay, e extra µs per short slice above the
charged endpoint, a equal extra ms per checked export and
redraw and z other campaign charges in T4-years. For .99
density replace the three exposure coefficients by .520835796,
22.409129110 and 16.633028751, and the right side by 122.106604.
Use disjoint costs. A measured whole-slice delta already
includes the exits, synchronization, instruction issue and
memory traffic inside its timers.

* At nominal density at least 73.739360% of the gross peak
  saving must survive. A trial-only increase of **5.041837%**
  in peak work would erase the projected gain. The same
  breakpoint is 74.531748 extra equivalent sites if charged
  on each of 127 regular carries and the bootstrap. For an
  increase x on the inverse alone the peak grows by
  `14x + 126 max(0,x−2)`, since the forward path initially
  costs two more. The limit is **69.943313** sites per
  inverse. This counts the change in the slowest role.
* In a [separate sm_75 comparison](gfn_carry_mid_cost.md)
  encoded distance per warp visit increased by 8.000134%
  even as total visits fell. Adjacent high multiplies and
  scheduling changed the distances. Applying that percentage
  to the trial peak alone gives 113,699.688 / 114,820.340
  years. This deliberately adverse transfer has no calibrated
  probability. Other warps can hide encoded spacing. In the
  [earlier 40×1,024 retiming](gfn_ring_stream_t4.md#measured-t4-result)
  an expected gain of 164–239 µs became a 162.015 µs loss.
  That run exceeded its drift limit.
* The reference used 129 waits on 76 blocks of 512 threads.
  The trial uses 141 waits on 40 blocks of 1,024. Only the
  difference of twelve multiplies a common price. At equal
  other costs, an extra **.862361 µs** on every trial wait
  eliminates the nominal advantage. The earlier [row](gfn_ring_rows.md#result)
  and [split](gfn_ring_split.md#pilot-result) probes of the
  original empty grid reported 1.395411 and 2.055690 µs
  on different allocations. Their .660279 µs gap costs
  7.923348 µs if common, 93.099339 µs if trial-specific.
  The second is a stress for the unmeasured difference.

## Standalone exits

Keep the [two-halo exit](gfn_discovery_direct_exit.md) distinct
from a protected export. The timed rate includes one standalone
exit per 33 mixed or 32 plain steps. With zero other excess,
the model permits 3.883102 / 3.899507 ms extra per exit.
Under the trial-specific wait stress it permits only
**.909950 / .926355 ms**. A further 1 ms per exit would
give **112,571.312 / 113,680.564 T4-years**, missing by
46.432 / 38.357 years. The endpoint allowance covers
18.599514 µs for nine column and eight carry address sites,
plus 14.356536 µs for the 16 extra inverse sites.
Measure the scaled exit against the full reference and
replace that allowance when measured costs are available.

The main comparison uses fractional slice counts. If each
[protected interval](gfn_ring_materialization.md#protected-exits)
forces a slice end, the first 298 complete mixed spans
add less than one rounding exit each because 1,584 is
divisible by 33. Bound the other 20 spans by 683 extra
cuts each and allow one additional phase split per job.
A full retry allows 683, including a possible phase split
in a mixed span with at most 662 segments. The old timings
imply .318718 to .726224 ms per lost reuse under a simple
additive model. Stress every excess cut with 1 ms of
lost V reuse, one lost trial boundary saving and a new
address debit. The exit limits under the trial-specific
wait stress then fall to .906655 / .923035 ms.

## Next check and reproduction

On the native build check the 65,536-byte dynamic shared
allocation, residency of all 40 blocks, register count,
stack and spill traffic for both multipliers. Compare
native peak paths for both V and trial including the
last sum, seed, predicates, carried 64-bit operations and
barrier handling. A matched timing must include the entry,
middle, internal calls and scaled standalone exit. A uniform
full-phase reduction of 3.120635% / 3.112951% reaches the
two budgets before new external costs. If the phase rates
cross, charge the higher one on retries. Preserve matched
ordering, drift and correctness controls on independent
inputs. The current evidence supports 0% elapsed credit, 1×.

Use the two local [sustained report archives](gfn_ring_materialization.py).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_stress.py
~~~

The final low-priority M4 replay used .98 CPU / 1.15 elapsed
seconds, peak 81,264,640 bytes. Including the receipt
inspection and three earlier replays gives 4.18 CPU / 4.61
elapsed seconds at the same peak. No device, cloud,
training, prime labels or target powers.
