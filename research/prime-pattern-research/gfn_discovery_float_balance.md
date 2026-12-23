# Fixed versus independent row scheduling on the T4

## Predeclared test · December 22, 2026

The [serial mixed middle](gfn_discovery_float_middle.md) lost
even when only its integer path ran. In a new isolated trial,
test whether removing that loop and letting each completed row
release its resources can make the packed transform faster than
the eleven-field integer K. Use a synthetic sequence, the same
two independent integer square oracles and the same two clock
measurements. Keep the 43-bit outcomes and five-set tags 7–15
sealed. Allow one supervised free T4 assignment, with the
150-second work window, watchdog and release check of the
previous trial. Stop on a nonzero balance or busy account.

Freeze [15 files](gfn_discovery_float_balance_t4.py) with manifest
`0d8dfb0bf1bed438c7fac2f59589ac06e72d35c6185bbee453789e46a4c1ca16`.
The device schedule, input preparation, timed calls, K, S,
paired row functions and damage checks use the previous
source. Compare two [new kernels](gfn_discovery_float_balance.cuh).

* B uses the [single-row map](gfn_discovery_float_single.md)
  with 768 threads and 51,200 shared bytes in one block.
  F and I disable its integer or floating-point path respectively.
* T launches 3,072 blocks for each of two field classes. With
  x = 3r + j, job 0 owns FP row r and jobs 1 and 2 own integer
  row r of the two corresponding fields. Each 256-thread block
  uses 17,408 shared bytes and can retire independently. Three
  fit on an SM when each thread uses at most 80 registers.
  Dispatch can change the local mix and warp order.

Each layout covers exactly 2,048 FP and 4,096 integer rows.
The host enumeration checked all four modes, the unchanged
control and timing functions, and the complete source manifest.
Require agreement on all active writes, sentinel checks on
inactive regions, the three damage checks, both square oracles
and compiler and runtime occupancy. Each of the 84 samples
has 32 timed calls, checking the last output. Ignore two warmup
rounds. The two six-round blocks balance position and ordered
predecessors within each round.

Advance B or T only if it beats K and S on pooled GPU and
host time and wins all four comparisons together in at least
ten of twelve scored rounds. Report both blocks and the effect
of dropping any one scored round. Test whether fixed isolated
times can explain B, using (F+I−B)/min(F,I) for apparent overlap.
F and I apply only to B. Compare T to B directly. Estimate the
boundary saving needed if each pooled middle ratio transfers.
The [independent reader](gfn_discovery_float_balance_check.py)
passed seven synthetic screen tests and rejected 25 damaged
receipts before measurement. Only a replicated full trajectory
can change campaign pricing.

### Startup failure and recovery before any results

Attempt `7f4e306b86694086a12523ab587f20d6` timed out during
launch. The first poll found no driver log. The controller
released the T4 and a separate account check confirmed idle.
No report arrived. The budget recorded 0.016914 estimated CU
and zero billed. The [supervisor](prime_norm_window_wheel_quartict4.py)
now waits for the same driver on a missing log and ends the
assignment after three missing-log polls within the existing
deadline. Six local poll states and four launch-timeout sequences
passed, including successful recovery after two absent logs and
one launch with a meter check on every call.

Allow one recovery assignment under the same zero-balance
protocol. Retain all 15 payload files, both clocks, controls
and decision rules. The controller change is outside the device
source and timed code.

## Matched T4 result

Keep K. The independently scheduled T reduced GPU time by
26.160% against fixed B, winning all twelve paired rounds.
It took **32.949% longer than K**. Neither proposal beat K
in any scored round. T beat S in eight of twelve rounds,
saving 5.072% in aggregate. T and B differed in launch size,
dispatch, integer barriers and addressing, so this comparison
measures their combined effect.

| Middle schedule | GPU ms/call | Host ms/call | GPU change from K |
| --- | ---: | ---: | ---: |
| K, eleven integer | 1.029250 | 1.029662 | — |
| S, separate integer and FP pairs | 1.441487 | 1.441957 | +40.052% |
| B, fixed 2 to 1 | 1.853161 | 1.853655 | +80.050% |
| T, independent blocks | 1.368374 | 1.368774 | +32.949% |
| F, only B's FP side | 0.955858 | 0.956273 | −7.131% |
| I, only B's integer side | 1.077105 | 1.077554 | +4.650% |

Each mean uses 384 scored calls. T's GPU losses against K
were 34.437% and 31.505% by block. Omitting any round gave
31.302% to 34.974%. Its closest round lost 13.213%. The
corresponding host losses by block were 34.422% and 31.491%,
with single omissions giving 31.290% to 34.959%. B's GPU
losses by block were 82.661% and 77.517%, with single omissions
giving 78.473% to 81.995%. The host figures were 82.624% and
77.505%, with omissions giving 78.450% to 81.970%. SM readings
spanned 585–1,170 MHz and 46–50 °C including warmups.

B's apparent GPU overlap was 18.810%, with 18.702% and 18.920%
by block. At the observed isolated durations it needs 105.007%
to tie K and 61.879% to tie S. Perfect overlap would still take
4.650% longer than K. If the measured middle ratios transfer,
even the [optimistic boundary floor](gfn_discovery_float_front_floor.py)
gives complete-step penalties of at least 31.185% for B and
12.205% for T within this model. T would need to save 21.214%
to 22.239% of K's boundary time at the two product weights.

The [second reader](gfn_discovery_float_balance_check.py)
confirmed all 17 compiler entries with zero stack and spills.
The two B kernels use 80 registers and one resident block,
the two T kernels 80 and three. Both independent square checks
passed on 23,068,672 integer and 8,388,608 packed outputs.
All 84 comparisons, unused-region checks and three damage
controls passed. Both readers agreed within 1e-12 ms per mean.
Inputs repeated out of place. Device execution of the full
packed carry pipeline and sustained speed remain unmeasured.

## Can the extra 16 MiB be recovered?

Yes, by letting a column block retain information for the
opposite half of its row. The [host construction](gfn_discovery_float_arcs.py)
attains **96 MiB** for both packed handoffs, the minimum for
four materialized three-byte fields with two reads and two
writes. The [112 MiB lower bound](gfn_discovery_float_single.md#an-exact-traffic-minimum)
uses independent owners for every 16-column job. Here each
owner serves two jobs across epochs.

For each matched pair of large and small column epochs,
assign their 64 jobs in two batches of 32, first tiles t in
0–127, then t+128. Each batch now has 16 jobs of each size.
Use slot 8f+(t mod 8) for packed field f in 0–3. The carry
times and integer jobs stay fixed. All 3,072 precedence
checks and 24 seed deadlines passed over 154 epochs. Peak
live half-fields is 296. Of the 1,024 matched pairs, 896
hold data one epoch and 128 span an intervening integer
epoch. Each slot needs one 8,192-byte cache, disjoint from
32,768 column bytes and 13,312 carry bytes. Total shared
allocation is 54,272 bytes per block before any extra state.

Keep low words in their old locations. For each t and f,
use a single 16,384-byte high array starting at
16,384(4t+f). On the carry side, including seed reads, place
the two 8,192-byte halves consecutively. On the middle side
interleave them into unsigned 16-bit values and sign-extend
the two bytes independently. Each middle thread gets digits
h and h+8 in one load. Each of the two half-warps consumes
a full 32-byte sector. A column warp consumes 32 adjacent
16-bit values in the first inverse and writes as many in
the second forward. The first inverse retains the second
half's bytes. The first forward retains its own future output.
All column input reads must complete before destructive output
writes, using the existing transpose synchronization across
512 threads. The four 32-bit cache planes per thread add
16 MiB of shared reads and writes combined.

An in-place host replay checked 8,388,608 tagged positions
per direction across the entire signed 24-bit range. It used
synthetic complements for column arithmetic and carry changes
and decoded the result in middle-thread order. This tests byte
ownership and overwrite order. The independent schedule replay
also matched the lifetimes, peak and deadlines. Device vector
loads, barriers, cache behavior and implementation costs remain
open.

### Why the recovered traffic is insufficient at uniform prices

The measured T middle would need to lose 339.125 µs to match K.
The data request count falls from 192 to 176 MiB. Even granting
all elapsed time to equally priced data sectors and free
repacking, the maximum saving is 1/12. Applying it to individual
rounds leaves the best GPU and host T/K ratios at 1.037787 and
1.037703, above even the 1.026613 relaxed allowance. Charging
the old high requests x times the other data sectors gives
fractional saving at most 16x/(160+32x). At a hypothetical
320 GB/s with all these transfers exposed, 16 MiB saves
52.429 µs and the pooled T/K ratio remains 1.278548.

| Target for T | GPU time to remove | Fraction of T | Necessary x | Exposed GB/s at tie |
| --- | ---: | ---: | ---: | ---: |
| Optimistic boundary allowance | 311.733 µs | 22.781% | 4.185 | 53.819 |
| Match K middle | 339.125 µs | 24.783% | 4.914 | 49.472 |
| Paired schedule, most favorable weight | 407.014 µs | 29.744% | 7.342 | 41.220 |

The last row uses the existing instruction vectors at perfect
overlap and grants free caching and packing. In the grouped
schedule, an active epoch has eight idle carry slots. Any
column role with more than eight copies must meet a carry.
Placing the 32 common jobs on the active slots realizes the
corresponding peak bound. The [exact check](gfn_discovery_float_arcs.py)
finds a forced affine branch dominating all assigned costs
at both ends of the weight interval in every epoch. Each
formerly small FP epoch now includes 16 large jobs. The price
increase is 15[(1008−845)+(1056−821)]+(1008−792)+(1056−816)
= 6,426 units. With wide weight 1+t the new boundary costs
143102.6875 + 14330.8125t. Using the upper chord for K gives
a fractional-linear threshold, maximized at an endpoint.
T/K must be at most 0.807803 at weight 1 or 0.934040 at
weight 2. These are additive sensitivities. Timing can also
change through vectorization, instruction count and stalls.

Retire these two mixed layouts and the traffic-only follow-up.
Require independent device evidence of a large additional
arithmetic or stall reduction before integrating either.

## Resources and reproduction

Successful attempt `70e6f555bbf44238a5f2ab2526910f55`, report
SHA256 `3c6a8e020b1e1c285272b4282855f56125144047fb7fc56323f2a8dbfd1a694e`.
Build 10.723257 s, trial 7.211915 s, receipt 27.643522 s and
verified release 28.137426 s from request. Nine meter checks,
0.010317 estimated CU, zero billed. A fresh meter check showed
zero assignments and rate. Together the two requests used
0.027231 estimated CU with zero billed. M4 supervision took
3.22 and 5.23 CPU seconds, peak 133,660,672 bytes. The second
reader took 1.27 CPU seconds and the final paired replay 0.69.
Use the [pinned offline environment](gfn_discovery_prefix42.md#reproduction)
including google-colab-cli 0.8.1 for the archived checks.

~~~sh
python -B gfn_discovery_float_balance_t4.py --verify 70e6f555bbf44238a5f2ab2526910f55
python -B gfn_discovery_float_balance_check.py --verify 70e6f555bbf44238a5f2ab2526910f55
python -B gfn_discovery_float_arcs.py
~~~
