# Alternating owners for the four-slot square

## Protocol · December 21, 2026

Test whether giving the final reader of a slot its next
inverse write can remove all inter-block reuse polling.
Keep the [four-slot map](gfn_skip_rotor.md), one initialization
grid barrier, 96 counters, separate carry waits and the
two-block-per-SM launch. At most 2,728 of 9,640 waits and
the corresponding releases disappear. Under the prior retry
costs this removes 24,552 visits per uniform additional poll.
In an equal-cost model alternating should also redistribute
the sustained column work. Dependencies on slow producers
may offset the benefit.

* At iteration i each piece in bank b = 0,1 owns inverse
  t = 2i−b and forward t−1. Use i = 0…64. Skip inverse on
  64 and forward on 0. The inverse at −1 owns tile 127.
  Compare separate inverse publication and forward input
  barriers with one barrier gathering the forward wait
  before publication. Keep the carry wait separate for both.
* Remove the post-forward barrier only if each lane's last
  shared reads and its next inverse stores use the same set
  of addresses, with no aliases across threads. Verify the
  boot and final two forward passes separately. Test ordering
  and progress, damage a dependency and check a cycle from
  combining both carry and column waits.
* Require agreement with the GMP-checked full-pitch reference
  on both shifts and multipliers. Check sm_75 binary ordering,
  register and shared sizes, spills, direct instruction visits,
  retry prices and critical paths against the separate
  [fixed roles](gfn_skip_signal.md). Prefer fewer steady-state
  visits and lower sensitivity to retries. Reject any arithmetic,
  ordering, occupancy or progress failure. Use the same full
  interval and exit tariffs. Device credit requires independent
  paired timing on both physical bases.

## Result

Retain the fixed roles for the device trial. The [alternating
dispatch](gfn_skip_relay.cuh) eliminates 28.30% of the poll
groups. However, the cheaper compiled variant adds 923,192
direct warp instruction visits per square with immediate poll
success. It loses to at least one existing schedule throughout
the [uniform retry model](gfn_skip_relay_counts.md#retry-sensitivity).

The [ownership proof](gfn_skip_relay_order.md) establishes
exclusive lane ownership at all 8,192 shared addresses.
For each x from 0 to 123 the final reader of forward x
is the block issuing inverse x+3. Its transpose barrier
orders all narrow reads before reuse. Between the forward
and next inverse, each thread has exclusive access to its
own 16 shared words. Retain the barrier at both the
inverse-to-inverse startup and forward-to-forward drain.

Inverse publications use a distinct bank for each parity.
Bank B publishes its held tile at generation one. In either
bank the generation for t is floor((t+3)/2). The final
carry uses the private fourth slot, with all held inverses
already ordered. Both dispatches passed 186,770 access checks
each. Combining the early column wait with an early carry
wait would create 88,704 direct cycles. Separate carry
waits avoid them.

## Full-width arithmetic

The [host harness](gfn_skip_signal_join.py) evaluated each
generated layout at shifts one and four for both multipliers.
All eight cases agreed with the full-pitch reference and
GMP, covering 184,549,376 signed words and 16,777,216
parities. No floors were adjacent. All grids published
6,912 times and acquired 179,872 words. For multiplier one
the [scheduler](gfn_skip_signal_join.cpp) delays bank B's
first high-half owner. It requires a stall at 86 releases
in separate mode or 43 in combined mode before resuming
the same grid. Multiplier three randomizes block progress.

| Mode and shift | Later generations ×1 / ×3 | Unready host polls ×1 / ×3 |
| --- | ---: | ---: |
| Separate one | 1,425 / 71,346 | 6,586 / 35,627 |
| Separate four | 1,397 / 74,479 | 6,586 / 37,587 |
| Combined one | 318 / 691 | 38,004 / 117,804 |
| Combined four | 406 / 704 | 38,011 / 119,464 |

These counts describe the host coroutine interleavings only.

## Selection and reproduction

The [native analysis](gfn_skip_relay_counts.md) gives
158,997,024 / 158,685,152 direct visits for separate and
combined on sm_75, 0.78287% / 0.58518% above fixed separate.
One failed poll per wait adds 121,344 visits. Combined
first wins over fixed separate at 38 uniform failures,
whereas the synchronized layout already costs fewer
visits by 24 failures. In the [placement check](gfn_skip_relay_critical.md)
both increase peak assigned work in all 352 fixed pairings.
Rotating carry delays of 25% increase the estimated critical
path by 6.56% / 21.49% relative to fixed roles. Actual
scheduler, cache and fence latency remains open.

Follow the [single-thread prefix and guest procedure](gfn_skip_signal.md#reproduction-and-costs)
with the same four arm names and /tmp/relay in place of
/tmp/signal. Run these commands with that prefix. The
compiler step belongs between staging and checking.

~~~text
gfn_skip_relay_order.py
gfn_skip_relay.py /tmp/relay
gfn_skip_relay.py --check /tmp/relay
gfn_skip_relay_counts.py /tmp/relay
gfn_skip_relay_critical.py
gfn_skip_signal_join.py --relay
~~~

The four successful guest builds took 12.09 CPU / 12.17
wall seconds, peak 256,148 KiB. The initial compile
caught a missing tile argument to advance and took .48
CPU seconds. The corrected source and binary fingerprint
is eac4fdc4d49fbf5ac4d855b5578fc1aa69fb204a55328ac36fbd51d4b86dac6f.
The joined M4 replay took 51.02 CPU / 56.46 wall seconds
at 359,383,040 bytes peak RSS. The standalone audit used
1.62 CPU / 1.80 wall seconds at 83,591,168 bytes peak RSS.
The [fixed-owner source and binary regression](gfn_skip_signal.md)
passed after sharing the staging and audit helpers.
The original separate shift-one joined test also matched
both multipliers after the harness changes. It took 15.43
CPU / 16.83 wall seconds at 384,942,080 bytes peak RSS.
Independent count, ordering and placement checks are
recorded separately. No GPU trial of alternating roles.
