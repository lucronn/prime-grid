# Can balancing the carry rows shorten a prime test?

## Protocol before changing the dispatch · December 24, 2026

The [paired profile](gfn_family_join_stage.md) places 65.38% of
mixed GPU time in the cooperative phase on a warming T4.
The [current schedule](gfn_family_column_slots.md) assigns each
block a column task on its lower 16 warps in most epochs.
The upper 16 warps carry either 16 rows or zero. In 114 ordinary
epochs the first eight blocks have forward columns and zero carry.
The more expensive inverse columns run with a full carry.
Every grid barrier waits for the last block.

Try a static assignment. Blocks 0–7 carry rows 384–511 in groups
of 16. Blocks 8–39 carry rows 0–383 in groups of 12. Keep the
142 epochs, all column jobs, offsets, staging and timing order of
each tile. Replace only the upper byte in the eight inactive
dispatch rows with the tile from block 8. Each active warp owns
one row for the whole launch. Keep the 512-thread seed barrier.
The four extra seed pairs in short blocks read valid predecessors
and fill private shared slots. Only the active warps advance.
This contrasts with the [earlier rotating rows](gfn_discovery_twelve.py)
that moved state between warps.

* Account for total and busiest-block work on the measured
  linked baseline under a fixed instruction cost model. Look for
  an explanation of the split under four schedulers. Count the
  seed overhead and report how sensitive the peak benefit is to
  changed instructions. Keep numerical work and grid cuts fixed.
  A modeled improvement only qualifies the design for a pilot.
* Verify both padded dispatch tables, the complete partition of
  512 rows, fixed owners at all 128 tiles, both signed wrap
  inputs, no overwrite before bootstrap and the two surrounding
  column deadlines for each tile. Include deliberately broken
  cases. Check the same five archived canonical representations
  and the short ordinary ring against independent powers.
* Use one supervised zero-balance T4 request with automatic
  release and a 540-second work window if the schedule and
  local checks pass. Keep the prior 14 device text pins, the
  two original dispatch tables and the shared control script.
  Check register, stack, occupancy, constants and table bytes
  on the additional two kernels and record their digests.
  The input is the known 100,042,392-digit composite. No fresh
  primality labels or reserved screens. Use one low-priority
  host process per numerical experiment.
* Use 16 paired runs of the original B and the new J. Same
  restored starting state, same fresh draw within each pair,
  same kernels outside the cooperative stage. Use order BJ JB
  JB BJ BJ JB JB BJ twice. Use both draws at each of the four
  offsets. Use the second B result from the first traversal
  at each offset for the next cold start, with separate
  destinations for every subsequent output. Check the initial
  K and B states and all 32 restored B and J outputs against
  archived references after timing. Keep both sets of 24 fault
  injections. Reject any missing or mismatched state.
* Score pairs 8–15. Report both clocks, boundary costs,
  order and paired intervals. Require at least .5% pooled
  savings on GPU and host, positive savings in each order and
  at least six of eight wins per clock, with no loss including
  draws and checkpoints. Flag any scored temperature under 74 °C
  or absolute between-half drift over 2% on either clock per arm.
  Require all gates before replication. The first eight pairs
  describe warmup only. A timing change needs an independent
  sustained repeat and real-script prices before campaign credit.

## What changes in the work per barrier

The [row generator](gfn_family_join_balance_plan.py) checks the
two original tables as one 48,640-byte image against the published
digest. It changes the mapped carry byte only on blocks 0–7.
It checks every bank selection, all 5,632 column jobs, the exact
row partition and all 128 forward and inverse deadlines. The
extra seed reads on the final short block finish at row 387.
The active rows include exactly one wrap at row zero. Six damaged
plans were rejected, including a late bootstrap input.

The [cost calculation](gfn_family_join_balance_cost.py) uses the
earlier native instruction paths for both multipliers. Both
linked images reproduced the 78-bank overhead and path weights.
For each epoch sum the work in each block and also in each group
of warps assigned to a scheduler by warp number modulo four.
Take the maximum for that epoch. Multiply by 40 or 160 respectively
before summing across epochs. In all totals charge the common
preload, loop and grid overhead once, assuming one successful
poll. Estimate extra initialization on a spare warp by adding
the old difference between ordinary initialization and regular
carry to the idle warp. This model excludes any new branching
or address cost.

| Schedule measure | Warp instruction visits | Encoded spacing | Wait sites |
| --- | ---: | ---: | ---: |
| B total | 83,438,856 | 184,344,882 | 5,929,368 |
| J total | 83,441,600 | 184,355,130 | 5,929,592 |
| B peak by block | 91,030,208 | 200,066,362 | 6,318,456 |
| J peak by block | 88,111,808 | 196,272,442 | 6,245,496 |
| B peak by scheduler | 91,050,248 | 200,124,082 | 6,319,896 |
| J peak by scheduler | 88,131,848 | 196,330,162 | 6,246,936 |

Total visits rise .00329%. The three scheduler peaks fall by
3.2053%, 1.8958% and 1.1544%. If time tracked each maximum
separately and the prior cooperative share held, this would
save 2.096%, 1.239% or .755% per mixed step. An extra 35.625
visits or 46.313 spacing units on every upper warp in every
active epoch would erase the corresponding peak gain.

### Optimality within this fixed model

Restrict each block to one static prefix of its upper 16 warps
and keep every lower warp on its original column. For each
metric and epoch enumerate the 17 prefix lengths per block.
A strict improvement over J requires that their maximum allowed
lengths sum to at least 512. The condition fails on every
active epoch except one. There are 14 other epochs with no carry.
On the exception, with 18 forward, 11 inverse and 11 idle
blocks, an improvement requires more than 12 rows on at least
one block numbered 18 or higher. That block also handles an
inverse job on 49 epochs with 18 forward and 22 inverse blocks.
The resulting total penalty in raw scheduler units is at least
7,840 visits, 10,192 spacing units or 196 waits respectively.
Even eliminating the entire possible excess over column work
at the exceptional epoch saves at most 1,148, 2,856 or 72.
This proves optimality for the summed scheduler maxima under
the stated model. GPU timings also depend on memory latency,
actual instruction choices and waits.

## Measured result

The [paired worker](gfn_family_join_balance.py) completed both
cycles. Every one of the 34 canonical records matched, including
the two starts and all 32 outputs. The original two arms detected
all 48 injected faults. No full primality test was attempted.
The mixed prefix uses the shared d = 484 control script on the
known composite. The actual fourth-power proof uses a different
script.

**The split missed both minimum savings and minimum wins.**
The scored 12,672 steps per arm took 53,862.187 GPU ms for B
and 53,675.867 for J. Savings were .34592% GPU and .34589%
host, with five of eight wins on each clock. Adding draw,
refresh, publication and restore gave .33766% and five wins.
Both orders favored J. Temperatures were 75–80 °C and clocks
540–960 MHz. B and J drifted −.568% and −1.563% respectively
between halves on the GPU. Host drift matched to .001 percentage
points. The first eight warmup pairs showed .52426% less GPU
time, outside the primary comparison.

| J time / B time | GPU | Host | Including boundaries |
| --- | ---: | ---: | ---: |
| Scored pairs | .996541 | .996541 | .996623 |
| B first | .995755 | .995756 | .995928 |
| J first | .997328 | .997329 | .997321 |
| Offset 29 | 1.004226 | 1.004227 | 1.004263 |
| Offset 1,613 | .998682 | .998682 | .998811 |
| Offset 3,197 | .991792 | .991793 | .991868 |
| Offset 4,781 | .991248 | .991248 | .991339 |

A scored visit averaged 12.643 ms to draw. Refresh, publication
and restore took 4.386, 7.885 and 9.836 ms with B and 4.417,
8.065 and 10.062 ms with J. The eight B minus J GPU differences
had mean 23.29 ms, sample standard deviation 74.59 ms and range
−91.61 to 129.17 ms per 1,584 steps. Dropping one pair at a
time gives .121% to .590% in pooled savings. These are sensitivity
checks on one device. The [complete timing log](gfn_family_join_balance.txt)
contains the individual clocks and sensor readings.

All 14 baseline text hashes, all three dispatch images and all
four module owners passed. The two new pipelines each used 63
registers, zero spill and zero stack, with 65,536 bytes of dynamic
shared memory and one active block per SM. Changing the recorded
J dispatch digest in a negative control caused rejection.

| Image | SHA-256 |
| --- | --- |
| Staged source manifest | `fabe4022ee648ededd7a7a02b7c5eb1a6e8dfa77d2d3a3d06ea46f103b804f9f` |
| J dispatch | `dca1b2fb7a7531c85b007c658d7a74cce44e164ae19a49cb4a9928032c68fe16` |
| J pipeline 1 | `761692534ea621eaf7dac0e2844a30b6e7021d0d5f43eb6c277d003176799615` |
| J pipeline 3 | `8245146921fcc46e587ed1b5061dc632fc384227c6e91cd10a44182e099bc668` |
| Trial output | `6b76d92e59171bd26175148168efcab1d5e5273de3f02d265cad29a0d11f536c` |

## Implications for the search

Retire the static split for this schedule. A lower maximum
estimated issue count was insufficient for the planned gain.
The [shared-factor selection test](gfn_family_four_factor_tail.md)
also missed its ranking thresholds. Keep the [separate conditional
budget](gfn_family_intervals.md) of 93,490.705158 T4-years at
modeled delivery .500089126765061. This pilot cannot reprice
that candidate family.

One further possibility is to transpose the 4,096 positions
in each row so each thread processes 128 consecutive digits,
retaining the six predecessor words locally. This could remove
the warp exchanges. Such a layout needs two predecessor
tiles before the first output and changes parity addresses.
Before timing, check lifetime of both initial tiles, extra
bootstrap work, register pressure and memory transactions
against the present layout.

## Reproduction

Use the [prior local environment](gfn_family_join_stage.md#reproduction-and-resources).
Running the driver without arguments performs the host checks.
The [timing scorer](gfn_family_join_balance_score.py) verifies
the public log, both orderings, the primary thresholds and 191
deliberately damaged records. The staged native checks use the
private supervisor receipt.

~~~sh
nice -n 19 python -B gfn_family_join_balance.py
nice -n 19 python -B gfn_family_join_balance_score.py gfn_family_join_balance.txt
~~~

Local preflight took 11.48 CPU and 13.00 wall seconds.
The separate native cost replay took 1.35 CPU and 1.56 wall
seconds. A single T4 built in 35.713 seconds and ran in
275.794 seconds. The supervisor received the report at
330.715 seconds after 89 meter checks.
The usage meter lagged the endpoint removal. The original
assignment reconciled at 531.082 seconds, with zero assignments,
zero hourly rate and zero metered CU. The offline receipt replay
verified the build command, source manifest, report hash, meter
and release. No second device was requested.
