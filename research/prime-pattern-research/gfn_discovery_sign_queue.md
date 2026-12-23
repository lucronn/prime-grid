# A timed ten-link screen with a compact replay list

## Protocol before drawing the windows · December 21, 2026

Test whether the [bounded first pass](gfn_discovery_sign_guard.md)
keeps a host gain after paying a real queue and regenerating
the keys. Keep full powers, the same 391-ladder plan, the
8,192 mask, inverse Euler gate, insertion of all 2,400 left
keys, 2,048 buckets and direct confirmation throughout.

* A is the original affine index, B an uncapped low-31 index,
  G the low-31 first pass with a ten-link cap. G writes a
  byte per Euler pass, then compacts flagged indices in
  ascending order. On any match or unfinished chain, repeat
  the entire key generation for that position and do A's
  complete search. No provisional hits. Charge allocation,
  compaction, regeneration, confirmation and output storage.
* Draw four disjoint 8,192-position windows from the 76, 78,
  83 and 84-bit bands using Python 3.12 Random(202612219884).
  Take the block number uniformly from the complete blocks
  at each width, restricting k to below \(13\cdot2^{56}\).
  Assert disjointness from both previous sets of timed host
  windows. Use every row including all composite positions.
  Check masks and Euler passes by independent host arithmetic,
  every endpoint key by ordinary powers and hits on all passes
  by sorted full keys. Independently check the compacted
  list by bucket counts and sorted low tags. At the first pass
  per window inject two opposite bases giving genuine hits
  and an extra false tag. Force capacity one and require
  discard, regeneration, exact recovery and no duplicates.
  Include empty and all-flagged lists.
* Warm all three paths once per window. Use every permutation
  of the three arms once per window over six rounds, rotating
  by window. Time from initial mask through complete output
  with C++ steady clock. Compilation and independent oracles
  are outside the interval. Report pure screen times and
  also add one shared plan and mask setup per arm across
  the timed batch. Reject on any correctness failure.
  Require G to save at least 2% vs A pooled before setup
  and to save time after setup, win at least 16 of 24 pairs,
  beat A in both width pairs, and retain positive savings
  after dropping any one window or round. Report G vs B
  and B vs A as secondary diagnostics with no selection
  between arms after timing.
* Single low-priority M4 thread, offline, no GPU or cloud.
  No candidate tests, new labels, training or inference.
  Keep full discovery and proof costs. These measurements
  pertain to the host screen on the named windows only.

## Stress protocol after the empty natural queues

The four windows passed the primary timing gate but none
of the 1,204 low probes flagged a position. Keep the
primary test as drawn. In a separate paired stress on
the first and last windows, force G to regenerate the
entire affine search on the first four Euler passes.
This exceeds the .011 aggregate rate from the prior
uniform bound on both windows. Keep ordinary results on
all other positions, OR the four flags with the natural
flags before compaction, and require the corresponding
four extra generations. Include the original mask,
gate, writes and compaction in the timer. Warm each
path once, then measure A–G and G–A, reversing the
initial order on the second window. Require a positive
total saving, positive savings for both windows and
at least three of four paired wins. This stress uses
the same positions again. Its purpose is to charge
real regeneration and lookup in the measured path.

## Matched screen result

The guarded path saved **4.37734%** (1.04578×) relative to
affine in the 24 paired comparisons. It won all 24.
The first width pair saved 4.4857% and the second 4.2655%.
Dropping any one window left at least 4.2821% and dropping
any one round at least 4.2916%. The pooled gain when G came
before A was 4.4586% and when G came after A was 4.2959%.

| Bits | First k | Mask survivors | Euler passes | A seconds | B seconds | G seconds |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 76 | 4028793493151744 | 1,029 | 319 | .262582332 | .251220917 | .251256750 |
| 78 | 9263060118282240 | 1,001 | 293 | .242901290 | .230179500 | .231552417 |
| 83 | 443919090068914176 | 1,029 | 291 | .241248292 | .229655499 | .230187208 |
| 84 | 607787059992961024 | 1,027 | 301 | .248473374 | .236934875 | .238645375 |
| Six rounds | | | | .995205288 | .947990791 | .951641750 |
| Plus one plan and mask | | | | 1.499596663 | 1.452382166 | 1.456033125 |

The extra .504391375 seconds per arm consists of the 391
plan, import, mask and parameter preparation reported by the
[complete setup helper](gfn_complete_screen.py). With this
charge the guarded lead is **2.90502%** (1.02992×). Including
also the unused ordinary and wide graph preparations would
give 2.69388% instead. These percentages depend on the
number of windows sharing the setup. The B control saved
4.74420% (1.04980×) against A with 24/24 wins. G took
.38513% longer than B and won only 5/24. That comparison
charges G for limiting the first pass and for the queue.

All four natural queues were **empty**. In one sweep A
walked 3,389,053 links and made two direct confirmations,
B and G each walked 3,388,602 with no equal tags. All
three found zero natural hits. These observations cover
1,204 Euler passes from 4,086 mask survivors in 32,768
raw positions. The main run measures queue creation and
compaction at zero deferrals. The separate stress below
adds actual regenerated joins. The original [uniform
sample](gfn_discovery_sign_guard.md#draw-and-validation)
had 29 flagged positions in 8,192 and gives broader
evidence about the replay fraction.

The [native timing code](gfn_discovery_sign_queue.cpp)
uses a separate sorted exact join on every passing row
and an independent test of the queue via left bucket counts
and binary search on the sorted low tags. All joined indices
and compacted lists agreed. The [driver](gfn_discovery_sign_queue.py)
compared all 38,400 endpoint residues with direct powers and
checked the unsplit mask and ordinary Euler decisions for
every k. For the first pass of each window, both injected
bases gave the correct hit. The B path visited the false
low alias and rejected it. G deferred the whole position,
overflowed at capacity one, discarded that output, reran
both the capped pass and the full regenerated search, and
returned exactly two hits. All four injections made four
key generations each including retry. Compaction of 8,192
all-set and all-clear flags passed. These audits were
outside the timing. All equality and output checks must
succeed when running the driver.

## Forced queue result

Both arms repeated every mask, Euler test and baseline
key generation. The G stress also regenerated the first
four Euler passes with the original affine index after
writing and compacting flags. This gave 323 vs 319 and
305 vs 301 complete key generations per window. The
two forced proportions were 1.254% and 1.329%, both
above the .011 bound on the aggregate uniform mix.

| Width | Round | First | A seconds | G seconds |
| ---: | ---: | --- | ---: | ---: |
| 76 | 1 | A | .046697792 | .044221500 |
| 76 | 2 | G | .045015416 | .043845375 |
| 84 | 1 | G | .041451291 | .041185708 |
| 84 | 2 | A | .042117875 | .040532875 |

At .175282374 vs .169785458 seconds G saved **3.13603%**
(1.03238×), winning all four comparisons. The 76 and
84-bit windows saved 3.9758% and 2.2144%. Adding the
separately recorded shared .550843042 seconds once per
arm in this short run gives .75702% saved. Forcing flags
tests the cost of queue consumption and regeneration
on ordinary positions. It does not reproduce pathological
chains or dense positive output. The four comparisons
share two windows, and the stress binary was compiled
separately. The tests used the same M4 and host arithmetic
as the earlier experiments. The actual queue timing still
requires independent replication.

## Reproduction and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_sign_queue.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_sign_queue.py --stress
~~~

Python 3.12 and Apple Clang C++17 at -O3, assertions enabled,
one low-priority M4 thread. The first command used 5.61
CPU / 5.99 elapsed seconds with peak 135,430,144 bytes.
Its all-plan setup, fixtures, compilation, warmup and native
audit took .622, .106, .976, .495 and .413 seconds.
The stress command used 1.88 CPU / 2.28 elapsed seconds,
peak 123,994,112 bytes. Total 7.49 CPU / 8.27 elapsed
seconds. Each driver prints the generation counts and
timings. The first also prints SHA-256 of the pass lists
and endpoint residues to reproduce the checks.

All arms cover the same candidates, order and sieve depth.
The gain applies to the host screen. Changing the hardware,
distribution of windows or degree of parallelism requires
a matched measurement with queue and output costs. GPU
and cloud usage were zero. Keep the [conditional 50% prices](gfn_discovery_survival.md#joint-support-and-revised-50-price)
of 112,524.691365 / 113,642.000729 T4-years at nominal /
.99 density. The 3.6 million 40-bit survivors gave 3,129,803
measured survivors at 46 bits and a modeled deeper mean floor
of 1,673,666.78. The prices include generation, screening,
transfers, 1,562,267 / 1,578,064 primaries, retries, recovery,
proof, independent replay and audit. Credit 0%, 1× campaign
savings. A device comparison would need real compaction,
launch and synchronization costs and enough natural replay
positions. No new qualifying prime or proof.
