# Complete host screens with a shared inverse across 32 seeds

## Protocol · December 21, 2026

The [diagonal experiment](gfn_diagonal_join.md)
timed the key calculation. Compare full raw
intervals including hashing and direct confirmations.
Use the unchanged shift-four axes and the original
contiguous mask to isolate the arithmetic. Strided
layout operation counts do not enter these timings.

* Use Python 3.12 Random(20261221542). For b=73,79,84
  in order take a single block starting at 8,192 times
  randrange from \(2^{b-25}/8192\) to \(2^{b-24}/8192\)
  exclusive. Cap the last upper endpoint at
  \(5\cdot2^{57}/8192\). An independent pilot found
  3,081 masked positions and 903 Euler passes across
  the three. Retain all positions, with no pilot
  access to execution times.
* Compare five implementations, ordinary 640 seeds,
  ordinary with inverse Euler and diagonal squares,
  grouped 391 seeds, grouped with those two changes,
  and the 32-seed grouping below with both changes.
  Use the original two-phase left and right keys,
  all 2,048 buckets, 31-bit tags, full link chains,
  direct verification on the original base and
  checking of emitted triples. Use one hash
  orientation across arms. Require identical mask
  and pass lists, full keys and all confirmed pairs
  including repeated outputs. Verify endpoint
  fingerprints independently and retain a separately
  planted pair of positives and a forced false tag
  per window. Test capacity one and retry with a
  larger buffer. Use UBSan for the audit.
* For the new grouping, take 254 common odd primes
  in increasing order and split into consecutive
  groups of 32, padding the last 30 with units.
  A CRT identity should recover the inverse
  Montgomery seed using a sum of rounded reciprocals,
  independent of the size of the exact group product.
  Test the entire table, the exact recovered inverse
  for each group at all positions, and a product tree
  producing the individual powers. Require fewer
  Montgomery calls than 15,364 and count other
  work explicitly.
* Freeze five scored orders by rotating the labels
  of (0,1,4,2,3) through all shifts. Warm each arm
  once. Time the whole block including the small
  sieve, Euler check, every passing join, all
  collisions, direct confirmations and storing
  actual hits. Preserve zero-hit blocks. Count
  one-time plan creation and validation separately.
  For a CPU lead require more than 6.65% lower
  aggregate elapsed time than the ordinary baseline,
  improvement in all three windows and at least
  four of five rounds. For the incremental wide
  group require 2% against the prior grouped
  diagonal arm and the same replication conditions.
  If setup erases the gain on one block, report
  how much work amortizes it. Calibrate thresholds
  with the existing high-band price at fixed odds.
  No GPU, cloud work or automatic transfer of time
  savings to the full campaign.

## Replication protocol after the first timing

The original comparison passed the two registered
timing gates, but removing round three changed the
incremental saving from +14.38% to −4.70%. Use
three fresh blocks, Random(20261221545), widths
74, 80, 83 with the same sampler. Compare arms
0, 3, 4 in all six lexicographic permutations after
a warmup, with the same whole-window kernel. Repeat
the five-way correctness audit. Obtain fingerprints
independently. Charge the common module import
before any plan builder, and measure the actual
incremental table conversion. Keep the original
timings in the record.

For this second test retain the 6.65% and 2%
thresholds and require wins in every window, in
at least five of six orders, and aggregate saving
above threshold after dropping any single order.
Report the decision separately from the earlier
one. No dropping observations from headline times.

## A fixed-width inverse for products over 300 bits

Let \(R=2^{87}, L=2^{23}, q=1+2^{24}k\), with
\(2^{72}<q<2^{84}\). Each surviving q is coprime
to the 304 odd seed primes. The eight products P
of shared primes have bit lengths 181, 251, 279,
298, 311, 322, 331 and 318. For each member p set

\[
 d_p=P/p,\quad g_p=(qd_p)^{-1}\bmod p,\quad
 c_p=\lceil 2^{112}/p\rceil,\quad C=\sum_p g_p/p.
\]

The table indexes each \(g_p\) by \(k\bmod p\).
It reserves zero for the forbidden residue.
Modulo p only its own term in \(qPC\) survives,
giving \(qPC\equiv1\bmod P\) by CRT. Thus
\(qC=N+1/P\) for an integer N. Set

\[
 A=\sum_p g_pc_p,\quad H'=\lceil A/2^{25}\rceil,
 \quad H=H'\bmod R,\quad X=qH\bmod R.
\]

Each summand in A is smaller than \(2^{112}\)
because \(g_p\le p-1\) and \(p^2<2^{112}\).
Thus \(A<2^{117}\). Upward rounding gives

\[
 0\le H'-RC < 1+32\cdot1618/2^{25}.
\]
Consequently
\[
 0<qH'-RN=R/P+q(H'-RC)<1.002q<R.
\]

This integer equals X, and \(PX\equiv R\bmod q\).
The proof needs only units and covers composite q.
At run time one 128-bit sum per group suffices.
For the last multiplication take the bottom 63 bits
of \(kH\), shift by 24, add H and mask to 87 bits.
There is no division by P on the hot path.
The first square satisfies \(X^2<qR\), so the
[diagonal ladder](gfn_diagonal_join.md#arithmetic)
returns a canonical \(RP^{-L}\bmod q\) after
23 steps and one final range correction.

Build a binary tree from the forward powers in
each group, padding the last group with two ones.
Store internal products except the root, whose
inverse is already known. For each parent inverse,
multiply by the opposite child's forward product
to get the required child inverse. Consume both
forward products before overwriting either.
For the eight groups the ascent uses \(8\cdot30\)
products, the internal descent \(8\cdot30\), and
the last descent 254. The [host implementation](gfn_complete_screen.cpp)
keeps the forward slots at 601–855, the eight root
and 50 private inverse ladders at 856–913, the
inverse of two at 991 and the two scale squares
at 554. After consuming the left keys, all parents
of leaves occupy 386–513 so publishing the right
seeds at 1–385 is safe. The 1,024-slot cache also
contains the left or right assembly nodes in their
respective phases. A parallel implementation would
need level barriers and explicit synchronization
before slot reuse.

The new count is \(255+8+50+1=314\) ladders.
Compared with the [391-ladder plan](gfn_group_seeds.md)
the total falls from 15,364 to
\(15364-77\cdot23+734-422=13905\) Montgomery
calls per join. This is **9.50%** below grouped
and **36.06%** below ordinary. The 304 table
lookups include 254 wide weighted terms and
50 singletons. There are eight new final low
products. The old 135 small quotient extractions
fall to 50. The revised shared subtables have
191,750 entries. The full 16-bit table uses
566,152 bytes and the padded wide metadata
another 8,192 bytes. The comparison executable
retains both tables to time all arms in one process.
An individual plan needs only its own table.
The [five-column variant](gfn_five_sums.md)
reduces the coefficient work in a different layout.

## Full-window checks

The [driver](gfn_complete_screen.py) verifies all
283,076 entries on building the original table,
then verifies the replacement digits and zero
pattern. It compares each mask bit against a
separate Python sieve, both Euler routines against
integer powers, and the 6,135 retained q values
against FLINT. Euler and primality agreed on this
sample. The actual gate is a necessary condition.
It does not certify any target prime.

| Bits | Initial k | Mask survivors | Passed | Links | Natural confirmations |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 73 | 527523052675072 | 1,051 | 321 | 901,146 | 0 |
| 79 | 27554068160954368 | 993 | 304 | 856,021 | 0 |
| 84 | 702656393867886592 | 1,037 | 278 | 782,644 | 0 |
| 74 | 1026967081730048 | 996 | 347 | 975,617 | 2 |
| 80 | 47858153398632448 | 1,031 | 316 | 889,682 | 2 |
| 83 | 307390663561289728 | 1,027 | 295 | 829,475 | 0 |

Across both panels UBSan compared **8,932,800**
canonical keys across all five implementations.
The ordinary and grouped replays share the
[three-limb arithmetic](gfn_group_seeds.h).
A separate implementation checked 57,600 endpoint
keys using direct integer powers and independently
supplied the pass and seed digests embedded in the
driver. The hashes serialize k in eight little-endian
bytes and residues in twelve little-endian bytes
after unpacking limbs, left followed by negated
inverse right. Every one of the 14,888 wide starts
also matched a full-product inverse and an exact
integer CRT quotient modulo q. One exceeded q.
At the additional control \(k=281474976747895\)
the last seed was \(1.000080929q\). All eight
extra powers agreed with direct negative powers.

Each arm used the same 2,048 heads, 2,400 links
and 31-bit tags. All four natural tag matches
failed direct confirmation. A separate sorted
full-key join agreed with all ordinary outputs.
Per window, in a separate control, two opposite
inputs yielded two records and the forced wrong
tag failed the full check. A one-record buffer
invalidated the output each time. Repeating with
capacity recovered both records. All six blocks
had zero natural hits. These are screen checks on
possible small divisors, with no new target labels.

## Timings and sensitivity

The C++ steady clock covers the full 8,192-position
window from clearing the mask through emitting any
records. Comparison with the reference result runs
outside the timer. Both tests ran single-threaded
at low priority on one Apple M4, Apple Clang 21
with C++17 and -O3. Per-square audit assertions
and the independent sorted join ran only under
UBSan, with the same terminal checks during timing.
All timings below include every scored observation.

| First panel, five rounds | 73 bits | 79 bits | 84 bits | Total seconds | Saving vs 0 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 ordinary | .582379042 | .552617999 | .491215082 | 1.626212123 | — |
| 1 ordinary, inverse and diagonal | .544559208 | .438187416 | .393857376 | 1.376604000 | 15.35% |
| 2 grouped | .493123291 | .428230752 | .393544458 | 1.314898501 | 19.14% |
| 3 grouped, inverse and diagonal | .367805916 | .394907250 | .329707417 | 1.092420583 | 32.82% |
| 4 wide, inverse and diagonal | .310703289 | .331113542 | .293494292 | .935311123 | 42.49% |

Arm 4 beat arm 0 in five rounds and arm 3 in
four. The 4 versus 3 savings by round were
6.99%, −39.59%, 54.01%, 11.36% and 2.97%.
The aggregate passed the original gate despite
the sign reversal when dropping round three.

| Replication, six orders | 74 bits | 80 bits | 83 bits | Total seconds | Saving vs 0 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0 ordinary | .909802832 | .812984083 | .792934542 | 2.515721457 | — |
| 3 grouped, inverse and diagonal | .551722667 | .494276916 | .454959127 | 1.500958710 | 40.34% |
| 4 wide, inverse and diagonal | .555771374 | .468786918 | .422101999 | 1.446660291 | 42.50% |

Both grouped variants beat ordinary in all six
orders. Dropping any one order leaves savings
of 38.95–43.17% for arm 3 and 39.92–46.32%
for arm 4. The complete wide screen achieved
**1.7390×** versus ordinary. Its incremental
3.62% saving over arm 3 failed replication.
It won three orders, lost .73% in the 74-bit
window, and its omit-one range was −1.21% to
5.53%. Keep arm 3 as the comparison for future
plans. These order sensitivity ranges describe
the short repeats on one machine.

The first run charged the lazy import of the common
planner to ordinary alone. Its setup comparison was
biased. The replication measures the common cost
separately at .628366 s. Ordinary then used .079295 s,
grouped .272822 s and table conversion .131320 s
extra. At the replication averages four windows
amortize grouped and six amortize wide versus
ordinary. The incremental break-even of 44 windows
assumes the unstable difference holds. The full
correctness audits took 2.238 and 2.460 seconds
outside compilation. This is experiment overhead.

At the [fixed campaign quotas](gfn_joint_exposure.md)
the high screen costs 1,894.998724 T4-years. Even
removing that entire charge leaves 110,458.624
or 124,012.977 T4-years at the two paired rates.
If its entire cost scaled at the second 4 versus 0
host ratio the difference would be 805.284 T4-years,
or .640% of the slower budget. A .1% saving requires
15.64% of that component to scale at this ratio
with no new cost. GPU parallelism, barriers, memory
traffic, transfers, full device timing and sustained
rates are unmeasured for these variants. Retain
[112,353.623 or 125,907.976 T4-years](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check)
at .500088250031 modeled odds. No ranking change
or new evidence about the supply of deep survivors.

## Reproduction

Run the first and second commands for the two
panels. The original header extraction was checked
using the last two commands. The raw timing wrapper
preserves the memory and CPU receipts.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_complete_screen.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_complete_screen.py --replicate
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_group_seeds.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_diagonal_join.py
~~~

The four parent runs including the two regression
checks used 31.35 CPU / 37.02 wall seconds, peak
RSS 164,134,912 bytes. The independent first
panel, seed and replication checks used .27, .15
and .38 CPU seconds. No GPU time, Colab allocation
or full target tests. The next arithmetic test
should combine the [pruned signed graph](gfn_axis_pruning.md)
with a compatible five-column expansion and verify
all scaled seeds and keys on fresh positions.
