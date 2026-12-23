# Preparing later quartic batches during an earlier CPU pass

## Protocol · December 20, 2026

The [two-row GPU benchmark](prime_norm_window_wheel_quarticinner.md)
left 2,353.07 years of modeled idle time after startup. Test
whether adjacent work can share CPU setup with all eight
[logical deliveries](prime_norm_window_wheel_quarticdual.md)
fixed. Keep every bin, depth, slot, quota, carry debit, build,
proof, reserve, handoff and correction. Use the slower of the
two verified two-row pooled times and the larger build and setup.
The prior rate of 1.6 ns per phase is primary. Price .8, 1.8
and 2 ns as sensitivities. The score remains conditional.

Keep the full generation budget of 5 ns per integer, even for
a skipped scan. Keep 10 µs per physical scan including setup
and marking. Charge an additional 100 ns per generated prime
in passes 2 through 6 to dispatch work. Count from the first
prime beyond the prior 17-bit screen, in a fixed increasing
order. Use the existing ceiling \(U_k=\lceil 2^k/
(\log(2^k)-1.1)\rceil\) on every pass, without subtracting any
already screened primes.

* During pass 2, also scan the bins of delivery 3 for primes
  through the depth of delivery 2. Skip these in pass 3.
* Leave ordinals below \(U_{56}\) out of further sharing.
  For ordinals at or above this boundary reset the counter
  to zero and take its residue modulo 64. In the four
  depth-60 deliveries, join 3+4 for the first \(a\) classes,
  4+5 for the last \(b\) classes, and 5+6 for the first \(c\)
  classes. Require \(a+b,b+c\le64\). Skip the corresponding
  later pass for each earlier joint scan. Deliver the later
  marks only at the original logical boundary.
* Choose the triple maximizing ns per phase before any
  delay beyond the first delivery. Break ties by fewer
  paid calls and then lexicographically. Include incomplete
  final blocks. Check the choice against an independent
  bound allowing arbitrary numbers of shares. Compare all
  16 partitions obtained by completely joining contiguous
  same-depth deliveries. Keep the original GPU workloads
  for these comparisons too.

Before observing new timings, freeze the masks. Require two
independent calendar calculations, a dispatch replay with
all 194 prefix lengths from zero to 193 and an independent
check of the depth boundary. Use the existing
[scalar and vector comparison](prime_norm_window_wheel_quarticdualtime.c)
on the physical cuts induced by all the selected classes,
two small positive controls and new seeds 20261220547 and
20261220548. Use eight new primes per distinct depth per seed,
three alternating passes per high prime. Require all strike
lists to agree. Report all matching-depth observations by
window, any excess above 10 µs plus 1.6 ns per exponent, and
a separate sensitivity charging the observed maxima on top of
the setup allowance. A timing miss rules out a universal timing
pass. Reject the method if work is lost or duplicated, the
conditional score changes, or modeled elapsed time fails to
fall. Do not transfer sampled timings to a sustained-throughput
claim. One low-priority M4 thread, offline.

### Frozen selection before timing

The unique optimum among 93,665 triples is **(16,7,7)**.
At 1.6 ns the maximum delay after the first release is zero.
Use all five physical partitions (ordinary, 2+3, 3+4, 4+5,
and 3+4 together with 5+6) for both seeds. Each partition
uses the same drawn primes and alternating orders. Count
every matching-depth high-prime interval, including repeated
intervals across partitions. For the maximum sensitivity
use the largest observed time for each interval over all its
appearances, charge setup additionally, and report the same
comparison with ordinary single intervals. Preserve the
full dispatch allowance in the shared case.

### Additional matched timing protocol

On the first sample all 1,680 intervals fit the envelope.
The maxima plus setup sensitivity puts both schedules at
294,405.15 years. To isolate whether fewer calls actually
save CPU time, alternate the ordinary and shared orders on
two new panels. Use seeds 20261220560 through 20261220575,
eight seeds per panel. Draw 64 new primes each of 56 and
60 bits per panel. In the first group, time passes 2–6
for ordinals coalesced at pass 2. In the second, time
passes 3–6 for a full block of 64 ordinals beyond the
reserved region. Start the latter at residue zero.
Rotate the assignment by 13 positions per round over 16
rounds. Alternate the leader in the order ordinary, shared,
shared, ordinary, reversing for the second panel. Use a
single process CPU clock around each 64-prime visit.
Compare every output against one full-width scalar list.
Replay positive controls outside the timings.

Require a lower pooled time, median paired ratio, both
halves and both lead-order ratios on both panels for a
reproducible kernel gain in a given group. Report reversals.
These samples omit production prime generation and final
bitmap publication. Keep their timing separate from the
calendar price and preserve the original envelope test.

### Longer held-out check

The original matched run passed both depths. A repeat passed
depth 56, but panel 1 reversed in a half and a lead group at
depth 60 and panel 2 lost 1.109% overall there. Make one
further test on fresh data with the same pooled, median, halves
and order criteria on both panels. Use seeds 20261220601–664,
32 per panel, for 256 new primes per panel and depth. Each
visit aggregates four blocks of 64, twice, adding a rotation of
31 on the second pass. Keep 16 rounds and the same order. No
retuning. Preserve the negative repeat even if the longer check
passes. Independently solve for the common setup charge per
physical scan at which the original and shared calendars first
start to wait at 1.6 ns per phase.

## Why sharing can remove the wait

Number deliveries from one. Each is an interval of exponents
and a fixed depth. In pass 2 the CPU scans a three-bin interval
covering deliveries 2 and 3 for primes through \(2^{56}\).
Store each later hit at its original address and carry the
partially screened bitmap forward. In pass 3 skip primes already
covered. The remaining joins are for equal depth, and no two
consecutive boundaries can be joined on the same ordinal.
The [dispatcher](prime_norm_window_wheel_quarticdispatch.c)
uses four rows of 64 bytes, with values zero for already
covered, one for the current interval and two for a joint call.
With \(a=16,b=c=7\), the first seven ordinals of a block pair
3+4 and 5+6, the next nine pair 3+4, the last seven pair 4+5
and the remaining 41 use single intervals.

A joint call enumerates the concatenated interval for the
same prime. Splitting its hits at the original boundary, with
the appropriate offset, therefore recovers the two separate
lists. Every original prime and exponent pair occurs exactly
once. A mark is idempotent and independent of the order of
other marks. Read the completed bitmaps only at each logical
delivery and keep the original order within them. Inductively
the available survivors, unused earlier survivors, assigned
slots and skipped slots then agree for **every** possible
input. The 642,532 last quota remains in the shortage bound,
including the 11,029 unused places. No assumption of independence
between deliveries enters this equivalence.

### Cost at a cumulative boundary

Let \(B_i\) be the old cumulative CPU time through delivery
\(i\), in ns, \(w_i\) the number of exponents in that delivery,
\(\delta\) the phase price, \(d_i\) cumulative dispatch ns,
and \(x_i\) the calls joined across boundary \(i\). The new
cumulative cost is

\[
 B'_i=B_i+d_i+\delta w_{i+1}x_i-10000\sum_{j<i}x_j ,
 \qquad x_8=0.
\]

At a crossing boundary one extra interval has been scanned
early. After it closes, its phase cost is exactly the original
cost and one setup is saved. The formula charges all eight
prime generators. The [scheduler](prime_norm_window_wheel_quarticcoalesce.py)
evaluates both this identity plus remaining GPU work and a
forward simulation from counts per physical window.

Use the same padded counts as in the previous queue.
There are 1,910,518,917,159,838 padded 56-bit ordinals and
28,475,050,547,771,776 padded 60-bit ordinals. Actual counts
can be smaller. At cut 2, more earlier ordinals always cost
more. From cut 3 onward, an unused joint charge for 2+3 pays
for any single 3 needed when the actual earlier pass was
shorter. The bound applies to cumulative work through the
cut. In the measured-maxima sensitivity a
padded 2+3 costs at least a single 3. Only ordinals after
the fixed reserved count participate in further joins.
Each extra ordinal there adds nonnegative physical work.
All partial blocks use the same routing as the full block.

For the selected triple, the exact padded numbers of joint
calls at boundaries 3, 4 and 5 are 6,641,132,907,652,992,
2,905,495,647,098,177 and 2,905,495,647,098,184. For each
cut after startup require \(B'_i-B'_1\) no greater than the
time for the GPU slots strictly before it. The tightest ratio
of constant budget to variable phases is the permissible
price. Enumerating all 93,665 legal triples gives a unique
maximum **1.630837311627 ns**, set by release 6. Independent
integer arithmetic reproduced the selection. The original
cutoff was 1.560374277 ns. Among the 15 whole merges, even
the cheapest needs 307,962.42 years.

With the same fixed opening and reserved region, a separate
upper bound drops the 64-class restriction. At each of cuts
3 through 5, give the current joint calls all spare time
divided by the next interval's phase cost, capped at the
eligible count. Round down for integer calls. Induction makes
this an upper bound on achievable cumulative sharing. Every
prior share enlarges the current budget by one setup and
ignoring possible overlap only enlarges the choices.
The upper price is 1.634254225529 ns. At the integer limit
the attainable counts are 6,946,628,633,666,941,
2,955,866,876,904,163 and 3,189,946,874,925,493. Consecutive
counts fit disjointly in the 26,564,531,630,611,938 available
ordinals, so taking the outer counts from the left and
the middle from the right realizes the bound to the reported
precision. Other opening policies or different logical
deliveries require separate analysis.

## Calendar and limitations

| Phase ns | Prior years | Shared years | Saved | Shared M4 years |
| ---: | ---: | ---: | ---: | ---: |
| 0.8 | 294,381.78 | 294,381.78 | 0% | 163,544.18 |
| 1.6 | 296,748.23 | 294,395.16 | 0.793% | 257,574.80 |
| 1.8 | 316,022.84 | 311,838.58 | 1.324% | 281,082.45 |
| 2.0 | 339,530.50 | 335,346.23 | 1.232% | 304,590.10 |

At the primary price the first delivery costs 68.32 years,
the primary T4 work 294,320.58 years and the remaining
charges 6.26 years. These sum to a lower bound for the
same first release, fixed slots, square rate and serial
charges. The new schedule attains it, saving 2,353.07 years
or 1.00799×. M4 work decreases by 4,184.26 years. Against
the earlier 304,639.45 years before the two-row change the
combined model saves 3.363%. At 1.6 ns the setup budget at
which the original queue first starts to wait is 9.358805 µs
per call at cut 6, compared with 10.400892 µs for the new
queue at cut 4. Both thresholds were checked one ns on
either side. Faster screening can leave both GPU schedules
fully occupied.

The repeated census gave 9,306,635 TF17 and 8,790,679 TF18
survivors over the 26 bins. The three conditional scores
reproduced .500083251, .500073274 and .500073960. The common
schedule uses 2,181,282 slots and 725,134,745,200,166 primary
squares. Actual deep survival and prime probability remain
open. A 1% reduction in the assumed prime rate still brings
the score to .496600. Neither this result nor the prior GPU
benchmarks establish sustained timings or a qualifying prime.

## CPU checks

The dispatcher passed 194 length checks, 983 mixed-depth
cases and four invalid-route checks. Five physical partitions
matched scalar results on 970 complete rows including positive
controls with 475 and 496 hits. All 1,680 matching-depth
intervals met the budget in each run. The largest observed
fractions were .654695 and .787469. Measured maxima plus
full setup gave identical calendars across policies at
294,405.15 years in the first run and 294,401.07 in the
repeat. In that comparison, the GPU already stayed busy
under the original policy.

| Test | Depth | Panel 1 saved | Panel 2 saved | Wins | All direction checks |
| --- | ---: | ---: | ---: | ---: | --- |
| Initial | 56 | 4.268% | 2.359% | 29/32 | yes |
| Initial | 60 | 0.823% | 1.307% | 25/32 | yes |
| Repeat | 56 | 1.534% | 2.848% | 26/32 | yes |
| Repeat | 60 | 1.147% | −1.109% | 18/32 | no |
| Held out | 56 | 2.159% | 2.406% | 28/32 | yes |
| Held out | 60 | 1.327% | 1.500% | 24/32 | yes |

The longer check used 1,024 distinct fresh primes. Times
in ns per prime for its two panels were 58,387.57 to
57,126.95 and 59,273.68 to 57,847.66 at depth 56, and
54,073.36 to 53,355.71 and 54,710.33 to 53,889.77 at
depth 60. The weakest held-out half or lead-order saving
was .629%. The short repeat had a negative half and a
negative lead order on its first 60-bit panel and all
directions reversed on the second. Repeated chains share
inputs. These local timings support a modest CPU gain with
observable variability. The elapsed saving depends on the
pricing assumptions above.

### Offline reproduction

Run with the project Python environment including NumPy and
FLINT and the local CUDA receipts. The second invocation
uses the fixed longer sample. Each compiles its native check
in a temporary directory.

~~~sh
rtk proxy nice -n 19 python -B prime_norm_window_wheel_quarticcoalesce.py
rtk proxy nice -n 19 python -B prime_norm_window_wheel_quarticcoalesce.py --confirm
~~~

The original calendar and census used 10.27 CPU seconds,
10.59 wall seconds, and 89,718,784 bytes peak RSS. The
first separate paired test used 1.00 CPU second. Integrated
replay used 11.12 CPU and 11.64 wall seconds with the same
peak RSS. The held-out check used 4.90 CPU and 5.20 wall
seconds with 69,238,784 bytes peak RSS. Other development
checks included short replays and compilation. All heavy
commands used a single low-priority CPU thread. GPU timings
came from the preceding archived assignments.

Once all later releases are hidden, the next route to a
lower elapsed time at the same hardware price is to reduce
the primary square count or the price of a full square.
Any proposed speedup must be repriced against all eight
delivery deadlines.
At the primary screening price, delivery four starts
to delay the GPU below 12.643422850 ms per square,
a 1.29054% time reduction from the slower new input.
