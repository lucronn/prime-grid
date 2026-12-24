# Can deferring a single admitted query per lane save warp work?

## Protocol fixed before replay · December 24, 2026

The [three-bit mask](gfn_family_four_filter.md) admits 4,291
of 171,200 synthetic queries. With 320 threads on 2,675
queries a lane has eight or nine opportunities to enter a
list. Keep that mask and every exact comparison. Save just
the first admitted query per lane and process it on a common
last iteration. Later admissions and all two-bucket queries
run immediately. No cross-lane exchange or shared allocation.

* Reproduce the published first and last position tags of
  panels 8 through 11 with multiplier 20, verifying both
  [prior digests](gfn_family_four_inline.md). Treat the
  positions as replay data. Use increasing insertion order.
  Compare immediate, one slot and a two-slot diagnostic.
  Count bitmap, head and link warp reads, bank service at
  each instruction and overflows. Allow ordinary broadcasts.
  Require at least 25% fewer issued reads and 10% less modeled
  bank service in each half of both samples for one slot.
  Check every matching pair against a sorted circular search,
  including duplicate tags, wrapping, empty and dense lanes.
  Deliberately drop an overflow and a deferred probe.
* A preliminary independent-query calculation gives 350.35
  versus 189.54 warp reads per position including bitmap loads,
  ignoring second-bucket passes. Compare with actual counts.
  This forecasts the work on limited samples under a model.
  Saving instructions on this lookup changes no screening
  classification or prime yield.
* Generate the single-slot CUDA join from the measured control.
  Reproduce the entire archived byte stream with a serialized
  host traversal at 320 lanes under UBSan. Check the sm_75
  frontend for 256, 320 and 384 threads, ten block barriers,
  32,388 shared bytes and no explicit local workspace. Report
  static changes at 320. Give no time credit before a matched
  device trial including setup and the entire screening path.
  Use just the released screen through 40 bits, existing synthetic
  cases, a single low-priority CPU thread and no device or cloud.

## One held query per thread

The [generated join and replay](gfn_family_four_deferred.py)
save the first admitted single-bucket query in each thread.
A slot holds its 32-bit tag and the original column index.
The empty index is 4,095, outside the 2,675 valid columns.
The bitmap still admits when all three marks match or the
low twelve query bits are below 12. In the latter case the
12-unit interval can cross a cell boundary. A bucket crossing
implies a cell crossing, so **both** lists always qualify.
Those queries run immediately, even across unsigned wrap.

For width $T$, split column $j$ uniquely as $iT+\ell$ with
$0\le\ell<T$. The lane $\ell$ computes that query once.
Partial final iterations skip out-of-range indices. If an
admitted query could occupy a slot and it is empty, record
the query and skip the walk. Occupied slots stay occupied,
so every later admission takes the ordinary path. After
$\lceil2675/T\rceil$ iterations every lane executes the
same final iteration and each occupied slot runs once.
The right-axis table is read-only throughout. Each admitted
query therefore visits exactly its original lists and uses
its original column for confirmation. Concurrent hit order
can differ. The archived comparison sorts hits before
checking them and the overflow flag still rejects a result
that exceeds capacity.

## Estimate and replay

For the main bucket alone, use the independent-query
[occupancy model](gfn_family_four_filter.md#predicted-and-observed-lookup-work).
Let $u_d$ denote the chance of admission and bucket size
at least d, including the 12/4096 bypass. The head probability
$p=u_0$ is about .02511951. At iteration $i$ starting at zero,
the probability of needing depth d immediately is
$u_d[1-(1-p)^i]$. A lane with n queries needs depth d at
drain with probability $(u_d/p)[1-(1-p)^n]$. For each warp
sum one minus the product of the lane miss probabilities
over depths, iterations and the drain. Add 84 first-pass
bitmap reads. This gives 350.35 reads per position for
immediate and 189.54 for one slot. The replay averages were
350.3984 and 189.9219 including one second-bucket pass.
The disparity between the independent model and shared
tables can vary with the data.

The [archived filter driver](gfn_family_four_filter_model.py)
recreated all first positions and the [index oracle](gfn_family_four_inline.py)
checked each matching pair by sorted circular search. Both
64-position digests matched the released samples. Each
half below covers 85,600 queries. The
[bank counter](gfn_family_four_cascade.py) charges one
service per distinct word in the most used of 32 banks
at each warp instruction. Price the same bitmap loads in
both arms, including the second bucket even though the
generated deferred path can bypass its bitmap.

| Positions | Panels | Immediate reads | One slot | Immediate bank service | One slot | Immediate overflow walks with one slot |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| First | 8–9 | 11,204 | 6,115 | 17,830 | 13,240 | 194 |
| First | 10–11 | 11,168 | 6,043 | 17,800 | 13,204 | 194 |
| Last | 8–9 | 11,422 | 6,061 | 17,963 | 13,130 | 178 |
| Last | 10–11 | 11,057 | 6,091 | 17,674 | 13,207 | 195 |
| Both | All | 44,851 | 24,310 | 71,267 | 52,781 | 761 |

One slot reduced modeled warp reads by **45.80%** and bank
service by **25.94%**. Both gates passed in all four halves.
The two-slot model reached 23,679 reads and 52,167 services,
with 36 overflows. The extra slot saved just 631 further reads.
All policies made the same 37,080 tag comparisons and found
the same four exact pairs. The separate dense fixture found
2,687 pairs including duplicates and wrapped hits across
all three widths. Suppressing either drain or overflow lost
required pairs. Empty lists gave zero admissions.

## Serialized arithmetic and static costs

At 320 threads, static sm_75 frontend sites rose from 2,464
to 2,497 and integer product sites from 543 to 544. Both had
90 loads, 50 stores and six atomic sites under the
[frontend counter](gfn_fourth_codegen.py). The generated
join at 256, 320 and 384 threads retained 32,388 shared
bytes, ten block barriers, a minimum-block directive of two
and zero explicit local allocation. Native register pressure,
spills, actual occupancy and elapsed device time require a
separate measurement. Dynamic control work and any cost
of keeping two values live are outside the read model.

The serial host kernel ran all 320 right-axis lanes under
UBSan. The [complete replay](gfn_family_four_wave.py) matched
all 27,080,216 archived bytes. The 4,858 real positions
above 32 through 40 bits reproduced 1,505,438 hits. The
41 synthetic windows reproduced 12,956 positions, 8,716 hits
and 8,985 probes. The complete replay SHA-256 was

~~~
4d7b5817c5df457d6cbf3681a0f511fdc403543f7759052a356bb8afc5d7f5fd
~~~

Use the pinned [offline environment](gfn_direct_sass.md#reproduction)
and run `gfn_family_four_deferred.py` with assertions enabled.
One low-priority host thread used 8.96 CPU / 11.26 wall seconds,
peak 173,735,936 bytes for the initial run. No GPU or cloud
allocation in this replay. The public 40-bit supply and its
4,093,353 unique survivors are identical. At a fixed depth
this scheduling change eliminates zero full primality tests.
The next check is a paired comparison of the entire screen
on identical inputs with both orderings.

## Device protocol before timing the new code

If the [paired preflight](gfn_family_four_deferred_t4.py)
passes, allow one automatically released, idle, zero-balance
T4 through the original free supervisor. Replay the synthetic
multiplier 20 on panel 8 with the unchanged mirrored orders.
Require matching outcomes for all 141 archived rows, including
every check, hit, output digest and pass list digest. Require
at least two active blocks, no local bytes on both joins,
at least 24 of 32 wins, at least 1% lower pooled time and
wins in both halves and both orders. Flag temperatures below
74 °C. Only a passing trial qualifies for the same replication
on panel 9. Preserve setup and full-job charges, the separate
proof and independent verification. Keep the campaign estimate
pending evidence on sustained speed and actual prime yield.

## First paired T4 result

The [raw panel 8 timings](gfn_family_four_deferred.txt) cover
16 distinct windows with 4,194,304 positions apiece, in two
mirrored visits per window. The synthetic multiplier is 20.
Both fourth-power implementations returned the identical
2,440,735 passing positions by count and digest and performed
52,747 exact checks per sweep. The full receipt matched all
141 archived rows after removing durations. Both kernels use
74 registers, 32,388 shared bytes and zero local bytes, with
two active blocks. The same gate, confirmations, launches,
copies and hit handling are timed. The separate setup took
.376173346 seconds. Full-list audit, controls and compilation
fall outside the scored intervals.

| Panel 8 | Immediate | Deferred |
| --- | ---: | ---: |
| Scored seconds | 2.225952405 | 2.002522947 |
| Wins in the 32 paired visits | 0 | 32 |
| Time ratio when this arm launched first, deferred / immediate | .910889 | .888491 |

**Time fell 10.0375%**, a throughput ratio of 1.111574×.
Savings were 10.0439% and 10.0311% in the two halves.
Dropping both visits for any one window gives savings
between 9.8953% and 10.1649%. The two visits share data
and a device. These are sensitivity checks on short runs.
Sensor readings were 1,365–1,530 MHz and 47–55 °C, below
the 74 °C operating threshold. The device trial passed the
short comparison. Sustained speed and performance on the
physical multiplier 4 past the released cutoff are open.

## Equal-odds cost analysis

The [pricing replay](gfn_family_four_deferred_price.py)
checks the timed rows against the [independent scorer](gfn_family_four_trio_score.py)
and sums integer nanoseconds for the same 14 width bands.
The [earlier method](gfn_family_four_filter.md#effect-on-a-search-at-equal-modeled-delivery)
uses the control kernel to calibrate each band. It includes
setup per started batch, incidents, primary and retry fees,
proof and independent verification. Both schedules use
the same 4,093,353 distinct public 40-bit survivors and
the same supply and prime-rate model. Rebuild all 49 choices
of depth at each yield. The two adjacent job scores bracket
the target of .500089126765061 at every depth.

| Panel 8 scenario | Immediate T4-years | Deferred T4-years | Deferred depth | Fewer primary tests | Saving |
| --- | ---: | ---: | ---: | ---: | ---: |
| By band | 92,053.398 | 91,899.291 | 84.5625 | 2,293 | .16741% |
| Uniform stress | 92,088.862 | 91,940.064 | 84.5 | 2,297 | .16158% |
| By band, .99 yield | 92,966.949 | 92,810.800 | 84.625 | 3,472 | .16796% |
| Uniform stress, .99 yield | 93,002.885 | 92,852.325 | 84.5625 | 2,316 | .16189% |

Keeping the previous optimum of 84.4375 bits would save
145.451 T4-years in the first row, with exactly the same
full tests. Using the cheaper screen to check more possible
divisors moves from 372,254,930,210 to 405,946,879,917 windows.
This drops primaries from 1,547,383 to 1,545,090 and retry
grants from 3,082,621 to 3,078,064. The further net decrease
is 8.655 years. At nominal yield the new adjacent delivery
scores are .5000891102835175 and .5000893350895803.

For sensitivity let a fraction f of each measured price
difference survive on a sustained run. Every depth then has
an affine price in f. The earliest tie with 84.4375 occurs
at f = .178159 for 84.5 bits. This follows by checking each
competitor with greater savings per unit f, dividing its
initial excess price by the difference of the savings. At
one quarter and one half the measured benefit the optimum
is 84.5 bits. It saves 1,148 full tests and respectively
36.867 and 74.986 conditional T4-years. At f = 0 both
choices cost the same at any fixed depth.

These numbers describe a single fourth-power scenario
conditional on the [field GRH and rate assumptions](gfn_family_join_height.md),
screen supply, device prices and reliability. No new
primality label was used. The [separate working family](gfn_family_intervals.md#recount-of-the-existing-schedule)
has a 93,490.705158 T4-year estimate. Combining the two
would mix different input lists and price calibrations.

## Reproduction

Use the [pinned dependencies](gfn_direct_sass.md#reproduction),
one low-priority numerical thread and the two independently
reconstructed [census inputs](gfn_family_four_even_census.md#replay).

~~~sh
nice -n 19 python -B gfn_family_four_deferred_t4.py
nice -n 19 python -B gfn_family_four_deferred_t4.py --replication
nice -n 19 python -B gfn_family_four_deferred_price.py live.bin ranks.bin check-ranks.bin
~~~

The two offline manifests in order are

~~~
7ee61093d531921e02976bd47f67f261ad8ba7c0929040a124971a40ee9c2e94
41c9a0d5676dcb45c92d6007f63578883c8e0d00363b1ce2d334e7071780e251
~~~

Panel 8 used 21.47 CPU / 22.92 wall seconds in preflight.
The supervised run, including another preflight and scoring,
used 26.14 CPU / 50.13 wall seconds on the host. The T4
build took 9.370 seconds, the trial 7.897 seconds, and release
was confirmed after 26.061 seconds with zero metered compute
units. Offline receipt verification cost 6.22 CPU seconds.
The two census runs cost 6.77 and 6.90 CPU seconds, giving
byte-identical live lists. The first price replay cost 16.11
CPU seconds and adding the sensitivity check gave 17.21 CPU /
17.58 wall seconds. Peak resident use for all these local
steps was 425,984,000 bytes. The separate panel 9 preflight
took 20.05 CPU / 20.53 wall seconds. Its first launch check
found a busy account after the repeated preflight and stopped
before assignment, costing 20.71 local CPU seconds.

## Replication and pooled timing

When the account returned to idle, a fresh assignment
timed out in the initial watchdog handshake. The supervisor
released it after 47.430 seconds and verified zero metered
units. That attempt cost 24.60 CPU / 73.71 wall seconds
and produced no timing data. The recovery retained the
same manifest and free-account checks.

The [panel 9 trial](gfn_family_four_deferred_repeat.txt)
on a new free T4 ran the second set of 16 windows in the
prescribed mirrored orders. It reproduced all 141 earlier
outcomes, the same occupancy and memory figures as panel 8
and 52,875 exact checks per sweep in each fourth-power arm.
The immediate and deferred paths took 2.155130976 and
1.934816754 seconds. All 32 paired visits favored deferral.
Savings were 10.22% pooled, 10.18% and 10.26% by half,
9.41% when immediate ran first and 11.02% in reverse order.
Dropping one window at a time gave 10.11–10.33% savings.
Setup took .378673395 seconds. At 1,425–1,530 MHz and
38–44 °C, this test also ran below the thermal threshold.

Across the two trials, the timed screen used **3.937339701
versus 4.381083381 seconds**, down **10.1286%** or 1.11270×
throughput. An independent calculation paired consecutive
visits to the two fourth-power kernels within each window
and recovered every win and the same integer nanoseconds.
Each panel repeats its inputs in reverse launch order.
There were 32 distinct windows. These measurements include
the three-bit bitmap in both arms.

| Panel 9 scenario | Immediate T4-years | Deferred T4-years | Deferred depth | Fewer primary tests | Saving |
| --- | ---: | ---: | ---: | ---: | ---: |
| By band | 92,063.939 | 91,902.825 | 84.5625 | 2,293 | .17500% |
| Uniform stress | 92,097.615 | 91,950.112 | 84.5 | 2,297 | .16016% |
| By band, .99 yield | 92,977.490 | 92,815.028 | 84.5625 | 2,316 | .17473% |
| Uniform stress, .99 yield | 93,011.869 | 92,862.817 | 84.5625 | 3,477 | .16025% |

In the second nominal by-band comparison, keeping the same
depth saves 156.168 T4-years. Deeper screening adds 4.945.
The first cutoff change needs 39.659% of the observed
difference to transfer. If half transfers, both panels favor
84.5 bits, projecting 1,148 fewer primaries and 74.986 or
78.762 T4-years saved. These comparisons are within each
paired experiment. Adding savings from separately calibrated
experiments would double-count differences in throughput.

The repeat used 30.91 CPU / 66.76 wall seconds on the host
including preflight, with 10.117 seconds of compilation and
7.515 seconds of trial on the assignment. Idle release was
verified at 37.347 seconds with zero metered units. The
two-panel price replay used 19.28 CPU / 19.66 wall seconds.
The next measurement should warm the same device to at
least 74 °C and check sustained paired rates, including
the time spent on preparation and actual returned matches.
