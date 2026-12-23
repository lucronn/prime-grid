# Pricing the parity screen on the T4

## Protocol before building the device program · December 22, 2026

Use the [5,350-key CPU comparison](gfn_discovery_parity_screen.md#measured-cpu-results)
to test pair reuse on the same geometry at target widths. The
prior allowance is .439390478066 s per late window, including two
25% margins. At a direct device rate of .15 s with .4 s of setup
per 64 windows, extending to 7W/4 could save about 1,015 T4-years
at matched modeled odds. At .30 s the proposed screen price would
be higher than the current allowance. W = 117,429,180,625.

1. Use identical 5d synthetic controls outside the campaign range
   for every large q. Preserve all original owner masks and the
   sealed 42-bit band. Check the first 8,192 raw positions of the
   known 41-bit band at the original multipliers. Require exact
   sorted pass lists, confirmations and sorted hit sets for direct
   and cached kernels. For all small checks compare all 5,350 keys
   at the first prime to independent CPU powers via a limb digest.
   Confirm the 6,482 original eligible hits by an independent
   sorted digest and check each hit on the host. Include planted
   signs and a false tag on all 13 high widths. Reject overflow.
2. Test the original 119 seed powers, 220 common products and
   either two multiplications per output or 859 reusable pairs
   with one final multiplication. Count setup, mask and Euler
   filter, tags, transfers and host output validation. Time audit
   fingerprints separately. Use the staged 438-slot layout and
   record registers, local storage, shared memory and occupancy.
   Require an offline compiler check, independent arithmetic
   replay and pinned program before a supervised free T4 attempt.
3. Use one full warmup in each arm, followed by 16 full windows
   in a shuffled order with ABBA and BAAB alternated. Generate
   a window of 2²² k positions in each 71–83 bit band and a
   second in each 80–82 bit band. The last band ends before
   k = 5 × 2⁵⁸. Use Python Random(20261222510 + run), runs
   0 and 1. Independently regenerate all small gates and the
   first full scored gate per run. Require at least 5% pooled
   reduction and both halves faster before a second attempt.
   Require both runs to pass to adopt pair reuse. Check both
   runs after release, with receipts, billed units and timing
   ceilings. Use a 150-second watchdog per free allocation.
4. Charge each arm at its slowest scored time over both trials,
   both historical 25% reserves, maximum setup once per started
   batch of 64 late windows and one extra preparation day.
   Include the warmup in a separate peak check. Compare at
   fixed and reselected depth with common earlier costs,
   including retries, proof and verification. Use the ten W
   multiples 1, 17/16, 9/8, 5/4, 3/2, 7/4, 2, 9/4, 5/2, 11/4.
   Retain all three matched delivery and density cases.
   Challenge with another 25% screen cost increase and 5%
   slower arithmetic. Require at least .1% total saving at
   nominal and .99 density against the old allowance and a
   positive saving under the combined common stress. Report
   the direct versus cached comparison separately. If the
   stronger time evidence raises the projected cost, show that
   as well. The estimate depends on throughput over much longer
   runs and on the existing prime and supply models.

## Decision

Use **95,767.681020 T4-years** as the new conditional estimate
for 50.008899% modeled delivery. Provision 1,591,069 primary
tests and 3,169,437 retry grants after 322,930,246,719
screening windows. This saves 26,996 primaries (1.668413%)
and 1,894.253970 T4-years (1.939603%, 1.019780×) against
the [previous plan](gfn_discovery_height_blocks.md#decision).
The cumulative change against the earlier [112,524.691365-year
GFN reference](gfn_discovery_survival.md) is 14.891852%
(1.174976×). This remains far beyond a one-GPU search.

**Attribution matters.** The previous late-screen price used
a transfer from a different 4,800-key layout with a different
exponent. Measuring the cached 5,350-key implementation and
keeping the depth fixed changes the projection to 96,481.882261
years, a difference of 1,180.052728. With that new price,
the deeper screen saves another 714.201241 years. A separate
comparison at the selected depth between the two matched
implementations gives **278.011796 years** attributable to
pair reuse (0.289458% of the direct budget). That comparison
overlaps the projected reduction above. The measured result
is a **17.231216%** saving in elapsed time on synthetic
screening windows. Full target primality tests and the actual
deep census remain open.

## Device computation and checks

The [planner](gfn_discovery_grid_t4.py) consumes the exact
[host graph](gfn_discovery_parity_screen.md#shared-products-on-the-actual-axes).
The [CUDA kernels](gfn_discovery_grid.cu) use a block of 320
threads per passing position and three 29-bit limbs. Both
arms do 119 seed powers followed by 220 products in ten
synchronized levels. Direct triples spend two products per
key. The cached arm inserts all columns with 223 shared
pairs, reclaims the column slots, then builds two sets of
318 row pairs for 2,092 and 583 probes. Total modular
products for key generation fall from 13,419 to 8,928.
The measured comparison includes the associated memory and
synchronization changes. A set bit in a 32-bit bucket mask
schedules a linked-list lookup. Full tags schedule independent
whole-base confirmations after the original ownership mask.
The 12-bit link indices accommodate both axes. An overflow
or chain error invalidates the window.

For \(N=2^{21}\), the only possible odd prime divisors
of \(C^N+1\) satisfy \(q=1+2^{22}k\) by the exact order of C.
The first filter removes small-prime multiples. Two is a
quadratic residue at these primes, so an inverse base-two
Euler test retains every such prime in the late range. The
specialization takes 21 final squares after the inverse
prefix, with \(2^{48}\le k<5\cdot2^{58}\), \(q<2^{83}\).
The initial prefix is at most 64 and the high-band seed
fits below q. Each raw square with optional doubling stays
below \(2q\) by the [existing reduction bound](gfn_inverse_gate.cuh).
The final comparison normalizes once and uses the computed
Montgomery unit. The 41-bit control uses the original
forward Euler chain with the shorter exponent.

Column values can span 90 bits, exceeding the 87-bit radix R.
The kernel splits \(x=x_0+Rx_1\) at that radix. Converting
\(x_0<R\) with the reduced \(R^2\) multiplier satisfies
the input product bound \(<Rq\). The converted high part
gets one more multiplication by \(R^2\) in Montgomery form.
Adding the two outputs and subtracting q if needed gives
the canonical \(Rx\bmod q\). Each hit is checked again on
the host with independent double-and-add multiplication.

* The [local check](gfn_discovery_grid_preflight.py) compiled
  the complete CUDA unit with the Clang sm_75 frontend and
  serialized every phase under undefined-behavior checks.
  The original 41-bit check produced 1,006 mask survivors,
  600 Euler passes, 6,483 confirmations and 6,482 distinct
  eligible hits in 8,192 positions. Independent regeneration
  by [the integer reference](gfn_discovery_grid_reference.py)
  and a reverse join using GMP agreed on the sorted triples
  with fold 9fa49b69a5d58c21. The direct and cached paths
  agreed in every local and T4 control. A separate simultaneous
  layer replay verified all 74,900 keys in each layout and
  all 13 planted tags.
* Each high control sets the small multiplier to 5d before
  building its seed power, putting every tested base outside
  the search interval. At the first prime of each small high
  window a fixture exercises two real root signs and a false
  tag. Every reported positive passed independent host powers.
  The [receipt reader](gfn_discovery_grid_receipt.py) checked
  the small window key, pass and hit digests against independent
  integer arithmetic. For each full-window pair the worker
  compared the entire sorted accepted lists, reported hits and
  confirmation counts. The first full scored gate in each trial
  was regenerated on the host. The 42-bit target band stayed
  sealed. No ordinary high-window hits occurred, so the high
  throughput sample covers only the case with no natural output.

## T4 measurements

| Scored quantity | Trial 0 | Trial 1 |
| --- | ---: | ---: |
| Distinct positions | 67,108,864 | 67,108,864 |
| Passed small-prime mask | 8,355,059 | 8,353,734 |
| Joins | 2,513,925 | 2,512,065 |
| Direct confirmations | 6,770 | 6,908 |
| Direct seconds | 2.969609807 | 3.113014554 |
| Cached seconds | 2.463964422 | 2.570549812 |
| Savings | 17.027334% | 17.425705% |
| Paired wins | 32/32 | 32/32 |
| Direct peak seconds | .101424335 | .103937954 |
| Cached peak seconds | .085210355 | .086546788 |
| Setup seconds | .327260772 | .353919623 |

Over both runs the scored time fell from 6.082624361 to
5.034514234 s (1.208185×). The totals include two timed
passes per arm per window. There were **32 distinct
windows**. The 64 comparisons share windows, clocks and
devices within each allocation. Even the slowest cached
repeat over the fastest direct repeat in the same window
was at most .847352 across the trials. The four scored
peaks occurred in the 71-bit band. Including warmup raises
the worst direct time to .145643321 and cached to .108882316 s.

Both Tesla T4 trials reported 42, 78 and 74 registers per
thread for the gate, direct and cached kernels respectively.
Their shared storage was 17,412, 32,340 and 32,340 bytes,
with 3, 2 and 2 active blocks per SM. All three had zero
local storage. Explicit allocations total 43,060,952 bytes
per trial excluding the driver and context. The timer covers
zeroing, both launches, mask and output transfers, checks
and validation of all hits. Additional testing transfers
of every accepted k, pass-list sorting and key fingerprints
are outside the timed production path.

## Price and supply

The [price replay](gfn_discovery_parity_tariff.py) retains
the prior first \(2^{26}\) windows, 74.035672 T4-years.
At 11W/4 rounded up the depth is 82.2324316186 bits.
The exclusive k limit 1,354,467,625,534,488,576 stays
86,684,255,224,070,144 below the pre-existing [sign
sample limit](gfn_discovery_parity_depth.md#evidence-for-the-common-supply).
Thus all the prior nonnegative hazard and fourth moment
bounds apply. The 41-bit panel contains 3,692,511 unique
survivors. The conditional mean lower bound is 1,779,612.11.
The last nominal [height-block deadline](gfn_discovery_height_blocks.md#which-candidates-fit)
is rank 3,525,130 at 332,596,514 bits. The repeated and
distinct sums of heights are 528,896,692,233,466 and
528,885,389,587,982. The nominal schedule uses 16 blocks
with expected shortage bounded by 1.821389 slots. Both
reduced-density schedules use 17 blocks with a 1.935225
slot bound. These counts come from the ceiling of the
primary quota divided by 100,000.

The prior crossing routine matched a slightly earlier target.
The first price pass at 1,591,068 jobs gave .500088770717140,
below the latest achieved .500088791316051. Matching the full
previous score adds one job at nominal and .95 density.
The final comparison checks both neighbors at every depth.
Independent reconstruction agreed on the three quotas,
scores and prices. In the nominal case one higher gives
.500089207535460. The new modeled marginal probability is
about one in 2,274,945. That figure and the higher-coordinate
survival model remain assumptions.

Use \(1.25^2\cdot.086546788=.13522935625\) s per late
window, charging setup of .353919623 seconds per 64 windows
or partial batch. The 5,044,736,529 setups cost 56.576902
T4-years in addition to 1,383.520112 for the late windows.
The price includes one extra preparation day and the prior
sorting, recovery, checkpoint, proof, 164 replay and audit
charges. The largest nominal pilot estimate is 95,712.908179
years. The larger integration estimate determines the budget.
All three densities favor 11W/4 in the ten preregistered
comparisons for each measured implementation.

| Density | Primary tests | Retry grants | Delivery score | Direct years | Cached years | Saved vs prior |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,591,069 | 3,169,437 | .500088989126348 | 96,045.692816 | **95,767.681020** | 1,894.253970 |
| .99 | 1,607,141 | 3,201,376 | .500088975406221 | 96,997.100658 | **96,719.088862** | 1,910.458968 |
| .95 | 1,675,575 | 3,337,370 | .500246837910491 | 101,048.520100 | **100,770.508305** | 1,979.669764 |

Holding nominal count fixed at the latter two densities gives
49.660167% and 48.240593% modeled delivery. In the combined
stress the previous and proposed budgets both pay a 25% higher
late fee and 5% slower primary and retry arithmetic. The new
prices at the three densities are 100,660.170939, 101,657.532415
and 105,904.638733 years, saving 2,059.630549, 2,076.618332
and 2,149.172692 against their respective stressed comparisons.

**Startup sensitivity.** Charging the largest cached warmup
in every window gives 96,124.732424 years at 11W/4. Rechoosing
the depth gives 96,119.079971 at 5W/2. Charging one full
additional warmup at each batch on top of the nominal budget
gives 95,785.086735. The prior-depth tie at the measured
setup is .159339 raw seconds per window. The unregistered
maximum supported count of 343,597,383,679 windows gives
95,757.455074 as a diagnostic. No extra credit is taken.

## Break-even check on the extra depth

Both implementations chose 11W/4. The direct version already
budgets 26,996 fewer primary tests than the old plan. At this
depth the cache alone saves 278.011796 modeled T4-years. Both
prices use the slowest scored window per arm. The 17.231216%
measurement instead pools elapsed seconds across all repeats.

The [budget check](gfn_discovery_grid_breakeven.py) holds the
cached implementation fixed. At 80.860463 bits, 1,618,065 jobs
cost 96,481.882261 T4-years for a modeled score of .500088791316051.
At 82.232432 bits, that budget covers 1,603,133 jobs with
3,193,412 retry grants, costing 96,481.829564 years. One more
job costs 96,481.888764 years in total. This comparison includes
the 17th block when the number of jobs exceeds 1.6 million.

Solving for the prime probability per test at the larger affordable
quota gives a **0.931392% relative increase** over the shallower
probability to match its score. The assumed gain is **1.696712%**,
the ratio of the two bit depths minus one. A 0.752550% decrease
in the deeper rate alone exhausts this margin. At 99% of the
assumed deeper rate, reaching the reference score costs
96,719.088862 years, 237.206601 more than at the nominal shallower
rate. The main table applies the same density stress to both depths.

For the funded 1,591,069 jobs, a 0.025605% relative decrease in
the prime rate takes the score to 50%. Using the old probability
per test gives 49.425710% and restoring the old count then costs
97,365.761837 years. A separate timing sensitivity charges both
depths the same additional overhead per batch of 64. The deeper
plan requires 3,096,277,223 extra batches. Another 7.279218
seconds per batch consumes its 714.201241-year advantage.

### Check against previously observed eliminations

For each starting bit depth \(b=32,\ldots,40\), take all candidates
left by the original screen and extend its divisor limit to
\(\lfloor 2^{br}\rfloor\), where \(r=82.2324316186/80.8604628413\)
uses the unrounded depths. Each row starts after finishing all
preceding bands. The join verifies every hit by a whole-base
power and counts each eliminated candidate once.

| Starting bits | Before | Remaining at scaled cutoff | Before / remaining − 1 |
| ---: | ---: | ---: | ---: |
| 32 | 4,701,323 | 4,626,903 | 1.6084% |
| 33 | 4,568,948 | 4,496,882 | 1.6026% |
| 34 | 4,443,257 | 4,380,864 | 1.4242% |
| 35 | 4,328,003 | 4,257,857 | 1.6474% |
| 36 | 4,208,798 | 4,140,449 | 1.6508% |
| 37 | 4,095,349 | 4,023,820 | 1.7776% |
| 38 | 3,984,763 | 3,917,917 | 1.7062% |
| 39 | 3,881,392 | 3,817,331 | 1.6782% |
| 40 | 3,785,596 | 3,721,879 | 1.7120% |

The last cutoff is 1,759,965,884,928. A separate reverse join
checked 11,289 progression primes and reproduced all 63,717
distinct removals and the survivor mask. The rule predicted
3,722,437 survivors, 558 above the observed count. Full bands
reproduced the 36-, 40- and 41-bit masks.

Only composites can be removed by these small divisors. If any
primes exist in a panel, its prime fraction increases by exactly
the ratio in the last column. The nine panels share candidates
and use previously examined data. This tests the amount of
shallow thinning. The 82-bit survival rate, prime probability
in the height-ordered subset and long-run T4 rates remain open.
The 42-bit outcomes stayed sealed. The budget retains the
original modeled depth gain.

## Reproduction and resources

Use the [offline Python environment](gfn_direct_sass.md#reproduction).
The following commands check the archived observations and
their sources without allocating a device.

~~~sh
python -B gfn_discovery_grid_receipt.py
python -B gfn_discovery_grid_breakeven.py
python -B gfn_discovery_grid_t4.py
python -B gfn_discovery_grid_t4.py --replication
python -B gfn_discovery_parity_tariff.py --rate .086546788 --rate .103937954 --setup .353919623 --extra-day --details
~~~

| Attempt | SHA-256 of report |
| --- | --- |
| bfad31d1a02347529b1d222d361ffac6 | dc0c462a77ba122b3524bde9873a92aa9314c77c096501a8c93b807d4fcaf26e |
| 1f80d23fc3f94928b25c37ed11b4288f | 470271fdece8e9facfc994650ae03c3a1e303605552c1ec47f36230dacaa0496 |

Both supervised free allocations were released. Build, trial
and lease seconds were 5.547 / 6.717 / 21.743 and 6.708 /
6.974 / 22.448. The elapsed CU equivalent was .016204,
with **zero billed units**. A final check showed zero active
assignments, zero balance and zero CU per hour. The worker
had a 150-second ceiling for each run.

On a low-priority M4 thread the two local preflights used
5.16 and 5.15 CPU seconds with peak RSS 158,498,816 bytes.
The first serial build stopped after 2.25 CPU seconds because
the host needed a count-leading-zeros intrinsic. The local
replay now supplies that intrinsic. The two supervised
drivers including repeated local checks used 8.89 and 9.20
host CPU seconds. The final combined price and receipt replay
used 13.34 CPU / 13.53 wall seconds and 303,890,432 bytes peak
RSS. The independent height and price reader used 6.45 CPU
seconds and peak 311,296,000 bytes. Two earlier tariff runs
used 9.37 and 9.32 CPU seconds and the initial device-rate
replay used 10.00 CPU seconds. The independent key controls
and mutation checks used 7.84 CPU seconds.

The remaining late screen is about 1.50% of the total.
The [signed middle transform](gfn_discovery_signed_branch.md#compiler-results)
targets the much larger cost of the power chain. The next
decisive test is to compare actual elapsed time on longer
connected intervals, including carry, restart, parity and
independent arithmetic checks. The current evidence covers
only 4,780 of 332,504,890 connected steps on a known
composite timing input. No qualifying prime or proof yet.

