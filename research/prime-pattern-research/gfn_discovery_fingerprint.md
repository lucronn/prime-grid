# Six products for the final screening comparison

## Protocol before the grid replay and timing

Replace the 5,350 last products at each passing position in the
[cached grid](gfn_discovery_grid_t4.md). Retain the seed powers,
220 common products and 859 pairs, eligibility mask and full
confirmation. Precompute 170 transformed single operands. This
test changes the cost of going deeper on the same candidates.

* Check the cyclic error at reduced widths and on physical
  83-bit inputs, including large omitted carries. Compare all
  matching comparisons with independent integer arithmetic.
  Exercise wrap at zero and both sides of the bucket and bitmap
  boundaries. Keep the old heads, 32-bit bitmap and 12-bit links.
  Require shared memory below 32 KiB. Verify both pair batches,
  their transition, all indices and the aliasing schedule.
* Replay the archived 41-bit window of 8,192 positions on both
  arms. Require the 6,482 distinct hits and sorted hash. At
  71 through 83 bits multiply every d by five, outside the
  candidate strip. Use the existing positive and negative root
  fixtures and false confirmation. Require every small pass set,
  accepted hit and exact key digest to match the integer reference.
  Confirmation counts may differ. Preserve original-grid 43-bit
  outcomes and reserved tags. Use offline one-thread host replay
  under undefined-behavior checks and the sm_75 frontend.
* Compare on a free T4 only after the replay passes. Use two
  shuffled schedules seeded 20261222581 and 20261222582,
  one window per width 71–83 plus another at 81, 82 and 83.
  Put the second 83-bit window entirely above the old cutoff
  k = 5·2^58, up to 2^61. Use the earlier warmup and ABBA or
  BAAB paired orders alternating by window and run. Include all
  setup and hit checking as in the earlier tariff. Require at
  least 5% lower pooled elapsed time and both halves faster
  before requesting replication. Report peak, by-order and
  by-width prices. Require two independent device runs for
  transfer. Price absolute rates and the paired ratio against
  the adopted allowance, including setup, two screening reserves,
  arithmetic, proof and retries. Report .99 and .95 yield stress.
  Each run is supervised at zero balance. No elapsed credit from
  static instruction counts, host timing or one device.

## Modular identity

Take B = 2^32. Write x and y for two cached ordinary Montgomery
words viewed as integers. The reference key represents xy/R
modulo q, where R = 2^87. The opposite key carries a minus sign.
The comparison is therefore xy + x′y′ ≡ 0 modulo q. Define
u = y q⁻¹ mod B⁴, with the **positive** inverse. Write xᵢ and uᵢ
for their base-B words. Compute only

    T = sum_{i+j=3} xᵢuⱼ + sum_{i+j=2} floor(xᵢuⱼ/B) mod B.

The first sum uses three low words and the second three high
words. The omitted real part E in xu/B³ modulo B is the sum
of three fractional parts, (x₀u₁+x₁u₀)/B² and x₀u₀/B³. The
latter three products together contribute at most
2(1−1/B)² + (1−1/B)²/B < 2. Thus 0 ≤ E < 5.

At a match write xy + x′y′ = hq. Then xu + x′u′ ≡ h modulo B⁴.
Even with all inputs below 2q, h < 8q < B³ at the tested widths.
Consequently D = E + E′ − h/B³ is integral and −1 < D < 10.
The right probe r = −T′ therefore satisfies r−T ∈ [0,9] modulo B.
Clearing the lowest bit at insertion widens the possible difference
to [0,10]. This argument covers zero and composite q too. All
candidates passing that comparison still undergo the exact
power check.

The link stores 20 bits below the 11-bit bucket and drops the
last bit. The bitmap selects the next five bits after the bucket.
The interval [r−10,r] intersects at most two consecutive bitmap
positions and two consecutive buckets cyclically. Test one union
mask when the bucket agrees. Otherwise walk each head once.
The final check subtracts the reconstructed even word with
unsigned wrap. The argument needs no distributional assumption
on tags. The number of extra hits is a timing question.

### Host comparison before measuring the new schedule

Use the serialized sm_75 stages on a single priority-19 M4 thread,
with ordinary Clang -O3, after the undefined-behavior controls.
Take the first 8,192 positions from every frozen primary window
of widths 71, 75, 79 and 83, including both 83-bit windows.
Warm once per arm at the earlier 81-bit starting point. Run the
paired order for each, then take the reverse order on a second
pass. Require identical gates and hits across arms, repeatable
checks within each arm, and independent gate reconstruction.
Report both process CPU and elapsed time. A CPU gain below 5%
would warrant a fresh arithmetic cost audit. Any GPU estimate
still requires hardware measurements.

The first host measurement saved 43.94% CPU time on five windows.
For the replication use all 16 fresh starts from the second
schedule, keeping 8,192 positions each, both orders and the frozen
kernel sources. Check the same counters and compare each width.
The wall clock was noisy on the low-priority thread in the first
pass. Keep both clocks and the original CPU criterion.

## Implementation and validation

The [trial](gfn_discovery_fingerprint_t4.py) reuses the original
cached kernel, 119 seed powers, graph, pass list, eligibility bitset,
and independent confirmation. The [new kernel](gfn_discovery_fingerprint.cuh)
uses a 1,418-word staging area. The initial 397 three-word slots and
54 converted column singles need 1,407 words. The two batches of
318 row pairs read the original operands before the block barrier.
Keep one pair per participating thread while consuming 583 probes.
After a second pair of barriers the retained pairs service 2,092
probes. Only 116 row singles occur, in slots 1, 2 and 6 through 119.
Thus the row layout needs 4·116 + 3·318 = 1,418 words. With the
2,675 links, 2,048 heads and 2,048 bitmaps the shared arrays occupy
32,756 bytes. Occupancy and register pressure on a T4 remain open.

The positive inverse starts at 2−q, correct to 44 binary places
since q≡1 mod 2²². Two Newton steps give the 128-bit inverse
with unsigned wrap. Each final comparison needs 3 low and 3 high
word products. The 170 single conversions, extra carries, false
tags, memory and barriers are all charged in the timed executable.

The [independent replay](gfn_discovery_fingerprint_check.py)
compared the six-product expression with full products minus the
discarded terms. It grouped all 403,859,536 matching quadruples at
five reduced moduli, including 33, and checked 8,192 physical pairs.
For q = 9,671,406,547,909,834,033,856,513 put
x = 5,513,676,456,031,702,047,229,416,
x′ = q−x and y = y′ = 9,070,170,955,155,534,295,512,946.
The left tag is 2,976,832,061 and the probe is 2,976,832,070.
Both bounds 9 and 10 are attained. Let x = 1, x′ = q−1 and
y = y′ = (2¹²⁸ / s) mod q for s = 1, 2,048 or 65,536. These
exercise wrap, a bucket crossing and a bitmap crossing.
The [serialized CUDA control](gfn_discovery_fingerprint_preflight.py)
required a lookup and an exact rejection at each of those four
edges. The host timing samples use different starts.

The 41-bit control found all 6,482 eligible hits among 600 passed
positions. The sorted hit fold is 9fa49b69a5d58c21. The fingerprint
arm made 6,488 exact checks versus the archived 6,483. Across
the 13 synthetic 71–83 bit controls, 4,022 positions led to 99
checks, including 26 planted hits and 13 planted false lookups.
The remaining 60 were rejected by confirmation. The exact key
digests and pass and hit sets agreed in all 14 windows. The
[receipt reader](gfn_discovery_fingerprint_receipt.py) compares
confirmation counts across repeats of one arm and exact output
sets across both arms. Two synthetic full reports passed, 46
damaged reports and two slower-half controls failed. Two paired
groups passed and 32 damaged groups failed.

An isolated Clang sm_75 comparison emitted 125 PTX instructions
for the existing product and tag and 31 for the six-product tag.
Both kernels read a single pair of operands from global arrays
and store one 32-bit tag. The latter reads the transformed operand
directly, excluding its preparation. This diagnostic excludes
the shared-memory schedule, lookups and full confirmations. It
used 2.81 CPU seconds and 75,759,616 peak resident bytes.

## Host measurements

The [serialized comparison](gfn_discovery_fingerprint_host.py)
ran on one low-priority M4 thread. Each distinct window contributes
four timed passes per arm across the two orders. In each window
the pass set matched an independent sieve and direct powers.
The fresh windows include one 83-bit interval above k = 5·2⁵⁸.
All proposals at these widths used the synthetic multiplier 5d.

| Quantity | Initial | Fresh starts |
| --- | ---: | ---: |
| Distinct windows | 5 | 16 |
| Distinct raw positions | 40,960 | 131,072 |
| Passed positions | 1,550 | 4,922 |
| Cached / fingerprint checks per set | 7 / 31 | 15 / 61 |
| Hits | 0 | 0 |
| Cached process CPU seconds | .953806 | 2.862726 |
| Fingerprint process CPU seconds | .534720 | 1.631862 |
| CPU saved | 43.938285% | 42.996221% |
| CPU speedup | 1.783749× | 1.754270× |
| Cached wall seconds | 2.40220109 | 21.10008166 |
| Fingerprint wall seconds | 1.01232663 | 13.67413341 |

Process CPU covers the call including list checks and pass hashing.
The internal wall counter ends after hit verification, ahead of
the extra pass-list audit. The second run used less CPU in all
32 window/order groups with ratios .536199–.616856. Elapsed time
improved in 26 of 32 groups. Contention on the low-priority CPU
makes elapsed ratios especially variable. Both panels used the
same implementation and compiler. GPU occupancy, divergence,
memory traffic and pricing need separate measurements.

## An 83-bit quota with the original candidate pool

The [depth calculation](gfn_discovery_fingerprint_depth.py)
extends the [42-bit prefix bounds](gfn_discovery_prefix42.md)
from L = 5·2⁵⁸ to H = 2⁶¹. Draw k uniformly on [L,H), thin
with probability L/k and count q = 1+2²²k prime. With seed
202612225383 and 262,144 proposals there were 205,782 retained
and 7,186 counted. The sample uses only progression primes,
without testing any candidate in the new range. Each counted
position passed an independent FLINT prime test. The Chernoff
upper count at exponent 32 is 7,886. The sampled sum controls
all prefixes at once by charging every such prime as compatible
with every candidate.

Since −log(1−1/k) ≤ 1/(k−1), the extra negative log survival
is bounded in the model by

    (H−L) · 7886 / ((L−1) · 262144) ≤ .018049621584.

Combining with the old 41·18278/(2²⁰−1) leaves mean survival
at least .480594245886 at each of 22 sampled ranks. The union
debit 4 exp(−27) + exp(−25) + 23 exp(−32) is below 2.17·10⁻¹¹.
The independent draw and conditional deep-survival assumptions,
prime-density calibration and incident model still apply.
The replay reconstructed both phase sums, all quotas, the
50,000 expected spare slots at each rank and the original costs.

At 2³⁹ windows, nominal 1,576,355 primaries and 3,140,197 retry
grants give .500089047219063 against target .500088989126348.
One less gives .500088826769978. At .99 and .95 relative yield
the same target takes 1,592,278 and 1,659,325 primaries.
For the nominal change an independent Decimal subtraction gives
841.265343 fewer T4-years of powers and 29.600250 fewer years in
other nonscreen costs, including the additional sampling day.
The increased number of windows matters. At the earlier peak
86.546788 ms per window the deeper model costs 95,891.351392
T4-years. At a hypothetical half-rate time it costs 94,713.599445.
Both figures charge .353919623 seconds per 64-window batch and
1.25² on timed work. These are conditional projections only.

| Total saving vs 95,750.485438 | Required upper time per late window |
| ---: | ---: |
| Break even | 81.371039 ms |
| .5% | 63.780542 ms |
| 1% | 46.190045 ms |

Every additional .1 second per batch lowers these thresholds
by 1 ms. Every 1 ms per late window costs about 27.217 T4-years.
The no-depth-change option also remains available if measured
rates improve only slightly.

## Reproduction and compute

Use the [offline command](gfn_discovery_prefix42.md#reproduction)
with the corresponding Python filenames. Run the independent
checker, then the depth script with --replay to regenerate the
42-bit phase sums. Pass --rate in seconds and --extra-setup in
seconds per batch for alternative prices. The default half-time
scenario is hypothetical. Run the host comparison first without
flags and then with --replication. An optional --source points to
the primary archive's source folder and must pass the manifest.
The [supervisor](gfn_discovery_fingerprint_t4.py) uses the same
environment with google-colab-cli==0.8.1 added. No arguments
preflights the primary. Use --replication for the second schedule.
Only --run followed by the corresponding manifest requests a
supervised zero-balance T4. Verify release and the report via
--verify ATTEMPT before interpreting a trial.

Primary manifest
7a059069ec6b715a9e22da0d96075fe17630d05503346bf3126e548bf87f9133.
The assignment request fc215e315fc343b0979d08ad898c4485 returned
Service Unavailable before assignment. Release reconciliation
took the recorded interval to 65.890633 seconds. The archive
matches all source hashes. The ledger shows zero metered CU and
zero assignments at release. The subsequent live meter was idle.
Device results remain outstanding.

| Local check | CPU seconds | Peak resident bytes |
| --- | ---: | ---: |
| Cyclic bound | .76 | 29,179,904 |
| Depth with complete prefix replay | 20.39 | 290,226,176 |
| Standalone primary preflight | 14.16 | 162,824,192 |
| Preflight and supervised request | 16.96 | 163,233,792 |
| Synthetic report replay | 7.99 | 94,502,912 |
| Initial host run including compilation | 6.64 | 140,771,328 |
| Replication including compilation | 8.86 | 141,066,240 |

Development and auxiliary checks used additional CPU time.

### Scaled seed and prefix test protocol · December 22

Use the frozen primary grid and compare its fingerprint arm against
a separately generated variant. Start the two seed groups from
raw scaled integers and charge the correction, replacement product
graph, barriers and every exact confirmation. Preserve the archived
files. The [prefix builder](gfn_discovery_fingerprint_prefix.py)
checks the 5,350 formal monomials. Before timing, require CUDA
sm_75 syntax, a serialized undefined-behavior replay, all 6,482
archived hits, the independent key and pass digests on the same
14 controls and direct evidence of each false planted lookup in
both arms. A total of three checks alone can include an unrelated
match. Exercise a missing false lookup with a compensating count.
Use the archived 41-bit interval and synthetic 5d high windows.
Keep reserved tags and original-grid 43-bit outcomes sealed.

For a local cost check repeat the five paired host windows above,
two orders, with both arms using the six-product comparison.
Measure process CPU and wall time including all candidate and hit
checks. Require identical passes and hits, and repeatable checks
within each arm. A 5% pooled CPU reduction and gains in both
orders warrant a fresh host panel. Keep T4 credit conditional on
direct device replication, including the original timing gate,
absolute prices and setup. A host result alone cannot establish
the benefit of reduced warp work.

The first panel passed the CPU gate in all ten window/order groups.
For replication use the next seed 20261222583, 16 new starts from
the same schedule generator, and 8,192 positions per start. Check
against both previous schedules for overlap. Apply the 5% CPU
criterion again in a direct comparison against the fingerprint,
including both launch orders. Also compare the combined change
directly against the earlier cached code on those same starts.
Record wall time separately. Check for zero hits, repeatable
check counts and the independent pass hash in both comparisons.

### Why the new seed scaling preserves every comparison

Write H = 2¹⁸, N = 8H and R = 2⁸⁷. Decode a word z as z/R
modulo q. The [paired replay](gfn_discovery_fingerprint_scaled.py)
appends two 119-entry tables of three-word seeds, nine stops and
267 products to a copy of the archived grid. It checks the
original manifest before generating the comparison. The original
offsets still serve the control arm.

* Start 58 variables at p²·2²². After 20 squares each decodes as
  pᴺ·2^(−260H).
* For the 61 multipliers start at (md/2)⁸. After 18 squares
  each decodes as (md)ᴺ·2^(−95H).
* Start the spare at the Montgomery conversion constant R² mod q.
  Square 18 times with the first four doubling bits 0011 and
  all others zero. Four further squares in the shared graph
  produce the correction 2^((16·87+3)H) = 2^(1395H).

Each left key uses 159 variable occurrences. A right key uses
164 plus one multiplier and the correction on the common cube.
The shifts coincide since −260·159 = −260·164 − 95 + 1395.
Powers of two are units at every odd q. This preserves equality
even at composite q. In a sampled audit, multiply the reported
keys by 2^(41340H) and any planted tag input by 2^(−41340H).
No audit correction runs at ordinary positions. The conventional
full check still uses the original values.

Every raw word is below R/3, checked when building the table.
A plain lazy square satisfies x′ < q + x²/R. Since q < R/16,
R/3 is invariant. All radix-2²⁹ limbs stay below 2²⁹, so even
a column of six limb products and its carry fits in 64 bits.
If x ≤ 3q/2 + r, then x′ < 3q/2 + 2r²/R since 9q²/(2R) < q/2.
Starting at r = R/3 gives rₜ = (R/2)(2/3)^(2ᵗ), below q/2 by
t = 7 for q > 2⁴⁰. One subtraction suffices after either ladder.
The spare starts below q and its doubled squares preserve x < 2q
by q + 8q²/R < 2q.

The new level counts are 23, 17, 32, 32, 32, 13, 32, 25 and 61.
The schedule goes from 13 to 10 nonempty product warps and
from 220 to 267 scalar products. The ladders drop 119 conversions
and 122 plain squares but add 18 spare squares. The graph checks
all 5,350 monomials and common shifts before writing the trial
table. A separate direct-power check passed 519 terminal values
at three positions and rejected a changed input in each level.

### Scaled prefix measurements and limitations

The generated host comparison has payload digest
c64f39a28b9a22f498ef80413fb5a0c32af136a57bc7935f900c982f4e19e1e2.
The sm_75 syntax check and both serialized undefined-behavior
replays passed. The scaled prefix recovered 6,482 hits from
6,493 checks on the archived control. On the 13 high controls
it ran 105 confirmations, accepted all 26 planted hits and
explicitly rejected all 13 prescribed false lookups. Both arms
matched the independent pass, hit and full-key digests. The
negative control failed as required at seven total checks and
two hits when the specific false rejection count was zero or
two. The frozen GPU pilot still tests only the aggregate count.
Require the specific rejection counter in a subsequent device
validation before using that result to claim full plant coverage.

| One M4 thread | Fingerprint → scaled, initial | Fingerprint → scaled, fresh | Cached → scaled, fresh |
| --- | ---: | ---: | ---: |
| Raw positions | 40,960 | 131,072 | 131,072 |
| Gate passes per set | 1,550 | 4,869 | 4,869 |
| Checks per set | 31 / 26 | 70 / 64 | 9 / 64 |
| Hits | 0 | 0 | 0 |
| Process CPU seconds | .527016 / .489450 | 1.305152 / 1.202387 | 2.053509 / 1.092502 |
| CPU saved | 7.128057% | 7.873796% | 46.798285% |
| Elapsed seconds | 1.371933 / 1.260853 | 1.346925 / 1.240050 | 2.121341 / 1.168956 |
| Elapsed saved | 8.096613% | 7.934788% | 44.895428% |
| CPU wins by window and order | 10/10 | 32/32 | 32/32 |
| Elapsed wins | 6/10 | 31/32 | 31/32 |

The last column is a direct paired measurement. Both fresh
comparisons used the same 16 windows, compiled separately.
Scaled CPU time varied between those two binaries. On the combined
comparison the CPU ratio ranged from .445774 to .576987. The
synthetic 5d benchmark exercises different key distributions
from a production d screen. Device occupancy, timing, absolute
peaks and transfer to production inputs remain unmeasured.

Run [the scaled comparison](gfn_discovery_fingerprint_scaled.py)
with --time and then --replication under the offline command above.
Either accepts --source with the archived primary source directory.
The first run used 20.05 CPU seconds and 167,182,336 peak resident
bytes. The second used 21.32 CPU seconds and 168,427,520 bytes.
Both totals include compilation and the control replay.

### How much of the total can screening change?

For the fixed schedules the full modeled costs in T4-years are
affine in the raw late-window time t in milliseconds. Keep the
historical setup of .353919623 seconds per 64 windows, the
two 25% allowances, the same candidate yield and all recovery,
proof and other expenses. With Y = 31,557,600,000 milliseconds,
use the expression

    total(t) = total(86.546788) + (W − 2²⁶) · 1.5625 · (t − 86.546788) / Y.

| Depth | W | Total at historical time | Total at zero timed cost | Maximum reduction vs incumbent |
| --- | ---: | ---: | ---: | ---: |
| 82.232432 | 322,930,246,719 | 95,750.485438 | 94,366.965326 | 1.444922% |
| 83 | 549,755,813,888 | 95,891.351392 | 93,535.847497 | 2.312926% |

These ceilings apply to the two displayed schedules. A 5% reduction
at the old peak gives 82.219449 ms, costing 95,773.576198 at 83
bits. This passes the pooled rate threshold for replication if both
halves improve, but the cost exceeds the incumbent. A full 1%
saving there needs a 46.629972% reduction. As a sensitivity check
only, imposing the combined CPU and elapsed ratios separately
on the historical T4 peak gives 46.044375 and 47.691237 ms,
straddling the 46.190045 ms requirement. Neither is a GPU timing.

The [depth chooser](gfn_discovery_fingerprint_optimum.py) checks
the incumbent and 13 successive sixteenth-bit cutoffs through 83.
It fixes the 15 full blocks and final rank 3,418,894, evaluates
the recovery model at each crossing and its predecessor, and
bounds interior power costs from the two verified endpoint sums.
At the historical price it selects 82.4375 with 1,587,112 jobs
and 3,161,574 grants for a ceiling of 95,736.595063, a .014507%
nominal saving. An additional common 25% timed-work margin
selects the incumbent again. Requiring one depth to work in
both margin cases gives sufficient raw limits of 63.731355706 ms
at 82.6875 for .5% and 46.190044924 ms at 83 for 1%.

The model bounds the grid's extra nominal cost by 1.176432
T4-years within this fixed policy at a constant window price.
The lower comparison uses the [necessary job count](gfn_discovery_depth_floor.md)
and concavity of the distinct sum and unrounded retry count.
The upper comparison uses the maximum per-job cost, the
observed excess over the endpoint chord and the second derivative
over half a grid step. This measures grid resolution only.
Run the chooser with the offline command, repeating --rate for
alternative raw seconds per window and using --extra-setup for
additional seconds per batch. The default run used 3.25 CPU
seconds and 75,792,384 peak resident bytes.

## Replicated T4 result · December 22, 2026

The original six-product [screen](gfn_discovery_fingerprint.cuh)
cut elapsed time by **18.948519%** against the cached implementation
on the two frozen samples. Both methods used the original prefix.
Each trial passed the advance rule. Changing the late screen alone
reduces the modeled budget by **258.533779 T4-years** at the existing
depth. Using the nominally cheapest of 14 depths raises the projected
reduction to **338.494191 T4-years**, or 0.353517% of the prior
95,750.485438. The second part depends on how the assumed prime
rate changes with depth.

### Measurements and controls

The [primary and replication](gfn_discovery_fingerprint_t4.py)
used separate free T4 assignments. The 32 aligned windows,
each 4,194,304 positions wide, are pairwise disjoint. Each window
has two timed passes per method in opposite order. Measurements
within an allocation share a GPU. Distinct physical device identities
were not recorded. The [receipt checks](gfn_discovery_fingerprint_receipt.py)
recovered both clock totals and compared the actual lists and digests
through the host and device controls.

| Measurement | Primary | Replication |
| --- | ---: | ---: |
| Distinct positions | 67,108,864 | 67,108,864 |
| After the small prime mask | 8,354,684 | 8,354,104 |
| Positions passing the gate | 2,506,149 | 2,509,504 |
| Cached exact confirmations per set | 6,747 | 6,799 |
| Fingerprint exact confirmations per set | 37,164 | 37,257 |
| Cached elapsed s | 2.382241965 | 2.505067421 |
| Fingerprint elapsed s | 1.934064217 | 2.027172435 |
| Time saved | 18.813276% | 19.077131% |
| First and second half saved | 18.974%, 18.643% | 18.998%, 19.158% |
| Cached first and fingerprint first saved | 18.473%, 19.156% | 19.026%, 19.128% |
| Timed wins | 32/32 | 32/32 |
| Slowest new over fastest old within a window, maximum | 0.841018 | 0.908467 |
| Time ratio after omitting any window | 0.811247–0.812720 | 0.805801–0.810918 |
| Setup s | 0.327564197 | 0.331695854 |
| Scored peaks in ms, cached and new | 82.214613, 66.233978 | 87.323774, 70.374079 |
| Including warmup in ms, cached and new | 110.614485, 73.734846 | 97.648949, 80.693103 |

| Bit width | Primary time saved | Replication time saved |
| ---: | ---: | ---: |
| 71 | 19.007% | 21.358% |
| 72 | 19.978% | 20.292% |
| 73 | 19.175% | 19.977% |
| 74 | 18.955% | 19.516% |
| 75 | 18.684% | 19.779% |
| 76 | 18.485% | 17.006% |
| 77 | 17.891% | 13.923% |
| 78 | 19.214% | 18.529% |
| 79 | 18.484% | 19.135% |
| 80 | 18.810% | 19.144% |
| 81 | 18.090% | 19.410% |
| 82 | 19.288% | 19.294% |
| 83 | 18.712% | 19.413% |

Pooled times were 4.887309386 and 3.961236652 seconds, giving
1.233784× screening throughput. The measured interval includes
zeroing, both launches, transfers of counts and results, and host
hit verification. Additional validation of full pass lists and
key hashes follows the timer. The gate, cached and fingerprint
kernels used 42, 74 and 80 registers, 17,412, 32,340 and 32,756
shared bytes, zero local bytes and 3, 2 and 2 resident blocks.
The 71–83 bit timings use 5d outside the candidate strip. They
had zero natural hits. Transfer to d, rare real output costs
and long-run throughput remain assumptions.

At 41 bits the original inputs gave 6,482 hits, with sorted
fold `9fa49b69a5d58c21`. Both methods recovered both planted
signs at all 13 high widths. Aggregate confirmation counts can
hide a missed false lookup. The [separate device check](gfn_discovery_fingerprint_controls_t4.py)
increments a counter only on the prescribed i=2, j=0 failed
confirmation at the designated position. Each method rejected
exactly one such lookup at every high width and zero at 41.
All 28 rows matched both timed trials on every counter and
digest except timing and the added counter. Missing and duplicate
rejection controls failed as intended. This instrumented executable
ran only the 14 small windows. Its time is excluded from pricing.

### Full search, proof and verification costs

The [price replay](gfn_discovery_fingerprint_price.py) takes
the larger of the worst scored fingerprint time and the old
86.546788 ms times the less favorable trial ratio. The former
sets **70.374079 ms**. Applying the combined paired ratio instead
would give 70.147454 ms. Preserve 0.353919623 seconds of setup
per started batch of 64, both factors of 1.25 on timed work,
the earlier 67,108,864 windows, and the preparation, sampling,
sorting, restart, proof and independent verification costs. The
late charge is 109.9594984375 ms per window plus setup.

| Nominal plan | Late price before reserves | Primary tests | Retry grants | T4-years |
| --- | ---: | ---: | ---: | ---: |
| Previous, 82.232432 bits | 86.546788 ms | 1,591,069 | 3,169,437 | 95,750.485438 |
| Matched cached, same depth | 87.323774 ms | 1,591,069 | 3,169,437 | 95,762.906185 |
| Fingerprint, same depth | 70.374079 ms | 1,591,069 | 3,169,437 | 95,491.951659 |
| Fingerprint, 82.6875 bits | 70.374079 ms | 1,582,313 | 3,152,037 | 95,411.991247 |
| Fingerprint, 83 bits | 70.374079 ms | 1,576,355 | 3,140,197 | 95,451.186252 |

At unchanged depth, comparison with the fresh cached peak gives
270.954526 years of savings. The smaller 258.533779 reduction
uses the historical bill. Both apply to the same 322,930,246,719
windows and exactly the same quota. Charging the largest grouped
ratio gives 74.496831 ms and 95,557.857172 years. Using the worst
warmup at every window gives 95,656.909569 years.

The [nominal grid](gfn_discovery_fingerprint_optimum.py)
selected 442,688,211,600 windows, the first count reaching
82.6875 bits. Its interpolated upper bill was 95,412.287614
years. An independent quota and cost calculation matched that
bound. Replaying the actual 42-bit cost keys at all 14 cutoffs
kept the same minimum and lowered this bill by 0.296367 years.
The two nearest competitors at 82.7500 and 82.6250 cost
95,412.990368 and 95,414.151418. At the common new screen rate
the additional 119,757,964,881 windows buy 8,756 fewer primaries
and 17,400 fewer retry grants. This reduces the conditional bill
another 79.960412 years. The two depths tie at 83.859191 ms
for a common new window time. The depth comparison assumes the
existing calibrated prime probabilities at each cutoff. For the
more conservative [fixed-calibration comparison](gfn_discovery_strike_cap.md),
70.374079 ms exceeds the 64.898153 ms needed to fund the entire
extension through 83 bits over the new screen at the old depth.

The additional sample verified 7,186 progression primes on
205,782 retained draws, giving the previous conditional mean
survival floor of .480594245886 across the 22 sampled ranks.
The 42-bit census reproduced all 3,603,715 shallow survivors.
The nominal rank limit is 3,418,894 with at least 50,000 expected
spare slots at each deadline. One fewer primary gives
.500088907146488, below .500088989126348. The quota search now
starts at the analytic lower bound and walks up to the first
crossing, since adding five jobs to that bound was insufficient
under .95 yield. The stress comparisons resize the primary and
retry counts to meet the same target.

| Relative prime yield | Tests | Grants | Modeled delivery | Previous years | New years | Saved |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,582,313 | 3,152,037 | .500089126765061 | 95,750.485438 | 95,411.991247 | 338.494191 |
| .99 | 1,598,296 | 3,183,799 | .500089041614109 | 96,701.955948 | 96,358.155142 | 343.800806 |
| .95 | 1,665,597 | 3,317,542 | .500089191181393 | 100,708.802557 | 100,342.822184 | 365.980373 |

Keep the chosen cutoff fixed under the stress comparisons.
Adding 25% to timed late work and 5% to arithmetic on both sides
leaves 323.837197, 329.400088 and 352.651213 years saved. Also
charging the slowest new warmup at every window leaves 41.156072,
46.718963 and 69.970089 years saved. At nominal yield and
ordinary margins the latter rate gives 95,638.136147 years.
Charging an extra warmup per batch instead gives 95,429.675413.
The worst grouped rate gives 95,502.342753. The preferred cutoff
varies with pricing. The fixed choice is the nominal grid winner.

### Receipts and reproduction

| Run | Attempt | Build s | Trial s | Through release s | Meter checks | Billed CU |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Primary | `84ec4bf36e7a41a3aaa3a6f4314124e0` | 6.520 | 5.505 | 22.124 | 6 | 0 |
| Replication | `360beb09240b449cabe1e42d01890e9c` | 6.450 | 5.771 | 23.111 | 7 | 0 |
| Controls | `174fd26539a84973b4b17c5a359ad4b0` | 6.277 | 0.634 | 27.846 | 5 | 0 |

Total estimated usage was 0.026796 CU. All three release meters
and subsequent checks were idle. On a low-priority M4 thread
the three supervised commands with preflights took 10.19, 10.80
and 10.20 CPU seconds. The final full inventory and pricing
replay took 14.90 CPU seconds and peaked at 379,174,912 bytes.
Separate receipt checks took 3.30, 3.37 and 2.29 CPU seconds.
The [price reader](gfn_discovery_fingerprint_price.py) pins all
three report digests, checks the live-source hashes against the
archived payloads, compares the controls and regenerates the
schedules. The original 43-bit band and five-set tags 7–15
remain sealed. Use the pinned offline environment with
google-colab-cli 0.8.1 for these receipt-only commands.

~~~sh
python -B gfn_discovery_fingerprint_t4.py --verify 84ec4bf36e7a41a3aaa3a6f4314124e0
python -B gfn_discovery_fingerprint_t4.py --replication --verify 360beb09240b449cabe1e42d01890e9c
python -B gfn_discovery_fingerprint_controls_t4.py --verify 174fd26539a84973b4b17c5a359ad4b0
python -B gfn_discovery_fingerprint_price.py --replay
~~~

### Independent cost difference

At nominal yield the first 15 deadlines have identical counts.
The last two sampled ranks are 3,229,167 and 3,418,894. Summing
only the removed slice of the sorted 42-bit keys, zero-based
[3,327,825, 3,336,581), gives 25,526,975,363,493,919,351,620.
The 8,756 little-endian signed 64-bit keys have SHA256
`fed5fc4e34d43fcaba28c36c16056ac993c8bd8fbc3bb3d5c698b585b91606a4`.
The new distinct and repeated upper sums are
2,886,185,164,422,078,216,563,373 and 2,936,479,028,753,713,444,352,373.

| Contribution to the nominal difference | T4-years saved |
| --- | ---: |
| Primary arithmetic | 497.308878 |
| Retry arithmetic | 3.309339 |
| Fees, job setup, bridge and exit | 17.616113 |
| Timed screening | −158.751621 |
| Screen setups, 5,044,736,529 to 6,915,954,731 batches | −20.985780 |
| Extra sampling day | −0.002738 |
| Net | **338.494191** |

The independent difference calculation reproduced
95,411.9912470822 against 95,750.4854382069. Its separate
42-bit replay used 9.40 M4 CPU seconds, peak 366,690,304 bytes.
The subtraction used another 0.92 CPU seconds. Both calculations
share the measured clocks, incident model, candidate census and
calibration assumptions.

The next timing comparison is the [scaled prefix](gfn_discovery_fingerprint_scaled.py)
against the measured six-product screen on new, nonoverlapping
synthetic inputs, with the individual rejection counter on
both sides. Require replication and absolute pricing before
combining improvements. The proving method and final independent
verification still apply to every potential discovery.

## Scaled prefix on the T4 · protocol before timing

Compare the original ten-level six-product screen (arm 0) to the
nine-level scaled version (arm 1). Both count the specific false
plant, require the two exact signed hits, and report the rejection
counter even in ordinary windows. Verify the old 41-bit interval and
all thirteen synthetic controls by independent integer arithmetic,
the serialized host trial and the device. Require identical sorted
pass lists and hit lists, matching key hashes on the controls,
repeatable confirmation counts within each method, and zero hits
on the synthetic timing panel. Repeat the first full gate on CPU.

Use the existing [schedule generator](gfn_discovery_fingerprint_t4.py)
at indices 3 and 4, seeds 20261222584 and 20261222585. Check all
32 starts for overlap with each other, the three previous schedules,
the grid trials, controls and warmup. Each run has 16 windows
of 4,194,304 positions using synthetic 5d at 71–83 bits. Alternate
ABBA and BAAB. Exclude the warmup from the main timing comparison.
Report setup, worst scored and warm-inclusive times, each half,
order, width, resources and both repetitions. Use the free T4
supervisor for one assignment. Require at least 5% pooled time
saved and a strict gain in each half before spending a second
assignment. Apply the same rule in replication.

At the existing 82.6875-bit depth and discovery probability, charge
the larger of the maximum new scored time and 70.374079 ms times
the worse of the two paired ratios. Charge at least .353919623 s
for every started batch of 64, raising this to the maximum observed
setup. Apply both 25% window reserves. Require a lower total than
95,411.991247 conditional T4-years before taking credit. Report
worst subgroup and warmup sensitivity if it passes. At unchanged
setup, a 1 ms reduction saves 21.915338 years. Even removing the
entire timed late screen at this depth could save at most 1.6165%.

### Scaled result · December 22, 2026

The [device comparison](gfn_discovery_fingerprint_scaled_t4.py)
passed arithmetic checks and missed the timing threshold. In
this trial the scaled version took **0.504632% longer**. It
won 15 of 32 paired timings and 4 of 16 window totals. Setup
took .323049533 s for the shared binary.

| Matched sample | Original six-product | Scaled |
| --- | ---: | ---: |
| Total seconds | 1.885729204 | 1.895245191 |
| First eight windows | .933861190 | .938644328 |
| Last eight windows | .951868014 | .956600863 |
| Original launched first | .944235209 | .949909620 |
| Scaled launched first | .941493995 | .945335571 |
| First repetition | .940884023 | .948444189 |
| Second repetition | .944845181 | .946801002 |
| Peak scored ms | 63.867836 | 64.733435 |
| Peak including warmup ms | 92.481200 | 79.470055 |
| Exact checks per set of 16 | 37,190 | 37,423 |

| Width | Scaled time change | Width | Scaled time change |
| ---: | ---: | ---: | ---: |
| 71 | +0.383% | 78 | +1.222% |
| 72 | +0.450% | 79 | −0.772% |
| 73 | +0.587% | 80 | −0.216% |
| 74 | +2.036% | 81 | +0.454% |
| 75 | +1.458% | 82 | +0.716% |
| 76 | −0.102% | 83 | +0.074% |
| 77 | +0.390% | | |

An independent summation from the archived rows reproduced both
totals and order assignments. Removing any one window left a
0.397074–0.589015% penalty. Dropping both 74 and 75 bits after
inspection left 1.639355925 versus 1.644564705 s. These are
sensitivity checks within one assignment. The observed difference
does not establish a general T4 slowdown. End this variant at the
first trial. Keep the measured ten-level implementation.

For 67,108,864 distinct positions the mask retained 8,355,291
and the gate retained 2,506,964, with zero synthetic timing hits.
The independent integer pass count and digest agreed on the first
full window. Both kernels used 80 registers, zero local bytes,
32,756 shared bytes and two resident blocks. The gate used 42
registers, zero local bytes, 17,412 shared bytes and three blocks.

Both arms reproduced the 6,482 archived hits at 41 bits in
6,488 and 6,493 checks. The thirteen higher controls took 99
and 105 checks. Each arm accepted 26 planted hits and rejected
the designated false lookup exactly once at each width. The
host replay agreed on every small control counter and digest.
Changing the rejection count to either other value in {0,1,2}
on each control row failed all 56 times. A separate replay of the
three earlier receipts preserved the 18.948519% original gain.

Manifest `e80bb88db8b3150c59f8b41e79a51dba8e1716d01ac6c30dcd896f221ee80649`.
Report SHA256 `946edd95845964d74c1ac4212607a4a903ef3cd826ceaba923d0da2b88dd39b0`.
Use the [pinned environment](gfn_discovery_prefix42.md#reproduction)
with google-colab-cli 0.8.1 for the offline receipt.

~~~sh
python -B gfn_discovery_fingerprint_scaled_t4.py --verify 0efd7c5055f64d2caf749927f289769d
~~~

Build 7.381271 s, trial 4.909472 s and 30.547877 s to verified
release. Six meter checks, .011201 estimated CU and zero billed.
A fresh account check returned idle. One low-priority M4 thread
used 9.51 user seconds during the supervised command including
preflight and receipt checks, peak 175,210,496 resident bytes.

### Where a full percentage point could come from

Hold the 82.6875-bit plan, recovery checkpoint schedule,
retries and all fees fixed. Use the [published primary step
count](gfn_discovery_signed_middle_price.py) and the two sums
in [the price subtraction](#independent-cost-difference). The
nominal bill for a new mixed step time t in milliseconds is

~~~text
95,411.9912470822 + 15,644.4871150080 × (t − 5.386190571241010).
~~~

The slope is 1,582,313 × 312,013,152 divided by 31,557,600,000.
Repricing both upper bills with the new mixed rate reproduced
the baseline and the 1% crossing at **5.32520295909 ms**, or
60.987612 microseconds saved per eligible step. A 0.1 ms saving
would cut 1,564.448712 modeled years, exceeding the entire late
timing allowance of 1,542.271733. These are sensitivity calculations.

The same last rank admits at most 812,599 [families](gfn_family_power.md#how-much-can-be-paired).
The smaller quota therefore still guarantees at least 384,857
disjoint pairs before dispatch constraints. Applying the
[private power allowance](gfn_family_power.md#required-arithmetic-improvement)
to these 769,714 jobs gives 40,990.199768 f − 458.305768 r
years saved before added overhead. Here f is the fraction of
common time removed and r is the price of a private product
in mixed steps. At r = 2, a 1% campaign saving needs f at least
4.563851%. Applying the measured plain-step rate to all paired
mixed steps would remove only 0.663213% of common time. This
comparison uses a conservative private allowance and assumes
pair availability. Prioritize a change applicable to every
mixed step, with independent exponent bits, before paying for
private products or paired scheduling.
