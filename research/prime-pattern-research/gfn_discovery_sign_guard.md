# A bounded first pass for the full-power low-word join

## Protocol before the draw · December 21, 2026

The [host gain](gfn_discovery_sign_tag.md#matched-host-timings)
for using the low 31 bits has no uniform hash guarantee. Test
a different schedule. Insert the original full left keys in
the 2,048 chains by low tag and probe with the negative right
keys, as in the [device orientation](gfn_wave.cuh). Read at
most ten links for each right key. **Defer the entire position**
on any tag equality or any unfinished search. In the first pass
do no direct powers and emit no divisors, just one replay flag
per position. A flagged position goes to the full original
affine join, including regenerating every key. Include all
hits, output overflow checks and independent recovery there.

* Draw raw k uniformly with replacement from
  \([2^{48},13\cdot2^{56})\) using Python 3.12
  Random(202612219878). Keep the first 8,192 passing the
  original mask through 8192 and base-two Euler test. Keep
  every pass regardless of primality. Use the 391-ladder
  host graph. Compare high joins against a complete affine
  traversal and direct confirmation. Recompute all residues
  and traffic at draws 0, 4095, 4096 and 8191 separately by
  integer powers and histograms. Include the two archived
  [41 and 46-bit positive positions](gfn_theta_unit_screen.md#offline-checks-and-cost)
  outside the draw. Force a true match at the eleventh link,
  a false alias, exactly ten links, a maximum tag and crowded
  inputs. Require all hits and a bounded first pass.
* Test the actual high-band fraction needing replay below
  .011 by the lower-tail Bernoulli KL test. Measure the
  **incremental** charged visits as capped work minus the
  old work on nondeferred positions, subtracting zero on
  deferred positions because their old path is fully paid.
  Clip old chains at ten for this comparison in the direction
  unfavorable to the new rule. Use a fixed unit-mean test
  of the upper bound 6 extra warp steps per position at 32
  consecutive probes per warp, and 100 extra scalar links.
  For a bounded difference X with maximum M and proposed
  ceiling c, use the product of \((M-X)/(M-c)\). Allocate
  risk \(10^{-9}\) separately to each of these three tests.
  Report failures and leave any alternative threshold to a
  new experiment. Reproduce all three statistics independently.
* Compare the gross saving after repeat key generation to
  4,800 affine tags of three scalar wide products. Check the
  sensitivity in warps. Include flag storage, compacting,
  traffic, setup, additional launches and exact replay as
  unmeasured costs. No device or time transfer from CPU.
  Use a low-priority offline M4 thread and no candidate tests.

## Why a deferred position is safe

For \(q=1+2^{24}k\) put \(R=2^{87}, L=2^{23}\). The complete
reference uses the canonical keys \(Rx^L\) and
\(-R(16y)^{-L}\) modulo q. Every input is a unit after the
small-prime mask. A true strike makes the full keys equal,
hence their low 31 bits equal, even when q is composite.
Store the 11-bit bucket and the other 20 bits as in the
[ordinary probe](gfn_progression.cu). The right tag can be
formed by subtracting just the low words of q and the
canonical inverse. The host control uses the full right
representative to share its inputs with the affine control.

If a right probe has more than ten linked entries, the
nonterminal pointer after ten reads always flags the position.
Otherwise every entry in its bucket was visited and any tag
match flags it. Both the flag and the capped lengths are
invariant under insertion order. Each probe can read all ten
even if a previous probe already flagged. There is no need
to maintain a shared list of provisional hits, to test a
candidate before the flag is final, or to reason about which
ten keys were visible. A negative flag proves no divisors at
that position. A positive flag requires the entire ordinary
search and direct confirmation. A false tag can only cost
additional work.

At the device's 416 threads, a block-wide OR after traversal
would suffice. One byte per input in a full \(2^{22}\) window
is at most 4 MiB. One alternative is a list of 32-bit input
indices with worst-case capacity 16 MiB and an atomic counter.
A replay list may contain the whole window. The flag-rate
bound below is over all positions and supplies no bound on a
particular window. Replay needs the original output protocol,
including checking capacity, discarding incomplete results
and retrying. The [host audit](gfn_discovery_sign_guard.cpp)
evaluates the reference on **every** position for comparison.
It emulates the flag rule, without implementing a GPU queue.

## Draw and validation

The [driver](gfn_discovery_sign_guard.py) sampled 233,648 raw
positions. Of these, 29,267 passed the small-prime mask and
8,192 also passed the Euler test. No test of primality was
required to enter. The low-tag pass deferred **29** positions
(.35400390625%). Twenty-eight had an equal tag, one had a
long chain and none had both. The two sums below include the
full capped probe lengths even on flagged positions. The
reference clip applies only to the counters. Every affine
chain was traversed to its end and every matching tag checked.

| Draws | Index | Links | Warp steps | Probes over ten | Tag equalities | Direct hits |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| First 4096 | Low 31 | 11,519,599 | 1,188,647 | 0 | 11 | Deferred |
| First 4096 | Affine | 11,522,095 | 1,188,219 | 2 | 6 | 0 |
| Last 4096 | Low 31 | 11,522,449 | 1,187,765 | 1 | 17 | Deferred |
| Last 4096 | Affine | 11,516,576 | 1,187,353 | 4 | 19 | 0 |

The [two known shallow controls](gfn_theta_unit_screen.md#offline-checks-and-cost)
at q = 1,375,362,613,249 and 43,980,666,437,633 both flagged
and the reference recovered **42 and 1** genuine hits. Direct
keys were supplied for these two shallow positions. Synthetic
tests checked ten links exactly, a hidden eleventh tag, an
alias, the largest tag and full crowding. With every tag
identical the first pass did 24,000 reads and 750 warp steps
and required replay.

An initial comparison recomputed the 19,200 high keys at
the four frozen endpoints by ordinary powers and used them
to reconstruct the traffic. An extra replay compared those
keys individually with the native outputs and strengthened
the hidden-tag test. The natural 46-bit pair at zero-based
indices 194 and 747 was verified by direct powering and
moved to the back of a chain with ten unequal synthetic
tags in its bucket. The capped search saw zero equal tags,
flagged one deep probe and the original affine search
recovered the hit. Both runs gave the same counters.

SHA-256 on the accepted k array as little-endian uint64 and
on the five little-endian uint32 counters per arm, shallow
rows first, followed by all sampled rows

~~~text
d27fea45f5a99807beab74f5716f4c78c097f21b8f1e75701608cafe3ec548e2
75be5b7b41119a2ace6f8aff593b3640bd06a0a963434fb4401597c619f5f766
~~~

## Charging a whole replay

Under ideal independent uniform proposals with replacement,
accepted draws are iid uniform over the post-Euler population.
No probabilistic model of the candidate keys enters the
traffic test. Let F denote a flag, V the capped initial work,
A the reference work and \(A_{10}\) its lower bound using
only the first ten links per probe. Use sums for scalar work
and sums of maxima over 75 groups of 32 for warp steps. The
416-thread stride is a multiple of 32 so these groups align
with the device. The change in traversal work satisfies
\[
 V+FA-A=V-(1-F)A\ \le\ X=V-(1-F)A_{10}.
\]
Flagged rows already pay the entire original traffic, even
if they contain severe collisions. The comparison subtracts
zero old traffic there. All original direct confirmations on
replayed positions are covered as well.

For flag rate r the fixed lower-tail test against .011 uses
\(nD_{\rm KL}(29/n\Vert .011)\) with n = 8,192. For each
difference X with upper bound M and proposed mean ceiling c,
a mean at least c gives
\[
 E[(M-X)/(M-c)]\le1.
\]
The factors are nonnegative. Independence of draws bounds
the expectation of the product by one, so Markov bounds
the chance of crossing \(10^9\) by \(10^{-9}\). Both tests
use integer products for the decisions. The one-sided KL
test uses the corresponding exact rational likelihood ratio
and the direction of the count deviation.

| Test | Observed total | Mean | Observed range | M | c | Log evidence |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Replay | 29 | .00354004 | 0 to 1 | 1 | .011 | 28.46294 |
| Extra links | 84,916 | 10.36572266 | −349 to 2,905 | 24,000 | 100 | 30.40999 |
| Extra warp steps | 9,247 | 1.12878418 | −52 to 309 | 750 | 6 | 49.08643 |

Deferred affine rows accounted for 81,539 links and 8,407
warp steps at the clip. A separate standard-library reader
of the signed 64-bit counters reproduced the three decisions
by integer products and the logarithms at 45-digit precision.
All three gates passed with total risk at most
\(3\cdot10^{-9}\) for this sample design. The two differences
refer to the [fixed affine seed](gfn_progression_t4.py)
20261224115 and the original axis order. New coefficients or
warp order require a new matched cost calculation. The flag
test is independent of the affine seed. The arithmetic proof
of coverage holds even if every position flags.

## Price sensitivity and reproduction

The [original 391-ladder join](gfn_theta_unit_screen.md#offline-checks-and-cost)
uses \(8221\cdot18+7143\cdot21+4800\cdot3=312381\)
source-level limb products before confirmations and index
setup. The low tags remove 14,400. Paying regeneration and
the full original tags on .011 of positions leaves at least
**10,963.809 products** in this proxy before other overhead.
For the [original unpartitioned ordering](gfn_group_warps.md#masked-multiplication-counts)
there are 331 assembly warp issues. The [measured kernel](gfn_wave.cuh)
has 275 ladder square issues, two scale squares in a
separate branch, eight forward conversions, six first-stage
expansion issues, eight triple and one separate pair issue,
and three marking issues. Thus the analogous warp proxy is
\(277\cdot18+357\cdot21+150\cdot3=12933\). Combining the
pair and triple branches would reduce it by 21. At the first
count only **307.737** product issues remain after replay.
Including the 13 per-warp index setups of 12 products adds
156 to the baseline and raises this margin to 462.021.

If the [1,858.074102 T4-year variable charge](gfn_discovery_sieve_joint.md#cost-and-next-test)
scaled purely with the narrower warp proxy at the tested
endpoint, the resulting difference would be 44.212 T4-years,
.03929% of the nominal campaign. The calculation excludes
changes in shifts, addition, memory, divergence, compilation,
occupancy, compacting, queue traffic, launches, error handling
and the measured extra visits. Effective cost could increase.
No timing credit. The [two-product field alternative](gfn_discovery_sign_bilinear.md)
retains pairwise uniformity at the cost of more work per key.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_sign_guard.py
~~~

The initial sample plus strengthened replay used 5.41 M4 CPU /
5.99 elapsed seconds summed, peak 87,310,336 bytes. Independent
statistics used .62 CPU / .65 elapsed seconds, peak 19,611,648
bytes. Low-priority offline single threads. No target
primality test, new prime labels, GPU or cloud use. The
[conditional 50% prices](gfn_discovery_survival.md#joint-support-and-revised-50-price)
remain 112,524.691365 / 113,642.000729 T4-years. Next compare
the cost of the actual guarded queue, including complete
replays, with identical screens. For a large campaign saving
the main leverage remains full-test arithmetic.
