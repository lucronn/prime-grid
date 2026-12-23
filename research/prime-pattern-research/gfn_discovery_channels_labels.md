# A sixteen-bit overlap test on proved generalized Fermat labels

## Protocol before labeling · December 21, 2026

The [finite grids](gfn_discovery_channels_grid.md) benefit from
one bit per sender. Try a physical version. Give each axis one
bit for each of 16 progression primes r. In the grid
\(N=(16xy)^L+1\) use the lower or upper half of the positive
residues of \(X=(4x)^L\) and \(Y=-(4y)^{-L}\) modulo r.
Only equal halves can give \(X=Y\), the exact strike condition.
Rank by increasing sum over agreeing bits of
\(\log(k/(k-1))\) rounded individually at scale \(2^{32}\),
where \(r=1+2Lk\). This is a fixed score with no training.

* Use the first 5,120 primes above 65,536, increasing. Split
  into 80 consecutive blocks of 64 primes. Within each block
  use alternating primes as the two axes, giving 32 by 32
  products. Use the first 40 blocks at L=4 and the second
  40 at L=8. Reserve L=16 on new seeds for confirmation only
  if both pass. Keep all jobs from a pair of axes in one block.
  Each odd core uniquely specifies its two seeds.
* First screen exactly at all progression primes with k below
  four. Use the next 16 such primes for the score and a direct
  comparison, then the next 16 as a deeper control. Check
  every direct verdict against individual modular powers.
  Freeze selections on both panels before primality decisions.
  Resolve ties and draw uniform controls by the same independent
  PCG64 priorities seeded with 20261221620 plus L. Take one
  quarter rounded down in every block and exact bit length.
* The primary comparison is overlap rank **after** direct
  screening on all 16 scored primes versus random selection
  there and direct extension by 16 more. Report the same
  comparison before the scored band as a diagnostic of
  rediscovering a sieve. Require ≥1.10× the conditional random
  expectation, one-sided p below .025 in 4,095 within-stratum
  label shuffles, 95% lower block bootstrap endpoint above
  one in 4,095 resamples and at least the deeper control's
  hits and occupied blocks on both panels. Report recall and
  missed primes. A failure retires this rule. No score can
  exclude a candidate as composite.
* Give every first-screen survivor a deterministic decision
  using the full known N−1 components and replay every
  certificate independently. Preserve charge for discarded
  labels separately. Time generation, summaries, direct
  joins, ordering, tests and replays on one low-priority
  CPU thread. Give no campaign credit from small powers alone.

## Measured result

The apparent lift came from partially recognizing the common
sieve. After both policies use the same 16 primes directly,
the overlap selector finds **693 primes in 8,096 tests**,
against 719.54 expected at random. Extending the direct
screen by 16 primes gives 782 at that budget. Both primary
panels fail. Retire this rule and keep L=16 unopened.

### Why this score can work before sieving

Each scored prime is \(r=1+2Lk\). Every divisor prime of
\((16xy)^L+1\) must be in that progression because the
order of the base there is exactly \(2L\). The seeds exceed
every scored modulus. Hence a strike occurs exactly when
\((4x)^L=-(4y)^{-L}\bmod r\). Unequal bits exclude this
possibility. Under independent uniform unit residues
both quantities are uniform in the subgroup of \(2k\)
L-th powers. This group contains −1, so pairing z with
−z puts exactly k values in either half. Conditional on
matching bits the strike probability is \(1/k\).
Independent columns give minus log survival equal to the
unrounded score. The [driver](gfn_discovery_channels_labels.py)
uses the XOR of the two packed words to index 65,536 costs.
The actual finite inputs need no randomness assumption to
evaluate the rule. Checking equality on the same values
gives the direct sieve.

### Labels, matched comparisons and uncertainty

The 81,920 raw candidates use 5,120 distinct prime seeds.
For L=4 the candidates are 145–149 bits, with sieve
endpoints 17, 409, 881. At L=8 they are 297–303 bits
with endpoints 17, 881, 1,873. The [full N−1 test](gfn_core_rank.md#reduced-powers-with-exact-labels)
uses \(N\equiv5\bmod12\) to reject a failed base-three
Euler test. For each pass, verify all prime components
of \(N-1\) by order witnesses, with separate Python
integer replays. All 51,148 initial survivors received
decisions. A [second implementation](gfn_discovery_channels_verify.py)
rebuilt both panels by direct modular powers, generated
the weights with decimal logarithms, rejected composites
with FLINT and proved all 2,891 positives by Pocklington
with \(F=(xy)^L>\sqrt N\) using a separate witness search.
All 12 ordered selection hashes and both prime hashes agree.

| L | Stage | Pool | Tests | All primes | Uniform expectation | Uniform draw | Overlap | Direct extension |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | Before | 30,780 | 7,680 | 2,100 | 523.98 | 519 | 638 | 832 |
| 8 | Before | 20,368 | 5,085 | 791 | 197.42 | 181 | 222 | 305 |
| 4 | After | 19,432 | 4,841 | 2,100 | 523.15 | 518 | 511 | 577 |
| 8 | After | 13,102 | 3,255 | 791 | 196.39 | 180 | 182 | 205 |

All twelve selections hit all 40 blocks of their panel.
The final deeper pools have 17,445 and 11,893 members.
Each before/after pair uses the same population of prime
labels. Only the after rows measure incremental value
once the scored primes have been used for direct screening.
The exact one-sided tail uses the integer polynomial product
of stratified hypergeometric counts. The intervals resample
entire blocks. The low simulated tail at L=4 before screening
is limited by the 4,095 permutations.

| L | Stage | Overlap lift | 95% interval | Shuffle p | Exact p | Recall | Missed |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | Before | 1.2176 | 1.121–1.317 | .000244 | 2.997e−9 | 30.38% | 1,462 |
| 8 | Before | 1.1245 | .980–1.265 | .02222 | .02279 | 28.07% | 569 |
| 4 | After | .9768 | .895–1.058 | .74536 | .74986 | 24.33% | 1,589 |
| 8 | After | .9267 | .792–1.061 | .89917 | .89763 | 23.01% | 609 |

At the target scale the [separate-message bound](gfn_discovery_channels.md#matching-the-gain-with-ordinary-tests)
uses an independent-lift model, a separate source of
evidence. The miniature experiments measure integer yield
and cannot validate that target-scale approximation.

### Sanity check using the sieve outcomes

After seeing the results, hold each block and bit length fixed.
Within each stratum also match the number of picks passing the
next 16 direct checks. If m candidates pass those checks, P are
prime and a of the overlap selections pass, uniformly choosing
a passers gives aP/m expected primes. The other picks are known
composites. Every stratum with positive quota q had m ≥ q, so
using the exact sieve first gives qP/m expected hits. Sum these
fractions across strata. These are descriptive controls on the
existing labels. The original decision uses the two after rows
and the original randomization tests.

| L | Stage | Overlap picks passing next sieve | Expected with that mix | Actual overlap | Expected using direct sieve |
| ---: | --- | ---: | ---: | ---: | ---: |
| 4 | Before | 5,878 | 634.75 | 638 | 828.64 |
| 8 | Before | 3,921 | 236.97 | 222 | 306.91 |
| 4 | After | 4,347 | 523.63 | 511 | 582.55 |
| 8 | After | 2,951 | 196.08 | 182 | 216.35 |

Before screening, matching sieve outcomes alone raises the
random expectation from 721.40 to **871.72**. This accounts
for the entire apparent 19.21% gain at 860 hits. After screening,
matching the next sieve moves the expectation from 719.54 to
719.71, with 693 observed. Tie breaking cannot change any of
the four overlap totals. Only the two L=8 comparisons split
a tie at a cutoff, once each, and each tied group has a single
label value. The [scalar verifier](gfn_discovery_channels_verify.py)
checks this and sums exact fractions. A separate array calculation
using the original labels and counts grouped by sieve outcome
reproduced every expectation.

### Reproduction and costs

Use the [offline one-thread prefix](gfn_direct_sass.md#reproduction)
for each script. Hash odd products in little-endian uint64
format. Use ascending block, x, y for the raw priority stream
and the positive-label hash. Selected products are ordered by
block, bit length, then selection priority. The two prime hashes
in order of exponent are

~~~text
6d58e761d2c9c79bd55d4a6e4108913fbb20722eec48669c1d888c51791c5462
6e7a572998e5f9b94ede32a591900ea79eae74f11dbcfe851e2b3fb4d8913b7e
~~~

The table charges one policy using the same per-candidate
timed test and replay observations. Setup includes generation
of all seeds per panel, common sieve, any extension, ordering
and selection. Excluded-label work is shown separately.
Values are M4 CPU milliseconds in one run.

| L | Stage | Method | Setup | Tests | Replay | Total | Excluded labels |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 4 | Before | Uniform | 24.58 | 39.73 | 17.67 | 81.97 | 173.62 |
| 4 | Before | Overlap | 27.53 | 40.72 | 21.71 | 89.96 | 168.58 |
| 4 | Before | Direct | 25.55 | 42.43 | 28.37 | 96.34 | 160.22 |
| 8 | Before | Uniform | 12.58 | 69.73 | 26.50 | 108.82 | 300.56 |
| 8 | Before | Overlap | 15.23 | 70.78 | 32.60 | 118.61 | 293.42 |
| 8 | Before | Direct | 14.51 | 72.81 | 44.58 | 131.90 | 279.41 |
| 4 | After | Uniform | 23.97 | 26.65 | 17.63 | 68.25 | 186.73 |
| 4 | After | Overlap | 25.14 | 26.57 | 17.41 | 69.12 | 187.03 |
| 4 | After | Direct | 26.31 | 27.18 | 19.63 | 73.12 | 184.20 |
| 8 | After | Uniform | 13.49 | 46.29 | 26.23 | 86.01 | 324.28 |
| 8 | After | Overlap | 14.17 | 46.33 | 26.72 | 87.22 | 323.75 |
| 8 | After | Direct | 18.09 | 46.96 | 30.07 | 95.11 | 319.78 |

Producing the two sets of axis residues took .822 and
1.480 ms, producing the packed scores .305 and .196 ms,
and exact grid comparison .343 and .365 ms. The complete
label run used 1.39 CPU seconds, 1.50 elapsed, peak
94,060,544 bytes. The final independent replay used .96
CPU seconds, 1.06 elapsed, peak 192,987,136 bytes. With
preliminary runs the verifier used 3.43 CPU seconds,
3.62 elapsed, peak 467,386,368 bytes. No cloud work.

The subsequent sanity check took 5.30 M4 CPU seconds and
5.53 elapsed across the two original reruns, a pilot, the
extended verifier and the array comparison. Peak RSS was
193,855,488 bytes. The extended verifier alone used .93 CPU
seconds and .95 elapsed.
