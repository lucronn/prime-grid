# Can cheap prime counts predict which rows to search?

## Protocol before any labels · December 21, 2026

The [key model](gfn_discovery_keys.md) limits gains from
residue summaries. The [neighbor argument](gfn_discovery_neighbors.md)
also gives little predictive power to other prime labels
under independent terminal outcomes. Test a departure from
both assumptions on actual integers. A shared axis key might
produce unusually many primes across powers and co-multipliers
even after the same exact sieve. Count primes in small pilot
grids and spend a fixed quota on the highest scoring cells.

* Use the first 4,480 primes above 4,096, in order. Divide into
  80 consecutive blocks of 56, the first 40 at L=4, the rest
  at L=8. Per block use primes [0,4) times [4,12) to make the
  32 ordered x keys, first factor outermost. Do the same with
  [12,16) and [16,24) for y. Use the 32×32 target grid
  \((16xy)^L+1\), x outermost. Reserve L=16 on undisclosed
  fresh seeds only if both panels pass. All primes reused in
  a block belong exclusively to that block. Check uniqueness.
* For every x key count primes among \((16xz)^2+1\) with
  z the primes in [24,40). For every y use [40,56).
  Sieve through 257 for every pilot and target. Let h of
  s surviving pilots for a key be prime. Give the key the
  smoothed score \((h+1)/(s+8)\). Each target takes the
  exact sum of its two key scores. No tuning. Verify all
  pilot and target decisions after screening by Euler failures
  or full N−1 certificates with independent positive replay.
* Use the best quarter rounded down within each block and
  exact target bit length, highest first. Resolve ties with
  ascending NumPy PCG64 priorities from seed 20261221950+L,
  one draw per raw cell in block order. Compare the same
  priority alone and priority after screening through 2,048,
  leaving any shortfall unfilled. Freeze both selections
  before evaluating target labels. Give all arms the same
  common screen. Charge the full pilot calculation, including
  screening, all surviving labels and positive verification,
  to the scored arm. Report the costs of discarded labels.
* Require ≥1.10× the conditional uniform expectation,
  one-sided p below .025 using 4,095 within-stratum shuffles,
  95% block bootstrap lower endpoint above one with 4,095
  resamples, at least the deeper control's primes and occupied
  blocks, and better hits per CPU second than both alternatives
  on both panels. Draw shuffles then blocks using PCG64 seed
  20261221960+L. Report recall and misses. Test the mechanism
  on small numbers even if pilot preparation proves expensive.
  Require independent reconstruction of the counts and integer
  decisions. Any failure retires this rule. Use one offline
  low-priority thread and award no search credit for these
  small examples alone.

## Measured result

At 9,105 total selected targets the pilot score gives **479**
proved primes, against 467.66 expected from uniform selection
and **575** found by deeper screening. It beats one random
draw of 433 by 10.62%, but beats the conditional expectation
by only 2.42%. The larger panel's apparent gain fails the
statistical and economic criteria. Retire this scoring rule.
The L=16 confirmation set is available for another hypothesis.

| L | Target bits | Pilot survivors | Pilot primes | Eligible targets | Deeper survivors | Target primes |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 209–250 | 9,159 | 1,428 | 20,725 | 15,601 | 1,387 |
| 8 | 501–531 | 9,063 | 1,362 | 15,810 | 11,949 | 489 |

Each panel starts with 40,960 pilots and 40,960 targets.
The [driver](gfn_discovery_pilots.py) uses a common multiple
of 8 through 24 to compare the score sums exactly. Each target
stratum is a block and exact bit length. In both panels there
are 42 strata and all arms fill every quota. Each arm finds
primes in 40 and 39 blocks respectively. The random expectation
is the sum of the exact quota times prime fraction in each
stratum. Within-stratum hypergeometric draws implement label
shuffles. The bootstrap resamples entire independent seed
blocks. Exchangeability and representative blocks are assumptions
for these diagnostics.

| L | Quota | Uniform expectation | Uniform draw | Ranked | Deeper | Ranked recall | Missed by rank |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 5,168 | 345.8877 | 314 | 344 | 419 | 24.80% | 1,043 |
| 8 | 3,937 | 121.7743 | 119 | 135 | 156 | 27.61% | 354 |

| L | Relative yield | Block interval, 95% | One-sided shuffle p |
| ---: | ---: | ---: | ---: |
| 4 | .9945 | .8994–1.0889 | .55273 |
| 8 | 1.1086 | .9858–1.2279 | .08740 |

### Cost and sensitivity

All times below are M4 CPU milliseconds from the same run.
The three arms share the common preparation and per-target
timings. The discarded-label column records the additional
experimental labeling work outside each selected list.

| L | Rule | Setup | Tests | Replay | Total | Discarded labels | Hits per second |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | Uniform | 22.786 | 50.799 | 45.683 | 119.268 | 312.235 | 2,632.7 |
| 4 | Pilot | 104.571 | 51.952 | 50.127 | 206.650 | 306.638 | 1,664.7 |
| 4 | Deeper | 33.297 | 54.180 | 61.015 | 148.492 | 293.522 | 2,821.7 |
| 8 | Uniform | 12.488 | 170.874 | 91.909 | 275.271 | 803.438 | 432.3 |
| 8 | Pilot | 98.991 | 173.516 | 104.732 | 377.239 | 787.973 | 357.9 |
| 8 | Deeper | 18.571 | 176.693 | 120.124 | 315.388 | 769.404 | 494.6 |

The two pilot calculations cost 80.978 and 86.191 ms, included
in setup. Subtracting these entire costs as a sensitivity gives
2,737.3 and 463.8 hits per second. The direct controls still
win in this run. The comparison uses small powers and CPU
arithmetic. The target-size prime rate and timing require
separate evidence.

### Proof and replication

All bases are units modulo three and multiples of four.
For each even power the candidate N is 5 modulo 12. Base
three must give −1 at exponent \((N-1)/2\) for a prime.
Use the [full factor order test](gfn_core_rank.md#reduced-powers-with-exact-labels)
to certify the passes, replaying every witness with Python
integers. An [independent scalar implementation](gfn_discovery_pilots_check.py)
used direct modular powers, rational scores, raw PCG64
priorities, FLINT composite rejections and GMP Pocklington
proofs with the odd part of N−1 exceeding the square root
of N. It verified all **4,666** positives. All six ordered
selection hashes and all four positive hashes agree. Hash
the odd products as little-endian uint64, positives in
generation order and selections by block, height and priority
with score first in the ranked arm. The target prime hashes
for L=4 and L=8 are

~~~text
c4c490da9db72947c04db5716f730a5af4f3f983bf6d509db7981794e5a55822
e53086d2cc81d93e49a9f1fe3fe8049c65a546ff8f7824f9aa832a9b97a17352
~~~

Run both scripts with the [offline one-thread prefix](gfn_direct_sass.md#reproduction).
The driver used 2.34 CPU seconds and 2.36 elapsed, peak RSS
94,240,768 bytes. The checker used 1.52 CPU seconds and
1.57 elapsed, peak 81,772,544 bytes. No cloud work. Zero
credited reduction in the target search cost.
