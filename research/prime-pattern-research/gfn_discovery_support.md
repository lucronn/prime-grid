# Can the small prime divisors of the base and its neighbors predict a prime?

## Protocol before labels · December 21, 2026

The [smoothness ranking](gfn_core_rank.md) uses only the largest prime
in the base. The [pilot grids](gfn_discovery_pilots.md) used four
distinct large prime components. Test a supervised rule that uses
the support and multiplicity of small primes in B and B⁴−1. The
partner u allows repeated small prime factors. A direct
divisibility effect in the next sieve band would be a competing
explanation for a lift. Check for a remaining effect among the
deeper survivors. Use no target-size primality decisions.

* Build N = Bᴸ+1 with B = 16pu. At (L, cutoff) equal to (4, 262144),
  (8, 314572) and (16, 393216), take the first 1,280 primes p above
  the cutoff in consecutive blocks of 32. In each block take the
  first 32 integers u ≥ ceil(53,500,000,000 / min p in block)
  divisible by neither 3 nor 16. Use every pair with p outermost.
  The shape check found disjoint p and u lists, 40 blocks of
  1,024 bases per split, all within the physical width interval.
  N has 159, 318 or 635 bits respectively. Train once on L = 4.
  Hold out L = 8 and transfer to L = 16. Reserve L = 32 with new
  seeds if both pass. Check uniqueness by prime anchors and actual
  products. Keep each pair of axes in a single block and split.
* Use the exponent of two in pu as the first categorical feature.
  For each odd prime r through 47 make one more. Give code zero when
  none of B, B−1, B+1, B²+1 is a multiple of r. Otherwise use the
  position 1 to 4 of that expression, adding four if divisible by
  r². For odd r at most one position qualifies. Use all 105 pairs
  of these 15 features. Fit to all M training survivors after
  screening through 257, of which H are prime. For each pair and
  code combination with h positives in m examples, including empty
  cells, use floor(2³⁰ (Mh+128H)/(M(m+128))). Sum these integers
  and prefer higher values. No tuning or alternative model.
* Screen every panel through 257. Compare the top quarter rounded
  down within each block with uniform ranking and with a direct
  extension through 2,048. Keep empty slots idle. Use common tie
  and random priorities from NumPy PCG64 seeded by 20261221890+L
  in generation order. Freeze both panels' picks before any test
  labels. As a diagnostic rerank the deeper survivors at a quarter
  quota within each block and compare with the same priorities and
  direct extension through 4,096. Separately compare the initial
  ranked selection with the conditional expected count given the
  entire first extension. The diagnostic cannot rescue a failure.
* Measure prime hits divided by the exact mean under uniform
  selection in each stratum, recall, missed primes, occupied blocks,
  and CPU seconds per proved prime. Use 4,095 independent
  hypergeometric shuffles followed by 4,095 whole-block bootstrap
  replicates, PCG64 seed 20261221910+L for the primary and
  20261221930+L for the diagnostic. Require both primary panels
  to reach 1.10× expected yield, one-sided p < .025 and 95% lower
  endpoint above one. Require at least the direct arm's hits and
  occupied blocks, higher hits per CPU second than both controls
  even after charging all training to each panel, and a residual
  uplift with lower endpoint above one on both deeper panels.
  Report any smaller gains. Each split must pass for promotion.
* Determine every survivor by the [known predecessor order proof](gfn_core_rank.md#reduced-powers-with-exact-labels)
  or a failed necessary congruence. Replay every certificate and
  require independent checks of the picks and labels. Time
  preparation, features, ranking, training, direct sieving, decisions,
  replay and discarded labels. Compare the complete-period effect
  above the common screen with the finite results. Retain the
  physical campaign estimates until independent evidence transfers.
  One low-priority host thread per run. No GPU allocation.

## Follow-up protocol before independent bases

The original predictor failed both primary panels. Among the deeper
survivors its exploratory counts were 203 and 179 against 186.052
and 170.764 expected. At physical scale the [estimated wider
supply floor](gfn_wave_fifth.md#what-the-fifth-count-measures) is
about 1.674 million versus a 1.562 million nominal quota. A policy
using almost the whole supply has to distinguish the bottom tail.
Test that decision and challenge the exploratory result without
refitting or opening L = 32. Keep the first decision final.

* In order, use cutoffs 235000, 281000, 338000, 364000, 415000,
  435000, 457000, 480000. Alternate L = 8, 16 starting at 8.
  The input check found eight new sets of 40 blocks
  with disjoint axes among these and the three original sets.
  Use the same frozen training set and integer scores. Generate
  one PCG64 tie per raw input with seed 20261222050 plus the
  zero-based panel index. Freeze all selections before labeling.
* Start every policy at 2,048. For the primary decision keep
  m−floor(m/16) of m survivors in each block. Compare with the
  same quota in priority order and after direct screening through
  2,560. Charge all candidates screened. If a block runs short,
  leave those tests idle and report that count. For replication
  only use floor(m/4) and direct screening through 4,096. Report
  each power separately using every held-out block. Exclude the
  first two panels from both new estimates.
* Test low prime count in the discarded tail by stratified
  hypergeometric draws. For the quarter use high retained count.
  Use 8,191 shuffles followed by 8,191 block bootstrap samples with
  NumPy PCG64 seed 20261222070+L, plus 100 for the quarter.
  Require p < .0125, lower 95% retained lift above one and at
  least the direct hits and occupied blocks at each power, with
  lower total CPU cost per prime than both alternatives. Charge
  training once per power and policy using the model. Record all
  missed positives and unselected label costs. Compare a hypothetical
  7% upper-quarter lift with the physical test requirement, conserving
  total prime mass. No campaign change from a small-panel result.

## Initial result

Retire this ranking. The [frozen rule](gfn_discovery_support.py)
found 385 primes at 11,443 tests, versus 357.27 expected and 435
with direct extension. The 7.06% pooled lift in the first deeper
diagnostic shrank to 2.13% in the larger fresh comparison. Every
ranked 95% interval includes one. Direct screening found 99 more
primes at the realistic retention quota in that comparison.

The 40,960 training inputs gave 21,308 survivors and 2,003 primes.
Initial decisions and independent witness replays cost 130.945 and
111.126 M4 CPU ms. Generation, training, screening and all training
labels together cost 281.729 ms. On L = 8 and L = 16, inference on
the common pool took 6.674 and 10.758 ms. Direct extension through
2,048 took 2.575 and 2.830 ms. Each set of 40 blocks had a common
exact candidate bit length.

| L | Initial cut | Pool | Primes | Tests | Expected | Uniform | Model | Direct | Model recall | Missed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 257 | 16,496 | 748 | 4,109 | 186.31 | 161 | 206 | 211 | 27.54% | 542 |
| 16 | 257 | 29,385 | 685 | 7,334 | 170.95 | 172 | 179 | 224 | 26.13% | 506 |
| 8 | 2,048 | 12,386 | 748 | 3,081 | 186.05 | 164 | 203 | 177 | 27.14% | 545 |
| 16 | 2,048 | 22,131 | 685 | 5,517 | 170.76 | 172 | 179 | 181 | 26.13% | 506 |

| L | Cut | Lift | Block interval | Shuffle p | Blocks with hits, uniform / model / direct | CPU ms per prime, same order |
| ---: | ---: | ---: | --- | ---: | --- | --- |
| 8 | 257 | 1.1057 | .9935–1.2190 | .04883 | 37 / 40 / 40 | .745 / 2.040 / .640 |
| 16 | 257 | 1.0471 | .9371–1.1567 | .25439 | 39 / 40 / 40 | 3.728 / 5.251 / 3.173 |
| 8 | 2,048 | 1.0911 | .9772–1.2081 | .08105 | 38 / 40 / 40 | .666 / 2.009 / .649 |
| 16 | 2,048 | 1.0482 | .9377–1.1611 | .23950 | 39 / 40 / 39 | 3.154 / 4.696 / 3.069 |

Of the initial ranked picks, 3,091 and 5,519 also survived through
2,048. Given those counts in each block, the random expectations
become 186.97 and 170.84. Hence this finite fluctuation has little
explanation from survival through that intermediate cutoff. The
two selections on the same inputs overlap. The tests assume label
exchangeability within each block for the shuffle and representative
whole blocks for the bootstrap.

## Fresh comparison

The [second run](gfn_discovery_support_tail.py) used 327,680 new
inputs, all eight selection sets frozen before outcomes. Among
138,392 survivors through 2,048 it proved 5,942 primes. All 320
blocks filled every quota. The model discarded 350 true primes in
the high-retention arm, versus 251 with the direct extension. At
the quarter quota the model's 1,511 hits also trailed a single
uniform draw of 1,541. All estimates below exclude the first two
evaluation panels.

| L | Policy size | Pool | Primes | Tests | Expected | Uniform | Model | Direct | Model recall | Missed |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | High | 49,900 | 3,249 | 46,859 | 3,051.00 | 3,038 | 3,061 | 3,108 | 94.21% | 188 |
| 16 | High | 88,492 | 2,693 | 83,040 | 2,527.12 | 2,514 | 2,531 | 2,583 | 93.98% | 162 |
| 8 | Quarter | 49,900 | 3,249 | 12,411 | 808.07 | 850 | 830 | 911 | 25.55% | 2,419 |
| 16 | Quarter | 88,492 | 2,693 | 22,065 | 671.47 | 691 | 681 | 750 | 25.29% | 2,012 |

| L | Size | Lift | Block interval | Shuffle p | Occupied, uniform / model / direct | CPU ms per prime, same order |
| ---: | --- | ---: | --- | ---: | --- | --- |
| 8 | High | 1.00328 | .99477–1.01188 | .24487 | 160 / 160 / 160 | .493 / .598 / .488 |
| 16 | High | 1.00154 | .99176–1.01059 | .40320 | 160 / 160 / 160 | 3.233 / 3.353 / 3.183 |
| 8 | Quarter | 1.02714 | .96388–1.09281 | .18005 | 159 / 160 / 159 | .555 / .956 / .542 |
| 16 | Quarter | 1.01419 | .95646–1.07399 | .34412 | 159 / 158 / 160 | 3.224 / 3.786 / 3.089 |

The high-retention direct arms screened to 2,560, the quarter
direct arms to 4,096. Per-prime costs include all setup, screening,
sorting, selected tests and successful replays. Each model price
charges 304.677 ms to recreate the frozen training fit. The ranked
and direct costs below are CPU ms in the high-retention trial.
Discarded labels are charged to the research measurement separately.

| L | Method | Setup | Selected decisions | Replay | Policy total | Discarded labels |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 8 | Uniform | 85.808 | 787.634 | 624.412 | 1,497.854 | 95.000 |
| 8 | Model | 414.085 | 788.411 | 628.153 | 1,830.649 | 90.482 |
| 8 | Direct | 87.721 | 790.938 | 638.814 | 1,517.473 | 77.294 |
| 16 | Uniform | 79.555 | 5,170.253 | 2,876.948 | 8,126.756 | 544.299 |
| 16 | Model | 424.681 | 5,171.799 | 2,889.224 | 8,485.704 | 530.477 |
| 16 | Direct | 81.631 | 5,184.483 | 2,955.302 | 8,221.416 | 451.715 |

## Paired check after direct screening

This retrospective diagnostic reuses the eight evaluation panels.
It asks whether the same frozen model helps as a tiebreaker within
the deeper pool. Keep the original high quota in each block. Use
the same uniform priorities and rank the survivors through 2,560
by the original score, breaking ties by those priorities. Check
the original ranked and direct selections against their recorded
hashes. Compare both rankings with the direct selection, proving
only the rows on which the three policies disagree after fitting.
Report gains and losses by power, and remove each of the eight
panels in turn to check sensitivity. Any advantage would need a
fresh confirmation and a timed comparison before use.

The [paired check](gfn_discovery_support_paired.py) reproduced the
four original high-quota selection hashes. Among 15,980 distinct
rows where the three policies differed, the following counts are
relative to the direct extension. Each swap replaces one selected
row. A win selects an additional prime, a loss gives one up.

| L | Policy | Swaps | Wins | Losses | Net | Primes kept | Primes missed |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | Model alone | 2,838 | 134 | 181 | −47 | 3,061 | 188 |
| 16 | Model alone | 5,096 | 105 | 157 | −52 | 2,531 | 162 |
| 8 | Screen then model | 1,834 | 136 | 108 | +28 | 3,136 | 113 |
| 16 | Screen then model | 3,336 | 108 | 109 | −1 | 2,582 | 111 |

The combined policy kept **5,718** primes against **5,691** for
direct screening (+.4744%). It lost one prime on the larger power.
In cutoff order its differences were +1, −2, +6, −3, +2, +10, +19
and −6. Leaving out one panel gave +8 to +33 combined and −104 to
−78 for the model alone. Allowing each panel difference to change
sign independently with equal probability gave 84 of 256 totals
at least 27 in absolute value. For the original ranking 4 of 256
had magnitude at least 99. These are sensitivity checks under
panel symmetry, with the same training fit shared across panels.

For the combined policy, both implementations agreed on all
129,899 ordered picks and the identities of all 461 primes among
10,340 changed rows. Given m swaps and h prime labels among the
2m changed rows of a block, exchangeability gives the count
\(\binom{m}{k}\binom{m}{h-k}\) for k wins out of
\(\binom{2m}{h}\) assignments. Convolving the integer counts under
independent within-block shuffles gives upper tails **.03704**
and **.55484**, pooled **.10731**. This is exploratory and uses
the same outcomes twice. The apparent gain falls short of the
original transfer requirements. Retire this tiebreaker as well.

The integrated replay took 284.300 CPU ms to fit and 26.773 /
45.589 ms to compute the features, score, sort and select after
the deeper screen. These are component timings. Only changed rows
were relabeled during the comparison.

## Transfer and sensitivity

Fix the prime anchor p and vary u over complete integer periods.
All features, the u restrictions and the common screen depend
only on powers of primes through 257. The Chinese remainder theorem
makes u uniform at every finite collection of new primes q > 257,
conditional on any attainable feature pattern and early survival.
If \(q\ne p\), the base is also uniform there. There are L roots of
\(B^L=-1\) for \(q\equiv1\bmod 2L\) and zero otherwise. At \(q=p\)
all u survive. That exception is shared by an entire anchor and
has relative effect at most \(p/(p-L)\). The physical cut is
larger than every base. This calculation uses complete periods.
It leaves the finite, short windows and nonlocal signals open.

The [four-sign argument](gfn_discovery_support_signs.md#the-training-exponent-has-a-special-identity)
identifies a real transfer hazard. At training exponent four the
product of the last three quadratic signs at a root is always
positive. At every larger doubling all eight combinations occur
with equal limiting frequency among prime-root pairs for each
fixed index parity. This is a change in the underlying arithmetic.
It does not establish what caused the observed ranking results.

For an illustration, take exactly 1,673,666 independent jobs with
common rate \(p=1-2^{-1/1562424}\). Give the first 418,416 jobs
1.07p and spread the remaining prime mass uniformly over all other
jobs. Using the first group then the second, the 50% crossing is
1,559,767. The saving is **2,657 jobs or .17006%**. Independent
58-digit direct powers gave failure probabilities .500000074616
and .499999857974 at the two neighboring counts. This scenario
assumes the supply is fixed and the uplift is real. The more general
[height-dependent character model](gfn_discovery_support_bands.md)
also accounts for the need to use most of the available supply.
The inventory assumption and the probability model require separate
validation at full size.

## Reproduction and verification

Run each argument line with the [offline one-thread Python prefix](gfn_direct_sass.md#reproduction).

~~~text
gfn_discovery_support.py
gfn_discovery_support_check.py
gfn_discovery_support_tail.py
gfn_discovery_support_check.py --tail
gfn_discovery_support_paired.py
gfn_discovery_support_bands.py
~~~

The [independent implementation](gfn_discovery_support_check.py)
reconstructs the axes and features, uses primorial gcds, checks
each prime anchor and tests with a negative Jacobi witness starting
at five. For \(F=(16p)^L\), \(F^2>N\) because \(p>u\). Pocklington
at 2 and p suffices for every positive. The first implementation
uses the full known prime-power decomposition of the predecessor,
with separate Python powers checking every certificate. All 24
ordered selection hashes and 11 distinct positive hashes agree
on the 450,560 inputs, 205,581 decisions and **9,378** primes.
Hashes use SHA-256 over little-endian uint64 pu in generation order
for positives and selection order for picks. The checker and
drivers emit all counts and hashes. L = 32 remains unused.

| M4 run | CPU s | Elapsed s | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| First fit and evaluation | 4.08 | 4.31 | 112,295,936 |
| Independent labels and fit | 3.52 | 3.61 | 65,945,600 |
| Fresh comparison | 11.86 | 12.17 | 168,116,224 |
| Independent fresh comparison | 9.92 | 9.99 | 75,792,384 |
| Paired check and proof replay | 6.62 | 6.67 | 140,509,184 |

Input checks added .14 CPU seconds. A separate sign and sensitivity
replay took .08 CPU seconds. Two preliminary paired runs used 4.77
and 2.12 CPU seconds. No GPU, cloud allocation or target
primality test. Credited time reduction 0%, speedup 1×.
