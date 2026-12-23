# Can witness characters rank generalized Fermat primes?

## Protocol · December 21, 2026

For \(N=(2^sD)^{2^j}+1\), the [witness inventory](gfn_universal_witness.md)
gives an inexpensive feature available without
powering modulo N. Encode the five signs \((q/N)\)
for q = 3, 5, 7, 11, 13. Test the joint table,
including all interactions, as one selector.
A competing null is that its complete residue
classes have identical local densities. Prove
or refute the local claim independently of the
held-out data. The [cost comparison](gfn_screen_cap.md)
puts most of the expense in primary tests. Only
sustained enrichment before those tests can save
that part of the budget.

* Use three blocks of 8,192 odd D starting at
  \(2^{s-1}+1\) in each of (s,j) = (17,3) for
  training, (18,4) for the primary holdout and
  (19,5) for transfer. Use contiguous strata of
  256 raw D per block subdivision, for 32 strata
  per split. Odd D and shifts are disjoint between
  splits. Reserve (20,6) and all other families
  for independent confirmation only on passage.
* Remove the same candidates divisible by primes
  through 257 for all methods. Compute signs via
  the small moduli and verify separately by Jacobi.
  Fit a smoothed rate for each sign vector, adding
  64 pseudo-observations with the pooled training
  rate. Freeze before evaluation. Rank each stratum,
  taking floor of one tenth of surviving candidates.
  Compare to a uniform draw, exact random expectation
  and extending the sieve through 4,096 then taking
  eligible candidates in random order to the same
  quota. Randomly break ties using the same fixed
  permutation as the random control. In case of
  insufficient sieve survivors leave slots idle
  and charge the full reservation.
* Use seed 20261221447 plus j in each split.
  Primary metric is hits divided by conditional
  random expectation. Require at least 1.10×,
  one-sided within-stratum shuffled-label p below
  .025 (1,999 permutations), 95% stratum bootstrap
  lower limit above one (3,999 draws), and at least
  the deeper-screen yield in both tests. Retire
  after any failure. Run both planned evaluations.
  Report recall, missed primes and comparative costs
  even on failure. No training on a held-out label.
* For every common survivor use a deterministic
  Proth decision with a negative Jacobi witness
  and GMP powering. Verify every positive by a
  separate Python power, and assert the shift
  order bound. Record label hashes and the measured
  cost to label both selected and discarded inputs.
  Time the feature, sieve and ranking steps locally.
  Use one low-priority CPU thread. No device runs.

### Target check after both statistical gates failed

Even granting arbitrary concentration of the
entire prior prime mass in the best sign class,
can a sign-only ranker with random tie breaking
reach 50%? Count the physical residue classes over
one period and certify at least 1,024 distinct
32-bit survivors of **each** by checking at most
its first 1,536 entries in increasing D. This
uses at most 49,152 inputs, with no new full-power
labels. A failed count would require revising
the lower bound. Use the measured joint inventory
and its reference *total* expected number of
primes, allowing any allocation across the 32
groups and any dependence. Permit adaptive binary
feedback. Derive the minimum expected number of
primes necessary for a 12-slot selector even under
that allocation. Exclude any additional tie-breaking
information beyond uniform random order.

## Local factors are identical

Let \(F(D)=(2^sD)^{2^j}+1,\ j\ge3,\ s\ge1\).
For any odd prime p dividing F, the order of
\(2^sD\bmod p\) is \(2^{j+1}\), so none of the
five feature primes is possible. Also \(F=1\bmod4\).
Thus \((q/F)=(F/q)\) depends only on D modulo q.
Modulo each of 3, 5, 7, 11 and 13 the positive
and negative counts are respectively (1,2),
(1,4), (3,4), (5,6), (9,4). The counts are
stable since the image and multiplicity of
the power map on each unit group stabilize
once j reaches three.

Let \(M=2\cdot3\cdot5\cdot7\cdot11\cdot13\).
All 32 patterns occur among odd D modulo M.
For any such residue r, \(F(r+Mt)\) is an
invertible linear substitution over the rationals
in a cyclotomic polynomial and is irreducible.
At primes dividing M there are zero roots. At
other primes the change of variable is bijective.
Consequently every residue has the same local
root counts, \(2^j\) for primes one modulo
\(2^{j+1}\), zero otherwise. The Bateman–Horn
local product and complete-period sieve density
are identical. This argument leaves the size
weight, incomplete-period fluctuations and any
nonlocal effect open. The fixed-polynomial
heuristic has no uniform guarantee in growing j.

The independent agent verified the counts and
enumerated two whole cycles. At (j,s,p) = (3,5,17)
each sign class retained exactly 9/17 and at
(4,7,97) exactly 81/97. In the first period of
M alone the all-positive and all-negative groups
retained 120/135 and 641/768 respectively at 97.
Measured finite fractions can differ.

## Both holdouts fail the gate

All 32 cells occurred in training, with 14 through
375 observations. Of 3,330 training survivors,
190 were prime. The [driver](gfn_witness_rank.py)
froze the table and constructed all three lists
before computing any evaluation labels. For these
inputs the shift satisfies \(2^{2s2^j}>N\).
The [order proof](gfn_witness_choice.md) makes
the exact Proth test definitive. Every positive
was independently powered in Python.

| Split | Survivors | Primes | Slots | Ranked / random / deeper hits | Expected random | Lift and 95% interval | Shuffle p |
| --- | ---: | ---: | ---: | --- | ---: | --- | ---: |
| (18,4) | 5,885 | 147 | 574 | 18 / 16 / 23 | 14.368 | 1.253 [0.649, 1.881] | .1770 |
| (19,5) | 5,980 | 76 | 579 | 9 / 8 / 17 | 7.350 | 1.224 [0.617, 1.935] | .3115 |

The ranked recalls were 12.24% and 11.84%, missing
129 and 67 primes. The shuffled central 95% ranges
were 8–21.05 and 3–13 hits by interpolated quantiles.
Sampling the selected hit count from its exact
hypergeometric law in each stratum implements the
within-stratum label permutation. The bootstrap
resamples the 32 strata of each split. Neither
comparison supports a gain over conventional
screening or a departure from the random null.
Retire this table and preserve the confirmation set.

Training cost .055395 CPU seconds. On the two
holdouts, feature and ranking costs were .006285
and .006366 s. Including common preparation, selected
powers and positive replay, the ranked, random
and deeper controls used .051991/.044923/.066036
and .199545/.189997/.226789 s respectively before
training. Charging the full fit to each ranked
deployment gives .107386 and .254940 s. Labeling
discarded ranked inputs for the experiment cost
another .282324 and 1.713763 s. The full timed
invocation includes the remaining validation and
resampling overhead. Signs need only small powers
of D with fixed moduli even at physical size.

SHA-256 of little-endian uint32 (D, flag) pairs
in increasing D for training, primary and transfer

~~~text
1b15001799f35e270f2550081d65a8c71a470d071a1a2cc24029c679516bac06
eb1d54a2e9bdc7d90f7862ed8c9b3bdd32cbddfa5aac82e37fe216b790f42476
bf914f0b33772e5b5eb864ce26d4e949cf9f62e561c9019ccd187a9c34fd99c2
~~~

## Physical tie groups rule out a 12-slot rescue

The first 1,536 distinct odd D in each pattern
gave **1,318 through 1,382 survivors** through
32 bits. This certifies a minimum of 1,318 per
class over the physical interval, without needing
to estimate a sampling fraction. All remain
unclassified for primality. The counts per period
of M were 60 through 1,728.

Fix any realization of prime labels. Generate
independent uniform permutations inside the sign
classes, and follow a sign-only selector's all-miss
branch for at most 12 positions. Any success must
appear on this path up to the first hit. A fixed
prime can occur in its class's first twelve with
probability at most \(12/1318\), even if all
twelve trials are assigned to that class. A union
bound and then expectation give
\[
 \Pr(\text{hit})\le (12/1318) E[\#\text{ primes}].
\]
The only prior input here is total expected prime
mass. Grant the [joint inventory](gfn_universal_witness.md)
its reference 1.032984506 expected primes and allow
arbitrary concentration and dependence. Even then
the gross chance is at most **.94051%**. Reaching
.5020021 gross requires at least 55.1366 expected
primes under this inequality. The predeclared
weaker count 1,024 already gives a 1.21053% ceiling.
A finer tie-breaker carrying primality information
would be a different selector. The check supplies
no change to the [139,617.70-year conditional
price](gfn_screen_cap.md).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_witness_rank.py
~~~

The holdout and physical follow-up used 4.95 CPU
and 5.21 wall seconds on single low-priority M4
threads, peak RSS 56,836,096 bytes. No cloud or
accelerator run. A future predictor must first
justify information within the large tied groups.
