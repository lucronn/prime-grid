# Can combinations of published grid patterns predict more survivors?

## Protocol before intersecting the masks · December 23, 2026

Use the public [density and complete-line masks](gfn_family_four_lines.md),
[spacing masks](gfn_family_four_gaps.md) and [strip overlay](gfn_family_four_overlays.md)
on the same 4,542,689 36-bit survivors. The 40-bit cutoff was
previously published and informed the feature choices. This
is an exploratory check. Every observation is one distinct
candidate, indexed by its first grid position.

* Reconstruct the original flags before loading the public
  40-bit array. Check the matched and random-peer flags, tight
  13-point span, full rising diagonal and any complete 13-cell
  line separately at 99% recall as specified in the
  [initial protocol](gfn_family_four_rootshift.md). For combined
  rules use four flags (matched, span, rising, any complete),
  13 flags (matched, four gap, eight density) and 17 flags
  (add four complete directions to the 13). The random-peer
  control stays outside the combinations.
* Allow an oracle to choose any acceptance probability per
  joint flag value after seeing the endpoint. Find the largest
  expected number of known removals at 99% survivor retention,
  and the greatest expected pass count in 2,271,257 picks.
  Compare with uniform selection. Verify both optima by
  independent exact dual bounds. Compare each with the same
  optimization on 199 random assignments with the pooled
  outcome totals fixed, PCG64 seed 20261223501. This diagnoses
  overfitting, without an assumption of independent prime labels.
* For a usable lookup, split by parity of the height block
  (floor of z divided by 2³⁰). Train on one parity, rank the
  other, then swap. Smooth every cell with ten observations
  at the training mean. Use the existing half quotas within
  each of 343 strata, tie seed 20261223502 shared by all three
  rankings and a shuffled control. Report both folds, combined
  lift and 9,999 height-block resamples with seed 20261223503.
  Retain a rule only for independent replication if each fold
  gains at least 1% and the pooled lower 95% limit exceeds
  zero. Blocks can share axes and training data. Only a proven
  exclusion can justify discarding a candidate safely.
* Use one low-priority M4 thread offline with the released
  inputs. Preserve later cutoffs and unresolved primalities.

## Held-out height blocks

The [replay](gfn_family_four_flags.py) found no enrichment on
the opposite height blocks. Even the best of the three
lookups selected 246.70 fewer survivors than the matched
expectation of 2,046,597.70. The original 13 primes were
on the ordinary integer grid. Here every pass is a surviving
100-million-digit candidate with unresolved primality.

| Lookup | Passes in 2,271,257 picks | Odd block gain | Even block gain | Combined gain | 95% block interval |
| --- | ---: | ---: | ---: | ---: | ---: |
| Shuffled | 2,045,979 | −.06116% | +.00070% | −.03023% | −.06044% to −.00037% |
| Four flags | 2,046,351 | −.02149% | −.00262% | −.01205% | −.04056% to +.01455% |
| Thirteen flags | 2,045,843 | −.02520% | −.04855% | −.03688% | −.06151% to −.01186% |
| Seventeen flags | 2,046,088 | −.01298% | −.03682% | −.02490% | −.05356% to +.00409% |

The intervals resample the fixed predictions across 49
blocks. Each fold uses a single fitted lookup from the
opposite parity. Refitting uncertainty and dependence
through shared grid axes can widen the intervals. Even the
shuffled control had a negative upper endpoint, so the
negative 13-flag result gives little reason to reverse its
direction. All three missed the replication threshold.

## How much can a lookup table fit by chance?

Group all candidates with identical flags. Within bin $j$
let $n_j$ be its size and $h_j$ the number surviving. A
lookup has one probability $x_j\in[0,1]$ per bin. After
seeing all outcomes, choose the probabilities maximizing
$\sum_j x_jv_j$ subject to $\sum_j x_jw_j\le B$.

* For picks take $(v,w)=(h,n)$ and $B=2271257$.
* For rejections take $(v,w)=(n-h,h)$ and $B=4093353/100$.

Fill bins in decreasing order of value per unit of budget,
taking free bins first. Randomize inside the last bin. For
every $\lambda\ge0$, an independent upper bound is

$$
\lambda B+\sum_j\max(0,v_j-\lambda w_j).
$$

This follows by subtracting the priced constraint and
using $x_j\le1$ on positive terms and $x_j\ge0$ on the
rest. The threshold ratio supplies $\lambda$. The replay
checked exact equality using integer arithmetic and
fractions for every table, including the randomizations.
These pooled bounds allow the optimizer to ignore strata.
They apply to the fixed binary masks and uniform sampling
inside each bin. Raw scores or additional covariates can
split a bin further.

| Flags | Occupied bins | Smallest bin | Best half-list gain | Median after shuffling | Shuffle tail | Extra rejections at 99% recall | Shuffled median |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 16 | 28,525 | .03090% | .03918% | .810 | 91.88 | 107.41 |
| 13 | 8,192 | 228 | 1.10443% | 1.10206% | .385 | 1,968.93 | 1,981.23 |
| 17 | 30,893 | 1 | 1.45869% | 1.45580% | .395 | 7,286.46 | 7,315.10 |

Half-list gains use the pooled random rate of
4,093,353 / 4,542,689. Shuffles draw exact multivariate
hypergeometric counts conditional on bin sizes and the
total passed. The reported upper tail includes the observed
table in numerator and denominator. The three rejection
tails were .635, .625 and .675. These comparisons measure
how much apparent improvement can come from choosing
which bins to keep after observing their outcomes.

## Single flags at 99% expected survivor retention

Rejecting 1% uniformly loses 40,933.53 survivors and removes
4,493.36 known composites in expectation. At the same
survivor loss, choosing the better rejection direction in
hindsight adds just **1.43** known removals for the overlay.
The random-peer control adds 1.65, the narrowest spans
9.09, the rising diagonal 12.22 and the complete-line flag
14.48. For the last flag the optimizer discards some line
centers. Both sides of every flag contain survivors. Keeping
every survivor therefore permits zero flag-only rejections.

The direct public extension removed all 449,336 known
composites without losing any later survivor. It already
forms part of the baseline. Neither experiment identifies
a verified prime or measures eventual prime yield.

## Reproduction

Use the sorted 40-bit file from the
[public census](gfn_family_four_even_census.md#replay).
One M4 thread took 13.89 CPU / 14.21 wall seconds,
peak resident memory 998,686,720 bytes. The time includes
reconstructing the earlier cut, rankings, checks and all
randomizations. No GPU or cloud job.

On the research Mac use the following one-thread prefix.
The offline environment includes the existing launcher imports.

~~~sh
probe() {
  rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 \
    OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
    --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
    --with google-colab-cli==0.8.1 --python 3.12 python -B -u "$@"
}
probe gfn_family_four_flags.py live.bin
~~~
