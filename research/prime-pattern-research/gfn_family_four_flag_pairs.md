# Does pooling similar 13-cell patterns reveal a transferable rule?

## Protocol · December 23, 2026

The [17-flag lookup](gfn_family_four_flags.md) saw as few as
one example in a cell. An additive effect could survive across
thousands of cells and still be lost in that lookup. Pool across
cells by fitting two fixed models with 17 terms or 153 terms
(all singles and all distinct pairs). This reuses the published
36→40-bit endpoint after examining earlier results. Treat it
as exploratory and leave later outcomes sealed.

* Rebuild all 17 flags on the 4,542,689 distinct inputs from
  the earlier cutoff first. Use signs −1 and +1 and their
  products. Solve least squares with a separate unpenalized
  intercept per training stratum and a penalty of .01 times
  the squared coefficient norm on the **mean** loss. No
  fitting of the penalty, interactions or cutoff to the results.
  Compare the compressed calculation against the direct
  residual equations.
* Train on odd height blocks, rank even ones, then reverse.
  Score by the linear combination alone. Select half rounded
  down within each of the same 343 strata. Use the earlier
  random order for ties and the same 9,999 resamples of
  entire height blocks. Refit both models to one independent
  shuffle of the labels within each stratum (PCG64 seed
  20261223504) with the same tie order. Include random order
  alone and record actual passes, matched excess, relative
  gain and survivor recall. Require both real folds to gain
  at least 1% with a positive pooled lower 95% endpoint for
  replication on new data. This cutoff matches the lookup.
  A positive result would prioritize a follow-up only.
* Use one low-priority thread offline. The response measures
  absence of an identified divisor in the public band. Final
  primalities are unresolved. No selection removes a candidate
  from the search.

## Observations

**Neither model earned replication.** The interaction model
selected 154.70 fewer survivors than the 2,046,597.70 expected
at random with the same quotas. The single effects alone
lost 45.70. Both are tiny differences. Calling a rejection a
composite based on these scores would lose about half the
later survivors. The direct screen identifies 449,336
composites while retaining all 4,093,353 later survivors.

| Outcome | Model | Passes in 2,271,257 | Odd gain | Even gain | Pooled gain | 95% block interval | Survivor recall |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Published | Singles | 2,046,552 | −.02246% | +.01800% | −.00223% | −.03670% to +.03114% | 49.99696% |
| Published | Singles and pairs | 2,046,443 | −.00380% | −.01132% | −.00756% | −.03813% to +.02149% | 49.99430% |
| Published | Random order | 2,045,979 | −.06116% | +.00070% | −.03023% | −.06044% to −.00037% | 49.98296% |
| Shuffled | Singles | 2,046,448 | −.02686% | +.01223% | −.00731% | −.03890% to +.02468% | 49.99442% |
| Shuffled | Singles and pairs | 2,046,905 | +.01086% | +.01917% | +.01502% | −.01279% to +.04238% | 50.00558% |
| Shuffled | Random order | 2,046,433 | −.02237% | +.00627% | −.00805% | −.03292% to +.01634% | 49.99405% |

The estimates compare each ranking with the **expected**
passes from uniform sampling in each stratum. The single
random draw happens to fall well below this expectation.
Its result exactly matches the old replay. The intervals
resample 49 blocks with the fitted scores held fixed.
Shared grid axes and the use of one training fold for many
predictions limit the inference. The shuffled refit checks
the pipeline and illustrates the noise in either direction.

## Checks and reproduction

The [driver](gfn_family_four_flag_pairs.py) recovers 30,893
observed flag combinations. To fit each model with a small
matrix it counts the inputs and outcomes by combination,
then subtracts the stratum means using training data alone.
It checks the resulting ridge equations against the residual
of every training observation, to absolute error below
$10^{-10}$ after division by the training count. Scores are
rounded to 12 decimal places before ranking. All 17 flags
have the [previous definitions](gfn_family_four_flags.md).
The 13-cell geometry here is applied to structured candidates
for the prize. The ordinary integer grid supplied the idea.

Use the [same one-thread prefix and input](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_flag_pairs.py live.bin
~~~

On the M4 the run used 13.26 CPU / 13.37 wall seconds and
980,697,088 bytes peak resident memory, including grid
construction, controls and checks. Retire both rankings.
The [native arithmetic study](gfn_family_four_rootshift_native.md)
examines reducing work per candidate instead.
