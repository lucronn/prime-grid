# Does the position of each surviving neighbor help after screening?

## Protocol before joining masks to known outcomes · December 24, 2026

The [count of survivors](prime_thirteen_survival.md#measured-results)
had a 9.48% lead over chance on the 213-bit sample. At the same
cut this became .004% on four other samples. A pure count loses
which sites were clear. Test the complete ordered mask, including
irregular gaps and asymmetries, for **incremental** value after
directly screening the center. The [earlier spacing study](prime_thirteen_geometry.md)
placed the neighbors around x. Here put them around the much larger
output $F=(2x)^8+1$. The five sets of proved outcomes are public.
This is a retrospective diagnostic. Keep all new populations sealed.

* For training use only the original 213-bit sample, all x for
  which F survives through 4,096. Each of the twelve bits records
  whether $F+30030r$ survives primes through 719 for r from −6
  to 6, excluding zero, with the lowest bit at −6. Retain direction.
  Indeed $F$ is 0 or 2 modulo 17 by Euler's criterion. Survival
  forces 2, so the neighbor at +4 is always divisible by 17.
  For each mask with n examples and h proved primes, rank by
  $(h+32p)/(n+32)$, where p is the pooled training prime fraction.
  Give unseen masks p. As controls use the identical formula on
  counts only and on masks with training labels shuffled within
  1,024-input blocks by PCG64 seed 20261224401. No tuning.
* Recreate the 211, 212, 214 and 215-bit samples. Take one quarter
  rounded down of the 4,096 survivors per original block. Use the
  earlier priority draws for random selection and for all ties.
  Compare the learned mask alone, the deeper direct screen through
  8,192 and the combination of that screen with the learned mask.
  Keep quotas identical. Test both learned controls at the deeper
  screen. Freeze all selections before recovering evaluation labels.
  Require the earlier direct counts and quota on every region.
* The primary measure is proved primes for the combination divided
  by the blockwise uniform expectation **after** direct screening.
  Require 5% gain, higher yield than the realized direct control
  in all four regions and higher pooled yield than both learned
  controls. Require a one-sided conditional shuffle tail below
  .025 and lower 95% whole-block bootstrap endpoint above one.
  Use 19,999 draws of each in that order, PCG64 seed 20261224402,
  resampling blocks within region. Report missed primes, omission
  sensitivity, costs including and excluding training, and the
  same diagnostic for the mask alone. Scheduling also requires
  lower CPU cost per prime than direct screening. A pass would
  still require new data. Retire the table on failure.
* Verify all masks by gcd, all labels on the screened pools via
  independent proof arithmetic, and the main selections by exact
  fractions. Charge one low-priority M4 thread and report the
  extra validation cost. No GPU or new prize-size outcomes.

## Results on the five archived populations

The [ranking and checks](prime_thirteen_mask_transfer.py) reproduced
3,516 proved primes among 34,614 training inputs. These supplied
2,047 different masks of at most 2,048 given the forced gap at
+4. The other four regions had 138,621 eligible outputs, 128,374
deeper survivors and 14,077 proved primes. All six methods
filled all **34,462** slots. Direct screening saved 10,247
inputs from further consideration without removing a prime.

| Policy | 211 bits | 212 | 214 | 215 | Total primes | Missed | Recall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Uniform at 4,096 | 860 | 907 | 869 | 861 | 3,497 | 10,580 | 24.84% |
| Learned mask at 4,096 | 856 | 917 | 852 | 856 | 3,481 | 10,596 | 24.73% |
| Direct through 8,192 | 922 | 983 | 946 | 934 | 3,785 | 10,292 | 26.89% |
| Direct plus mask | 921 | 973 | 938 | 914 | 3,746 | 10,331 | 26.61% |
| Direct plus learned count | 917 | 935 | 976 | 904 | 3,732 | 10,345 | 26.51% |
| Direct plus shuffled training | 900 | 980 | 956 | 898 | 3,734 | 10,343 | 26.53% |

After the deeper screen, adding the pattern lost **39 primes**
against the realized direct order. Its matched expectation was
3,779.44. Omitting any one evaluation region still gave fewer
hits than expected. The intervals include equal yield. Retire
this ranking. The difference is small enough to arise by chance.

| Screen before mask ranking | Matched mean | Yield ratio | Null upper tail | 95% block interval | Ratio omitting one region |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4,096 | 3,499.82 | .99462 | .65160 | .96709–1.02248 | .98211–1.00595 |
| 8,192 | 3,779.44 | .99115 | .75025 | .96497–1.01774 | .98343–.99521 |

Shuffles assume exchangeability conditional on each block's
survivor and prime counts. The bootstrap uses whole blocks as
sampling units. These retrospective diagnostics share outcomes.
The reported differences cannot measure future prime yield.
The run checked all 173,235 masks by direct gcd, all eligible
labels by [separate arithmetic](prime_thirteen_survival_check.py)
and both mask orders by exact fractions.

### Costs on the reduced examples

CPU milliseconds reconstructed from shared timings include x
generation, screening, priorities, ordering, selected decisions
and proof replay. The ranked paths pay for masks on the entire
4,096 pool as implemented. Deferring masks until after the deeper
cut would reduce this work. Charging training once adds 562.441
ms to the four regions together. The learned controls are
diagnostics outside the cost comparison.

| Policy | Setup | Decisions | Proof replay | Per prime after training | Per prime including training |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform | 198.880 | 288.540 | 231.697 | .20564 | .20564 |
| Mask | 252.081 | 288.319 | 233.131 | .22222 | .38379 |
| Direct | 232.342 | 291.187 | 251.441 | .20475 | .20475 |
| Direct plus mask | 284.424 | 290.573 | 250.694 | .22042 | .37056 |

The mask cost 45.804 ms and the direct extension 35.230 ms.
The combination cost 7.65% more per prime even after training.
All evaluation decisions and proof replays cost 2,097.539 ms,
including unselected labels. Independent integer checks took
3.706 CPU seconds. Process total 9.59 CPU / 10.06 elapsed
seconds, peak 138,805,248 resident bytes on one M4 thread.
The existing data generation and previous runs are separate.

## Target-width protocol before the mask census

Use all 4,542,689 distinct [published 36-bit survivors](gfn_family_four_even_census.md)
with $P=(4z^4)^{2^{21}}+1$. Form the same twelve bits from
$P+30030r$ through 719. Reuse the mask learned at 213 bits
without refitting. Rank the upper half rounded down within
each of the [343 height and valuation groups](gfn_family_four_flags.md)
with PCG64 seed 20261224403 for ties. Also take a random half
by the same priorities. Freeze both selections before joining
the public 40-bit outcomes. Validate all residue tables and a
systematic sample of masks independently. Require a 1% relative
gain over the matched mean and a positive lower endpoint over
9,999 whole-height resamples with seed 20261224404 for further
study. The two families can have different mask distributions.

Give a second method every 40-bit answer. Find all mask values
at 36 bits that only occur on inputs removed by 40 bits. Their
total population is the most a rule using only these masks can
reject while keeping every observed survivor. Also compute the
[optimal randomized choices](gfn_family_four_flags.md#how-much-can-a-lookup-table-fit-by-chance)
at 99% recall and at a pooled quota of 2,271,257 selections.
These ceilings use uniform choices inside each mask. The endpoint
is a sieve pass with unresolved primality. Keep all later cuts
sealed and use one offline thread.

## All 3,072 possible patterns have both outcomes at prize size

The [inventory replay](prime_thirteen_mask_inventory.py) covers
4,542,689 distinct inputs with 100,000,048 to 100,300,478 digits.
Of these, 449,336 were removed between 36 and 40 bits, leaving
4,093,353. **Zero** can be removed by the 12-bit pattern alone
if all 4,093,353 survivors must be retained. This is a finite
statement about the published list and this specific selection rule.

There are twelve neighbors, so initially there are 4,096 patterns.
The 17 obstruction depends on z. For $17\mid z$ we have $P=1$
modulo 17. For other z the exponent is a multiple of 16 and
$P=2$ modulo 17. Since $30030=8$ modulo 17, the cell at $r=+2$
is blocked in the first case and $r=+4$ in the second.
The two bits cannot both be set. This leaves at most
$3\cdot 2^{10}=3072$ patterns.

All 3,072 occur. **Each pattern includes both a confirmed
composite removed in the extension and a survivor**. Any
exclusion by pattern value therefore discards at least one
survivor. The code verified every residue table against direct
powers, then independently checked 6,144 representatives after
seeing the mixed counts. For each mask it took the smallest z
of each outcome, looked up membership by binary search in the
digest-checked 40-bit file, and reconstructed all twelve flags by
gcd against the product of the primes through 719. The two results
are screening statuses. The surviving centers have open primality.

| Comparison at 2,271,257 slots | 40-bit survivors |
| --- | ---: |
| Matched uniform expectation | 2,046,597.695 |
| Random draw | 2,046,312 |
| Learned mask | 2,046,620 |

The learned ranking kept 22.305 more than expected, **+.00109%**
relative, with a 95% height-block interval of −.02499% to
+.02756%. It missed 2,046,733 survivors. The inventory shares
seed primes across blocks. The resampling interval is descriptive.
Even choosing acceptance rates in hindsight using the answers,
the largest expected relative gain against **pooled** random
selection at the same quota was .64598%. At 99% expected recall
the hindsight optimum removes 1,444.55 extra known composites
over uniform rejection, at a loss of 40,933.53 survivors.
The direct extension identifies all 449,336 removals.

### Digests and replay

The masks are unsigned 16-bit values in increasing z order,
low bit at −6. The witness file is represented by its digest
over the 3,072 rejection seeds then the 3,072 survivor seeds,
each in increasing mask order. All z values are unsigned
64-bit integers. The byte order is little-endian.

| SHA-256 input | Digest |
| --- | --- |
| Masks | 0bc395deb90e4d225fa57f5965e3b09b21771c80d4ac761c38bfa0f91c57d67b |
| Random selection by z | 2f22d71fdb9d9c29301d86379f3b25e55984090b144bea772bbd2228158a2f29 |
| Learned selection by z | 71bdfaaf2a8ed986e577808fab54cbf060e3c0c43a2bd1704a154f51fb77d42e |
| Witnesses | 4c791a86ceaa95cc9c86eb5b8b6233f6ff5396d53470ac6180bc0b9c2c27c81d |

Use the [run13 environment](prime_thirteen_survival.md#reproduction)
and [live.bin reproduction](gfn_family_four_even_census.md#replay).
Run each command separately.

~~~sh
run13 prime_thirteen_mask_transfer.py
run13 prime_thirteen_mask_inventory.py live.bin
~~~

The inventory run used 7.83 CPU / 8.72 elapsed seconds and
486,424,576 peak resident bytes. With the additional witness
check the repeat used 7.87 CPU / 8.31 elapsed and 513,441,792
bytes. Mask calculation with table checks used 1.037 CPU
seconds and ranking with both priority lists .604 seconds
in the repeat. These runs use one low-priority M4 thread and
reuse the 40-bit census. No GPU or cloud runs.
