# Does a multiplier's prime yield transfer across disjoint products?

## Protocol before training · December 22, 2026

Every current base is C = d S where S consists of five variable
fields. A persistent difference between multipliers could help
rank the shallow survivors. Complete residue periods predict no
advantage from a fixed d once all its prime divisors are below the
cutoff. A positive result would require a finite-grid effect beyond
this prediction. Earlier [family losses](gfn_discovery_parity_siblings.md)
and [individual-field losses](gfn_discovery_field_forecast.md)
did poorly at predicting the next composite flags. Use proved
prime labels instead. The target has no such labels.

* Use the canonical 5,801,814 distinct bases and the [same tags](gfn_discovery_yield42.md)
  at the five-set level, PCG64 seed 202612220421. Train on all
  existing C²+1 labels on tags 0 and 1 and C⁴+1 labels on tag 2.
  Require the archived screen and positive hashes. Validate on C⁴+1
  with tags 3 and 4 and C⁸+1 with tags 5 and 6. All cuts use q below
  16,384. Preserve tags 7 through 15, higher powers and the 43-bit
  target outcomes. No split shares any five-set. Single fields and
  the 61 multipliers recur by design.
* Separately in each training panel set pᵢ proportional to
  1/log Cᵢ, rescaling to the total proved count among the survivors.
  For each d score the residual count across both powers divided
  by sqrt(sum pᵢ(1−pᵢ)) in that class. Flag the lowest r = floor(n/20)
  scores among n survivors in each validation panel. Break ties
  by increasing (2654435761 × row-major cell id + 20261222) mod 2³².
  All flags are hypothetical exclusions. Compare with uniform
  selection of n−r jobs before and after the exact additional screen
  through 23,170 (14.5 bits rounded down). Include all survivors
  when fewer than n−r remain. Freeze both predictions, controls
  and complete screen counts before reading validation labels.
* To limit CPU time prove all flagged survivors and a uniform
  sample of 2r of the retained group, chosen without replacement
  from ascending cell IDs with NumPy Generator(PCG64(202612220600+D))
  using choice, D the degree. Count those removed at the deeper
  cut as composites. For all remaining sampled cells require
  a failed necessary congruence or a full predecessor certificate.
  A second implementation must match all IDs and prove positives
  separately. Charge one-thread preparation and validation times.
* For y missed primes and retained total K, lift per paid test
  over uniform is nK/((n−r)(K+y)). Use the expansion estimate of K
  from the retained sample. Invert its exact hypergeometric law
  for a central 97.5% interval per panel, giving simultaneous 95%
  coverage by a union bound under ideal random sampling. This
  concerns the two finite panels with labels fixed, so related
  labels are allowed. For comparison after direct screening replace
  n by the number surviving that screen, floored at n−r. As a
  diagnostic report the lower tail of the flagged count under
  uniform permutation among the 3r audited positions. This last
  null requires exchangeability.
* Require at least 1% estimated lift, lower endpoint above one,
  shuffle tail below .01 and more retained primes than the matched
  deeper screen in **both** panels. Deeper screening retains every
  prime before subsampling. A ranking that cannot beat it in hits
  even at zero scoring charge fails this prioritization test.
  Report counts, misses, recall, sampling power, direct screening
  and feature costs. Promotion would need new independent powers,
  measured full costs and target-scale transfer. At 95% retention
  even perfect exclusion gives only about 5.26% lift.

### Frozen masks before validation labels

The [replay](gfn_discovery_multiplier_transfer.py) fixes all 61 scores
by their ordering and eight SHA-256 digests, each on ascending
little-endian uint32 cell IDs. The smallest adjacent score gap is
.00196326. The 14-bit panels have 224,834 and 173,398 positions.
Flag 11,241 and 8,669. Sample 22,482 and 17,338 control positions.
The deeper screen leaves 217,213 and 167,775. At matched quotas,
its expected lifts over uniform before that extra cut are therefore
1.03509× and 1.03352×. The planned flag counts have about 442
and 170 expected positives. A normal approximation at independent
rare rates gives 80% power for an 18.1% or 29.4% deficit in
flagged primes at one-sided .01 size (roughly .91% or 1.49%
lift). Smaller effects and the joint gate are harder to resolve.

## Two held-out powers

Retire this multiplier ranking. Both point estimates favor keeping
the higher scores by less than half a percent. The 97.5% intervals
for lift include one and exclude 1.01. At equal test counts,
screening through 23,170 instead of ranking has a higher expected
yield on both finite panels, even at the confidence endpoints
most favorable to ranking.

| Quantity | C⁴+1 | C⁸+1 |
| --- | ---: | ---: |
| Distinct bases | 728,235 | 724,460 |
| Survivors at 14 bits | 224,834 | 173,398 |
| Paid test quota | 213,593 | 164,729 |
| Primes in discarded group | 425 / 11,241 | 161 / 8,669 |
| Primes in random retained sample | 907 / 22,482 | 350 / 17,338 |
| Estimated retained primes | 8,617.06 | 3,325.36 |
| 97.5% interval on retained count | 8,034–9,231 | 2,964–3,719 |
| Estimated recall | 95.300% | 95.382% |
| Lift vs uniform | 1.003152 | 1.004016 |
| 97.5% interval on lift | .999741–1.006298 | .998394–1.008948 |
| Lower permutation tail | .13614 | .20167 |
| Composites removed by extra half bit | 7,621 | 5,623 |
| Expected missed primes after direct screen and uniform selection | 150.69 | 63.30 |
| Ranked yield / expected direct yield | .969149 | .971457 |
| 97.5% interval on ratio | .965854–.972189 | .966018–.976229 |

Of the 59,730 sampled or flagged positions, 1,922 had a divisor
in the extra half bit. The remaining 57,808 entered the primality
checks. Among the **1,843 verified primes**, 586 fell in the
flagged group. Direct screening retains every prime through its
new cutoff. Uniform subsampling to the same quotas would retain
an estimated 274.31 and 97.70 more primes than ranking. The two
expected miss counts use estimates of total primes in the
respective panels. No target prediction uses this lift.

As a retrospective check, apply the frozen flags only to the
direct survivors. The flags still include 10,853 and 8,422 cells.
The omitted primes are identical. At these revised quotas
the point lifts over uniform on the direct survivors are 1.00312
and 1.00423, with respective upper endpoints 1.00627 and 1.00917.
This comparison reuses the same estimated prime totals.

### Uncertainty and independent checks

For N retained cells and a sample of size s, observing x positives
has probability binom(K,x) binom(N−K,s−x) / binom(N,s) if there
are K positives. Invert both inclusive tails at 1/80 with integer
arithmetic. Lift increases with K because y is fixed. A separate
calculation with binom(s,x) binom(N−s,K−x) / binom(N,K)
checked all four endpoints and the four adjacent rejected counts.
The recurrence matched enumeration on 74,529 combinations through
N = 26. A separate sum over placements of the observed positives
among all three samples of size r reproduced both permutation tails.

The main code used inverse column joins for the shared cut,
forward products for the extra cut, a base-three Euler condition
and full predecessor proofs. The independent pass used insertion
ranks in the combinatorial index, gcd against whole products for
both cuts, the base-two Euler condition and [column proofs](gfn_discovery_yield42_check.py).
The product of the three prime powers from the column exceeds
the square root of the candidate. Both methods reproduced the
training hashes, all eight frozen masks and all four positive
digests. The positive hashes in the replay were supplied by the
independent implementation after the selections were frozen.

### Work charged

On the M4, reconstructing the training labels and fitting took
11.95 CPU seconds. Reusing its fixed ranking took .0298 and .0320
CPU seconds on the two validation panels. Extra direct screening
took .1737 and .0888 seconds, after .6863 and .4429 seconds of
common screening. The proof runs used 2.267 and 9.442 seconds,
or 69.5 and 374.6 µs per input reaching the proof stage.

For a sensitivity, grant free training and scoring. Let t be a
common time per paid test, m the quota, T the extra screen time
and R the upper confidence endpoint of the ranked/direct ratio.
Even granting the ranking zero other cost, direct screening wins
in expected primes per second when T < mt(1/R−1). With the
observed screen costs the thresholds are 28.5 and 22.2 µs per
test rounded upward. Both observed sample averages exceed them.
Real proof costs vary with input and result. The actual full
quotas and target-size powers were never run.

Use the [pinned single-thread environment](gfn_discovery_prefix42.md#reproduction).
Run `python -B gfn_discovery_multiplier_transfer.py --train --labels`.
The two staged runs used 14.40 and 14.53 CPU seconds, peak
154,386,432 bytes. The independent run used 28.04 CPU seconds,
174,931,968 peak bytes. Interval checks used another 2.82 CPU
seconds. No GPU or Colab use. Higher powers and the 43-bit
target band stay available for other hypotheses.
