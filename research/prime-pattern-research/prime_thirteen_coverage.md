# Does the 13-prime ranking save tests across an entire search?

**The historical advantage did not clear the decision threshold.**
The top quarter recovered 7.41 of 20 discoveries on average
versus five expected by chance. The exact upper tail was 9.66%.
At prize size ordinary screening selected more candidates from
the archived available list than any weighting of the two
neighbor counts at the same quotas, even with full hindsight.
The learned 12-bit pattern also missed its transfer criteria.
[Historical results](#complete-historical-search) ·
[Prize results](#prize-sized-archive) ·
[Limits and transfer](#maximum-yield-from-the-observations)

## Protocol fixed before scoring the full intervals · December 23, 2026

The [earlier replay](prime_thirteen_predict.md#which-exponent-would-we-try-first)
knew which 8,192-wide blocks contained a discovery. A search
has to spend time on blocks with zero discoveries too. Use
the December 19 archived [PrimeNet status](https://www.mersenne.org/primenet/)
and [factoring effort](https://www.mersenne.org/report_factoring_effort/)
records for two comparisons. The archive was collected before
the 13-prime ranking was proposed. The discovery list and some
candidate statuses have been seen in earlier comparisons.

* Historical interval [500,000, 84,000,000). The lower cutoff
  permits twelve positive neighbor sites even at twice the
  spacing. The upper cutoff starts the first million in the
  snapshot with incomplete coverage. Require all status totals
  below that boundary to be accounted for by reported primes,
  known factors and verified tests. Match every reported prime
  count against SymPy 1.14.0. Treat this as a retrospective
  comparison of known discoveries. Use the status totals only
  for the coverage audit. Derive individual eligibility using
  a uniform screen, without using eventual factor depth.
* Prize interval [333,000,000, 450,000,000). These are the whole
  millions of prize-sized exponents in the existing archive.
  Measure whether each policy selects exponents in its unassigned,
  untested list with trial factoring recorded. Query pages came
  from slightly different times. Assignment, prior tests and
  varying factor effort can affect membership. Missing entries
  have no individual compositeness label here. Measure how many
  untested entries the aggregate table has beyond the list.
  Use an adversarial allocation of these extra entries to bound
  sensitivity, conditional on a nested snapshot.
* Generate every prime exponent x and exclude those with a
  divisor 2kx+1 at 1 ≤ k ≤ 16. For the deeper comparison extend
  through k = 32. Each q tested is less than (2x+1)² and can
  divide only if prime, by the order of 2. Use q ≡ ±1 mod 8
  and discard q with small prime divisors before modular powers.
  Independently reproduce all first hits and all neighbor counts.
* Strata are millions of exponents crossed with x modulo four.
  Spend one quarter of the screened candidates in **every**
  stratum in expectation. Rank by decreasing count of actual
  primes at x ± jD, j = 1 through 6 and D = 30,030. Split ties
  uniformly, allowing a fractional last slot. Compare to uniform,
  doubling D, and uniform among the deeper passes at the original
  quota. All counts and costs average the random ties. Compare
  the cost proxy x² log₂ x, summed over selected tests, as a
  sensitivity to size. This proxy does not include transform
  thresholds, retries or proof costs.
* Primary endpoint is historical discovery recall per modeled
  work relative to uniform selection. Also report raw discovery
  hits and missed reports. Use 99,999 independent uniform-label
  shuffles in the historical strata for the one-sided tail of
  the D hit total, keeping the report count per stratum. Use
  19,999 whole-million bootstrap samples per interval for
  uncertainty on the yield ratio, PCG64 seed 202612232101
  for shuffling and 202612232102 and 202612232103 for the two
  bootstraps. Bootstrap intervals are descriptive. For a new
  study require at least 1.05× historical yield, lower endpoint
  above one, shuffled tail below .025 and better yield than
  both controls. A positive replay still needs genuinely new
  discoveries for confirmation. Apply no time credit for
  predicting archive membership.
* Give an oracle the stratum and score of every historical
  discovery. Within each class of equal observed features
  suppose locations are exchangeable. Bound its chance to
  find one of the reports in 14 tests and how many tests
  it would need for a 50% chance. Repeat allowing both scores.
  This deliberately favorable comparison quantifies how
  many exponents remain tied, conditional on that restriction.
  It does not constrain other observations or future primes.

Keep the two published factor-depth checks on the original
grid separate from the primary counts. Leave reserved generalized
Fermat results unopened. Use one low-priority CPU thread.

## Can different weights rescue the ranking?

### Protocol after the density comparison

On the prize interval the top quarter selected 577,930.89
available exponents versus 578,988 expected uniformly.
Extending the direct check from k = 16 through 32 selected
594,288.24. Examine all rules using the same observations by
giving them the exact archive counts in every class, including
counts in the evaluation data. This is a ceiling on predicting
a specific list from a feature. A candidate entering that list
remains unresolved.

1. Within every million and residue class modulo four, compute
   the largest possible expected membership count in a quarter
   of the shallow passes. Allow any fixed probability of
   selection per feature class, with uniform treatment of ties.
   Use the D count, the pair of D and 2D counts, and the exact
   oriented 12-bit D mask. Give each stratum its own oracle.
   Also use the oriented D mask with just modulo four and no
   exponent range information, with a quarter quota by residue.
   Check each optimum by a primal allocation and an independent
   exact dual bound. Compare the direct extension under each
   quota. Test whether adding all 3,041 unassigned-list gaps
   to the oracle's yield could change the ordering, conditional
   on nesting.
2. For an implementable mask prediction, fit (members + 1) /
   (candidates + 2) separately by x modulo four and 12-bit
   mask in [333, 390) million. Leave a million-wide gap,
   then spend a quarter of each million and residue class in
   [391, 450) million, breaking score ties uniformly. The gap
   exceeds the combined offsets of both windows. Count hits,
   compare with uniform and direct screening, and resample
   19,999 whole evaluation millions with PCG64 seed 202612232104.
   Require the trained rule to beat both controls and have a
   95% lower endpoint above uniform. The original density test
   already included these exponents. This evaluates spatial
   transfer of the mask lookup within the observed snapshot.
3. Verify the 12-bit flags by a second implementation that
   also regenerates all exponents and early divisors. The
   check of primality for these small neighboring integers
   is separate from the large Mersenne candidates.

### Robust comparison for the D count

The D-only maximum on the observed inventory fell 2,724.12
short of the direct control. Adding 3,041 unknown entries to
that maximum alone could reverse it. Tighten the sensitivity
by charging the direct policy whenever it also admits an
added record. Freeze the following check before calculating
the corrected margin. This remains conditional on nesting.

In one million let h be its number of extra untested entries.
For each of the two residue strata the direct selection
probability among k = 32 passes is n/(4d), with n shallow
passes and d deeper passes. Take b to be the smaller of the
two probabilities. For an extra entry in count class i with
selection probability wᵢ, its contribution to the D policy
minus direct is at most 1−b if it passes the deeper screen.
For a shallow pass that fails the deeper screen it contributes
wᵢ ≤ 1−b+bwᵢ. A shallow failure contributes zero. Thus a
bound on the advantage over direct in that million is

    (1−b)h + max Σᵢ (aᵢ + b fᵢ) wᵢ − H,

where aᵢ counts known inventory members, fᵢ counts all
additional rejections at k = 17 through 32, and H is the
direct hit expectation on known members. Use the smaller of
this and the earlier bound with b = 0 in each million.
Compute each maximum under the same per-residue quotas
and verify by exact rational arithmetic. This allows the
ranking to be chosen after all missing entries are revealed.

### Wider direct control after the bounds at 32

The two-count oracle and the full-mask oracle pooled by
residue both exceeded direct screening at 32. Test a direct
extension through k = 128 on the same prize exponents.
This depth is chosen after seeing the preceding ceilings.
Keep the same pool after k = 16, the same quotas and the
same archive outcomes. Compute all first hits through 128
with the two independent methods, checking agreement with
the initial stream through k = 32. Compare with the four
previous oracle maxima. Credit all 3,041 extra entries to
each oracle and zero to the direct extension for a conservative
sensitivity under nesting. Give actual CPU time and the
measured rejection count. This tests direct screening as
a control for predicting a recorded eligibility list, without
crediting eliminated work already done by GIMPS.

## Complete historical search

The aggregate status table covers every prime exponent below
84 million with a known factor, a verified test or a reported
prime. Its next million has 2,605 entries in the unverified
LL/PRP column. The catalog counts agree in every million.
Dropping exponents below 500,000 leaves **4,847,601** prime
exponents with 20 discoveries. The common k = 16 screen
retains 4,225,245, and the deeper comparison retains 4,103,241.

Of the 1,056,311.25 expected test slots, 929,857.25 belong to
the 148 strata with no discoveries. That is 88.03% of the slots.
The earlier 20.59% position reduction used groups chosen around
known reports and a different screening depth. It cannot be
applied as a percentage saving across a search.

| Policy | Expected reports out of 20 | Work / uniform | Reports per work relative to uniform | 95% block interval |
| --- | ---: | ---: | ---: | ---: |
| Uniform | 5 | 1 | 1 | |
| D | 7.411 | 1.000003 | 1.4822 | 0.7164–2.2869 |
| 2D | 7.204 | 0.999998 | 1.4407 | 0.6721–2.2803 |
| Direct through 32 | 5.152 | 1.000000 | 1.0305 | 1.0285–1.0324 |

The D rule retained 37.05% of reports and missed 12.589 in
expectation, averaging ties. Its one-sided shuffle probability
was .09666. An exact check after the replay gave **.096648**.
Each of the 20 winning strata contains one known report.
With a uniform report location, the expected hit given the
location is zero below the boundary score, one above it,
and a fixed fraction on it. Convert these three values to
integer units with a common denominator. Convolve the counts
in two groups of ten and sum all pairs reaching the observed
hit total, counting equality. This exact reference assumes
independent uniform report locations within the strata.
The bootstrap over millions is descriptive since neighboring
sites can span adjacent millions. The primary ranking misses
both the shuffle and the interval requirements.

### How many choices stay tied?

Suppose a predictor even knows which score classes contain
the discoveries within each million and residue. Within a
class assume the location is uniform and each test returns
only success or failure. Let s be the size of the smallest
winning class. On the path with only failures the first J
distinct choices are fixed for any fixed random seed. By
a union bound the chance to hit one in those choices is at
most J/s. Choosing within the smallest winning class attains
this for J ≤ s, since it has one discovery. This also covers
adaptive rules up to the first hit.

| Information in addition to the winning strata | Smallest winning class | Maximum chance in 14 tests | Tests for 50% |
| --- | ---: | ---: | ---: |
| Winning count at D | 1,865 | 0.751% | 933 |
| Winning pair of counts at D and 2D | 144 | 9.722% | 72 |

These are idealized historical bounds. The oracle is given
information unavailable in a fresh search. The calculation
allows other rules to distinguish candidates using additional
features only in separate experiments.

## Prize-sized archive

The 117 full millions contain 5,914,770 prime exponents. The
screen through 16 retained 5,242,042. Through 32 it retained
5,107,068. The December 19 snapshot contains 2,315,952
distinct recorded available candidates in this interval.
The aggregate table counts 2,318,993 untested entries.
The per-million gap ranges from zero to 916. The list was
collected between 03:21 and 03:26 UTC, with the aggregate
table obtained at 03:22. The bounds that include missing
entries assume the inventory is nested within the untested
set of each million at a common time.

All methods use 1,310,510.5 expected slots. All recorded
available candidates pass the direct controls, so a deeper
screen has a structural advantage on this particular endpoint.
Passing even the deepest check leaves primality unresolved.

| Policy | Expected available entries | Entries per work relative to uniform | 95% block interval |
| --- | ---: | ---: | ---: |
| Uniform | 578,988 | 1 | |
| D | 577,930.89 | 0.99817 | 0.99677–0.99962 |
| 2D | 579,085.53 | 1.00017 | 0.99854–1.00178 |
| Direct through 32 | 594,288.24 | 1.02643 | 1.02628–1.02657 |

For D, allowing all possible placements of the 3,041 gaps
bounds the count ratio to uniform between 0.99686 and
1.00212 under nesting. The result gives no scheduling gain.

## Maximum yield from the observations

For a stratum of size n, let class i contain nᵢ candidates,
aᵢ of which are recorded available. A rule gives each
member of that class equal inclusion probability wᵢ and
uses Σ nᵢwᵢ = n/4. Then for any price t,

    Σ aᵢwᵢ ≤ t n/4 + Σ max(0, aᵢ − t nᵢ).

Order classes by decreasing aᵢ/nᵢ, filling a quarter with
one fractional boundary class if needed. Its rate as t
gives equality. The implementation checks the exact dual
value against the feasible allocation in every stratum.
Correlating the picks within or across classes does not
change the expected count at fixed inclusion probabilities.

| Features used by the oracle | Quota groups | Maximum expected available | Direct through 128 |
| --- | --- | ---: | ---: |
| D count | Million × mod 4 | 591,564.12 | 628,417.93 |
| D and 2D counts | Million × mod 4 | 615,829.27 | 628,417.93 |
| All 12 D bits | Million × mod 4 | 817,176.70 | 628,417.93 |
| All 12 D bits | Mod 4 only | 602,249.78 | 628,420.16 |

The D-only bound gives the direct control through 32 a lead
of 2,724.12 entries in the observed list. Under nesting the
[charged bound](#robust-comparison-for-the-d-count) still
guarantees at least **83.58** in expectation. The check
uses exact fractions for all rates and evaluates the dual
at every breakpoint. This is a conservative guarantee.

At 128 the direct screen retains 4,829,694, excluding 412,348
additional composites compared with the original k = 16
screen. It beats even the two-count oracle by at least
**9,547.66** expected entries after giving all gaps to the
oracle. The same conservative margin for the pooled 12-bit
mask is **23,129.37**. The full mask with separate million
and residue classes still has a much higher ceiling because
it can fit individual small groups using their known outcomes.

### Does the full mask transfer?

On the later 59 millions, using the mask table learned on the
first 57 millions and a million-wide gap, the 658,548.25
expected slots selected 291,842.40 available entries. Uniform
selection expects 292,104.50 and the direct control through
32 selects 299,792.42. Relative to uniform the result is
0.99910 with a 95% block interval of 0.99667–1.00147.
Relative to direct screening it is 0.97348 with interval
0.97107–0.97583. These observations reject the trained
lookup for scheduling. The retrospective ceiling with a
separate table in every million requires access to outcomes
that the trained rule could not recover.

The archive has already benefited from large-scale factoring
work. These counts confer no additional prime labels, proof
or GPU throughput improvement. Historical discovery ranks
and available-list membership measure different events.
## Reproduction

The [historical analysis](prime_thirteen_coverage.py) and
[mask comparison](prime_thirteen_coverage_masks.py) use the
[archived manifest](<../experiments/short-transform-332268407/race/common-power/folded-lucas/grid_census_20261219/manifest.json>).
Use `--archive` for a copy of that directory. The manifest
hash and the decoded page hashes are pinned. Reconstruct the
inventory from short.csv, tf77.csv and the lower-depth rows
pages after removing duplicate exposures. The sorted exponents
including the partial 332 million band agree with the archived
uint32 digest. Only complete millions enter the comparison.

The [C++ program](prime_thirteen_coverage_check.cpp) uses a
packed odd sieve and Montgomery powers. The [Python replay](prime_thirteen_coverage_replay.py)
uses a segmented sieve, a separate small-prime table and GMP
powers. All 10,762,371 exponent records agree on both counts
and first hits. Each record is the exponent in little-endian
uint32 followed by three bytes for D count, 2D count and
first k through 32. A zero k indicates no hit. The extension
has one first-k byte per prize exponent through 128. The mask
comparison checks each mark using the C++ list of prime centers
and FLINT at the two outside edges, then compares every bit
with the segmented sieve. Bit zero is the offset −6D.

Use [run13](prime_thirteen_survival.md#reproduction) and a
temporary directory. The raw output redirection preserves the
binary records and the timing output goes to standard error.

~~~sh
trial_dir=$(mktemp -d /tmp/prime-coverage.XXXXXXXX)
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++20 -O3 -Wall -Wextra prime_thirteen_coverage_check.cpp -o "$trial_dir/check"
rtk proxy /usr/bin/time -l nice -n 19 "$trial_dir/check" > "$trial_dir/records.bin"
rtk proxy /usr/bin/time -l nice -n 19 "$trial_dir/check" --extend > "$trial_dir/more.bin"
run13 prime_thirteen_coverage_replay.py "$trial_dir/records.bin"
run13 prime_thirteen_coverage_replay.py "$trial_dir/records.bin" --extension "$trial_dir/more.bin"
run13 prime_thirteen_coverage.py "$trial_dir/records.bin"
run13 prime_thirteen_coverage_masks.py "$trial_dir/records.bin" --extension "$trial_dir/more.bin"
~~~

| Data | SHA-256 |
| --- | --- |
| Original stream | `d11f1bcd1ca5ac1a8cb83276ebd5c28cda739098cad5fb7ae4d556112fc5d82a` |
| Extension | `7741505084f6978f1c616bbcd5993f92cd721dd5484704182794dce2b7be4a43` |
| All prize masks as little-endian uint16 | `6829a98f916bf5bed9fa84edf2a0c4df26f242dabc6acdb73fea70fd5d718017` |

| Single low-priority M4 thread | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| C++ stream through 32 | 4.23 | 4.24 | 29,802,496 |
| C++ prize run through 128 | 8.91 | 8.92 | 30,081,024 |
| Python stream check | 10.08 | 10.21 | 180,535,296 |
| Python extension check | 15.01 | 15.26 | 280,494,080 |
| Complete comparison | 3.56 | 3.86 | 515,686,400 |
| Mask bounds and transfer | 4.05 | 4.35 | 469,975,040 |

The final runs used 45.84 CPU seconds plus 0.36 for the build.
Earlier timed replays, a data check and an initial parse
failure on the table separator rows used another 42.44 CPU
seconds, with 0.49 for the first build. The runs include
independent checks and archive reconstruction. No GPU,
Colab, new large primality tests or reserved outcomes.
