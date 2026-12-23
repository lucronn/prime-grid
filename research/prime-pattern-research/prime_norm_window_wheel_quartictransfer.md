# Held-out prime yield from the 24 growing Jacobi signs

## Protocol · December 20, 2026

The [presence model](prime_norm_window_wheel_quarticalert.md)
requires exceptional specificity. Test the much
weaker hypothesis that a simple model of these
signs enriches even a single top pick at a fixed
exponent on a smaller range. This measures genuine
prime yield. No transfer to the physical strip
is assumed.

* Recreate the 41 admissible signed quartics for
  each \(a=64,\ldots,383\). Use all primes through
  \(2^{17}\) to screen both arms. Label every
  survivor by the deterministic base-three Euler
  criterion. Check every positive independently
  with base six using Python integers. Verify
  every grown sign by direct Jacobi evaluation.
  The previous sign and prime-modulus pilots used
  lower exponents. No other family enters training.
* Use \(64\le a<192\) for training. Keep the
  chronological halves \(192\le a<288\) and
  \(288\le a<384\) for evaluation only. Keep
  all 41 related labels and all their features
  together at each exponent. Reserve \(a\ge384\)
  and other families for separate studies.
  Exclude strata with fewer than two survivors
  from fitting and scoring, recording their counts.
* For each eligible exponent pick exactly one
  TF17 survivor. Primary model is ridge regression
  on the 24 signed bits from the
  [frozen census](prime_norm_window_wheel_quarticcodes.md).
  Other models are these 24 plus all 276 pairwise
  products, 82 multiplier-parity indicators alone,
  and those indicators plus the 24 signs. Center
  features and labels by exponent, use ridge
  penalty equal to half the number of training
  survivors on raw centered columns and no
  intercept. Break ties in a fixed pseudorandom
  order using seed 20261220369. Include a uniform
  pick, a shuffled-training linear fit and a
  conventional deeper sieve through \(2^{19}\)
  choosing the first survivor in that same order
  (first unrestricted if none survive).
* Fit once before evaluating test prime labels.
  Primary metric is total top-one true primes
  divided by the exact random expectation at
  frozen exponent margins. Report recall and
  hits per arm. Test the four trained models
  with one-sided exact within-exponent shuffle
  tails and Bonferroni .05/4. Advance a sign
  predictor only with an adjusted pass, positive
  lift on both halves and more hits than the
  deeper sieve overall. Also require incremental
  gain over row-only for the combined model.
  Report 95% common conditional odds intervals
  translated to yield and a 16-exponent block
  bootstrap sensitivity with 4,096 resamples.
  No retuning after opening the holdout.
* Compare the test count and measured incremental
  costs to screening all TF17 survivors, including
  lost primes at the cutoff. Preserve all negative
  findings, unresolved physical labels and previous
  full-scale accounting. One low-priority M4
  thread, target under eight CPU seconds. No
  physical-size powers, GPU or cloud.

### Nuisance and power controls

Before opening the new labels, freeze a second
test on the primary picks conditioning also on
holdout prime totals for each multiplier and
parity. Use an exact sparse coefficient recursion
with a 100,000-state limit. Check signature
overlap across the split. Also simulate the
power of the primary model at a planted odds
multiplier 16 for the first **minus sign at m=7**
being negative, keeping all exponent margins and
tie breaks fixed. Refit 512 times with seed
20261220370 and count the .0125 shuffle-tail
crossings. This is a sensitivity for that rule
alone. The synthetic control is ineligible for
a discovery claim.

### Checks after the frozen comparison

The linear fit and shuffled training each found
eight primes, whereas both the uniform and TF19
picks found two at the frozen tie order. Compute
the exact expected number under random tie
breaking after TF19 to assess that seed. Check
the only cross-split code repetition, compare
the actual sets of picks and independently
verify the primary upper tail by integer polynomial
coefficients. Hold all predictors fixed.

## Result

The linear fit picked **8 of 36 primes** in 192
attempts versus 6.319 expected from random choices.
The one-sided conditional tail was .28873. Training
on shuffled labels also found eight primes with
only 16 of 192 picks in common. None of the four
models passed the frozen threshold. No candidate
is excluded using these scores.

### Inputs and proof labels

The [replay](prime_norm_window_wheel_quartictransfer.py)
generates the full grid with \(y=(-2)^a\) and the
same multipliers and signs as the target pool.
The two-adic valuation of \(N-1\) is \(2a\)
because \(v\) is odd. For a fixed exponent,
equal values would require
\((s_v-s_w)y=w-v\), forcing equal signs and then
\(v=w\) by the multiplier range. This proves
there are no shared integers across the split.

All labels are 17 modulo 24. Write \(L=2^{2a}\)
and \(N=L^2+uL+1\) with \(u=s_v(-2)^a+v\) odd
and \(|u|<L\). A prime gives Euler value minus
one in bases 3 and 6. Conversely a base-three
minus-one endpoint forces every prime divisor to
be one modulo \(L\). A composite below
\((L+1)(2L+1)\) could only be \((L+1)^2\),
which would require \(u=2\). This is the
[deterministic quartic proof](prime_norm_window_wheel_quarticrows.md).
The replay used gcds with disjoint prime products
through 251, 4096 and 131,072, followed by FLINT
base-three powers. Python integer base-six powers
independently confirmed every prime. All 24 signs
per survivor agreed with direct Jacobi evaluation.

Training had 5,248 raw labels and 809 TF17
survivors, 64 prime. Its only singleton was
composite. All 192 held-out exponents had at
least two survivors, yielding 1,214 of 7,872
raw positions and 36 primes. There were 808
distinct training signatures among the eligible
training rows and 1,213 held-out signatures.
The only shared signature across the split
was 11185540 at \(v=-19,\ a=72,360\).
The fitted rules use no lookup of prime labels
by signature. The common residue patterns can
still induce dependence.

### Frozen rankings

For an exponent with \(n_a\) survivors and
\(k_a\) primes the random top-one probability
is \(k_a/n_a\). Conditional on the margins
and independent within-exponent permutations,
the total hit count has generating function
\[
 \prod_a \frac{n_a-k_a+k_a z}{n_a}.
\]
Exact integer coefficients gave the same
primary tail as the probability recursion.
The halves have expectations 3.8504 and 2.4683.
The table reports unadjusted upper tails. The
four adjusted comparisons require .0125 or less.

| Rule | First half | Second half | Lift | Recall | Tail |
|---|---:|---:|---:|---:|---:|
| Frozen random ties | 1 | 1 | .317 | 5.56% | .99226 |
| TF19 and frozen ties | 1 | 1 | .317 | 5.56% | .99226 |
| 24 signs | 5 | 3 | 1.266 | 22.22% | .28873 |
| Shuffled training | 5 | 3 | 1.266 | 22.22% | .28873 |
| Signs and products | 2 | 1 | .475 | 8.33% | .96596 |
| Row only | 4 | 2 | .950 | 16.67% | .62600 |
| Rows and signs | 5 | 3 | 1.266 | 22.22% | .28873 |

TF19 removed 128 more composites. Every exponent
still had an available choice. Its exact expectation
over fresh random tie orders is 6.8227, so the
two hits on this particular tie order make a poor
standalone comparison. Adding row identity to
the signs left 183 of 192 top picks unchanged.

### Uncertainty and nuisance effects

For a common conditional odds ratio \(\theta\)
between the selected and unselected labels,
replace each top-one probability by
\(\theta k_a/(n_a-k_a+\theta k_a)\). Invert the
two exact .025 tails and divide the implied
expected hits by the null expectation. These
are model-based 95% intervals for conditional lift.
The block sensitivity resamples twelve contiguous
blocks of sixteen exponents with replacement.

| Trained rule | Conditional lift interval | Block percentile interval |
|---|---:|---:|
| Signs | .581–2.213 | .565–1.939 |
| Signs and products | .100–1.268 | 0–1.148 |
| Rows | .366–1.853 | .330–1.579 |
| Rows and signs | .581–2.213 | .565–1.939 |

The prime-researcher agent suggested conditioning
on the holdout prime count in every multiplier
and parity row as well as each exponent total.
The sparse recursion selects \(k_a\) members of
the eligible set for each exponent. It deducts
those choices from the remaining row totals and
counts hits on the frozen linear picks. It
retains 738,498 configurations with conditional
expectation 5.3570. The fraction with at least
eight hits is .05550. This secondary comparison
also falls short.

In the planted control, positive subsets of the
observed size were weighted by \(16^j\), where
\(j\) is the number of members with the chosen
negative sign. The entire linear fit was redone
on each synthetic training set. The primary
shuffle threshold was 13 hits. Mean hits were
12.805 with 278 passes in 512 trials. Even this
one strong artificial effect has only about 54%
power in the specified protocol. The real negative
result gives no universal bound on weaker effects
or other candidate families.

### Cost and next test

In the final run the TF17 holdout scan cost .115
CPU seconds. Testing every survivor in base three
took .333 seconds, plus .095 for all base-six
confirmations. The 192 linear picks alone cost
.0517 base-three seconds, an 84.48% reduction
or 6.44 times less work at the expense of missing
28 of 36 primes. A random 192 picks cost .0522.
Held-out sign construction added .0252, all
feature matrices .00885, and fitting the linear
rule .00017. Training required .0539 for TF17,
.0164 for signs and .0546 for both proof stages.
The additional TF19 scan cost .189 seconds.
These small integer timings establish no equal-odds
speedup on the physical search. The one-T4 and
one-M4-thread .50 projection remains about 138,000
years including the earlier proof and replay terms.

Next check a stronger retrospective question. Can
**any** affine rule on the 24 signs achieve high
recall and zero false positives even if given all
the holdout labels? Use exact convex intersection
witnesses and keep this distinct from prediction
on a fresh population. The range starting at 384
has not been used in this study.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quartictransfer.py
~~~

Two runs including the audit cost 3.68 M4 CPU and
3.82 wall seconds, peak RSS 114,393,088 bytes.
No GPU, cloud, qualifying prime or target power.
