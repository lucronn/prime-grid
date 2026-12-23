# Coincident primes at a common quartic exponent

## Protocol · December 20, 2026

The [ranking replay](prime_norm_window_wheel_quarticorders.md)
revealed that all 36 held-out prime labels had distinct
exponents. This is a retrospective observation. Reuse only
the [training and test groups](prime_norm_window_wheel_quartictransfer.md)
at \(64\le a<384\), screened through \(2^{17}\). Count
within-exponent prime pairs and look for an exact
counterexample to mutual exclusion in training.

Condition on the prime total. Compute the probability of
zero pairs under uniform sampling without replacement and
under independent rates proportional to the established
TF17 formula, using that formula directly. Check the
coefficient calculation against enumeration on a toy
population. Quantify the greatest possible gain from
negative dependence alone among the 2,351,260 TF56
slots of the [staggered model](prime_norm_window_wheel_quarticfifo.md)
when exponent groups are independent and individual
marginal rates are fixed. Retire it as a calendar lever
if even perfect repulsion gains less than one percent
of the attempts at .50. Do not spend new holdout labels.

## Result

At \(a=70\) both \(v=-55,25\) give proven primes.
Of 128 training exponents, 40 had one prime, nine had
two and two had three. The 809 survivors contained
64 primes with 15 unordered same-exponent prime pairs
against 14.896 expected under uniform allocation.
The 1,214 test survivors contained 36 primes with no
pairs against 3.134 expected.

For \(m_a\) survivors and \(K\) primes among \(M\)
positions the conditional probability of no collision is

\[
 \frac{[z^K]\prod_a(1+m_a z)}{\binom{M}{K}} .
\]

The numerator chooses zero or one label per group.
Moving a label from a larger to a smaller group when
their sizes differ by at least two increases the
quadratic coefficient of those two factors and
preserves the other coefficients. Balancing all sizes
therefore gives an upper bound. The test probability
is .0349821, below the balanced .0498670 for 130
groups of six and 62 of seven.

For independent nonuniform rates \(p_i\), cancel the
all-fail factor and use odds \(w_i=p_i/(1-p_i)\).
Replace each \(m_a\) by the group's sum of odds and
the denominator by \([z^K]\prod_i(1+w_i z)\).
The heuristic \(p_i=17e^\gamma/(4a+1)\) gives .0329728.
An exhaustive six-label unequal-odds check agrees at
every degree. The unusual test count was selected after
inspection. Neither this count nor the training result
justifies a transferable selection rule.

## Limit on the value of repulsion

Fix a list independently of prime outcomes and assume
independence across exponents. For any group the union
bound allows at most the sum of marginal probabilities
\(s\). Under within-group independence the union
probability is at least \(s-\sum_{i<j}p_i p_j\).
The difference of products of group failure rates is
bounded by the sum of positive differences. With
\(n=2{,}351{,}260\) attempted TF56 slots, at most
\(m=41\) per exponent and
\(p_* = 56e^\gamma/(4a_0+1)\), the increase is at most
\(n(m-1)p_*^2/2 < .000004240\) in absolute probability.

More precisely, \(-\log(1-s)/s\) increases with \(s\)
by its power series. Set \(R=-\log(1-mp_*)/(mp_*)\).
The excess log failure reduction above independence
is bounded by \((R-1)\sum_i p_i\), since the independent
log reduction already exceeds the sum. Here
\(R<1.000006156\). Dividing the excess by the minimum
single-slot probability across the original exponent
window gives fewer than 14.84 equivalent TF56 slots,
or .00064% of the schedule. Even this grants complete
repulsion free of charge. These are fixed-list bounds
conditional on the previous rates. Empty slots can
only lower the absolute bound under this conditioning.
No constraint on cross-exponent dependence, change in
marginal rates or label-based adaptive sampling follows.

Retire this route for the current calendar. Keep the
same proof, replay, screening and reserve charges and
roughly 138,000 conditional years to .50. No new labels
or exclusions were used.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticpairs.py
~~~

The [replay](prime_norm_window_wheel_quarticpairs.py)
took .97 CPU and 1.08 wall seconds on one Apple M4
thread, peak RSS 54,542,336 bytes. No GPU or cloud.
