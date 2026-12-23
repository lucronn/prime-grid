# Diffusion on 231 complete rows of the cyclic sum

## Protocol fixed before evaluating the two blocks

Take the [complete rows](proth_cm58wraprows.md) at
\(n=1+58(2^u(3073+6i))^2\). Form 24 consecutive XORs,
with row \(r\) in group \(\lceil24r/231\rceil\) for
\(1\le r\le231\). Convert zero to minus one and one to plus
one. Train the existing [six-step mask model](proth_diffusion_fareyboxneural.md)
on those signs, with seed 2026121827. Rank by log likelihood ratio
within each exponent, breaking ties by smaller index.

Use 4,096 raw indices per exponent and sieve through \(2^{17}\).
Use the twelve highest-ranked survivors per exponent. Freeze and
hash every ranking in both evaluation blocks before computing
either block's labels. Check labels by base-three Proth and
verify the picks independently with FLINT.

| Block | Inclusive range of \(u\) | Starting index |
|---|---:|---:|
| Training | 53–68 | 7,214,019 |
| Test | 119–142 | 24,705,037 |
| Replication | 211–234 | 52,391,609 |

Compare with matched uniform sampling, a random permutation,
and the same permutation after further sieving through \(2^{18}\).
Train separate models with prime labels permuted within exponent
and with the planted target of equality at coordinates 0 and 9.
Record the contingency table for the parity of all 231 rows.
Require 1.5 times the matched expectation, one-sided tail at
most 0.01, whole-exponent 95% bootstrap lower endpoint above one
and more primes than the deeper sieve expectation in both
blocks to advance. Also check the extreme likelihood ratios
per reveal order over all 24-bit inputs, treating their implications
for prize-size prior odds as a model diagnostic.
[Replay](proth_cm58wrapdiffuse.py)

## Held-out results

The ranker picked **49 primes out of 576** against a uniform
expectation of **43.282**. The matched probability of 49 or more
under random selection was **0.20110**, with a central 95% range
of 31 to 56. The model trained on permuted labels found 52. Both
blocks missed the advancement criteria. Training had 19,153
survivors and 3,177 primes.

| Quantity | Test | Replication |
|---|---:|---:|
| Bit lengths | 299–345 | 485–531 |
| Sieve survivors | 28,905 | 28,838 |
| Primes | 2,652 | 1,690 |
| Hits in 288 picks | 31 | 18 |
| Uniform expectation | 26.413 | 16.869 |
| Lift and 95% bootstrap interval | 1.174 [0.825, 1.541] | 1.067 [0.556, 1.630] |
| Uniform upper tail | 0.1984 | 0.4228 |
| Shuffled training hits | 32 | 20 |
| Random ordering hits | 25 | 19 |
| Extra sieve hits | 29 | 20 |
| Extra sieve expectation | 28.037 | 17.867 |
| Planted hits | 288 | 288 |
| Full prefix XOR one among primes | 1,311 of 2,652 | 834 of 1,690 |
| Full prefix XOR one among composites | 13,224 of 26,253 | 13,554 of 27,148 |

The [second calculation](proth_cm58wrapdiffuse_check.py) matched
both complete ranking hashes and counted 31 and 18 selected primes
using FLINT. It checked each partial fraction by multiplying out the
denominator, evaluated the modular progressions literally and multiplied
the conditional probabilities directly. Both replays use the same
training procedure. The check counts ordered urn draws at each
exponent with integer arithmetic, convolving all 48 distributions.
The combined probability measures the upper tail for this one
ranking rule. Several other rules have also been tested.

## Moving one set of tables between exponents

A component of odd order \(d\) and period \(P\) only needs
\(H=29\cdot2^{2u-1}(3073+6i)^2\bmod 2P\). The binary part
of \(2P\) divides the common shift at every exponent tested.
Build the tables once at the prize exponent \(U=166096403\).
Let \(a=(-2)^{u-U}\bmod 3d\), so \(a\equiv1\bmod3\). Use
\[
          j=ai+3073\frac{a-1}{3}\,2^{-1}\pmod d.
\]
Then \(3073+6j=a(3073+6i)\bmod d\). Squaring removes the sign
and supplies the correct factor \(4^{u-U}\) even when \(3\mid d\).
Each table entry packs all 24 XORs. The second calculation indexes
the same data by \(2^u(3073+6i)\bmod d\) instead, reconstructing
\(n\bmod8P\) directly. Both methods reproduced the published
[combined table hash](proth_cm58wraprows.md).

## Maximum evidence in this specific fitted model

For any observed 24-bit word, the ratio of the two mixture
likelihoods is a weighted average of the four path likelihood
ratios, with weights proportional to the composite likelihoods.
The [extrema calculation](proth_cm58wrapbounds.py) checks all
\(2^{20}\) possible first five groups per path. Given a prefix,
the last four bits are independent under each generator. Switching
one sign from minus to plus adds its prime logit minus its
composite logit to the log likelihood ratio. This optimizes the
last group without visiting all sixteen suffixes. The script
checks each extremizing word with the ordinary scorer and also
checks all 4,096 words for the three-group version of each path.

| Reveal order | Minimum log ratio | Maximum log ratio |
|---|---:|---:|
| 1 | −2.400918 | 1.786948 |
| 2 | −2.069894 | 1.790805 |
| 3 | −2.068495 | 1.947959 |
| 4 | −2.076906 | 1.866438 |

The numerical upper bound on the fitted likelihood ratio is
\(e^{1.947960}<7.015\). For a scale comparison, suppose the
class-conditional model transferred exactly to prize inputs and
one used the [heuristic prior](proth_cm58band25.md)
\(\pi=1.78825/13332059\) for every candidate. Under that scoring
model, a ratio \(B\) converts to a marginal probability
\(B\pi/(1-\pi+B\pi)\). The sum of twelve such probabilities
would be at most about 0.00113%. To reach a sum of 50% even
one ratio would have to reach \((1-\pi)/(23\pi)\), about 324,146.
The twelve picks correspond to a one-T4-year budget with
2,300,000 seconds per test, one independent verification and
1,000 seconds of setup. This comparison concerns probabilities
assigned by this fit under assumed transfer. Actual prize-size
probabilities and the performance of other models remain unknown.

At the prize exponent the [uncompressed row decoder](proth_cm58wrapinvert.md)
can often identify the input index using 40 individual rows.
It uses a different representation from the 24 packed parity bits.

## Reproduction

The hashes cover the protocol through the replay link with final
newline, the primary script, the extrema script, the checking
script and the two lists of rankings. Each exponent contributes
the eligible indices, primary ranking, permuted-training ranking,
planted ranking, random permutation and deeper-sieve permutation.
Each list is prefixed by the exponent and length, with all fields
little-endian unsigned 32-bit integers.

~~~text
d6835f3385d5a4830aaae63e65f9435cd25e08dde21255ea152c85781e120c91
bd335919d1563a63d6b9c8939d5442f2cea77c9950dc69a9f7977b57081b277e
351d044380ed70240c3bb21c32ca3e0dcb8ee8d229a7d09045cb157a0d145511
c045a13991681ee6ba3d641196046db47234b56fe162452652fc417ea07a886d
b816464373a8a5fad4eae73729a65a01d843a752a91f3d6d90a84b703e3c9799
d272dca8c1d8437ba052b06edd155f4337619d0a717d700ae76c401b3f1d79d5
~~~

The main run used 23.807 internal CPU seconds, 31.56 seconds
elapsed and 122,388,480 peak resident bytes. The second calculation
used 16.099 internal CPU seconds, 20.03 elapsed and 79,314,944
peak resident bytes. Each used a single low-priority CPU thread.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapdiffuse.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapdiffuse_check.py
~~~
