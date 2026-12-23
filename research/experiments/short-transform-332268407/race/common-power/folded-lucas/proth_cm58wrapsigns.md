# Diffusion on two short power chains

## Protocol before scoring either evaluation split

Take \(s=3073+6i,\ k=29s^2,\ M=2u+1,\ n=1+k2^M\).
For each \(u\), start with 4,096 indices and sieve through 131,072.

| Split | Inclusive range of \(u\) | First index |
|---|---:|---:|
| Train | 72–87 | 11,608,173 |
| Test | 150–173 | 31,419,043 |
| Replication | 244–267 | 60,174,117 |

For each survivor compute \(x_{b,j}=b^{k2^j}\bmod n\) for
\(b=3,2\), \(0\le j<8\). A zero Jacobi symbol of \(1+x_{b,j}\)
with a proper gcd certifies compositeness. Remove those cases before
ranking and compare against uniform draws after the same removal.
Stop to investigate any gcd equal to \(n\). Encode positive symbols
as set bits, first base three in bits 0–7 then base two in bits 8–15.
The base-three chain would give a Proth proof at \(j=M-1\).

Diffuse training histograms for positives and all inputs on the
16-dimensional bit cube, flipping each bit independently with
probability \(1/4\). Rank by the ratio of the diffused masses,
breaking ties by smaller index. Select twelve per exponent. Use
within-exponent permuted training labels, a uniform permutation,
a deeper sieve through 262,144 and a planted target of agreement of
bits 0 and 8 as controls. Use NumPy seed 2026121843. Freeze both
sets of choices before computing the held-out prime labels.

Count hits using base-three Proth, cross-check picks with FLINT.
Require at least 1.5 times the matched expectation, one-sided upper
tail at most 0.01 under the convolution of the per-exponent
hypergeometric laws, and more hits than the deeper sieve expectation
on both splits. Time the features and ranking separately from the
sieve and reference proofs. Check the strongest likelihood ratio of
the trained model over all 65,536 words.
[Replay](proth_cm58wrapsigns.py)

## Results

The model picked **38 primes in 576 held-out choices**, compared
with 38.74546 expected for uniform choices in the same groups.
The probability that uniform choices would do at least as well was
0.57373. The central 95% interval for uniform choices was 27–51.
Neither split met the advancement criteria.

| Quantity | Test | Replication |
|---|---:|---:|
| Bit lengths | 361–407 | 551–597 |
| Proper factors at zero symbols | 2 | 3 |
| Remaining examples | 28,495 | 28,942 |
| Actual primes | 2,343 | 1,514 |
| Diffusion hits in 288 picks | 25 | 13 |
| Matched expectation | 23.679 | 15.067 |
| Upper tail | 0.41858 | 0.74583 |
| Shuffled training hits | 20 | 17 |
| Uniform permutation hits | 18 | 22 |
| Extra sieve hits | 20 | 24 |
| Extra sieve expectation | 25.044 | 15.943 |
| Planted hits | 288 | 288 |
| Two-base feature CPU seconds | 1.629 | 2.485 |
| Three rankings CPU seconds | 0.327 | 0.322 |
| Extra sieve CPU seconds | 0.181 | 0.179 |
| Proth and spot-check CPU seconds | 1.073 | 2.651 |

Training retained 19,098 examples, including 2,694 primes, after
one proper factor. The three sets of rankings include the shuffled
and planted controls. Timing the reference includes a FLINT primality
check at every 101st example. The features alone took 4.11 CPU seconds
over both holdouts versus 3.72 for the reference calculation. The
relative costs at 100 million digits are unmeasured.

The [second implementation](proth_cm58wrapsigns_check.py) used
a separate sieve and Walsh convolution. It reproduced both ordered
pick lists and the tail probability, using integer hypergeometric
counts. Both programs use the same FLINT library for the Jacobi
symbols and independently check selected Proth decisions with
FLINT primality tests. Each digest below covers just the 288 picks,
in increasing exponent then rank order, little-endian uint32.

~~~text
20dbe4a2eb525435dc3f9f4ab09cbfe16d437e9eca18f597a6625d256892f828
7acf8563991b3a183aaf71ca94ee37300513f75dee98dceff6cda054954eafe4
~~~

## How strong is the largest score?

At Hamming distance \(h\) the weight scaled by \(4^{16}\)
is \(3^{16-h}\). Divide the positive and negative masses by
their respective training counts. Over all 65,536 words the maximum
ratio of these two class-conditional densities is
\(60786687006/35117494667=1.730952\) to six decimal places,
at word 9910. If this fitted likelihood ratio transferred exactly
and each label had prior \(\pi=1.78825/12796732\), even twelve
copies of the highest posterior would sum to only 0.000291%.
This is a diagnostic of this particular trained score. The prior
comes from the [updated count](proth_cm58wrapcollision.md).
Prize-size prime locations and feature distributions are unknown.

The [prize-size experiment](proth_cm58wrapcollision.md) instead
evaluates exact zero conditions modulo potential prime divisors.
It also considers the shared odd exponent. No predicted label
was removed from the live mask.

Each replay used one low-priority CPU thread. Internal CPU times
were 11.424 and 9.678 seconds, with zero GPU or Colab time.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapsigns.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapsigns_check.py
~~~
