# Can a discrete diffusion generator concentrate the prime rate?

## Protocol fixed before held-out labels

Use \(N=1+(6t+5)2^m\) and sieve by every prime through 65,536.
Training reuses odd exponents 63–125 and \(0\le t<8192\) from
the [classifier](proth_diffusion_model.md). Generate the low 12 bits
of \(t\). The new evaluation uses odd exponents 401–591 and
\(2^{20}\le t<2^{20}+4096\), disjoint from training in both
multipliers and exponents. Reserve odd exponents 601–791 with
\(2^{21}\le t<2^{21}+4096\) for an independent confirmation only
if the test passes. Seed 20261219. All choices are frozen before
reading any held-out primality results.

Use absorbing mask diffusion. Choose one of eight random bit orders
with equal probability. The forward chain erases one bit at a time
in reverse order. Generate from the all-mask state by filling one bit
per step. At each step, count the sieved completions \(n_0,n_1\)
of each branch. A missing branch gets probability zero. Otherwise
the probability of one has log odds
\[
          \log(n_1/n_0)+2 L_j.
\]
With zero guidance this samples every surviving multiplier equally.

Learn \(L_j\) from pairwise conditional odds. For each of the periods
\(5,7,11,13\) train on the rows with the requested exponent residue.
Let \(R_j\) be the log odds for bit \(j\) among the positive examples
minus the log odds among all survivors, adding 32 to each count.
Compute \(R_{j|i=v}\) by restricting each group to the indicated
value of bit \(i\). Average the following expression across periods
for exposed bits \(S\) with values \(x\).
\[
       R_j+\sum_{i\in S} (R_{j|i=x_i}-R_j).
\]
This is a pairwise approximation to the reverse conditional log
odds correction. A separate fit uses agreement of bits 3 and 7 as
a planted target. No architecture or seed selection follows either test.

Calculate the mixture's exact proposal masses by multiplying reverse
transition probabilities and averaging over the orders. This avoids
sampling error when ranking. Also draw one generated sample per row.
The primary statistic uses the six highest masses per row, ties by
smaller \(t\). Compare prime count to the exact expectation and
upper tail from within-row permutations of the same survivors.
Report the one-pick and direct sample as diagnostics. Bootstrap 20,000
whole-exponent resamples for the primary lift interval. Advance only
if lift is at least 1.5, the lower 95% endpoint exceeds one and the
one-sided permutation probability is at most 0.01. Any such result
still requires confirmation before a speedup claim. Use Proth's theorem
with base three and independent checks on the selected examples.

## Measurements

The generator selected 34 primes in 576 proposals against 31.76
expected by uniform sampling. Its conditional tail probability was
0.366. Retire this configuration. The confirmation range is unused.

| Target | Survivors with target / total | Top six hits / 576 | Random expectation | Lift and 95% interval |
|---|---:|---:|---:|---:|
| Prime | 3,315 / 60,024 | 34 | 31.757 | 1.071 [0.709, 1.459] |
| Bits 3 and 7 agree | 30,047 / 60,024 | 576 | 288.303 | 1.998 [1.983, 2.013] |

On the 96 held-out exponents, taking only the most probable completion
gave six primes and the independent reverse-chain draws gave three.
Uniform generation would give 5.293 on average for each. The same
diagnostics on the planted task returned 96 and 84 matches against
48.05 expected. With all learned corrections set to zero, the largest
absolute difference from uniform probability on the first held-out
row was below \(10^{-14}\).

Training used 10,749 primes among 39,739 sieve survivors. The held-out
set started with 393,216 integers. Every label used the base-three Proth
criterion \(3^{(N-1)/2}\equiv -1\bmod N\). Here \(6t+5<2^m\) and
\(6t+5\) is odd. Proth's theorem proves sufficiency and \(N=5\bmod
12\) makes the criterion necessary for primes by quadratic reciprocity.
FLINT primality checks agreed on all top-six and sampled candidates
of the prime model, plus the regular spot checks within each group.

The null distribution is a convolution of hypergeometric laws,
equivalent to shuffling within each exponent. The one-sided upper
tail for the prime result was 0.36554. The group bootstrap measures
sensitivity to the observed exponent blocks under a representative
blocks assumption. The top-six picks cover 0.960% of the pool and
recall 1.026% of all primes. Even 576 perfect picks here would give
only \(576/31.757\approx18.14\) times the expected count. These small
examples cannot establish the roughly 111,000-fold gain sought at
prize scale.

## Cost and replay

One low-priority Apple M4 CPU thread used 0.321 CPU seconds to sieve
and label training data, 0.022 for the prime fit, 0.688 to sieve the
held-out rows and 0.309 to compute the prime proposal distributions
and draw the samples. Full evaluation labels cost 3.293 CPU seconds
and checking all prime-model selections and draws took a further
0.117. The entire experiment including controls and resampling took
5.117 CPU seconds internally, 6.90 elapsed seconds including startup,
and 108,625,920 bytes peak resident memory. GPU and Colab usage was zero.

The [replay](proth_diffusion_generate.py) hashes each held-out
exponent followed by the six selected \(t\) values in descending
mass order and the sampled \(t\), as little-endian unsigned 32-bit
integers. The SHA-256 before evaluating primality was
`fce3258702d3736d4703822446ca01455aa9546dcb8263571e0c0edcb50fb977`.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_generate.py
~~~

