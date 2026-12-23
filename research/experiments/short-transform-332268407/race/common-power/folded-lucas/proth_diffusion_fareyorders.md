# Averaging all bit orders before judging a guided proposal

## Diagnostic and confirmation protocol

The [masked sampler](proth_diffusion_fareyguide.md) under eightfold
guidance selected 20 and 11 primes on its two small-number tests.
A subsequent diagnostic integrated over every bit order for the
**first draw only** on those same exponents. The ratio of assigned
prime probability to uniform probability was 1.18678 and 1.17026.
This discovery analysis uses the original test outcomes. The
follow-up below freezes that statistic on two untouched blocks.

Use the exact same training, sieve, model, 12-bit offsets and
guidance rule as in the masked experiment. The offset varies
between blocks, with 4,096 consecutive labels each time.

| Split | Exponents inclusive | Initial label |
|---|---|---:|
| Prior reserve | 272–287 | \(2^{23}+2^{20}+2^{16}\) |
| Second confirmation | 320–335 | \(2^{25}+2^{24}+2^{23}+2^{20}\) |
| Further reserve | 376–391 | \(2^{24}+2^{22}+2^{21}+2^{20}\) |

Compute and hash all first-draw probabilities before testing
either block. The statistic is the sum over the sixteen exponents
of the probability on actual primes. Normalize by the sum of the
uniform prime probabilities on exactly the same survivors.
Advance only with lift at least 1.10, a one-sided permutation
tail at most 0.01 and a lower 95% exponent bootstrap endpoint
above one **in each of the first two rows**. Use 4,095 independent
within-exponent randomizations of prime locations conditional on
prime counts, counting ties above and including the actual sample.
Resample the sixteen exponent groups with replacement 20,000
times for the bootstrap. NumPy PCG64 seed 2026121727 with
separate streams per split and task. Keep the third row unused.

[All-orders calculation](proth_diffusion_fareyorders.py) ·
[Confirmation](proth_diffusion_fareyconfirm.py)

## Results

Both confirmation sets fell below the minimum 1.10 lift. Their
bootstrap intervals include one. The model assigned a little
more probability to primes than uniform sampling in all four
blocks. The new evidence is too weak to justify scaling this
predictor or changing the discovery estimate.

Each entry for expected hits is the sum for one proposal per
exponent, with 16 exponents per row. Retraining and the first two
blocks use exactly the earlier training outcomes and earlier tests.
The last two rows were sealed separately before validation.

| Exponents | Primes / survivors | Guided | Uniform | Ratio (95% bootstrap) | Upper tail |
|---|---:|---:|---:|---:|---:|
| 184–199 | 1,311 / 19,363 | 1.285936 | 1.083550 | 1.18678 | Exploratory |
| 240–255 | 1,009 / 19,097 | 0.989769 | 0.845772 | 1.17026 | Exploratory |
| 272–287 | 948 / 19,197 | 0.852944 | 0.790006 | 1.07967 (0.889–1.297) | 0.20044 |
| 320–335 | 826 / 19,048 | 0.738173 | 0.694238 | 1.06328 (0.900–1.241) | 0.24219 |

The randomization counts at least as large as observed were
820 and 991 of 4,095. Including the observed arrangement adds
one to numerator and denominator. Central 95% random ranges
were 0.657–0.949 and 0.575–0.829. The bootstrap treats exponent
groups as representative. Each permutation conditions on the
observed prime count at each exponent. These checks address
a fixed model and the finite populations under study.

## Computing the full first-proposal law

There are \(12!=479\,001\,600\) possible orders. A partial word
\(x\in\{0,1,*\}^{12}\) records every exposed bit and its value.
It determines all learned scores through the sum of the
pairwise changes. The probability of which bit comes next
is uniform over the remaining \(r\) masked positions, irrespective
of the order of earlier reveals.

Start with unit mass on the all-masked word. For each masked
position \(j\) form the two counts of surviving completions,
multiply the preferred count by eight and call these resulting
weights \(w_0,w_1\). Add to the child setting \(j=b\) the mass
\[
                 P(x)\frac{w_b}{r(w_0+w_1)} .
\]
States with no completions receive zero. Sum incoming mass in
order of decreasing \(r\). This integrates every order and
every random choice through \(3^{12}=531\,441\) states with
\(12\cdot3^{11}\) possible bit choices. The known empirical
outcomes are consulted only for evaluating the resulting
probability vector. After deleting a candidate the counts
change. The original twelve-proposal test includes those
deletions. These marginal expectations concern the first
proposal only.

The implementation checks normalization, zero guidance against
uniform probabilities, and all 120 orders for a five-bit test.
On the diagnostic rows, let \(w_i\) be the mass of label \(i\)
among \(n\) survivors with \(h\) primes. Conditional permutation
variance for the mass on primes is
\[
 \frac{h(n-h)}{n(n-1)}\sum_i(w_i-1/n)^2.
\]
Summing variances across independently permuted groups gives
diagnostic deviations of 2.36 and 1.83 standard deviations.
Their selection after the earlier trials motivated the two
fresh confirmations.

The direct state space would grow to \(3^{26}=2\,541\,865\,828\,329\)
at full label width, requiring over 20 decimal TB for one dense
vector of eight-byte values. A single sample can reveal just
one path. It still needs a reliable way to favor the right bits.

## Independent checks and reproduction

A separate implementation used an Eratosthenes sieve, positive
modular powers, two tables for the score contributions of five
and six neighboring bits and a separate probability recursion.
It reproduced all four survivor and prime counts. Its summed
prime masses agreed within \(4\cdot10^{-16}\), with different
last-bit rounding in the binary64 vectors. It rejected composites
by probable-prime testing and proved the remaining positives
by the Proth criterion. The primary calculation used the
criterion on every number and FLINT spot checks.

These SHA-256 digests respectively identify the frozen protocol,
integration script, confirmation script and the two primary
confirmation prediction vectors. For each exponent the data
digest consumes the exponent, size and label list as little-endian
unsigned 32-bit integers, followed by the corresponding masses
as little-endian binary64 numbers.

~~~text
162019e63c74f76ed37f6adef40be230b4618283c67a0c8612adda8c787266a5
b5f31a6fa0a25c035839fe84ec3c3b8418552e57399ed6b0427a29399e3c7614
ef5ebd2de508c6896b8fe992133efea02633a013010787cac69c8f76f0d8129a
4c83d86775cf960a94b3a57c58c42acb3f030ff858228871e0d2e37d6cf7e03f
2a78514421a0693e1de7a97b4f2264a9d5b82d0efa7cbe574dd8f059c4088a76
~~~

The single-thread low-priority M4 diagnostic took 2.7604 internal
CPU seconds, including 1.1459 for integration, 3.11 elapsed
and 104,415,232 peak resident bytes. Confirmation took 5.0710
internal CPU seconds, including 1.9723 through freezing, 5.77
elapsed and 121,356,288 peak bytes. Independent validation used
10.0729 internal CPU seconds, 10.39 elapsed and 92,438,528 peak
bytes. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyorders.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyconfirm.py
~~~
