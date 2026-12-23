# Diffusion to prioritize divisors of the 100-million-digit integers

## Protocol fixed before scoring either held-out block

Work with the [quadratic list](proth_cm58wrapcipolla.md), \(B=2^{26}\),
\(n_i=1+58(2^{166096403}(3073+6i))^2\), \(0\le i<B\).
Take the first 32,768 primes starting at \(7B\) for training, then
\(8B\) for test and \(9B\) for replication. Require \(p=3\bmod4\),
\((-58/p)=1\) and odd part of \(p+1\) at least 65,536. The last
condition keeps these disjoint from the [small odd parts](proth_cm58wrapplus.md).
A positive example means the prime divides a previously live label.
Use the mask at entry to each block, then update it with all hits on
leaving the block. Count both hits and distinct labels.

Encode \(p\) by the signs \((q/p)\) for the first sixteen primes
\(q\ne29\). Diffuse the training counts of positives and all examples
on this cube by independent bit reversals with probability \(1/4\).
Rank by the posterior ratio of the two diffused masses. Fit controls
on shuffled training labels and on equality of the first two signs.
Use NumPy seed 2026121831. Freeze both unseen rankings before either
set of root calculations. Use deterministic increasing-prime tie breaks.

Select 16 out of each 128 successive eligible primes, 4,096 per block.
Compare to random sampling without replacement within each group,
an actual random ordering, and the first 16 in each group. Use the
convolution of the group hypergeometric laws for the one-sided upper
tail. Require 1.5 times the matched expectation, tail at most 0.01
and lower CPU time per distinct verified exclusion than direct
selection in both blocks to advance. Time inference plus root lookup
against direct lookup, giving the model its training and the common
list of eligible primes for free. Also time the full direct block.
[Replay](proth_cm58wrapguide.py)

## Results

Among 8,192 held-out choices, diffusion identified **357** fresh
composites compared with **370** from directly taking the first
16 primes per group. The random-selection mean was 362.75.
The central 95% interval was 329–397 and the upper tail at 357
was 0.638. Both blocks missed the advancement criteria.

Even a perfect choice of 16 divisors per 128 can capture at most
all 2,902 hits. That caps the improvement over the random mean
at eightfold for this selection budget. This bound applies to
the divisor lookups in these blocks. It says nothing about other
uses of diffusion or the cost of a full primality proof.

| Measurement | Test | Replication |
|---|---:|---:|
| First eligible prime | 536,870,923 | 603,979,799 |
| Last eligible prime | 539,514,263 | 606,626,071 |
| Distinct hits using every divisor | 1,518 | 1,384 |
| Diffusion | 167 | 190 |
| Matched expectation | 189.75 | 173 |
| Upper tail | 0.9692 | 0.0865 |
| Shuffled training targets | 181 | 158 |
| Random ordering | 179 | 168 |
| First 16 per group | 205 | 165 |
| Planted target | 4,096 | 4,096 |
| Planted expectation | 2,045.25 | 2,055.125 |
| Diffusion CPU microseconds per exclusion | 112.03 | 82.54 |
| Direct CPU microseconds per exclusion | 65.97 | 68.12 |

The diffusion model estimates the training hit probability
conditional on observing a noisy sign vector. A clean training word
at Hamming distance \(d\) from the query contributes weight
\(3^{16-d}\). The replay verifies the kernel directly at three words,
as well as the total mass. Timings use medians over six rotations.
The measured cost includes finding the witness and looking up the
live flag. Separate independent verification is outside the timers
for both methods. Dividing the sum of the two median durations by
the total exclusions gives 96.34 µs for diffusion and 66.93 µs for
direct selection. A separate first run gave 83.04 and 62.83 µs.

## Witnesses and reproducibility

For every eligible \(p\), splitness gives
\[
 r=(-58)^{(p-3)/4}2^{p-1-U}\bmod p,\quad U=166096403,
 \qquad r^2=(-58\cdot 4^U)^{-1}\bmod p .
\]
The allowed \(s_i\) are odd and smaller than \(p\). Exactly one of
\(r,p-r\) is odd. Check whether it belongs to the progression.
The independent calculation used a segmented sieve, solved for
the index via a separate square root of the inverse coefficient,
and checked all 24,782 raw incidences by direct modular arithmetic.
The training block contributed 1,799 fresh labels. Both calculations
matched the three successive mask hashes after 1,799, 1,518 and
1,384 exclusions. The independent counts of the direct controls
arrived before model evaluation. The scoring rule and selected block
definitions were already fixed.

Applying all 4,701 witnesses to the [small odd part mask](proth_cm58wrapplus.md)
also gives 4,701 fresh labels. The disjoint prime sets could have
hit the same indices, so the union was checked explicitly. There
are **12,819,098 unresolved and 54,289,766 proven composite** in
the resulting mask. The trained selection accounts for 357 of
these new exclusions. The previous heuristic with 1.78825 expected
primes gives 4,968,837 tests for a 50% chance. At 2,300,000 seconds
per T4 test plus one verification and 1,000 seconds of setup,
that is about 362,390 T4-years in this quadratic family.

The following SHA-256 hashes cover the ordered test and replication
selections (five lists each, little-endian 32-bit primes), the
three progressive masks starting from the Cipolla archive, and the
combined mask in that order. Each mask uses one byte per input with
a one for an unresolved index.

~~~text
ed21d94d34e8109a0d814c1bf50c5dc5eaf6807c810787ac220dbcb54d41fc2a
fa94aa27df14d3a6c37a3900f66e7fb8e5652ad17701baeffeb54fcd4f764cbf
e70b60031bee4bb8754c32785bd6225e4e07e4ed5b00324ea450a536c04e59d2
d7952fb6f26fe868b6b9e5f3d221fe3cefb58a3bc5f9e41013a930383e351a05
b1aa846e091f5a125a9787f41306cc32cfefb13f518fcce02d90af4020878fc7
a40f6bd3de0c8fc07257366ebb626645b804e1c91ebcf077167b11aa022576c7
~~~

The final replay of the experiment and combined mask used 5.736
internal CPU seconds, 7.16 elapsed, 226,590,720 peak resident bytes
and one low-priority thread. Pilots and independent runs were extra.
No GPU or Colab usage. Run the script for the experiment or call
its mask function for the combined sieve.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapguide.py
~~~

