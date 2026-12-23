# Denoising ten arithmetic phases of the known norm point

## Protocol fixed before evaluation

Use the [quadratic family](proth_diffusion_fareypool.md) with
\(s=3073+6i,\ S=2^u s,\ n=1+58S^2\). Reuse the training block and
sieve through \(2^{17}\) of the [earlier model](proth_diffusion_fareylearn.md).
Each exponent supplies 4,096 consecutive labels before sieving.

| Partition | Exponents inclusive | First label |
|---|---:|---:|
| Training | 32–47 | 0 |
| Test | 200–215 | \(2^{23}+2^{21}+2^{17}\) |
| Replication | 288–303 | \(2^{25}+2^{22}+2^{19}\) |
| Reserve | 400–415 | \(2^{24}+2^{23}+2^{16}\) |

In the algebra \(w^2=-58\bmod p\), use the first ten primes \(p\ge5\),
\(p\ne29\) for which \(d=p-(-58/p)\) is a multiple of four.
The candidate phase at each prime is
\[
 \left(\frac{1+wS}{1-wS}\right)^{d/4}.
\]
Code \(1\) by zero, \(-1\) by two and the square roots of \(-1\) in
the norm-one group by one and three in increasing lexicographic
order of their nonnegative coefficient pairs. Pack the first phase
in the least significant pair of bits. These primes lie inside the
sieve. This retains which way the ratio points as well as its sign
after squaring.

For each of two steps, independently hold each phase fixed with
probability \(6/8\), rotate it clockwise with probability \(1/8\) and
counterclockwise with probability \(1/8\). The two-step kernel has
integer weights \(19,6,1,6\) over 32. At every clean test signature
rank by the exact posterior fraction of prime training examples
after this diffusion. Break ties by a random permutation. Fit two
controls with the training prime labels shuffled inside each exponent
and with equality of the first two phases as a planted target.
Use NumPy PCG64 seed 2026121761 and independent streams.

Freeze and hash both held-out rankings and controls before reading
either set of primality results. The primary measure is the prime
count among the twelve highest ranks per exponent. Compare with
the exact within-exponent random law, one shuffled ordering, and
its first twelve survivors through \(2^{18}\). Advance only if lift
is at least 1.5, the one-sided permutation tail including ties is at
most 0.01 and the lower 95% endpoint from 20,000 whole-exponent
bootstrap replicates exceeds one on both sets. Check the selected
examples independently with FLINT. Keep the reserve sealed.
[Replay](proth_diffusion_fareycompass.py)

At the prize exponent, measure how often a sampler given the
true prime counts per signature could succeed, with uniform ties
and twelve attempts. Compare the first nine phases, nine plus the
parity of the tenth, and all ten under the independent equal-rate
model with 1.78825 expected primes. The actual outcomes are unknown.

## Held-out results

**The two runs selected 11 and 14 primes.** The first score was
below chance expectation and the second lacked the required strength
of evidence. Retire this fitted predictor. The [capacity analysis](proth_diffusion_fareycapacity.md)
compares the fitted score with what could be achieved by giving a
sampler perfect information about the target group.

| Block | Bits | Primes / eligible | Hits / 192 | Random mean (95% range) | Recall | Lift (95% interval) | Upper tail |
|---|---|---:|---:|---:|---:|---:|---:|
| Test | 458–488 | 1,243 / 19,181 | 11 | 12.443 (6–19) | 0.885% | 0.884 (0.534–1.238) | 0.70661 |
| Replication | 638–668 | 864 / 19,146 | 14 | 8.664 (4–15) | 1.620% | 1.616 (1.062–2.173) | 0.05301 |

Training used 5,434 primes among 19,138 eligible labels. The
shuffled training fit found 11 and 8 primes. Direct shuffled
selection gave 13 and 8. The extended sieve retained every prime
among 18,161 and 17,985 remaining labels. Its selections gave 14
and 9 versus expectations of 13.143 and 9.224. The planted target
had 4,775 positive training examples. Both sets returned 192 of 192
against expectations of 47.28 and 47.63. All labels in the two
held-out blocks were checked by the base-three Proth criterion.
Each integer is \(17\bmod24\) and has odd multiplier \(29s^2<2^{2u+1}\).
Quadratic reciprocity gives necessity of the congruence
\(3^{(n-1)/2}=-1\bmod n\) at a prime, and Proth's theorem gives
sufficiency. The reserve remains available.

The permutation tails convolve one hypergeometric distribution per
exponent, conditioning on that exponent's actual prime count. The
percentile bootstrap resamples whole exponents. These are different
uncertainty calculations. For example, the second bootstrap interval
excludes one while the conditional upper tail exceeds 0.05.
The results cover two small-number ranges and one model.

## What each phase encodes

The ten moduli are \(7,11,19,23,37,43,61,71,101,103\).
Write \(\alpha=1+wS\). In the split algebra, the two coordinates
of \(\alpha\) have product \(n\). Their ratio has order dividing
\(p-1\), and its quadratic character equals that of \(n\).
In the field case, \(\bar\alpha=\alpha^p\), so
\(\alpha/\bar\alpha=\alpha^{1-p}\) has order dividing \(p+1\).
Raising to half this group order gives
\(\alpha^{-(p^2-1)/2}=n^{-(p-1)/2}\), again the Legendre sign.
Thus the square of each phase is the sign, and the direction of
each square root is available as a further input. The equalities
were checked at every residue with nonzero norm.

Over the \(4^{10}\) words, convolve the training counts for
primes and all eligible labels separately with the product kernel.
Each of ten one-coordinate passes costs four terms per word.
The numerator and denominator at each word give the posterior
fraction directly, since the common factor \(32^{10}\) cancels.
Sort by exact rational order. The implementation checks selected
convolution results by direct evaluation on the individual samples.

## Independent verification and reproduction

An independent implementation used an Eratosthenes sieve, modular
square roots, scalar split-field characters and binomial expansion
in the inert fields. It contracted ten copies of the squared
four-state transition matrix. FLINT primality on all training
examples and held-out picks reproduced both complete ranking
digests and all five selection counts on each set. The primary
cutoff had a strict gap at every exponent.

The digests below cover the protocol before the results, the
original program, the final replay after extracting the common
convolution, and the two frozen rankings. Both versions yielded
the same rankings. For each exponent, hash the eligible list,
prime, shuffled-training and planted rankings, the random
permutation and its deeper survivors. Each list starts with the
exponent and length. All fields are little-endian unsigned 32-bit
integers.

~~~text
df6fce357f6645cbbf2571eddfc368dc09f0f9762517ea19faa665ee591bc473
89f5c47a5e0d0a74d35f55db8cb0d924ad02872020ddf21dc273b7e7b1a4fb07
e1b1d6d086ea97fe5238df12c50c636df4d2eb1b05c67db23e285b7911ed70d7
cdb68f21bd9d0b80a9dea2525134625e9b1e0a9eaae5e6201af8c468de0040c8
31c751f4bea6b67b6689e59d94a09a843d2928fc5acc484be6a04bdcb1f66686
~~~

The one-thread low-priority M4 runs took 3.8626 and 4.4339
internal CPU seconds, 4.47 and 5.78 elapsed and at most
143,654,912 peak resident bytes. The final fit used 0.708 CPU
seconds, and ranking with both controls used 0.502. The
independent implementation used 1.4459 internal CPU seconds,
1.93 elapsed and 101,761,024 peak resident bytes. GPU and
Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareycompass.py
~~~
