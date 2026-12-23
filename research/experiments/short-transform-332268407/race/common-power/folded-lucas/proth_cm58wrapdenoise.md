# Neural diffusion using approximate mirror checks

## Protocol fixed before scoring

Use 4,096 successive indices per exponent from the [quadratic list](proth_cm58wrapcenter.md).
Sieve through 131,072 and take twelve candidates per exponent.
At each lag \(j=7,\ldots,18\), record two bits, the sign test
\(W_j>W_{-j}\) and the parity of \(W_j-W_{-j}\) at \(X=58S,Y=S\).
These give 24 coordinates for the [six-step masked diffusion model](proth_diffusion_fareyboxneural.md).
Rank by the ratio of prime to composite likelihoods averaged separately
over four paths, breaking ties by smaller index. Use seed 2026121977.

| Block | Inclusive \(u\) | First index |
|---|---:|---:|
| Training | 83–98 | 15,228,913 |
| Test | 163–178 | 38,903,113 |
| Replication | 259–274 | 57,289,621 |

Hash the two sets of picks before scoring either. Compare to a uniform
permutation and the same permutation sieved further through 262,144.
Fit controls with targets shuffled within exponent and with the
planted target of equality of coordinates 0 and 9. Use the exact
within-exponent hypergeometric laws. Advance only with at least
1.5 times matched expectation, upper-tail probability at most 0.01
and more hits than expected with the deeper sieve in **both** blocks.
Use Proth to label survivors and check selected labels with FLINT.
[Replay](proth_cm58wrapdenoise.py)

## Results

The neural model selected **20 primes in 384 picks**. A uniform
selection matched to each exponent has expectation **24.44724**
and central 95% interval 16–34. The upper tail at 20 is 0.85191.
The model recovered the deliberately planted pattern on 384 of
384 picks. Neither held-out block met the criteria for continuing
this predictor.

| Measurement | Test | Replication |
|---|---:|---:|
| Number of bits | 388–418 | 581–611 |
| Survivors | 19,174 | 19,253 |
| Primes | 1,471 | 974 |
| Selected primes in 192 picks | 13 | 7 |
| Uniform expectation | 14.729 | 9.719 |
| Observed / expected | 0.883 | 0.720 |
| Upper-tail probability | 0.7200 | 0.8591 |
| Shuffled training labels | 14 | 4 |
| Uniform permutation | 13 | 8 |
| Further sieve | 13 | 8 |
| Further sieve expectation | 15.581 | 10.292 |

The training data contained 2,490 primes among 19,237 survivors.
The inputs to the network were positive and negative signs. To
calculate the two sides at lag \(j\), reduce \(X,Y\) modulo
\(3^{j+1}\) and evaluate the positive lag in both orders.
Every 251st input in each reduced batch was checked using the
original modulus and the modular inverse for the negative lag.
The base-three Proth results agreed with independent FLINT
primality tests on the selections.

For the first 4,096 raw indices at the prize exponent the method
produced 4,094 distinct words. The range of fitted log likelihood
ratios in this sample was −1.435 to 1.443. The true primality
labels of unresolved prize candidates are unknown. A separate
[calibration](proth_cm58wraphint.md) quantifies how much predictive
information one noisy hint would need to carry.

SHA-256 in ascending exponent order covers twelve little-endian
uint32 indices each for primary, shuffled, random, additional
sieve and planted picks. The two hashes in block order are

~~~text
f99d610a2dfed83b54ab18b2218c2c215f0d16353138cf284620287debb4ffb0
53166be4a24a016c650352945daaff1addeae1ab86bbf2028458e89b742b194e
~~~

The replay used 22.04 internal CPU seconds and 89.8 MB peak
resident memory on one low-priority thread. GPU and Colab use
was zero.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapdenoise.py
~~~
