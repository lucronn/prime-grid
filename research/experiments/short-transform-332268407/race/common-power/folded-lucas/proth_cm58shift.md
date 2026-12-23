# Diffusion on shifted values of the CM polynomial

## Protocol fixed before scoring the holdouts

For \(n=1+58S^2,\ S=2^u(3073+6i)\), put \(w=58S\bmod n\).
Use the [monic polynomial H of degree sixteen](proth_cm58octic.md)
whose local roots test for CM level three. Use the 32 Jacobi
symbols \((H(c\pm w)/n)\), \(c=1,\ldots,16\), computed by
[small-modulus reciprocity](proth_diffusion_fareygenus.md).
These are accessible without factoring the candidate.

Start with 4,096 consecutive indices at each exponent. Apply
the \(2^{17}\) trial sieve, then remove zeros of the 32 new
and the [twelve earlier signs](proth_diffusion_fareyboxwalk.md)
for all methods. Use fresh, disjoint input ranges.

| Block | Exponents \(u\) | Starting index |
|---|---:|---:|
| Train | 43–58 | 4,969,033 |
| Test | 94–109 | 11,711,831 |
| Replication | 165–180 | 45,001,913 |
| Reserve | 265–280 | 60,927,499 |

Mask one orientation uniformly and diffuse the visible sixteen
signs by independent flips of probability \(1/4\). Sum the two
unnormalized heat kernels \(3^{16-d}\) with within-orientation
Hamming distance \(d\). Score by the ratio of mass from training
primes to mass from all training points. Rank by the exact ratio
with lower index first for equal scores. Repeat with shuffled
prime labels within exponents and with equality of the first
and last plus signs as a planted target. Use NumPy PCG64 streams
from seed 2026121741.

Freeze and hash the complete rankings of both held-out blocks
before computing their prime labels. Use base-three Proth
and an independent FLINT check on picks. At twelve per exponent,
compare to the exact stratified uniform distribution, a random
order and the same random order after sieving through \(2^{18}\).
Advance only with lift at least 1.5, a one-sided upper tail at
most 0.01, a 95% whole-exponent bootstrap lower endpoint above
one and yield above the deeper sieve expectation in both blocks.
Use 20,000 bootstrap samples. Keep the reserve sealed otherwise.

Separately count how often the score prefers the prime in an
unlike pair sharing the twelve earlier signs at the same exponent.
Report ties separately. Pairs may share a candidate. As a
diagnostic on the two previously measured small blocks, compare
the score on CM-passing and CM-failing composites sharing those
same signs. Reconstruct those labels from their factorizations
only at evaluation. Also time the first 4,096 raw prize indices
and check the prime support of all 32 probes for actual zeros.
[Replay](proth_cm58shift.py)

## Results

The model chose **34 primes in 384 attempts**. Uniform selection
predicted 36.756, and a deeper sieve chose 39. Both blocks
failed the advancement criteria. The reserve stayed closed.
The training block had 19,187 entries including 3,691 primes
after a single zero was removed. Neither holdout had a zero.

| Quantity | Test | Replication |
|---|---:|---:|
| Bits | 246–276 | 392–422 |
| Eligible | 19,086 | 19,205 |
| Primes | 2,172 | 1,491 |
| Top twelve per exponent | 22 / 192 | 12 / 192 |
| Recall | 1.013% | 0.805% |
| Uniform mean, central 95% range | 21.847 [14, 31] | 14.909 [8, 22] |
| Lift, bootstrap 95% range | 1.007 [0.800, 1.210] | 0.805 [0.349, 1.315] |
| Uniform upper tail | 0.5201 | 0.8211 |
| Random permutation hits | 27 | 10 |
| Deeper sieve hits, expectation | 28, 23.110 | 11, 15.803 |
| Shuffled training hits | 24 | 25 |
| Planted hits, expectation | 192, 95.859 | 192, 95.600 |
| Within earlier ties, prime preferred | 262 / 556 | 207 / 417 |

The new score broke all 973 of the earlier ties, ranking the
prime first in **469**. On the previously used small blocks
at \(u=18,23\), six and five inputs had zeros. Among the
remaining composites that shared an earlier word with another
composite, 23 of 801 and 28 of 944 had the required local
roots. The ranking preferred the CM pass in 15 of 27 and
21 of 41 opposite-outcome pairs, with no tied scores.
This diagnostic used factorization for the outcome only.
The sample prime rates are much higher than those at prize size.

An independent implementation used Horner evaluation in
\(\mathbf Z[w]\), direct Jacobi symbols at the candidate,
another square-root sieve, Walsh–Hadamard multipliers
\(2^{32-\operatorname{wt}(j)}\) and 96-bit fixed-point
quotients. The score denominators are below \(2^{48}\), so
distinct fractions differ by more than \(2^{-96}\).
It reproduced both full ranking hashes, the prime counts,
pair preferences and all four controls. It checked every
selected prime outcome with FLINT.

## Cost and scope

The first 4,096 raw prize labels yielded 4,090 nonzero patterns
in 0.1028 CPU seconds and took 0.0133 seconds to rank. The
[complete zero scan](proth_cm58support.md) found three new
ordinary factor witnesses on the full archive. That scan
also explains which local data these features use. A separate
[bound on hidden random shifts](proth_cm58noise.md) applies
when adding uniform noise to the start of a probe sequence.

The primary nice-19 single-thread M4 replay used 7.1093
internal CPU seconds, 7.52 elapsed, 110,592,000 peak resident
bytes. Training and setup used 0.7953 seconds. Test and
replication preparation used 0.7068 and 0.6948, primary scoring
0.0557 and 0.0517, extending the sieve 0.0837 and 0.0796.
The small factor-based diagnostic used 2.7715. The independent
replay used 4.0986 internal CPU seconds, 4.41 elapsed and
143,589,376 peak resident bytes. Pilots were additional.
GPU and Colab use was zero.

SHA-256 of the protocol through the replay link with a final
newline, the script and both full rankings follow. Each exponent
contributes its eligible list then the model, shuffled training,
planted, random and deeper orders, each prefixed by \(u\) and
its length, all little-endian unsigned 32-bit integers.

~~~text
97ac690c68ab0972a46db6db745759c44f08e20443d200b375b245334feca28f
e20e17a8886dcf9702a85cec6f865048403c629df0ec0a0765d21086315189df
dbb1e6a07a757cb31cd308db81cd1c36ca9fb568aa414fe9d8a3c4e6c919ee78
d9f9022ee8ab188cb14f988a83604229b310268dca273c21de8d1a54f17a6f45
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58shift.py
~~~
