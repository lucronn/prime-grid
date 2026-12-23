# Can masked diffusion recognize a prime early in a Proth test?

The model selected **284 primes in 3,072 picks**. Uniform sampling
at the same exponents and sieve depth gives an expectation of
269.85 and a central 95% interval of 240–300. The apparent gain
in the first block disappeared in the second. The faster of two
implementations used 3.24 times the CPU of the uniform control.
[Experiment](proth_diffusion_prothpath.py) · [Arithmetic diffusion](proth_cm58wraplogheat.md)

## Inputs and measurement

For odd \(m\) take \(n=1+k2^m\), \(k=6t+5\). This is the
odd-multiplier half of the [wide progression](proth_cm58wraplogroot.md).
Start each exponent with 4,096 consecutive t values. Reject every
candidate divisible by a prime through 65,536. Inputs cover
disjoint ranges of both m and t.

| Group | Odd m, inclusive | First t | Survivors | Primes |
|---|---:|---:|---:|---:|
| Training | 107–137 | 34,119,053 | 9,940 | 1,874 |
| Holdout | 195–289 | 66,581,173 | 29,602 | 3,172 |
| Replication | 335–429 | 113,104,951 | 29,680 | 2,034 |

Compute \(r_0=3^k\bmod n\), \(r_{j+1}=r_j^2\bmod n\). For
\(j=0,\dots,11\) retain parity and whether \(2r_j>n\). Feed
the 24 signs to the [six-step masked diffusion model](proth_diffusion_fareyboxneural.py).
After training, rank survivors by the log likelihood ratio
of the prime and composite models. Use four reveal orders and
seed 20261217611. Take the first 32 per exponent, breaking ties
by lower t. Separate fits use labels permuted within each training
exponent and equality of coordinates 0 and 9 as a planted target.

Hash every selection in both blocks before evaluating any held-out
primality result. Finish the selected tests by raising the saved
\(r_{11}\) to \(2^{m-12}\) modulo n. The desired final residue is
\(-1\bmod n\). Proth's theorem applies since \(k<2^m\), and
Euler's criterion gives necessity for primes because \(n=17\bmod24\).
Direct powering from 3 provided all evaluation labels. FLINT
primality checks agreed on every distinct pick across all four arms.

## Results

| Group | Picks | Model | Uniform expected | Random draw | Shuffled fit | Upper tail |
|---|---:|---:|---:|---:|---:|---:|
| Holdout | 1,536 | 180 | 164.648 | 158 | 145 | 0.10508 |
| Replication | 1,536 | 104 | 105.200 | 110 | 107 | 0.56489 |
| Combined | 3,072 | 284 | 269.848 | 268 | 252 | 0.18468 |

The upper tail comes from convolving the within-exponent
hypergeometric laws. The combined observed-to-expected ratio
was 1.0524. A percentile bootstrap resampling the 96 exponent
groups 20,000 times gave 0.9383–1.1690. The planted fit picked
3,072 matches in 3,072 attempts. The two blocks used the same
trained model. These experiments measure selection on small
numbers. Prime labels for the prize-size survivors remain unknown.

Both arms pay for the same sieve. CPU seconds for the FLINT replay
include sorting or random selection and the final primality tests.
They exclude training, controls and independent verification.

| Stage | Uniform | Diffusion |
|---|---:|---:|
| Sieve | 0.31119 | 0.31119 |
| Early residues and features | 0 | 0.40127 |
| Selection | 0.00160 | 0.41429 |
| Complete tests | 0.04714 | 0.04018 |
| Total | 0.35992 | 1.16693 |

This gave 32.7% as many primes per CPU second as the random arm.
The first version used Python integers for the prefix and timed
continuations separately. Moving the prefix to FLINT and retaining
the exact states reduced the relative cost from 4.88 to 3.24.
Both versions produced the same frozen hashes. Full replay including
controls took 4.02 CPU seconds on one low-priority thread.

At the tested selection fraction of 3,072/59,282, even keeping
every prime could improve the pooled prime rate by at most
\(59282/3072=19.30\) times. To reach 110,000 times by selection
alone with perfect recall would require accepting at most about
nine candidates per million. This small experiment cannot resolve
the performance of such a rare selection.

## Replay

The SHA-256 input for each exponent is m followed by the t values
in order for primary, shuffled, planted and uniform selection,
all little-endian unsigned 32-bit integers.

~~~text
42fbff232a81c8fa7f15c7a14c66ec829d73338c008bea4c918f4ff8e9ad19f4
0496298992d2eb2d76ee0413ab0a9fa59c2c35571e80569440074b98e017dc49
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_prothpath.py
~~~
