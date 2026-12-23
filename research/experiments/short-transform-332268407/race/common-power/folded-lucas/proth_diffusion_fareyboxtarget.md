# Full-size factor check for the frozen neural diffusion model

## Protocol before reading the factor outcomes

Apply the [neural generator](proth_diffusion_fareyboxneural.md)
with the same seed, training examples, mask paths and score to
the actual \(u=166\,096\,403\). The two small prime-selection
tests have finished. This follow-up checks only avoidance of
known factors at the prize exponent. Use 16 consecutive blocks
of 4,096 raw labels starting at \(2^{23}+2^{22}+2^{15}\).
Keep the survivors of a complete sieve through \(2^{17}\) with
all 24 symbols nonzero. Freeze the top twelve scores per block,
the shuffled-training control, the planted control and a random
permutation before extending the sieve. Use the same uniform
ordering filtered through \(2^{18}\) as an arithmetic comparison.

Primary endpoint is survival through \(2^{24}\), compared to
uniform draws without replacement from the same eligible block.
Report all checkable factors in the evaluation by testing the
original expression modulo each witness. Require more survivors
than expected under the deeper sieve and one-sided conditional
uniform probability below 0.01 for a lead. Report a 95% interval
from 20,000 whole-block bootstrap resamples. These blocks share
the same exponent. Resampling measures sensitivity to blocks.
Survivors retain unknown primality. [Replay](proth_diffusion_fareyboxtarget.py)

## Follow-up fixed after the first block

The first score gave 148 survivals against 135.207 expected
and the shuffled-training control gave exactly 148 too.
The test missed its predeclared probability threshold.
To check the apparent 9.46% excess, replay the frozen scorer
on a separate 65,536-index interval starting at
\(2^{25}+2^{23}+2^{19}\) with the same block size and random
streams. Stop after this check. Log the overlap with the
shuffled-control top twelves on both intervals. This is a
diagnostic. The original decision criterion still applies.

## Results

On the fresh interval **134 of 192 survived**, close to the
135.97 expected at random. Both intervals missed the decision
threshold of 151. The deeper trial sieve gave 285 surviving
picks in total compared with 282 for the diffusion model.
These are screens for small factors on actual 100-million-digit
inputs. None of the surviving picks received a prime label.

| Quantity | Original | Fresh |
|---|---:|---:|
| First index | 12,615,680 | 42,467,328 |
| Eligible after \(2^{17}\) | 19,083 | 19,135 |
| Additional zero-symbol exclusions | 0 | 0 |
| Survivors through \(2^{18}\) | 17,975 | 18,135 |
| Survivors through \(2^{24}\) | 13,438 | 13,552 |
| Diffusion picks surviving through \(2^{24}\) | 148 | 134 |
| Shuffled-training picks surviving | 148 | 129 |
| Overlap between the two sets of 192 picks | 1 | 2 |
| Random picks surviving | 135 | 129 |
| Uniform expectation and central 95% interval | 135.207 [123, 147] | 135.969 [124, 148] |
| Ratio and 95% bootstrap interval | 1.095 [1.008, 1.188] | 0.986 [0.896, 1.070] |
| One-sided probability | 0.02341 | 0.65650 |
| Deeper sieve picks surviving / expected | 146 / 143.539 | 139 / 143.480 |
| Planted signal matches / expected | 192 / 96.538 | 192 / 95.344 |

Every strike in the measured intervals was checked with
\(1+29s^2 2^{332192807}\bmod p\). A separate sieve, paired
gcd checks for all signs and exact integer hypergeometric
convolutions reproduced the population counts, both random
and deeper pick totals, reference means, ranges and decision
thresholds. The first ranking digest was identical before
and after adding the second block. The check used no
additional training data. Both block digests are below.
Each receives the eligible, neural, shuffled-training,
planted and random orders per block, each prefixed by its
length, all absolute indices in little-endian unsigned
32-bit form.

~~~text
42115ed6ce8c658d0e3a38a978eb8b6f5c2b7ac957ed7301b1ee02b6f54e5e9a
8aafab739ab18aafb6e4e625e963e9f66d21091f8c295a6fbe2557dde4cf89f7
~~~

## Cost

The two-block low-priority single-thread M4 replay took
6.27662 internal CPU seconds, 6.69 elapsed and 158,531,584
peak resident bytes. Computing the signs took 1.397 and
1.317 seconds, then scoring with the primary model took
0.121 and 0.121 seconds. The arithmetic comparison through
\(2^{18}\) took about 0.012 seconds per interval. Even
extending to \(2^{24}\) took only another 0.940 and 0.989
seconds, including the direct witness checks. Timings use
the same raw intervals, with the initial sieve shared.
The first single-interval experiment took 4.3304 CPU seconds,
and an independent check took another 1.0864. GPU and Colab
use was zero. Retire this ranking rule.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyboxtarget.py
~~~
