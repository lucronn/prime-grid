# Masked neural diffusion on Jacobi symbols of widely spaced binary blocks

## Protocol fixed before evaluating the holdouts

Write \(Y=2^r,\ u=3r+2,\ s=3073+6i,\ D=928s^2\) and
\(n=1+DY^6\). Train a generative model for the 24 signs
\[
         \left(\frac{Y^j+a}{n}\right),\qquad
          j=1,2,3,\quad a=-7,-5,-3,-1,1,3,5,7.
\]
In each group use 4,096 consecutive indices. Sieve through
\(2^{17}\) and remove any zero symbol as a verified factor
for **all** methods. Use base-three Proth labels. The model
sees only the signs at inference. The training exponents, test
exponents and index ranges are disjoint between partitions.

| Block | \(r\) inclusive | First index |
|---|---:|---:|
| Training | 11–26 | \(2^{19}+2^{15}\) |
| Test | 37–52 | \(2^{23}+2^{18}+2^{14}\) |
| Replication | 74–89 | \(2^{25}+2^{20}+2^{16}\) |
| Reserve | 150–165 | \(2^{24}+2^{22}+2^{15}\) |

Pick uniformly among four permutations of the 24 signs, fixed
by the seed 2026121823. Form six successive groups of four
positions. The forward process masks a group at a time in
reverse order. Train a neural network to restore the next
group from the visible signs and the class. Represent a masked
coordinate by zero. Use a shared 48-unit tanh layer with separate
linear output weights and biases per class. Use independent
logistic predictions for the four restored signs. Average
their cross entropy over balanced batches of 256, random masks
on the four paths, eight nominal passes with replacement and
Adam at learning rate 0.003. The visible coordinates identify
the masked set. The model predicts all missing signs and uses
the four logits chosen by the path at that step.

For each class multiply the probabilities of all 24 actual
signs along a path and average the four path probabilities.
Rank by the log ratio of the resulting prime and composite
probabilities. This uses the exact masses of the fitted
six-step generators. Break ties by smaller index. Fit two
additional models with shuffled targets within each training
exponent and with equality of signs 0 and 9 as a planted target.

Freeze and hash both unseen blocks before looking up any
held-out prime status. Compare the top twelve picks at each
exponent to the conditional uniform law, one random permutation
and the same permutation filtered through \(2^{18}\). Use the
pre-existing [scoring routine](proth_diffusion_fareyheat.py).
Require at least 1.5 times uniform prime yield, a one-sided
permutation probability at most 0.01, a 95% whole-exponent
bootstrap lower limit above one and yield above the deeper
sieve expectation in both blocks to advance. Leave the reserve
sealed unless both blocks pass. Measure feature extraction
at the actual \(r=55\,365\,467\) on 4,096 raw indices as a
cost check only. [Replay](proth_diffusion_fareyboxneural.py)

## Measuring prime yield

**Neural diffusion selected 22 primes in 384 tries, versus
29.139 expected.** The upper-tail test failed on both blocks.
The model trained on shuffled prime status selected 29. The
planted model found 384 matches in 384 selections. Keep the
reserve unused. The [prize-size test](proth_diffusion_fareyboxtarget.md)
instead checks the risk of selecting a known composite.

| Quantity | Test | Replication |
|---|---:|---:|
| Candidate bits | 284–374 | 510–600 |
| Survivors / primes | 19,256 / 1,840 | 19,223 / 1,081 |
| Neural selections / primes | 192 / 17 | 192 / 5 |
| Uniform mean and central 95% range | 18.3434 [11, 27] | 10.7956 [5, 17] |
| Yield ratio and 95% bootstrap interval | 0.927 [0.618, 1.223] | 0.463 [0.091, 0.941] |
| Upper-tail probability | 0.66583 | 0.98520 |
| Fraction of primes selected | 0.924% | 0.463% |
| Shuffled-training picks with prime status | 15 | 14 |
| Uniform picks with prime status | 17 | 6 |
| Deeper sieve survivors / selected primes | 18,185 / 17 | 18,144 / 7 |
| Deeper sieve expected primes | 19.4211 | 11.4335 |
| Planted hits / uniform expectation | 192 / 95.76 | 192 / 94.75 |

The experiment trained on 19,261 survivors, of which 3,716
were prime and 9,636 had the planted equality. The sign-zero
screen removed zero additional examples on all three splits.
Each model took 608 updates. A synthetic check independently
multiplied one probability per sign, path and class at ten
random inputs. The largest absolute score difference relative
to the batched log-domain code was \(5.33\cdot10^{-15}\).
The scorer fits the conditional distribution of the signs. Its
success at the planted target does not quantify sensitivity
to unknown arithmetic structure.

Each \(n=1+29s^2 2^{2u+1}\) is a Proth number in these ranges
and \(n=17\bmod24\). The sign of three at a prime is negative,
so \(3^{(n-1)/2}=-1\bmod n\) is necessary and sufficient.
FLINT independently checked the neural, random, deeper-sieve
and shuffled-training picks plus regular spot checks.
The uniform reference convolves one hypergeometric law per
exponent. The interval on the ratio resamples 20,000 sets of
whole exponents, assuming those groups are representative.
The small samples and much higher prime rates limit transfer
to the actual target.

## Computing the inputs

Write \(e=Y^j+a>0\) and \(C=1+D(-a)^{6/j}\).
Both \(C\) and \(n\) are 1 modulo four. Reciprocity gives
\[
 \left(\frac{e}{n}\right)
 =\left(\frac{n}{e}\right)
 =\left(\frac{C}{e}\right)
 =\left(\frac{e}{|C|}\right).
\]
For negative \(C\) the sign from \(-1\) cancels the sign
from reciprocity. Compute \(e\bmod |C|\) using modular powers
of two. The largest modulus is below \(2^{85}\) throughout
the full pool. This gives an exact feature of a 100-million-digit
number. A zero reveals a divisor directly via \(\gcd(e,C)\).
At either nonzero sign, any primality preference requires
separate empirical evidence. The features satisfy at least one
relation, since \((Y-1)(Y+1)=Y^2-1\).
[General polynomial version](proth_diffusion_fareyboxperiod.md)
· [Wider search for zero symbols](proth_diffusion_fareyboxzeros.md)

The replay checks direct Jacobi symbols at every 97th example
and all zero cases on reduced data. A separate calculation
checked all 24 symbols on 42 additional inputs with \(r\)
from 11 to 1,111. On the first 4,096 *raw* prize indices, 3,791
had all signs nonzero. Evaluating the features took 0.30657
CPU seconds and scoring the remaining examples took 0.04306.
These raw zeros can duplicate trial factors. Only the separate
wider scan counts newly excluded candidates.

## Replay and accounting

The SHA-256 digests give the protocol and script at the time
of prediction followed by both ranking digests. Each ranking
digest receives, for each exponent, the eligible, neural,
shuffled-training, planted, random and deeper-sieve lists.
Each list is prefixed with \(u\) and length. All fields are
little-endian unsigned 32-bit integers.

~~~text
04bfec4bed98ad747532a12282218782ba8b738c1ea78dd741d978e1ab7b666b
55ee523dc57509554d459a8a045a84171c5fdc9f45e7f5d7ebd5bb9a314fb304
2ffd7cdaf6ee2171c91b15daba0c9ed565b606da701a8d47d4be865a5864176a
5ec894be40d0a2a20b6d36d954b0a560bf80397c78f956841184f693f5896598
~~~

On a single low-priority M4 thread, setup with all three models
took 1.751 CPU seconds. In the two blocks the initial sieve
with features took 0.721 and 0.924, primary scoring 0.216
and 0.233, and extending the sieve 0.102 and 0.110 respectively.
Label evaluation with spot checks took 0.557 and 1.392.
The complete replay including controls and the full-size
cost check took 9.173 internal CPU seconds, 10.84 elapsed and
110,329,856 peak resident bytes. Development checks were
additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyboxneural.py
~~~
