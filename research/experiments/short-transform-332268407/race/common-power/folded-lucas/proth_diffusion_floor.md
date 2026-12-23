# How much final noise can a 26-bit diffusion search afford?

For the [eligible Proth archive](proth_diffusion_cm.md), a sampler
that still flips each bit independently with probability 20–50%
before checking membership has less than **49.23%** chance of
selecting any particular winner in 13 distinct tests. Even choosing
the noise center optimally after every miss is allowed. With the
archive's estimated mean number of primes, the probability of any
success is bounded above by **43.07%**. These are ceilings.
The experiment measured how much mass the final step has to spread
among eligible labels. It used no prize-size primality labels.
[Replay](proth_diffusion_floor.py) · [Integer transform](proth_diffusion_floor.cpp)

## Conditions on the sampler

Let \(A\) be the set of 4,798,585 eligible 26-bit labels \(t\)
for \(1+(2+3t)2^{332192807}\). At each attempt choose any center
or mixture of centers, including centers outside \(A\). The final
step flips bits independently with rates in \([f,1/2]\), possibly
different for each bit and center. Accept the result exactly when
it belongs to \(A\) and has yet to be tested. Earlier stages and
adaptation between draws can be arbitrary.

More generally, at every history the conditional weights of the
untested labels may be any nonnegative function with positive sum
satisfying
\[
          w(u)\ \ge\ w(t)\rho^{d(t,u)},\qquad \rho=f/(1-f),
\]
where \(d\) is Hamming distance. For a product of independent
bit flips, changing one output bit costs a probability ratio of
at least \(\rho\). Multiplication over the changed bits proves
the bound. Mixing preserves it, as does restricting to eligible,
untested labels and normalizing. Ranking a denoised score, further
selective rejection and a cleaner final step can violate the ratio
condition. The [15-sign test](proth_diffusion_signheat.md) ranks
clean inputs and has its own measurement.

## Conditional hit probability

Define \(D\) to be any lower bound for
\(\min_x\sum_{u\in A}\rho^{d(x,u)}\). Suppose \(j\) distinct
attempts have missed label \(t\in A\). Each removed label takes
at most \(\rho\) from the sum at center \(t\), since its distance
is at least one. Thus the remaining total weight is at least
\(w(t)(D-j\rho)\), whatever the actual weights of the removed
labels. The chance to hit \(t\) next is at most \(1/(D-j\rho)\).
All denominators used here exceed one. Iterating conditional miss
probabilities gives
\[
 B_k=1-\prod_{j=0}^{k-1}\left(1-\frac{1}{D-j\rho}\right)
\]
as an upper bound on hitting that label in \(k\) tests. A union
bound for a fixed set of \(K\) winners gives \(KB_k\). Averaging
gives \(\mathbb E[K]B_k\) for an assumed winner count model.
No independence between the tests or between winner labels is
required. Stopping after a discovery can only reduce the chance of
ever selecting an individual label.

## A certified lower bound from all 67,108,864 centers

Use \(f=a/b\) and initialize a 16-bit array to 65,535 on \(A\),
zero elsewhere. For each bit pair entries whose indices differ
only in that bit, replacing them simultaneously by
\[
 (x,y)\longmapsto
 \left(\left\lfloor\frac{(b-a)x+ay}{b}\right\rfloor,
       \left\lfloor\frac{ax+(b-a)y}{b}\right\rfloor\right).
\]
Every intermediate numerator fits unsigned 32-bit arithmetic.
Without floors, the exact entry at \(t\) after 26 stages is
\[
 65535(1-f)^{26}\sum_{u\in A}\rho^{d(t,u)}.
\]
Each stage is a convex average followed by downward rounding.
Consequently the stored entry is a lower bound and the total
shortfall is less than 26. If the smallest stored entry is \(m\),
take \(D=m/(65535(1-f)^{26})\).

| Final rate floor | Minimum \(m\) | Exact scaled heat there | \(D\), rounded | First draw lift ceiling, rounded up |
|---:|---:|---:|---:|---:|
| 25% | 4,489 | 4,495.619 | 121.362 | 39,540× |
| 2/9 | 4,356 | 4,366.239 | 45.748 | 104,893× |
| 20% | 4,205 | 4,214.062 | 21.230 | 226,027× |

The minimizing stored index was 23,614,875 in all three runs.
An independent Hamming distance histogram there gives the third
column using exact rational arithmetic. The first-draw relative
gain is bounded by \(|A|/D\) for any nonempty winning set. The 25%
bound improves the [earlier estimate](proth_diffusion_discrete.md)
of 92,759× on the slightly larger preceding archive.

## One T4 year

The [direct testing model](proth_diffusion_cm.md) estimates
2,256,001 seconds per test. A 365-day year has at most 13 such
slots on one T4 and 12 if reserving a full independent replay.
This grants free generation, training, scoring and failed draws.
The model gives \(p=e^\gamma \log_2(17183108573)/332192807\),
approximately \(1.822946\cdot10^{-7}\), so that
\(\mathbb E[K]=|A|p\approx0.874756\). The last two columns
depend on that expectation. Entries round ceilings upward.

| Final rate floor | \(B_{12}\) | \(B_{13}\) | Any winner, 12 tests | Any winner, 13 tests |
|---:|---:|---:|---:|---:|
| 25% | 9.60% | 10.37% | 8.39% | 9.07% |
| 2/9 | 24.04% | 25.84% | 21.03% | 22.60% |
| 20% | 46.28% | 49.23% | 40.49% | 43.07% |

For an independent algebra check at \(f=1/5\), the 13-test miss
product telescopes to
\(\prod_{j=13}^{16}(4D-j)/\prod_{j=0}^{3}(4D-j)\).
The stored minimum of 4,205 exceeds the 4,122 needed to put
\(B_{13}\) below one half. A different number of tests, archive
or selection rule calls for a fresh calculation.

## Small exact control and cost

For 5-bit labels other than multiples of seven, optimize two
attempts for each possible single winner. The second choice
may use any of 32 centers after each possible first miss. The
best mixture is attained by a single center because the conditional
probability is a weighted average of the component probabilities.
Direct enumeration gave maximum chances 0.51947, 0.59972 and
0.66478 in row order against respective ceilings 0.52940,
0.61040 and 0.67548, rounded upward.

The final low-priority Apple M4 replay, including compilation,
used 2.70 user CPU seconds, 0.21 system seconds, 3.14 elapsed
seconds and 144,130,048 bytes peak resident memory. An earlier
run with the looser additive probability bound used 2.53 user
seconds. GPU and Colab usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_floor.py
~~~
