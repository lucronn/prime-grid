# How accurate would one noisy index prediction need to be?

For the [updated list](proth_cm58wrapcenter.md), a signal that
predicts each of the 26 bits of one prime index independently
with the same accuracy needs **94.4442% to 94.4443%** accuracy
for a modeled 50% discovery chance in twelve trials. The calculation
gives the search an optimal decoder. Producing the signal remains
open. The [neural experiment](proth_cm58wrapdenoise.md) tested
a ranking using information computed from the integers themselves.

## Noise model

There are \(N=12,775,884\) survivors. Give each independent prior
probability \(p=\lambda/N\) of being prime. When there is at least
one prime, pick one of the primes uniformly as the target \(X\).
Provide the decoder a hint \(Y\) obtained by independently flipping
each bit of \(X\) with probability \(1-a\), with \(1/2\le a\le1\).
The decoder knows the entire sieve and gets \(k=12\) tests. That
is the [one-T4-year budget](proth_cm58wrapdiffuse.md) under the
previous timing assumptions. It can make deterministic decisions
and use success or failure after each test. The model supplies
one hint for the whole list. New independent hints, correlated
errors or information from actual factors change the calculation.

Conditioned on a nonempty set of primes, \(X\) is uniform among
the \(N\) survivors even given the total prime count. The posterior
probability for an index at distance \(j\) is proportional to
\(a^{26-j}(1-a)^j\). Follow the all-fail path of any testing strategy.
Its \(k\) labels define the entire success event. For a given
number \(h\ge1\) of primes, if the designated prime lies outside
the list, the probability all other primes miss is
\(\binom{N-1-k}{h-1}/\binom{N-1}{h-1}\). It is the same for every
list. Thus the \(k\) nearest survivors are optimal. At \(a=1\)
one only needs the exact match when the signal exists.

Across the \(2^{26}\) hints, let \(C_j\) count selected slots at
distance \(j\). For mask vector \(f\) on the cube and adjacency
matrix \(A\), the three nearest shell sizes are \(f,Af\) and
\((A^2 f-26f)/2\). A walk of length two either returns to the same
point or changes two different bits in either order. Every hint
had at least 30 survivors in the union of these shells. Filling
the lists in order yielded

| Distance | Selected slots |
|---:|---:|
| 0 | 12,775,884 |
| 1 | 332,127,742 |
| 2 | 460,402,742 |
| Total | 805,306,368 |

The exact recall given a target is
\[
 R(a)=\frac{1}{N}\sum_{j=0}^2 C_j a^{26-j}(1-a)^j .
\]
The binomial sum of the miss probabilities above gives the
unconditional chance of any prime in the list,
\[
 P(a)=1-(1-p)^N-(1-R(a))\frac{N}{N-k}
                 \left((1-p)^k-(1-p)^N\right).
\]
The endpoints are \(1-(1-p)^k\) and \(1-(1-p)^N\).
Recall is nondecreasing since a more accurate signal can simulate
a less accurate one by further independent flips.

| Per-bit accuracy | Target recall | Discovery at \(\lambda=1.78825\) | Discovery at \(\lambda=1.5\) |
|---:|---:|---:|---:|
| 50% | 0.000094% | 0.000168% | 0.000141% |
| 80% | 2.947% | 2.454% | 2.290% |
| 90% | 27.998% | 23.316% | 21.751% |
| 94% | 56.161% | 46.768% | 43.630% |
| 95% | 65.038% | 54.161% | 50.526% |
| 100% | 100% | 83.275% | 77.687% |

With exactly one prime guaranteed, 50% recall requires accuracy
between 93.2624% and 93.2625%. For \(\lambda=1.5\), the 50%
discovery threshold is between 94.9254% and 94.9255%.

## Other channels carrying information only about the designated index

Suppose \(Y\) is any message generated from \(X\) and independent
randomness, conditional on at least one prime. The same formula for
\(P\) holds with the actual recall \(R\). At the central mean the
required \(R\) is 0.60042173. Under the product of the marginals
of \(X,Y\), a list selected from \(Y\) contains \(X\) with
probability \(k/N\). Data processing on the inclusion event gives
\[
 I(X;Y)\ge D_{\rm KL}({\rm Bern}(R)\,\Vert\,{\rm Bern}(k/N))
        \ge 11.0509\ {\rm bits}
\]
at the target recall, taking base-two logs. This concerns information
about the hidden index. The messages themselves can be long.

For \(b\) noiseless binary answers, even adaptive ones, the decoder
has at most \(2^b\) transcripts for fixed random coins. The union of
the lists covers at most \(k2^b\) labels. Nineteen answers fall short.
If the revealed bits are a fixed prefix or suffix, the exact covered
count is the sum over groups of the smaller of \(k\) and group size.

| Visible index bits | Covered by high bits | Covered by low bits | Discovery using high bits |
|---:|---:|---:|---:|
| 18 | 3,145,728 | 3,145,728 | 20.504% |
| 19 | 6,291,084 | 6,291,058 | 41.006% |
| 20 | 11,435,211 | 11,445,560 | 74.536% |
| 21 | 12,768,350 | 12,768,154 | 83.226% |

## Verification

[Replay](proth_cm58wraphint.py) uses integer shell counts and
160-bit ball arithmetic. Each total shell size is checked before
truncation and 256 hints are checked by literal bit flips. An
independent run matched all three slot counts and the minimum.
A separate enumeration using exact fractions checked the discovery
formula on 84 small cases with 3–7 survivors and up to three
picks, summing over every possible prime set and hint.

The replay used 3.88 internal CPU seconds including prior mask
generation, 230.7 MB peak resident memory and one low-priority
thread. Independent checks were additional. GPU and Colab use was zero.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraphint.py
~~~
