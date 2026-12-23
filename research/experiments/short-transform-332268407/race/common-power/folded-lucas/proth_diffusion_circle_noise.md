# Recovering positions after truncating the factor calculation

On 256 small intervals, retaining seven sums and a parity bit instead
of one sum increased the number of intervals yielding a prime from
**22 to 190** with up to three final tests, at a cutoff of \(n^{0.49}\).
Allowing 13 tests recovered a prime in all 224 intervals that contained
one. The larger experiment simulates the sums from known factors.

A separate run computed the sums directly from the input progression
on 1,155 small candidates. At that cutoff, gathering and decoding the
sums took **134.964 CPU ms**, versus **1.085 ms** for direct Proth
testing of the entire list. This comparison already favors the sums by
excluding the cost of the final proof attempts. Generation remains the
expensive step. [Replay](proth_diffusion_circle_noise.py)

## A recoverable summary from one pass

Use the [circle character and interval](proth_diffusion_circle.md).
Include \(x=1\) and every proper unordered coprime split \(xy=n\)
with \(x<y\) and \(x\le n^\alpha\) for \(0<\alpha\le1/2\).
A position contributes when its split count is odd. Every prime
contributes. At the square root, only primes contribute for these
numbers. At lower cutoffs even numbers of observed proper splits
can give spurious contributions, including zero observed splits.

For each split write \(z=\chi(x)\chi(y)/\chi(D)\).
Use the parity of the split count and the seven binary-field sums
\(s_j=\sum z^j\) for \(j=1,3,5,7,9,11,13\). This uses 379 bits at
prize size. Each weight is a product of two separate factor weights.
Compute the seven powers by multiplying repeatedly by \(z^2\).
For the entire circle the trivial splits add one to the parity and
zero to each of these sums since the circle order exceeds 13.

The parity gives \(s_0\), squaring gives \(s_{2j}=s_j^2\), and
conjugation gives \(s_{-j}=\bar s_j\). This supplies every power sum
from \(-14\) through 14. If t distinct contributors remain after
cancellation, \(t\le14\), their monic root polynomial is the minimal
recurrence polynomial. Indeed the leading \(t\times t\) Hankel matrix
of samples factors as
\[
   V\operatorname{diag}(z_1^{-14},\ldots,z_t^{-14})V^\mathsf{T}
\]
with V a nonsingular Vandermonde matrix on those distinct tags.
Berlekamp–Massey on the 29 samples recovers the polynomial. Require
distinct roots of norm one, recompute the observation and use discrete
logs for positions. More than 14 contributors may give a false list,
so every proposed prime still requires a Proth proof.

An independent implementation used Hankel elimination and complete
circle root scans. All 1,500 planted sets over the field of size
\(2^{10}\) and 225 over the field of size \(2^{18}\) recovered exactly.
The parity bit resolves an actual ambiguity. In the latter field,
partition the subgroup of order 19 into sets of sizes nine and ten.
Their seven nonzero-index sums agree since the full subgroup sums
vanish. The two parity choices decoded to the respective sets.
The prize circle also contains a subgroup of order 19.

The replay recovers all 256 subsets of size at most four in a circle
of size nine with two odd sums and parity. It checks 15 planted lists
of sizes 0 through 14 over the actual field. The first 14 distinct
in-range positions in the [31-bit factor archive](proth_eta_band31.md)
also decode correctly. For each actual recorded factor d the test
computes \(n_i\bmod dp\), divides this remainder by d and uses the two
factor tags, with p the auxiliary circle prime. These 14 are known
composite examples. The full prize-scale sums remain unknown.

## Experiments

For the larger test take \(m=55,57,59,61\), \(Q=2^m\), and the circle
of length 33 with auxiliary prime 67. At each m translate the base
interval by \(67j\) for \(j=1\) through 64. This gives 8,448 labels
and 517 primes checked with base-three Proth and FLINT. Factor each,
multiply the factors back, and generate all coprime splits by assigning
entire prime powers. Use exact integer roots for the cutoff. In each
interval test the one-word singleton and both pair members if
available. For seven sums use the first three or 13 recovered positions
in increasing r. Each win needs at least one actual prime in the queue.

| Cutoff exponent | Composite contributors | One sum, up to 3 | Seven sums, up to 3 | Seven sums, up to 13 | More than 14 contributors |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 0 | 148 | 224 | 224 | 0 |
| 0.49 | 805 | 22 | 190 | 224 | 0 |
| 0.475 | 1,452 | 13 | 146 | 223 | 1 |
| 0.4625 | 1,692 | 15 | 130 | 222 | 2 |
| 0.45 | 1,856 | 13 | 126 | 223 | 2 |
| 0.4 | 2,201 | 19 | 107 | 206 | 17 |
| 1/3 | 2,489 | 15 | 92 | 184 | 41 |

Uniform sampling without replacement, conditional on each interval's
prime count, would yield 44.33 wins for three tests or 144.89 for 13.
An ideal screen rejecting every label with any prime factor below or
at the cutoff left 26 composite contributors at 0.49 and 376 at 1/3.
The parity approximation loses information even on composites with
an observed small divisor.

For the direct test take every odd m from 11 through 23 and translates
1 through 5. Scan smaller factors up to the cutoff for the largest
input, solve for possible indices mod d and check the individual
cutoff and coprimality. Compute the sums before obtaining reference
labels. All 35 intervals had primes, 193 in total. At 0.49 the decoder
found a prime in all 35. At 1/3, the scan and decode took 32.427 ms
versus 1.013 ms for direct tests, 28 intervals overflowed and seven
yielded a prime. Independent factorizations reproduced each observation.
The complete replay including both experiments took 12.10 s elapsed
on one low-priority CPU thread.

## How much noise could the large interval tolerate?

Use an illustrative independent model on the 11,648,887 trial survivors.
Assign probability \(p=150\cdot10^{-9}\) to primality, independently
per position. Keep every prime and let each composite independently
contribute with probability e. Set \(r=p+(1-p)e,\ N=11648887,\ h=13\).
These assumptions differ from the joint bounds used for the exact
word. The actual errors from truncating a factor sum can be structured.

Given \(K=k\) contributors, the support is uniform, and each of its
members is independently prime with probability \(p/r\). For one word,
up to two contributors can all be tried using at most three guesses,
including the ambiguity. Their total win probability is
\[
 B(r)=Np(1-r)^{N-2}\big[1-r+(N-1)(r-p/2)\big].
\]
For \(k\ge3\) fix a word and a guessed contributor. Choosing any \(k-3\)
other contributors determines the last pair uniquely by the circle
property. Divide by \(\binom{k-1}{2}\) for repeated counts. There are
\(q=2^{54}\) possible words. A strategy using h binary proof attempts
has at most h guesses along its all-failure path for each word. Even
allowing arbitrary denoising, its conditional chance is at most
\[
 \frac{2qhk}{N(N-k+1)(N-k+2)}\frac p r .
\]
Multiplying by the binomial probabilities and summing bounds the extra
chance above B by
\[
 \frac{2qhp}{N(N+1)(1-r)^2}\Pr\{\operatorname{Bin}(N+1,r)\ge2\}.
\]
The first term B decreases for \(r\ge p\). The displayed upper bound
on the extra term increases. The replay checks the endpoints of
22.71–22.77 and 22.77–4,000 false passes per billion, dropping the tail
factor for the second interval. Above 4,000, even revealing the full
support gives at most \(hp/r<1/2\). At 22.60, B alone exceeds 1/2.
Thus the one-word crossing is between **22.60 and 22.71 false passes
per billion composites**. A separate nine-position check exhausts all
supports and three-guess strategies per word.

With seven sums, count only cases that fit and attempt up to 13 proofs.
The resulting model probability is
\[
 \sum_{k=1}^{14}\binom Nk r^k(1-r)^{N-k}
       \big[1-(1-p/r)^{\min(k,h)}\big].
\]
At 992.41 false passes per billion this is 0.5000044 and at 992.42 it
is 0.4999939. This tolerates about **44 times the error rate** of one
sum in this model. Both calculations assume the observations are
already available. Even this seven-sum threshold requires about one
spurious contributor per million composites. The [earlier screening
budget](proth_eta_stages.md) illustrates the cost of reaching such
low error rates by looking for factors. None of these rates establishes
a search time or a prize-scale discovery probability from measured data.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_circle_noise.py
~~~
