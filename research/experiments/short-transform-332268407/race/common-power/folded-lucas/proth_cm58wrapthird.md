# Ternary diffusion with two windows of the multiplication-by-three orbit

## Protocol fixed before scoring the predictions

Use \(m=2u+1,\ k=29(3073+6i)^2,\ n=1+k2^m\).
After sieving through 131,072 use the survivors of 4,096
indices per exponent, in three disjoint blocks.

| Block | Inclusive \(u\) | First index |
|---|---:|---:|
| Training | 79–94 | 13,840,061 |
| Test | 157–180 | 34,128,121 |
| Replication | 235–258 | 55,380,203 |

Set \(J=\lfloor (m+63)\log_3 2\rfloor\). Read the six trits
ending at position \(J+60\) of \(1/n\) and the six trits
immediately preceding the last trit of its repeating period.
The last trit itself is always one. Pack the first window
as the low six trits. In base three, independently keep a
digit with probability \(2/3\) and send it to either other
value with probability \(1/6\) each. After dropping the common
denominator, each training example contributes \(4^a\) to a
query when exactly \(a\) trits match. Rank by diffused prime
mass divided by diffused total mass, ties by smaller index.

Take the top twelve per exponent. Hash both sets of choices
before evaluating either. Use the within-exponent hypergeometric
laws, a shuffled training target, a planted target matching
the low trits of the two windows, and an additional sieve
through 262,144 as controls. Use NumPy seed 2026121961.
Require a lift of at least 1.5, upper-tail probability at most
0.01 and more hits than the extra sieve expectation on both
splits. Also calculate the greatest possible concentration of
a direct noisy sampling step on the actual prize-size survivors,
allowing an oracle to select the center.

## Results

The model found **38 primes in 576 picks**, with an expectation
of **36.71549** from matched uniform sampling. The probability of
at least 38 by chance was 0.43703. The central 95% interval was
26–49. The training set contained 2,572 primes in 19,087 cases.
The planted target was recovered on all 576 picks. Both held-out
blocks missed the criteria for continuing this ranking scheme.

| Metric | Test | Replication |
|---|---:|---:|
| Bit lengths | 376–422 | 533–579 |
| Survivors | 28,629 | 28,637 |
| Primes | 2,114 | 1,537 |
| Top 288 | 21 | 17 |
| Uniform expectation | 21.265 | 15.451 |
| Upper tail | 0.55651 | 0.37790 |
| Shuffled training labels | 27 | 12 |
| Actual uniform draw | 32 | 12 |
| Further sieve | 33 | 14 |
| Further sieve expectation | 22.525 | 16.363 |

A second calculation using direct powers, inverses and integer
weights reproduced both sets of picks, the prime counts and the
tail probabilities. The largest fitted class-conditional likelihood
ratio over the entire word space was \(81299152025/17147899512\),
about 4.74. The prize-size feature distribution was computed
separately. The actual locations of any primes are unknown.
[Replay](proth_cm58wrapthird.py) · [Exact probability and its denominator](proth_cm58wrapthird_exact.md)

## Shared calculation at 100 million digits

The states are \(a_j=3^j\bmod n\), starting at one. The ordinary
trits of \(1/n\) are \(f_j=\lfloor3a_j/n\rfloor\), indexed from
zero. The number of visits to \(0<a_j<n/3\) in the first \(t\)
steps is the number of zeros in the \(t\)-trit padded expansion
of \(\lfloor 3^t/n\rfloor\).

At \(m=332192807\), \(J=209590365\). For \(t=J,J+60\) respectively,
\(A_t=\lfloor 3^t/2^m\rfloor\) is

~~~text
4732997563266881520
200637248820658991310246254514579132538802824470
~~~

Interval arithmetic at 256 bits certifies the floors, fractional
parts above \(2^{-16}\), and \(A_t/k<2^{m-16}\) even at the
smallest multiplier. Thus \(q=\lfloor A_t/k\rfloor\) satisfies
\(q(k+2^{-m})\le3^t/2^m<(q+1)(k+2^{-m})\). The same two
integers serve all 12,796,732 [survivors](proth_cm58wrapcollision.md).
At \(t=J\) end each run of equal positive quotients at
\(\lfloor(\lfloor\sqrt{A_J/(29q)}\rfloor-3073)/6\rfloor\),
capped by the list boundary. There are 312,273 runs, with 95,775
occupied. Among survivors 3,859,308 have odd zero count.
At most 22 trits contribute anything beyond the leading zeros.
The number of steps represented here is a poor measure of the
work saved. The forward feature uses six **later** trits.

The \(r\) trits immediately before the orbit returns to one give
\(Q_r=-n^{-1}\bmod3^r\). Indeed the starting residue of this
segment is \((1+nQ_r)/3^r\). The difference of two candidate
integers at indices \(i,j\) has 3-adic valuation
\(1+\nu_3(i-j)\) by factoring the difference of squares. Hence
\(i\bmod3^{r-1}\mapsto Q_r\) permutes all residues that are one
modulo three. At \(r=16\), 6,397,317 survivors have odd zero count.

The actual 12-trit word is
\[
 y=(\lfloor A_{J+60}/k\rfloor\bmod729)
   +729\lfloor Q_7/3\rfloor .
\]
All 531,441 words occur, with 4 to 51 labels per word.

## What can a noisy sampling step achieve?

Here each untested **label** is sampled in proportion to its
weight. The following bounds allow a different oracle-chosen
weight function after every failure, including full knowledge
of prime locations. They apply to this sampling rule. The
deterministic ranking above was assessed empirically.

Let \(H(y)\) be the measured number of labels at word \(y\),
\(d\) be Hamming distance and \(K(y,c)=4^{-d(y,c)}\).
For any direct nonnegative mixture of kernels, or any positive
weight function changing by a factor at most four per trit,
choose a maximum at \(c\). Then \(W(y)/W(c)\ge K(y,c)\).
The minimum total mass in maximum-label units is at least
\[
 \min_c\sum_y H(y)K(y,c)=51723652348/4^{12}.
\]
It occurs at center 99185 for that single kernel. The maximum
first-draw improvement over uniform for one target is 4150.781
times. Two independent integer transforms gave the same minimum.

The bound changes for a denoiser sampling proportionally to
a ratio \(W=A/B\). Allow \(A,B\) to be arbitrary nonzero
nonnegative mixtures of kernels. This includes a learned
posterior or a positive-to-negative density ratio. By Cauchy,
with \(s=d(y,c)\),
\[
 \frac{\sum_y H(y)W(y)}{W(c)}
 \ge \sum_y H(y)4^{-s}\frac{B(c)}{B(y)}
 \ge \frac{(\sum_y\sqrt{H(y)}10^{-s})^2}
            {\sum_y25^{-s} B(y)/B(c)}.
\]
The last denominator is a convex combination of sums for
individual kernel centers. Per coordinate, equal letters in
the two centers give \(1+2/100\). Unequal letters give
\(1+5/25\). Thus the denominator is at most \((6/5)^{12}\).
Rounding each square root **down** at four decimal places,
the minimum scaled numerator before squaring occurs at 116703
and equals \(403937830441474499/(10^4\,10^{12})\).
This certifies a mass above 183.00127, or an initial improvement
below 69,928 times for any one target.

With \(h\) primes and a mass lower bound \(L\) on the initial
list, \(t\) failed tests remove at most \(t\) maximum weights
even after refitting. The conditional chance at the next draw
is at most \(h/(L-t)\). The chance by twelve tests is bounded
by \(1-\prod_{t=0}^{11}(1-h/(L-t))\).

| Sampling rule | One prime | Eight primes |
|---|---:|---:|
| Direct weights | 0.3893% | 3.0753% |
| Ratio of diffused weights | 6.5574% | 42.5140% |

These are upper bounds rounded upward, conditional on the
stated counts. Twelve trials are the [one-T4-year budget](proth_cm58wrapdiffuse.md)
allowing one independent verification. Different features,
lower noise, further exclusions or deterministic choices can
change these bounds.

## Verification

SHA-256 values in order cover the forward parity bytes,
backward parity bytes and 12-trit words by increasing survivor
index, then both ordered pick lists. Words and picks are
little-endian uint32. The independent population calculation
used a 729-entry inverse table and two matrix multiplies.

~~~text
4adf5371c3a5ec3c1d3996fd28cbb152285676784bf9bb4491e4a65219b2f6d6
408f24b9bb77cff2e9c3df1bce00c46582478f6c982457d44c4529824da6091a
d5a29795be143d07cd3f5cdb49952232dfa82ae795f3214c445ec7100d92e03e
476c72d2b072a7421bd5264ebfc71e2244f21e29640442c607521a365604d914
0182573db602fe91712f2282e7e7ae991fba254a427b28b38b5167b7b6b6eeff
~~~

The final replay used 8.20 internal CPU seconds for the prize
population including loading and 5.93 for the smaller-model
experiment. The two held-out feature batches took 0.0209 and
0.0182 seconds. Checks and pilots used additional CPU time.
All runs used low-priority single threads with zero GPU time.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapthird.py
~~~

