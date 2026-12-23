# Selecting one surviving position with 26 residue tests

For a full \(N=2^{26}\) panel, **26 adaptive bits** suffice to
retain the [smooth survival bound](prime_norm_window_sampler_smooth.md)
at its two-, three- and four-draw crossings. Each bit asks whether
the number of marks on the left of the current split is nonzero
modulo a small integer. With parity alone the same number of bits
works at higher cutoffs.

Use the unwrapped line and zero prior exclusions from that bound.
A mark indicates a label with no prime divisor through \(2^\ell\).
All primes in the population are marked. The probability floors
assume Dirichlet GRH for the progression counts and timely computation
of the aggregate replies. The proof of a selected prime is unconditional.

## Descent and the exact miss probability

Independently shuffle all positions of each fresh draw. Start at
the entire panel. For a fixed modulus \(q\), take the left half
if its number of marks is nonzero modulo \(q\), otherwise take the
right half. Continue to one leaf and pay for its proof, including
on an empty panel. Repeated labels have separate positions.

Once a nonzero count modulo \(q\) has been reached, the chosen
child always has nonzero count modulo \(q\). The leaf is then
marked. Therefore the only possible miss takes every right turn
and ends at an unmarked position. Its left siblings form disjoint
sets of sizes \(1,2,4,\ldots,N/2\). Given \(M\) marks, the chance
of a miss is

\[
 F_q(M)=\binom NM^{-1}[x^M]\prod_{j=0}^{25}
 \left(\sum_{\substack{0\le a\le 2^j\\q\mid a}}\binom{2^j}a x^a\right).
\]

This is one at \(M=0\), and zero whenever \(q\nmid M\).
Condition on the set of marked shuffled positions. Every named mark
is equally likely to occupy the selected position on a hit, so its
selection probability at \(M>0\) is \((1-F_q(M))/M\).

## Retaining the uniform-choice floor

Let \(S\) be the lower smooth harmonic bound through triples, and use
the [wheel enclosure](prime_norm_window_sampler_log.py)
\(V_-=.04049846092781,\ V_+=.04049846092782\).
Define

\[
 u=\frac{(N-1)(1+2^{-20})(1+2^{-122})}{V_-S},
 \qquad \rho=\frac{1}{V_+\,332192840\log 2}-2^{-180}.
\]

Conditional on any specified slot being prime, the expected number
of other marks is at most \(u\). Put \(k=1+\lfloor u\rfloor\).
To attain the earlier integer-occupancy lower line it suffices that

\[
 \frac{1-F_q(M)}M\ge\frac{2k+1-M}{k(k+1)}
 \quad\Longleftrightarrow\quad
 k(k+1)F_q(M)\le (M-k)(M-k-1).
\]

Only \(1\le M\le2k\) needs checking because the right side of the
first inequality is nonpositive thereafter. Compute the displayed
product through this degree using integers. Average the affine
lower bound conditional on each prime slot and sum the disjoint
events of selecting those positions. The single-draw floor is
\(p=N\rho(2k-u)/(k(k+1))\), with no independence assumption on marks.

| Draws | Cutoff exponent | \(k\) | Smallest passing \(q\) | First failing \(M\) for each smaller \(q\) from 2 | Net floor |
|---:|---:|---:|---:|---|---:|
| 4 | 30,613,116 | 44 | 6 | 38, 42, 44, 45 | .500000000257 |
| 3 | 40,818,244 | 34 | 4 | 30, 33 | .500000000194 |
| 2 | 73,641,981 | 24 | 7 | 20, 24, 24, 25, 24 | .500000000973 |

The modulus minimum concerns this specific lower line. One
nonzero test reads one decision bit. An evaluator returning the
whole residue instead would use three, two or three bits per
call respectively.

## Pure parity

The [balanced parity descent](prime_near_parity_budget.md) gives
a particularly simple product. At \(q=2\) the factors telescope to
\(((1+x)^N-(1-x)^N)/(2Nx)\). Thus for even \(M\),
\(F_2(M)=(N-M)/(N(M+1))\). Each named mark has selection probability
at least \(1/(M+1)\) for even \(M\) and exactly \(1/M\) for odd \(M\).
Put \(k=2\lfloor(1+u)/2\rfloor\). The chord of \(1/(M+1)\)
through the even counts \(k,k+2\) is a lower bound outside that
interval by convexity. At the intervening odd count it is
\((k+2)/((k+1)(k+3))<1/(k+1)\). This gives the floor
\(p=N\rho(2k+2-u)/((k+1)(k+3))\). The chord changes continuously
at even counts and the floor increases as \(u\) decreases.

| Draws | Parity cutoff exponent | Net floor one exponent lower | Net floor at crossing |
|---:|---:|---:|---:|
| 4 | 31,347,225 | .499999998438 | .500000010136 |
| 3 | 42,284,239 | .499999997960 | .500000005542 |
| 2 | 85,290,244 | .499999999677 | .500000000736 |

## Shuffle, cost and checks

For Fisher–Yates with \(j\) positions left, accept a fresh 32-bit
word below \(j\lfloor 2^{32}/j\rfloor\) and reduce modulo \(j\).
The conditional rejection probability is at most \(1/64\).
Cap the stream at \(W=N+2^{21}\) words. Coupling to the unlimited
shuffle, overflow requires at least \(2^{21}\) rejections. The
expectation of two to the rejection count grows by a factor at
most \(65/64\) per word, so overflow costs at most
\((65/64)^W2^{-2^{21}}<2^{-500000}\). Charge \(2^{-128}\)
per draw. The permutation can occupy a 256 MiB array of 32-bit
indices. Each left query addresses a contiguous slice of that
array and hence a generally scattered set of original slots.

The tables round the net floor
\(1-(1-p)^d-.002102-2^{-60}-d\,2^{-128}\) to 12 decimal places, including the
earlier .0001 arithmetic allowance. The [proof calendar](prime_norm_window_sampler_bulk.md)
charges all positions, inputs, setup, primary proofs, one replay
and 75 reserve days. The remaining seconds must cover shuffling,
mask access and evaluation of the requested aggregates. The input
includes \(2\cdot219000000+32W\) bits per draw.

| Draws | Total calls | Packed input bytes | Whole seconds left | Average seconds per call left |
|---:|---:|---:|---:|---:|
| 4 | 104 | 1,326,296,256 | 2,870,880 | 27,604 |
| 3 | 78 | 994,722,192 | 7,303,258 | 93,631 |
| 2 | 52 | 663,148,128 | 11,735,635 | 225,685 |

The [replay](prime_norm_window_sampler_residue.py) matched 238
miss coefficients against 460,684 exhaustive subset cases, including
empty panels. It checked equal selection counts in 62,552 injections
of named marks. The physical check uses degree at most 88 and 180-bit
interval arithmetic. Two low-priority offline M4 runs, including the
change to capped rejection sampling, used 1.89 CPU seconds, 2.01
summed wall seconds and 71,270,400 bytes peak RSS. A separate
scalar check used .43 CPU and .46 wall seconds. No target-scale
aggregate evaluator was timed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_residue.py
~~~
