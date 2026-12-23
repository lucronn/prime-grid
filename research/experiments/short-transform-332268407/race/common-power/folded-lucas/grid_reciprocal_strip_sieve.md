# Faster filtering and a limit on predictions from grid spacing

The [two rectangles](grid_twin_rectangles.md) use the same shifts at every position. A large-scale version puts all the small-divisor exclusions on one interval. On two single-thread replays the new filter ran **6.68–7.28 times as fast** as the previous filter on identical inputs, measured in CPU seconds. Both returned exactly the same 50,000 decisions. The fixed experiment specifies 5,500,000 distinct candidates with over 100 million digits. Their primality is unknown.

## A shared interval

Use the [primorial progression](grid_reciprocal_flat.md) with certified product q, \(W=\prod_{p\le y}p\) at the first prime y with \(qW\ge 2^{332192810}\), and \(M=2^{28}\). Given q, choose R uniformly modulo W and u uniformly among units modulo W, independently. For each offset \(0\le t<M\) define
\[
 c_t=(-q^{-1}+u(t-R))\bmod W,\qquad n_{t,d}=1+q(c_t+Wd),\qquad 1\le d\le5000.
\]
At each \(p\mid W\), the label equals \(qu(t-R)\) modulo p. One forbidden class \(t=R\bmod p\) applies to all 5,000 columns. Remove one parity and number the remaining offsets \(t=e+2k\). Of \(R\bmod p\) and \((R\bmod p)+p\), exactly one has parity e for each odd p. Divide its integer value by two, rounding down, then strike every p-th bit from that index. This needs 16 MiB of working bits, plus the input and program buffers. Repeated strikes clear the same bit. For small p the implementation processes one cache block at a time. [Native sieve](grid_reciprocal_strip_sieve.cpp) · [Reference filter](grid_reciprocal_star_sieve.cpp)

Draw up to 50,000 offsets independently with replacement and use the first 1,100 survivors. On a fresh experiment the probability bound for a prime with a successful witness among the first 958 accepted rows is above 50.01464%. For one or two prime positions with witnesses in 1,100 rows the bound is above 50.010526%. These are pre-sampling bounds for the existence of suitable positions. Evaluating the proposed locator and proving a prime are additional computations. [Sampling assumptions and proof](grid_reciprocal_strip_bounds.md)

## Full-width comparison

The fixed run used the saved q, \(y=153437741\), and 8,626,651 primes. Each prime has an independently specified R residue and a nonzero u residue, using separate NumPy generators seeded from 293,179,543 and 308,044,073. A third generator seeded by their difference supplies the 50,000 proposals. These are reproducible pseudorandom inputs. The Chinese remainder theorem specifies the large labels without writing them individually. All selected t values were distinct. Equality of two labels would require equality of t modulo W and then equality of d. Here \(M<W\).

| Measurement | Interval filter | Previous rule-by-rule filter |
|---|---:|---:|
| Work counted | 362,112,817 bit strikes | 13,483,901,259 residue tests |
| CPU seconds, run 1 | 0.511843 | 3.727976 |
| CPU seconds, run 2 | 0.572718 | 3.826696 |
| Wall seconds including data transfer, run 1 | 0.617 | 3.833 |
| Wall seconds including data transfer, run 2 | 0.681 | 3.958 |
| CPU seconds, audit replay | 1.544483 | 6.814713 |
| Wall seconds including data transfer, audit replay | 2.233 | 7.124 |

The audit replay reproduced the full mask digest and all 50,000 decisions. This run saved 5.27 CPU seconds, a factor of 4.41 for screening. Input generation took 0.942 wall seconds and assigning the forms took 1.726 wall seconds in the replay.

The comparison includes the complete interval calculation in the first implementation. The reference checks just the proposals. Both columns exclude compilation, input generation (0.48–0.51 seconds), level selection and every large primality test. The interval filter requires offsets in this short range. The old filter also accepts arbitrary 64-bit offsets.

The full interval had **7,995,951** admissible offsets. Of 50,000 sampled positions, **1,472** passed. Proposals 31,768 and 36,784 supplied accepted rows 958 and 1,100. Packed from least significant bit to most significant, the mask SHA-256 was 70f3a1fd93ff67029faa7b9f0ac6c0eecf7277b75e15ea039caca8a40ce9f6ae. The replay also checked 22 boundary cases, 16,384 small gcd decisions, and direct remainder tests at all primes for three selected offsets. [Benchmark replay](grid_reciprocal_strip_sieve.py)

The small residues give the quadratic character of every column in a row from \(qu(t-R)\bmod p\). All 1,100 rows received a [square-series assignment](grid_reciprocal_flat_theta.md), including 548 at \(p=7\) and 268 at \(p=11\). Reconstructing q and assigning the forms took 0.88–0.94 wall seconds. Computing the required square-series coefficients still costs more than direct primality checks in the reduced experiment.

## Why the pattern alone cannot favor a particular row

Fix q, the whole table R and any information computed solely from those inputs and the sampled offsets. For an admissible t, the multiplier \(t-R\) is a unit modulo W. The map
\[
 u\longmapsto -q^{-1}+u(t-R)\pmod W
\]
is a **bijection** from the possible unit steps onto the admissible row starts. Consequently, for any fixed column d, each surviving t has exactly the same chance of being prime over the random u. This holds even for a t chosen after examining all the stripes, gaps, overlap counts and rejected positions. It concerns the marginal probability at one address. Several choices can be correlated.

In a reduced check use \(q=29\cdot31,\ W=2310,\ R=14864530\bmod W\). Every one of the 480 surviving offsets visits each of the 480 legal starts once as u varies. The counts of prime hits at columns 1, 2, 3 and 4 are respectively 160, 159, 152 and 155 for **every** surviving offset. [Symmetry and numerical checks](grid_reciprocal_strip_check.py)

For the fresh-step distribution, the [single-column upper bound](grid_reciprocal_flat.md#one-independently-translated-row) on good q is
\[
 p_*=\frac{C_+(1+2^{-45})(1+2^{-492})}{(332192810-1)\log 2}
 <1.458138\cdot10^{-7}.
\]
Suppose a selector has q, R, the complete mask, its own randomness, and only a binary prime or composite answer after each choice. Fix its random coins and follow the sequence it would select if every answer were composite. A first success within K calls must occur at one of those K addresses. The union bound gives \(Kp_*+2^{-38}\) including the probability of an exceptional q. With the unrounded bound even **3,429,032** choices fall below 50%. This count is specific to decisions using only that information and testing individual labels.

One can additionally disclose every u residue at primes through 947, which reveals all the form assignments. Let J be their product and \(K=W/J\). For any one admissible address, the remaining units still select uniformly among \(\varphi(K)\) legal starts with the fixed residue modulo J. Prime labels are contained in one reduced progression modulo qJ in an interval of length qW. The Brun–Titchmarsh bound divided by \(\varphi(K)\) is
\[
 \frac{2qW}{\varphi(qJ)\log(W/J)\,\varphi(K)}
 =\frac{2(q/\varphi(q))(W/\varphi(W))}{\log K}<4.37875\cdot10^{-7}.
\]
Here J has 1,311 bits and \(\log_2 W>221243946\). Even for a fixed valid q and these extra inputs, a selector with only binary feedback needs more than 1,141,878 individual tests for a 50% chance under random undisclosed u. Algorithms using the rest of u, the full candidate arithmetic, or a collective reading have different information.

## Replay

Run from this folder with assertions enabled. Both scripts use the same Python environment as the visualizer scan.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_strip_sieve.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_strip_check.py
~~~
