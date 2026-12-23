# Diffusion on cycles for the quadratic prime search

Exact walk counts produced trial divisors that ruled out **21**
of the [12,824,928 remaining inputs](proth_cm58wrapcolumn.md).
A comparison with almost identical prime sizes removed 17.
The first 524 eligible trial primes above the old cutoff removed
212. The three sets of newly excluded labels were disjoint.
The resulting count is **12,824,678 unresolved**, with 54,284,186
proven composite. [Reproduction and mask](proth_cm58wrapwalk.py)

## Using a walk to generate trial divisors

Use the target exponent \(U=166096403\), \(M=2U+1\),
\(s_i=3073+6i\), \(n_i=1+58(2^U s_i)^2\), \(0\le i<B=2^{26}\).
Start at position zero on a cycle of width \(w\). Each step
stays put or moves one site right with equal probability.
The unnormalized integer path counts obey
\[
 R_{t+1}(j)=R_t(j)+R_t(j-1),\qquad
 R_t(j)=\sum_{k\equiv j\bmod w}\binom tk .
\]
At \(3\le w\le16,\ 2w\le t\le32\), take all adjacent pairs
\((R_t(j),R_t(j+1))\). Divide both entries by their GCD to get
\((a,b)\). Factor \(a^2+58b^2\). For any prime divisor \(p>B\)
the ratio \(a/b\) is a square root of \(-58\) modulo \(p\).
Thus every trial prime admits two roots, which are available
directly from the two counts. The indices satisfy
\[
             i\equiv \left(\pm\frac{a}{58b\,2^U}-3073\right)
                           6^{-1}\pmod p .
\]
Each root hits at most one index because \(p>B\).
The walk produced 1,217 distinct ordered pairs after cancellation,
and 524 distinct trial primes. Independent calculation summed the
binomials, computed the roots by FLINT and Tonelli–Shanks, and
tested the actual number modulo each reported divisor.

| Source of 524 trial primes | Raw incidences | Expected under uniform roots | Fresh composites |
|---|---:|---:|---:|
| Walk counts | 89 | 92.580 | 21 |
| Nearby eligible primes | 91 | 92.580 | 17 |
| Smallest eligible primes | 1,048 | 1,047.847 | 212 |

For each walk prime the size control used the next unused prime
with \((-58/p)=1\) outside the walk set. The largest displacement
was 412. The ordinary sieve used the first eligible primes above
\(B\), ending at 67,128,431. Walk primes ranged from 68,219,819
to 7,229,170,541,433,010,129. Smaller primes put more roots in
the index range. With a randomly placed pair of opposite nonzero
roots for \(s_i\), the expected raw incidence count for one prime
is \(2(B-[(-3073/6\bmod p)<B])/(p-1)\). This model describes
raw counts before any previous exclusions.

Median CPU seconds over nine runs generating the primes and
mapping their roots were 0.008693 for the walk and 0.002183
for the direct sieve. A second run measured 0.017094 and
0.004786 respectively. Both timings omit loading the existing
mask, checking the answers and counting fresh exclusions.
The walk gave fewer exclusions at greater cost in this experiment.

| Index | Prime factor | \(t,w,j\) | Reduced adjacent counts |
|---:|---:|---|---|
| 2,419,884 | 225,014,137 | 32, 16, 2 | 237619, 175090 |
| 7,130,536 | 87,674,651 | 21, 9, 7 | 799, 1225 |
| 10,071,142 | 136,005,167 | 24, 9, 4 | 417841, 333964 |

A separate calculation used standard Python binomial coefficients,
trial division through the integer square root of each divisor,
and direct modular exponentiation. The three residues of \(2^M\)
were 171194262, 50397788 and 34659705. All three residues of
the corresponding \(n_i\) were zero.

## Can a compressed walk replace the common binomial?

The [shared product](proth_cm58wrapshared.md) starts with
\(\binom K{K/2}\) before normalization. Every prime in
\((K/2,K]\) divides this coefficient, and every later binomial
has a smaller upper argument. Put \(h=K/2,\ d=h\bmod w\).
Replace the central coefficient by the cyclic count \(R_K(d)\),
computed exactly by squaring \(1+X\) modulo \(X^w-1\).
The probability is this count divided by \(2^K\).

For \(h<p<K\) prime, put \(v=K-p\). Modulo \(p\),
\((1+X)^K=(1+X^p)(1+X)^v\).
The first contribution to the selected cell has \(k\equiv d\)
and the second has \(k\equiv d-p\). Reflection \(k\mapsto v-k\)
takes the second class to the first since \(K-d\equiv d\bmod w\).
Consequently
\[
                R_K(d)\equiv 2\sum_{k\equiv d\bmod w}\binom vk
                         \pmod p .
\]
If \(v<d\), divisibility is guaranteed. If \(d\le v<d+w\), the
sum contains exactly one term, a unit since \(v<p\). Divisibility
then always fails. The replay checked this identity for every
prime in each interval using independent ordinary binomials.

| Steps \(K\) | Sites \(w\) | Correct relative bits | Guaranteed hits | Actual hits | All required primes |
|---:|---:|---:|---:|---:|---:|
| 1,024 | 129 | 46 | 18 | 18 | 75 |
| 1,024 | 257 | 193 | 36 | 36 | 75 |
| 4,096 | 257 | 45 | 31 | 31 | 255 |
| 4,096 | 513 | 186 | 62 | 62 | 255 |
| 16,384 | 513 | 45 | 49 | 50 | 872 |
| 16,384 | 1,025 | 184 | 105 | 105 | 872 |

Here relative bits are the floor of minus the base-two logarithm
of the relative error. In the last row, an error smaller than
\(2^{-184}\) still lost 767 required primes. The [Gaussian test](proth_cm58wrapheatprecision.md)
also lost divisibility.

Even modest relative accuracy in this positive cyclic construction
needs a large width. The two nearest extra coefficients imply
\[
 \frac{R_K(d)-\binom Kh}{\binom Kh}
 \ \ge\ 2\prod_{\ell=1}^w\left(1-\frac{2\ell-1}{h+\ell}\right)
 \ \ge\ 2\left(1-\frac{w^2}{h+1}\right)
 \quad(1\le w\le h).
\]
A relative error below one therefore requires \(w>\sqrt K/2\).
For \(K=2^{166096435}\), even one bit per site takes more than
\(2^{83048216}\) bits. The bound concerns this explicit cyclic
approximation. A method for directly evaluating the required
odd residues remains open.

## Reuse and costs

From the prior mask, clear the union of the three fresh sets.
The SHA-256 digests below cover, in order, the walk, size control
and direct sieve witness lists, followed by the final mask.
The lists use ascending decimal index, one space, decimal
divisor and a newline per entry. The mask uses one byte per
raw index, with one for an unresolved label.

~~~text
c6f587bf1037ad679332010ee84a7af7eac61b7df39412c215bfe3a3fbc72f54
ddb2c75d9707359aa43ba8a4c7e23d8566560392978f946d5c805b238e140d96
b051e5f868185183815510fd5f022b2d67e7779520c71cf088faea55ea19f116
2c9f998ab0d2f857f56514a7411bc1a7a1f85ea4b68f749df2365293d945f29f
~~~

Using the [earlier model](proth_cm58wrapcolumn.md) with mean
1.78825, the new count gives 4,970,999 tests for a 50% chance.
At 2,300,000 T4 seconds per full test plus one verification
and 1,000 setup seconds the estimate is 362,548 T4-years
in this family. Both the yield and timing are assumptions.

The run rebuilding the prior mask used 22.259 internal CPU
seconds, 30.78 seconds elapsed and 411,123,712 peak resident
bytes. It used one low-priority CPU thread. The short replay
after correcting the uniform-root expectation used 0.469 CPU
seconds. No GPU or Colab time was used. Omit the last flag for
the short replay, or call the module's mask function to regenerate
the updated list.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapwalk.py --mask
~~~
