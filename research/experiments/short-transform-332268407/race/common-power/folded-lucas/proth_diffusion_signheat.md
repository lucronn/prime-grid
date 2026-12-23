# Diffusion on quadratic residues

## Protocol fixed before checking held-out labels

Use the [classifier's sieve and exact Proth labels](proth_diffusion_model.md)
for \(N=1+(6t+5)2^m\). The same 32 training exponents are odd
from 63 to 125, with \(0\le t<8192\). Use a fresh 32 odd exponents
from 811 to 873 with \(2^{22}\le t<2^{22}+2048\) for evaluation.
Reserve odd exponents 901–963 and offset \(2^{23}\) for confirmation
if the primary result passes. Sieve all groups through 65,536.
Every candidate has \(N\equiv17\bmod24\) and \(6t+5<2^m\).
Consequently \(3^{(N-1)/2}\equiv-1\bmod N\) is both necessary
for a prime by quadratic reciprocity and sufficient by Proth's theorem.

Represent the candidate by 15 bits. Bit \(i\) is one if \(N\) is
a square modulo the \(i\)-th prime from 5 through 59, inclusive.
On sieved inputs no residue is zero. Count all training examples
by signature and do the same with just the primes. Independently
flip each bit with probability \(1/4\) using the
[integer kernel](proth_diffusion_discrete.md). Rank clean test
signatures \(x\) by the exact ratio
\[
  \frac{\sum_{i\ {\rm prime}}3^{15-d(x,x_i)}}
       {\sum_{i\ {\rm training}}3^{15-d(x,x_i)}} ,
\]
where \(d\) counts disagreeing bits. Use a seeded uniform permutation
for ties. Controls use the same kernel after shuffling training labels
inside each exponent or planting agreement between bits zero and one.

Take the first 32 candidates per evaluation exponent. Hash all three
sets of picks before reading evaluation outcomes. Compare the primary
prime count to uniform sampling without replacement from the same
sieved groups via a convolution of hypergeometric distributions.
Bootstrap 20,000 whole-exponent samples to measure sensitivity to
the groups. Advance only with at least 1.5× lift, lower 95% endpoint
above one and one-sided upper tail at most 0.01. The two controls are
diagnostics. Use NumPy seed 20261220 with separate streams for
shuffling, ties and resampling. Also measure the maximum possible
concentration using only these signatures on the actual archive.

## Measured outcome

The 39,739 training survivors contained 10,749 primes. The 65,536
evaluation candidates yielded 9,959 survivors with 328 primes.
The 1,024 top picks included 31 primes, giving 9.45% recall.
Independent FLINT checks agreed on every prime-model pick and on
the [regular spot checks](proth_diffusion_model.py).
The frozen SHA-256 of the selections was
`abcedf58285e537419e04cde465fd3e354faaf905514993211cfebc029901e24`.
Each group contributed the exponent followed by the prime, shuffled
and planted picks in rank order as unsigned little-endian 32-bit
integers. [Replay](proth_diffusion_signheat.py)

| Training label | Hits | Matched mean | Lift | 95% group bootstrap | Upper tail |
|---|---:|---:|---:|---:|---:|
| Primality | 31 | 33.762 | 0.918× | 0.566–1.297 | 0.722 |
| Shuffled primality | 29 | 33.762 | 0.859× | 0.668–1.053 | 0.834 |
| Planted agreement | 1,024 | 509.483 | 2.010× | 1.975–2.046 | Underflow |

For the perfect control the probability of uniform success is
the product of the per-group ratios of binomial coefficients.
It is positive and below the precision of the floating-point
convolution. The bootstrap intervals depend on the exponents being
representative groups. The prime result missed the advancement
criteria. The confirmation range stays reserved.

## Maximum concentration on the actual candidate list

Use the [updated mask](proth_diffusion_cm.md) with \(A=4,798,585\)
eligible labels. Here \(N=1+(2+3t)2^{332192807}\) and \(0\le t<2^{26}\),
including even multipliers. The signature counts \(n_x\) range from
99 to 197 over the 32,768 signatures. One smallest group has code
2102. A sampler assigning equal probability within each signature
can improve the chance of any single label, or any set of labels,
by at most \(A/99<48,471\) over a uniform first draw. This holds
even if the sampler knows the best group. The planted and prime tests
used randomized ties, so their clean ranking respects equal weights
in expectation before seeing tie draws.

For a proposal that gives each eligible label weight
\(3^{15-d(x,y)}\) for a chosen center \(y\), the normalizing sum
is \(\sum_x n_x3^{15-d(x,y)}\). The exact minimum over all centers
is 156,057,627,927 at 19210. A direct distance sum checks the
minimum's value there. Even a mixture of such proposals therefore
has gain at most
\[
 \frac{A\,3^{15}}{156057627927}<441.212.
\]
This second bound concerns sampling proportional to the weights.
Ranking ratios of two diffused distributions has the first bound.
Both results depend on using only these 15 signs for selection.
[An adaptive sampler over all 26 label bits](proth_diffusion_floor.md)

## Cost

One low-priority Apple M4 thread used 0.231 CPU seconds on training,
1.351 on the held-out gcd sieve, 0.056 on scoring including controls,
1.483 on evaluation and 1.827 on the archive. Total internal time was
4.947 CPU seconds, 5.66 seconds elapsed with startup, peak resident
memory 148,520,960 bytes. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_signheat.py
~~~
