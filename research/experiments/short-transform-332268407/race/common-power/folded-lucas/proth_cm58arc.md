# Can a compressed part of the heat sum guide a prime search?

## Protocol fixed before evaluating either block

For \(S=2^u(3073+6i),\ n=1+58S^2,\ T=\sqrt{3n}\), an
[imaginary quadratic heat sum](proth_cm58squareheat.md) has
target value \(2\bmod 4\) at a prime. Approximate it by retaining
the terms \(j=t m^2,2t m^2\) for every \(t\mid P\) and every
positive \(m\), where \(P\) is the product of the first \(k\)
primes starting with five. Use the predicted contribution
\[
       \frac{2\pi T}{27}\prod_{p\mid P}\Big(1+\frac{(-3n/p)}p\Big).
\]
Rank by circular distance to two modulo four, closest first.
Use the same rank as for a wrapped Gaussian denoiser centered
on the prime residue with uniform background. There is no fit.
The experiment asks whether the discarded terms behave like
small noise on new inputs.

Use 4,096 consecutive indices per exponent starting at the
given offset. Share the complete sieve through \(2^{24}\)
across the methods. Use 12 picks per exponent. This matches
the trial bound of the [current pool](proth_cm58support.md).
The prize-specific additional witnesses concern a different
exponent and are excluded from this protocol.

| Block | Exponents \(u\) | First index | \(k\) |
|---|---:|---:|---:|
| Test | 89–104 | 18,832,951 | 14 |
| Replication | 162–177 | 49,032,883 | 25 |
| Reserve | 327–342 | 63,328,079 | 50 |

Use the common factor \(T_0=2^u(3073+6i)\sqrt{174}\) in
place of \(T\). Round \(2^{192}(2\pi\sqrt{174}/27)2^u/P\)
to the nearest integer once per exponent, then use integer
arithmetic and break ties by increasing index. Verify the
orders against ball arithmetic with the exact \(T\). Hash both
rankings before computing either set of prime labels.

Compare with the exact stratified random null, a random
permutation, and that same permutation sieved through
\(2^{25}\). Use one shuffled-label control within each exponent
and a positive control comparing the score to the full sum
when it is cheap enough to evaluate directly. Use NumPy PCG64
streams spawned from 2026121791. Check the base-three Proth
labels on picks independently using FLINT. Report 20,000
whole-exponent bootstrap samples. Require lift at least 1.5,
a one-sided random upper tail at most 0.01, a bootstrap 95%
lower endpoint above one and yield above the deeper sieve
expectation on each block before opening the reserve.
[Replay](proth_cm58arc.py)

## Results

**56 primes in 384 picks** compares with 54.105 expected
under the stratified null, a ratio of 1.035. A random order
picked 52. The same order with the deeper sieve picked 54.
Neither block cleared the advancement criteria. The reserve
stayed closed.

| Quantity | Test | Replication |
|---|---:|---:|
| Bits | 238–268 | 387–417 |
| Eligible | 13,654 | 13,550 |
| Primes | 2,312 | 1,524 |
| Top twelve per exponent | 30 / 192 | 26 / 192 |
| Recall | 1.298% | 1.706% |
| Random expectation, central 95% range | 32.505 [23, 43] | 21.600 [13, 30] |
| Lift, exponent bootstrap 95% interval | 0.923 [0.635, 1.221] | 1.204 [0.824, 1.609] |
| Exact stratified random upper tail | 0.7151 | 0.1831 |
| Random order | 31 | 21 |
| Deeper sieve survivors | 13,122 | 12,996 |
| Deeper sieve hits, expectation | 32, 33.822 | 22, 22.522 |
| Shuffled labels | 39 | 15 |

The score uses Gaussian diffusion on a circle. Given a prime
endpoint of two modulo four and wrapped Gaussian error, the
density of the observed partial sum decreases with circular
distance from two. This follows from the Jacobi triple product
for the heat kernel. Each angle-dependent factor has the form
\(1+2a\cos(\pi d/2)+a^2\) with \(0<a<1\). Thus all positive
noise variances give this same order against a uniform background.
That noise model was a hypothesis. The [missing-band experiment](proth_cm58band.md)
shows why it can fail in a multiplicative comparison model.

The prime-only error bound on the retained part was below
\(2^{-74}\) and \(2^{-82}\), respectively. Replacing \(T\) by
\(T_0\) changes it by less than \(3\cdot2^k/T_0\) since
\(T-T_0=3/(T+T_0)\). Fixed-point rounding costs at most
\(sP2^k/2^{193}\), below \(2^{-24}\) for \(k=25\) using
\(\prod (1+1/p)\le\prod_{j=2}^{103}(1+1/j)=52\)
in place of \(2^k\). The independent exact-\(T\)
ball evaluation verified strictly increasing distances for
**every** adjacent pair in both ranked blocks. Minimum gaps
were \(3.14\cdot10^{-7}\) and \(2.52\cdot10^{-7}\) or greater.
The [direct check](proth_cm58squareheat.md) recovered all
23 primes in 42 smaller examples when the entire heat sum
was included.

## Costs and reproducibility

One nice-19 M4 thread used 12.119 internal CPU seconds,
18.16 elapsed and 231,079,936 peak resident bytes. Building
the primorials used 1.456 CPU seconds. The product-tree sieves
used 2.937 and 3.691. Calculating and sorting scores used
0.0386 and 0.0553. Independent high-precision comparisons
used 0.336 and 0.480. The preliminary tests were additional.
GPU and Colab use was zero.

At the actual exponent, the product numerators for 4,096 raw
indices with 25 primes took 0.00758 CPU seconds. That timing
omits the common high-precision constant. Computing it would
require about 166 million significant bits by this method.
Only the two reduced blocks were ranked. The failed enrichment
test gives no basis to charge a speedup to this score.

SHA-256 of the protocol through the replay link with one
final newline, the code and the two frozen rankings follow.
For each exponent hash the eligible, heat, random and deeper
orders in sequence, each prefixed by the exponent and length,
all as little-endian unsigned 32-bit integers.

~~~text
9c8eb9d1bda0ff79706e5cddf689e91e628fdc1c3838a0d6238f3e9a7baa5a7c
59d3ec8adf609a97f225e1938bb1587bf9a9f60f2be542c63b802b8fababef7b
a4323baa28603562cc3c2637b05ea89fb453eeb780a25554f8f685a902aa53cf
bb193351113a7216921310dc7b375c9a2c058a7ca012374862beadc1b7e0eed7
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58arc.py
~~~
