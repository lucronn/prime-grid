# Testing the two-block carry on 58,148 additional Mersenne exclusions

A complete sweep for \(q=16p+1\) in the [previous list](principal_mersenne_words.md) reduced the 7,630,497 remaining Mersenne candidates to **7,572,349**. Every new exclusion has a verified prime divisor. All 56 examples used in the [Gaussian projection bound](principal_carry_projection.md) were still present before this sweep.

I also computed the first carry for the [two-block partition test](principal_factorial_partitions.md) on each of the 58,148 new composites. All produced a carry within 18 positions above the units digit. This calculation used the factors from the ordinary sweep. It gave zero further exclusions. [Replay](principal_mersenne_eight.py) · [Shared sieve and list reconstruction](principal_mersenne_words.py)

## Full sweep

For a prime exponent \(335544235\le p\le500000000\), a prime divisor of \(n=2^p-1\) has the form \(q=2bp+1\), since two has order p modulo q. For \(b=8\), any prime pair in this range must have \(p\equiv1\bmod6\), since \(16p+1\) must avoid multiples of three. The previous screen covered all \(b<8\). Hence the new complete bound is \(q<18p+1\).

Sieve both progressions through \(\lfloor\sqrt{16\cdot500000000+1}\rfloor\). In the modular power test, use the smaller of x and \(q-x\) before each square so all products are at most \(4000000000^2<2^{64}\). A separate FLINT calculation checked every prime pair. FLINT primality checks and the trace recurrence for \(2^p+2^{-p}\) verified all hits.

| Measurement | Count |
| --- | ---: |
| Prime pairs | 483,407 |
| Pairs with \(2^p=1\bmod q\) | 60,589 |
| Already set aside | 2,441 |
| Newly excluded | 58,148 |

The complete block replay reproduced the digests of both earlier exponent lists. Separate scalar powers and intersection with the earlier word tests and report records gave the identical fresh set. For the smaller b, a composite \(2bp+1\) cannot divide n since each of its prime factors would be at least \(2p+1\).

The surviving exponents sum to 3,161,659,071,355,945. SHA-256 on sorted unsigned 32-bit little-endian exponents gives the following.

| Set | SHA-256 |
| --- | --- |
| New exclusions | 3d7cb288394ef3b1317f30cecabe05dd5510872655cba97502f1feb1a209a509 |
| Remaining exponents | 486c492dabbc6518ddd2cad41c9c14b933511f6a429d050b1ef446c6a5b1454a |

## Measuring the actual carry

The two-block partition number is \(E_2(n)=\binom{2n}n/2\). For odd q, Kummer's theorem counts its valuation by carries in \(n+n\) in base q. With a known q, the first carry out of position i is detected by
\[
 2\big((2^p-1)\bmod q^{i+1}\big)\ \ge\ q^{i+1}.
\]
Number positions from zero. Every candidate here has zero units digit at its supplied divisor. For a separate check FLINT powered modulo the final prime power and extracted each digit by division. All earlier digits were below \(q/2\) and the triggering digit was above it.

| First position | Inputs |
| --- | ---: |
| 1 | 29,284 |
| 2 | 14,425 |
| 3 | 7,176 |
| 4 | 3,577 |
| 5 | 1,843 |
| 6 | 929 |
| 7 through 12 | 896 |
| 13 through 18 | 18 |

The last carry was at \(p=344272801,\ q=5508364817\), using only \(q^{19}\) for the final projection. This is evidence about composites with a known factor of a particular size. The two-block test alone misses the smaller composite \(2^{29}-1\), as shown by the partition controls.

On the first low-priority run, reconstruction and both sieves with cross-checks took 5.98 CPU seconds. The new vectorized sweep itself used 0.34 seconds and its FLINT and trace checks used 0.61 seconds. The extra carry work took 0.73 seconds. Peak resident memory was 220 MB.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_eight.py
~~~
