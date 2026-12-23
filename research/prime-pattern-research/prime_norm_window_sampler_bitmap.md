# A 4 KiB exact zero test on a full-width panel

Use the [15-bit selector](prime_norm_window_sampler_walk.md).
Its mark means **no positive hit** through the cutoff.
The [three-product logarithm](prime_norm_window_sampler_log.md)
first forms signed coefficients and then tests the sum for zero.
For this particular Boolean question the unweighted support
already suffices. Every hitting index above one includes a prime
at or below the cutoff, and each hitting prime is itself an index.
The bitmap therefore works at any multiplicity. It needs no tail
bound for repeated or numerous events.

## One pass

Number all \(2^{15}-1\) positions from one. Start the XOR at
zero since each bit occurs \(2^{14}\) times in this set. Keep
a zeroed bitmap with position zero reserved. For an incoming
position, XOR it into the running answer only on its first
occurrence, then set its bit. At every prefix the answer is
the XOR of all positions still clear. A zero answer can include
several clear positions whose labels cancel. The sampling rule
accounts for collisions by crediting only singleton primes.

The [native control](prime_norm_window_sampler_bitmap.c)
accepts a positive 16-bit address per event and rejects values
outside the panel. The [state bound](prime_norm_window_sampler_suffix.md)
shows why a single 15-bit running value would require a guarantee
of distinct addresses. The [planted distribution](prime_norm_window_sampler_planted.md)
also tests additive summaries of raw counts under the available
probability bounds.

## Measured checks

Run on one low-priority M4 thread. Each panel has 32,767
positions with the [miniature progression](prime_norm_window_sampler_panels.py)
at the stated depth. Generate addresses by the existing
[clipped progression expansion](prime_norm_window_sampler_word.py)
on all indices from 2 to the cutoff. This timing includes empty
progressions, the full support vector and the address list.
Independently sieve the panel using only the primes identified
by the ordinary totient sieve. Rebuild the signed coefficients,
separate the quadratic partial sum and its complement modulo
3,600, add both nonnegative residues per hit and count the
wraps on final reduction.

| Depth | Cutoff | Hits | Clear slots | XOR | Naive XOR of all arrivals | Wraps |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 4,096 | 65,185 | 7,782 | 24,082 | 27,264 | 2,152 |
| 9 | 16,384 | 78,150 | 6,661 | 28,054 | 3,738 | 4,166 |
| 10 | 65,536 | 91,122 | 5,827 | 19,429 | 16,361 | 6,800 |

The bitmap, prime-only sieve and signed zero tests matched all
98,301 positions. Reversing and doubling each stream preserved
the bitmap and XOR. XORing every arrival gave the wrong answer
on all three lines. The proof and replay on all three nonzero
outputs agreed with FLINT primality. These panels check arithmetic
at high occupancy. Their prime yield has no role in the physical
projection.

| Cutoff | Explicit preparation ms | Native bitmap ms | Signed replay including split ms |
|---:|---:|---:|---:|
| 4,096 | 2.2882 | .0853 | 2.6564 |
| 16,384 | 5.2222 | .0823 | 10.7125 |
| 65,536 | 19.6079 | .1113 | 48.3880 |

The signed replay includes a second product to expose the
intermediate residues. It reuses the generated progressions.
The bitmap timing includes clearing its state. The explicit
generator and signed replay run in Python, the bitmap runs in C.

Synthetic streams had \(2^{20}\) preloaded addresses, with five
passes per distribution. At 1, 32,766 and 32,767 distinct addresses,
median throughputs on the final replay were 2,110, 1,810 and 1,854
million updates per second. The slowest pass across both runs
processed 689 million updates per second. This checks only the
consumer side of the [service calculation](prime_norm_window_sampler_service.md).
The explicit generator scales with the numerical cutoff. Even one
bit per tested prime would already exhaust the year by exponent 73.
The [staged budget](prime_norm_window_sampler_stages.md) prices
a producer that can skip eliminated positions.

Two offline runs including compilation, checks and the change to
expose intermediate carries used 1.42 CPU seconds, 1.52 summed
wall seconds and 85,213,184 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_bitmap.py
~~~
