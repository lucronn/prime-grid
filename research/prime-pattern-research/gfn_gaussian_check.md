# Which odd moduli can distinguish the two Gaussian signs?

## Protocol after the norm pilot · December 21, 2026

The [Gaussian family](gfn_gaussian_norm.md) showed no sign
separation at seven. For norm units test whether that is exactly
a collapse of the quotient by scalar units. Predict a tie fraction
\(\gcd(m,\ell-\chi_4(\ell))/(\ell-\chi_4(\ell))\)
on all Gaussian units at odd prime \(\ell\), where
\(\chi_4\) is the nontrivial character modulo four. Require
the exact formula for m=8,16,32 and every odd prime through
97. Include the nonunit split case as a negative control.
Identify all forced ties at \(m=2^{22}\), and any such
coordinates that also force a physical divisor. Require
a proof before rejecting a ranker or candidate.

Independently rebuild the 4,096 signed ranks, recompute
the first strike over all split and inert positions through
36 bits by ordinary two-coordinate arithmetic and require the
prior full trace. Check the Euler certificate on a fresh panel
a=25 through 32 with 0<b<a, excluding common three, both
signs and m=16, using the least sufficient h in the strict
norm inequality. Require agreement with FLINT on every
label. This is an arithmetic validation of the family.
It gives no additional physical survival draws.

## Exact tie law

The sign difference is \(N_+-N_-=4FT\). For odd prime
\(\ell\), equality modulo \(\ell\) is equivalent to
\(\gamma^m\) being scalar. When the norm is a unit,
pass to the multiplicative group modulo scalar units.
For an inert prime this is
\(\mathbb F_{\ell^2}^*/\mathbb F_\ell^*\), cyclic of order
\(\ell+1\). For a split prime, the ratio of the two
nonzero components identifies the quotient with
\(\mathbb F_\ell^*\), cyclic of order \(\ell-1\).
Exactly \(\gcd(m,\ell-\chi_4(\ell))\) classes have m-th
power one. All cosets have equal size, proving the
proposed fraction. A nonzero split nonunit has exactly
one nonzero component after powering and cannot be
scalar. The zero element is always a tie.

At the physical exponent the forced norm-unit moduli
are precisely the primes with \(\ell-\chi_4(\ell)\)
dividing \(2^{22}\). Enumerating the two neighbors of
each power of two gives **3, 5, 7, 17, 31, 127, 257,
8191, 65537, 131071, 524287**. For inert primes a
scalar r gives \(r^2+1\ne0\). At a forced split prime
each projection of \(\pi^m\) is either zero or one.
Neither equals a square root of minus one, and on
units both labels are two modulo the prime. Thus these
forced moduli give no sieve hits. The tie argument
concerns choosing a sign at fixed input. It leaves
open other rankings across different inputs.

## Independent checks

The [checker](gfn_gaussian_check.py) obtained 25,448 ties
in 194,280 norm-unit cases across 72 panels, with the
predicted fraction on every panel. All 3,024 nonzero
split nonunits distinguished signs. A binomial expansion
of the two Gaussian coordinates gave 406 fresh Euler
checks, five prime. All agreed with FLINT. Together
with the [two test ranges and signed-ray controls](gfn_gaussian_norm.md#low-exponent-checks-and-rejection-of-the-ranking)
that gives 942 label checks and 36 prime outcomes.
The ray controls include equivalent representations.

The independent prefix-rank inversion and C++ direct
two-coordinate recurrence used all 982 possible prime
positions through 36 bits, stopping at the first strike
per signed label. This calculation uses neither projected
split roots nor the inert norm prefilter. The earlier
counts 3,505 and 3,151 at 32 and 36 bits and all 4,096
first strikes matched. The little-endian rank and
first-prime SHA-256 was

~~~text
90345f0ff8402d986a6f9f2d64877947e46e3f7f36bde23020db482651e6c066
~~~

These are the same physical ranks as the original sample.
Deep survival and target prime density remain unknown.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_check.py
~~~

The M4 replay including compilation used 4.21 CPU /
6.22 wall seconds, peak RSS 97,337,344 bytes.
