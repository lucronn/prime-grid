# Reusing a periodic row and the rank of an exact prefix

One shared timeline reproduced all **26,836,992** synthetic
prefix bits. With a 1,024 by 1,024 grid and twelve shifts, one
[projected coordinate](prime_norm_window_sampler_project.md)
took .000941 CPU seconds including .000429 setup. Rebuilding
the response at each shift took .003917 seconds. With constant
unit weights, the times were .001045 seconds including .000537
setup and .005047 seconds respectively. The shared operation
still visits each active period. A finite rank bound also rules
out replacing the timeline by a small exact linear table split
at the middle of the starting word.

## Test

The [replay](prime_norm_window_sampler_foldrank.py) uses a
synthetic event every \(d\) ticks for each odd \(d\) in the
specified interval. Use the low coordinate of the base-four
digit monomial at \((a,1+a,a)\) in the field with \(a^2=1+a\),
or give every index weight one. Build the digit tensor by
successive products. Form one packed timeline through the last
shift and accumulate the first twelve prefixes at shifts
\(i(1+i(2+i))\), starting at zero. A control uses repeated
field multiplication for each individual index and constructs
each shifted sequence separately. Timing includes preparation
of the digit weights and all event data. Rank verification is
separate.

| Side | Periods | Active for digit weights | Digit rank range | Unit rank range |
|---:|---|---:|---:|---:|
| 64 | 9 to 15 | 2 | 8–18 | 30–40 |
| 256 | 9 to 31 | 7 | 110–115 | 188–200 |
| 1,024 | 17 to 63 | 16 | 510–520 | 741–756 |

For each prefix the measured binary matrix rank agreed with
a second calculation. Let \(P\) be the polynomial lcm of
\(1+x^d\) over active periods and \(Q=\sum_d P/(1+x^d)\).
For shifts \(g_i\), the prediction was
\(\deg P-\deg\gcd(P,Q\sum_i x^{g_i})\).
Each odd period gives simple roots. At a root of \(P\), the
numerator selects the corresponding Fourier amplitude, up to
a common nonzero factor. Reversing the sign of all shifts gives
the same rank because the collection of amplitude zeros for
the original impulse trains is closed under inversion. All
72 rank checks passed.

## Full-size raw linear output

Fix the three nonconstant words of a [cubic](prime_norm_window_sampler_thin.md)
and let the constant coefficient be \(a\in[0,K)\) with
\(K=2^{219000000}=J^2\). For a nonempty prefix of \(t\le2^{26}\)
positions, let \(f(a)\) be the sum of the unmasked linear
responses before the zero comparison. Use a binary projection
bit or an [unweighted count](prime_norm_window_sampler_scalar.md)
over a prime field of characteristic at most \(2^{30}\).
For the fixed power-of-two count this argument applies to the
low bit. Each contributing integer index has odd period
\(d<z=2^h,\ h=31000000\). The wheel removes all even periods
and gives one residue per contributing address and period.

Extend these periodic functions to all integer starts. If \(T\)
is the unit shift, let \(V\) be the span of shifts of \(f\) and
\(D=\dim V\). The separate period spaces give
\(D\le\sum_{d<z}d<z^2<J\). The joint period is odd, so \(T^J\)
generates the same shifts as \(T\). Its first \(D\) iterates on
\(f\) form a basis by cyclicity. Restriction to the first \(J\)
coordinates is injective on \(V\) by the characteristic
recurrence of the invertible shift. Therefore the matrix
\(f(u+Jv)\), \(0\le u,v<J\), has rank exactly \(D\).
This argument also covers small periods divisible by the
field characteristic.

There are more than \(2^{h-26}\) primes in \((z/2,z]\)
even after excluding collisions between any two addresses.
Indeed the [prime count bound](prime_norm_window_sampler_join.md)
gives relative mass above \(2^{-26}+2^{55-h}\) in units of
\(z\). A nonzero difference of cubic coordinates has fewer
than \(219000081\) bits up to rounding, hence at most seven
distinct prime divisors in this range. Fewer than \(2^{55}\)
exceptions suffice across all pairs. Use the resulting common
set of \(M\) primes for all prefixes.

For one such prime \(p\) with nonzero coefficient, the period
component has exactly \(t\) occupied residues. A basis of its
translates must cover all \(p\) residues, so their dimension
is at least \(\lceil p/t\rceil\). A shift by the product of all
other periods followed by subtraction isolates the component
and costs at most one dimension, the constants. No other
period is a multiple of \(p\). The differences have zero
coordinate sum over a period. Their subspaces over different
primes are independent, since applying the same shift difference
to a relation would force the isolated component to be constant
and hence zero. Here \(p\) exceeds the characteristic.

Each active prime contributes at least \(2^{h-27}\) dimensions.
For unit weights this gives rank above **\(2^{61999947}\)**.
For one binary coordinate let \(b_p\) be its weight. Two distinct
monomials agree at a random field point with probability at most
\(\delta=3171300000/2^{64}\). Averaging the additional uniform
binary row gives
\(\mathbb E(-1)^{b_p+b_q}\le\delta\) for \(p\ne q\). The
mean square of the average of these signs is at most
\(1/M+\delta\). Except with probability at most
\(4(1/M+\delta)<6.88\cdot10^{-10}\), at least \(M/4\)
coefficients are nonzero. Thus the rank exceeds
**\(2^{61999945}\)** simultaneously for every prefix.

This bound concerns exact separation of the low and high
halves for the raw response over every start. Masking,
nonlinear decisions, approximation and computing only at a
particular start require their own cost analyses.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_foldrank.py
~~~
