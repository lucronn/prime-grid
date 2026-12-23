# Reading circle coordinates on the screened quartic grid

Checking 29 directions identified **1,864 new composites**. Two
subset joins and direct substitution agreed. The same 29 samples
prove a large linear rank for the complete sequence of circle counts
over the pool before those eliminations. The proof does not bound
the cost of computing just the total.

[Replay](grid_inspector_cube_directions.py) ·
[Circle sweep and normalization](grid_inspector_cube_circle.md) ·
[Earlier cutoff](grid_inspector_prune.md)

## One coordinate per trial prime

Use \(P=2^{82589933}-1,\ Q=P^2,\ t_A=8(B/P)V_A,\ Y=Qt_A^2\) and
\(N=1+Y^2\) from the [grid](grid_inspector_union.md). A normalized
point satisfies \(x^2+y^2=N,\ x=1\bmod8,\ 4\mid y,\ y>0\).

For each prime \(p=1\bmod8\) in \(2277377<p\le2279113\), take
\(p=a^2+b^2\) with a positive odd and b positive divisible by four.
Put \(c=a^2-b^2,\ d=2ab\). Then
\[
 c^2+d^2=p^2,\qquad c=1\bmod8,\qquad 8\mid d .
\]
Exactly one normalized point has \(x=c/p\bmod Q\) if \(p\mid N\).
Otherwise there is none. The point \((1,Y)\) never has this residue.
The markers are distinct since the reduced fractions \(c/p\)
have distinct prime denominators, and their cross differences
have magnitudes less than Q.

Indeed \(y=\sigma d/p\bmod Q\) for one sign \(\sigma\), since d
is a unit at P. Set \(u=cx+\sigma dy,\ v=cy-\sigma dx\). Then
\(u=p\bmod Q,\ v=0\bmod Q,\ u^2+v^2=p^2N\). Thus \(u=p\bmod Q^2\)
since \(u+p\) is a unit. The bound \(t_A^2<2^{1038594}\) gives
\(|u|<p(Y+1)<Q^2-p\), forcing \(u=p,\ v=\epsilon pY\).
Inverting gives
\[
 x=(c-\sigma\epsilon dY)/p,\qquad
 y=(\sigma d+\epsilon cY)/p .
\]
Positivity fixes \(\epsilon=\operatorname{sign}(c)\).
The first numerator vanishes modulo p for some sign exactly when
\(Y^2=-1\bmod p\), since \(c/d\) is a square root of minus one.
The sign is unique, the second numerator then vanishes too, and the
two quotients have the required residues modulo eight and four.
This proves both directions.

For example, \(p=2277481\) gives \(a=1509,\ b=20,\ c=2276681,\ d=60360\)
and 64 hits. A separate small check used \(P=8191\) and all 16
multiples of eight through 128 for t. Directly scanning x in each
marker class agreed on all 160 cases, with 10 hits.

## Updated trial screen

The first implementation uses four eighth roots with 13 low
address bits. The second groups fourth powers using 14 low bits.
Both produce identical lists at every prime. Direct substitution
of the archived factors and the selected variables checked every
hit on the previous pool, including integrality of the rotation.
The 29 hit lists on this pool were disjoint.

| Trial cutoff | Eliminated | Remaining | Modeled tests for 50% |
|---:|---:|---:|---:|
| 2,277,377 | 98,363,630 | 35,854,098 | 6,125,688 |
| 2,279,113 | 98,365,494 | 35,852,234 | 6,125,360 |

The packed bitmap from `verified_mask()` has SHA-256

~~~text
f73a723fc6cec7f56c93299d473929bea33018acf02847d2e451dfc9b3d44768
~~~

The [independent rough-number model](grid_inspector_prune.md#time-at-the-new-cutoff)
now crosses 50% at 6,125,359.86576 tests. The change saves 328
whole tests, or 0.00535%. The one-year allowance is 5.1484 seconds
per test. Separate tests extrapolated at the Mersenne step rate
take **431,655 T4-years**. Using the same 16 GiB limit and
320 GB/s for dense pooled writes alone gives **over 7,095.3
T4-years**. These are estimates for different implementations.

## Rank for every nonzero affine weight

Fix the **35,854,098** survivors through 2,277,377. Given a binary
affine weight \(\lambda(A)=v_0+\sum_{i=0}^{26}v_{i+1}A_i\),
form the binary sequence on \(z\bmod Q\)
\[
 f_\lambda(z)=\sum_A\lambda(A)\,\#\{(x,y)\ne(1,Y_A)
                  \text{ normalized at A}:\ x=z\bmod Q\}\pmod2 .
\]
The total plus the known trivial contribution gives weighted parity
of \(\tau(N_A)/2\). Odd parity by itself can admit composites.

At marker \(c/p\), the row for this evaluation is the XOR of
the vectors \((A_0,\ldots,A_{26},1)\) over the pre-update hits
at p, ordering the coefficients accordingly. The actual 29 by 28
binary matrix has rank **28**. Thus every nonzero weight produces
a nonzero sequence. Removing the 1,864 hits makes all these samples
zero, so this argument specifically uses the pre-update pool.

For \(L=2277377\), every prime divisor q exceeds L and is one modulo
eight. Since \(q^{1/28}>3/2\), successive terms
\((e+1)q^{-e/28}\) decrease for \(e\ge1\). The maximum over all
nonnegative e is \(\max(1,2q^{-1/28})\). With \(X=2^{28}\) and
\(A(t)\) the number of eligible primes in \((L,t]\), this gives
\[
 \log_2\tau(N)\le \frac{332436920}{28}
             +\int_L^X\frac{A(t)}{28t\log 2}\,dt .
\]
There are 5,760 residues per period of 120,120 that are one modulo
eight and coprime to \(3\cdot5\cdot7\cdot11\cdot13\).
Using \(A(t)\le5760(t/120120+1)\) gives an upper bound of
12,531,764.971 bits, strictly below 12,531,765.

Each label contributes at most \(\tau(N)/2\) positions. There
are fewer than \(2^{26}\) labels. Hence the support size S of
any weighted sequence is less than \(2^{12531764+26}\). For a
nonzero weight, choose r cyclic shifts forming a basis of the span
of all shifts. Their supports cover every position, since a missing
position would vanish in every shift. Consequently
\[
 rS\ge Q>2^{165179865},\qquad r>2^{152648075}.
\]
This applies to a cyclic linear realization of the full sequence
and, since Q is odd, its Fourier support in characteristic two.
The single zero-frequency value remains a separate problem.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_cube_directions.py
~~~
