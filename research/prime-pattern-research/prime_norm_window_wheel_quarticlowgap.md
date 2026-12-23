# A 32-bit gap for every native two-field quartic square

At \(n=3\cdot2^{19}\), allowing both twist signs inside a field
gives two split primes per multiplier with

\[
 p=2^{64}-\delta,\qquad \delta=1+k2^{19}\le3,744,464,897<2^{32}.
\]

The [search and replay](prime_norm_window_wheel_quarticlowgap.py)
covered all 159 active multipliers using 98 distinct primes. The
minimum pair product exceeds \(.99999999972763\cdot2^{128}\).
The negative channels use real input and output multipliers.
For odd \(k\), fold one sign change at odd output positions into
their inverse weights. This extends the
[Good–Thomas transform](prime_norm_window_wheel_quarticnegpack.md)
to primes with \(n\mid p+1\) and \(2n\nmid p+1\).

## Exact ceilings

For order \(D=w2^b\), descend through primes \(p\) with \(D\mid p+1\),
starting at the largest possible multiple of \(D\) below \(2^{64}\).
Equivalently \(k\equiv2^{64-b}\bmod w\) in \(\delta=1+k2^b\).
Use FLINT's deterministic primality test. For
\(F_v(Z)=Z^4+Z^3+vZ^2+1\), the identity
\(Z^{p-1}=1\bmod F_v\) is equivalent to four distinct prime-field
roots since \(Z^{p-1}-1\) splits with simple roots. Recover and
evaluate all four. Multiplying the roots by \(t\) supplies the row
with cubic coefficient \(t=\pm1\).

Keep the largest two eligible primes independently for every \(v\).
The maximum second gap is necessary and sufficient for coverage,
as the limiting row has just one eligible prime at a smaller gap.
Here the two coverage columns count multipliers with both primes
below the indicated strict gap bounds. Each witness lists the
first and second eligible offsets for its row.

| Order \(D\) | \(<2^{32}\) | \(<2^{33}\) | Limiting \(v\) | Offsets \(k_1,k_2\) | Least maximum gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(3\cdot2^{20}\) | 131 | 159 | 89 | 2,014 and 7,168 | 7,516,192,769 |
| \(27\cdot2^{20}\) | 2 | 28 | 61 | 32,764 and 97,537 | 102,274,957,313 |
| \(27\cdot2^{19}\) | 21 | 63 | 199 | 35,531 and 50,084 | 26,258,440,193 |
| \(3\cdot2^{19}\) | 159 | 159 | 167 | 143 and 7,142 | 3,744,464,897 |

The narrowest choice uses separate primes for the 108-unit replay.
Every [previously certified primary pair](prime_norm_window_wheel_quarticnegfields.md)
at order \(3\cdot2^{20}\) lies in the mixed search at order
\(3\cdot2^{19}\). Its two primes can only increase when ordered by
size. The six-bit coefficient range therefore preserves every raw
position and TF17 survivor. For the two joint rows in the table
\(27\mid D\) supports the 108-unit replay as well.

### How much does uniformity cost?

An auxiliary scan used \(C=Z^{(p-1)/2}\bmod F_v\). A constant
\(C=\pm1\) gives equal characters on all four roots. Multiplication
by the cubic sign \(t\) swaps the character if \(t=-1\).
Requiring one prescribed character on all roots of both fields
counts 318 signed rows. Choosing either common character per pair
or choosing a separate uniform character per field counts 159
multipliers since the choices are symmetric in \(t\). The
mixed-root scan above only requires \(C^2=1\). The auxiliary
scan tested 84,664 and 87,347 polynomial powers, respectively.

| Order | Required character | \(<2^{32}\) | \(<2^{33}\) | Least maximum gap |
| --- | --- | ---: | ---: | ---: |
| \(3\cdot2^{20}\) | Prescribed | 16/318 | 62/318 | 63,217,598,465 |
| \(3\cdot2^{20}\) | Either common | 16/159 | 61/159 | 38,328,598,529 |
| \(3\cdot2^{20}\) | Uniform per field | 26/159 | 82/159 | 36,205,232,129 |
| \(27\cdot2^{20}\) | Prescribed | 0/318 | 1/318 | 746,164,584,449 |
| \(27\cdot2^{20}\) | Either common | 0/159 | 1/159 | 289,414,316,033 |
| \(27\cdot2^{20}\) | Uniform per field | 0/159 | 2/159 | 229,308,891,137 |

## Scalar packing with a norm-minus-one twist

Set \(n=6R,\ R=2^{18},\ m=3R\). All selected primes satisfy
\(p=-1\bmod n\), so \(2\) is a square, \(-1\) is a nonsquare,
and \(\gcd(n,(p-1)/2)=1\). For \(y=x2^{-a}\), let \(s\) be its
quadratic character. Take

\[
 b=(s y)^{n^{-1}\bmod((p-1)/2)}\in\mathbb F_p,\qquad b^n=s y .
\]

The real input weight contains \(b^j\). Squaring modulo \(X^n-s\)
contributes the correct scalar \(s b^n=y\) at each wrap. Positive
channels use the existing cyclic path. On a negative channel set
\(X^m=-\mathrm i\), packing \(A_j-\mathrm i A_{j+m}\) in one
Gaussian slot. In Good–Thomas coordinates take \(X=ZY\),
\(Z^3=1,\ Y^R=\mathrm i\), so \(X^{3R}=-\mathrm i\).
Index \(j=d+uR\) maps to \((j\bmod3,d)\) with factor
\(\mathrm i^u\). Coprimality gives a bijection and the two real
halves recover from the real and negated imaginary components.

The norm-one group contains a primitive \(n\)-th root \(\zeta\).
Take \(\eta^2=\zeta\) by the
[quadratic-extension square root](prime_norm_window_wheel_narrowfold.py).
Such a root exists since \(2n\mid p^2-1\). Conjugating the choice
if necessary gives \(\eta^m=\mathrm i\). Write \(J=(p+1)/n\).
Then \(\eta\) has order \(2n\) and

\[
 \eta^{p+1}=(-1)^J,\qquad
 \rho=\eta^3,\qquad \rho^R=\mathrm i,\qquad
 \rho^{-d}=(-1)^{Jd}\overline{\rho^d}.
\]

For the primary \(J=(2^{45}-k)/3\), so \(J\) has the parity of
\(k\). Odd \(J\) precludes a primitive \(4R\)-th root in the
norm-one group. The same root exists in the extension with norm
\(-1\). The ordinary binary root \(\rho^4\), the ternary root
\(\eta^{4R}\) and the split factor \(\rho^{R/2}\) retain norm one.
Only the inverse diagonal phases \(\rho^{(1+4q)d}\) require the
additional sign \((-1)^{Jd}\) on conjugation. Both split branches
have the same sign. Because \(R/2\) and \(m\) are even, that sign is
\((-1)^{Jj}\) on both real output halves. Multiply the existing
inverse scalar by it. A precomputed scalar table can incorporate
this sign directly.

## Checks

At both rectangular endpoints every root of both fields and
both cubic signs passed \(h^n=y\), using \(h=b\) or \(h=b\eta\).
For the negative choice, \(\bar h\zeta=(-1)^J h\). Among the
5,088 checks, 1,448 were negative with odd \(J\), 1,096 negative
with even \(J\) and 2,544 cyclic. The replay independently verified
the generator orientation, order and norm on every selected prime.

At \(n=24,48,96\), four dense inputs per quotient parity and length
used the existing Good–Thomas implementation. The corrected outputs
agreed with direct scalar convolution modulo \(X^n-y\) on all
1,344 coefficients. Omitting the correction failed all 12 odd
quotient cases and passed all 12 even cases.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticlowgap.py
~~~

The four mixed catalogs, endpoint tests and toy squares took
.56 CPU and .67 wall seconds on one M4 thread, peak RSS
35,569,664 bytes. The auxiliary scans and an independent direct
root enumeration took 1.96 CPU and 2.36 wall seconds. GPU and
cloud use were zero. The effect of the smaller gap on a complete
square still requires a device measurement.
