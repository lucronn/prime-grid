# Direct coefficient checks and the two boundary layers

For each selected formula, evaluate the Laurent series at the
required heights by direct polynomial multiplication in
\(\mathbf F_2[z]\). The [replay](proth_diffusion_mixedcheck.py)
reuses the raw arithmetic constraints, prime witnesses and
square-normalization routines. It independently recomputes the
series coefficients, upper path polynomials, fifth-window
projection and low-weight cancellations.

## Direct series

At width \(W\), a raw entry of height \(h\) asks for degree \(Wh\).
Use the [theta-root identity](proth_diffusion_highdigits.md)
\(\Delta A_{j,a}^2=X_j\), where \(X_j\) sums odd positive
multiples of divisors congruent to \(\pm a\bmod 2^j\).
For \(d\) the smaller positive representative, strip \(z^d\) from
\(X_j\) and \(z\) from \(\Delta\), then halve the remaining
exponents. The quotient of the latter unit by the former gives
the unit of \(A_{j,a}^{-1}\), with pole \((d-1)/2\). This works
directly in the variable \(z\) and checks the substitution
\(T=\Delta(z)\) in the solver.

For each key \((q,k,\epsilon)\), sum over the selected \((a,h)\)
after multiplying the root product by \(z^{35+W(64-h)}\).
The maximum pole is 35. Reverse through degree \(64W+35\) and
take binary dot products with \(\Delta^D\) for every possible
nonnegative \(D\). All higher powers vanish at this precision.

At \(W=32\), use both signed carries for the ten zero steps and
solve the full 342-row system against the eight Lambert constant
terms. All entries above offset 2048 vanish. Grow upper strings
from the top down, then sum the positive submask shifts to recover
all fifth-window labels. At \(W=256\), read off all 112 separate
prefixes from the first formula. At \(W=64\), for the second
formula take the XOR at \(2v+i+D\) over all odd upper costs
\(v\) of a given \(u\). Pack these answers into parallel bits
and propagate the two signed carries through the remaining steps.
This checks every initial row before any rank reduction.

| Calculation | Separate prefixes | Costs grouped by weight |
|---|---:|---:|
| Raw terms | 224 | 230 |
| Odd fifth-window labels | 3,894 | 3,925 |
| Normalized labels | 788 | 766 |
| Labels lacking certificates | 0 | 0 |
| Empty terms | 18 | 19 |
| Code at zero, hexadecimal | 00 | fc |
| Vanishing row checks | 165,312 | 8,317,260 |

The grouped checks use 4,753 pairs with \(i>0\) and \(9\cdot98\)
with \(i=0\), each at 1,476 initial profiles.
[Separate formula](proth_diffusion_shiftfree.md) ·
[Grouped formula](proth_diffusion_mixed.md)

## Beyond the sufficient equations

The enlarged calculation checks all \(8,634,600\) entries for
\(u+i<100\), including the previous cases. The only possible
nonzero cases are

* \(u=98,\ i=1\)
* \(u=98,\ i=0,\ n=1\), at three initial rows, all with \(D=78\)
* \(u=99,\ i=0,\ n=1,2\).

Here \(G=F^2/2,\ i=\lfloor b/G\rfloor\), and when \(i=0\),
\(G/2^n\le b<G/2^{n-1}\). Suppose \(x<199F/2\).

At \(u=99\), \(y<F/2\), so the digit at \(F/2\) is zero.
It follows that \(b\le yF/4<F^2/8\), excluding both positions.

At \(u=98\), \(y<3F/2\), so the digit at \(F/2\) is 0 or 1.
Digit 2 is impossible because its local weight would be even
and bit one of twice that weight plus one would be zero. If the
digit is zero then \(b<3F^2/8\). If it is one, the remaining
weight is below \(F\). The digit \(d\) at \(F/4\) is at most 3,
and every subsequent place is at most \(F/8\). Consequently
\[
 b<F^2/4+dF^2/16+(F-dF/4)F/8\le15F^2/32 .
\]
Thus \(i=1\) is impossible. For \(n=1\), \(G'=F^2/4\) and
\(b-G'<7G'/8\). The [prefix estimate](proth_diffusion_recode.md)
gives \(D\le\lceil 17+64(7/8)\rceil=73\), excluding all
three formal rows. This proves the stronger cutoff
\(199F/2=199R/64\) after the fifth window is removed.

The low-priority single-thread M4 replay used 1.6334 internal CPU
seconds, 1.91 elapsed seconds and 48,955,392 bytes peak resident
memory. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_mixedcheck.py
~~~

