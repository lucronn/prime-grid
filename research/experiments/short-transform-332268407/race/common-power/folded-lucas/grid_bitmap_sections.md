# One rational series for all 33 positions

An ordinary coefficient over the integers gives the entire 33 MiB
[strong-test bitmap](grid_companion_digit.md). The rational series
has only geometric denominators. At a field point the 805,306,368
terms collapse into 33 short calculations. The full point at two took
2.53 CPU seconds after setup. Recovering the requested coefficient
requires more information than these evaluations provide.
[Replay](grid_bitmap_sections.py)

## Common index

Use \(A=6j+5,\ n=Y/A+u,\ d=An=Y+uA\) for the 33 positions
\(u=1,\pm3,\ldots,\pm3^{16}\), and index \(i=33j+\mathrm{position}(u)\).
The base here is \(p=2^{255}-19\). No label is divisible by it. For
each position the replay checks that \([-Y/u]_p\) is outside the
allowed progression. Also \(\gcd(Y,n)=1\) since \(Y/A\) contains
every prime of \(Y\) and \(u\) is prime to \(Y\).

For every target \(p^t=\sigma\bmod n\) in the strong test, take the
same \(e\ge\max t\), put \(N=Yp^e\), and define
\[
 G(X)=\sum_{i,t,\sigma}2^i
        \frac{X^{Y(p^e+\sigma p^{e-t})}}{1-X^{d}}.
\]
The coefficient \([X^{2N}]G\) is the exact bitmap. A term contributes
when \(d\mid Yp^{e-t}(p^t-\sigma)\), equivalent to the target because
\(A\mid Y\) and \(n\) is prime to \(Yp\). The degree difference is
nonnegative. Each position passes at most one target. Retain the full
rectangular array for point evaluation, then intersect the decoded
bits with the saved masks. A neighbor pass still needs verification.

Choosing \(e\) larger gives the same coefficient at its corresponding
index. For the point arguments take \(L_0=\operatorname{lcm}(1,\ldots,16)
=720720,\ e=(L_0+1)Y\). All actual \(t\) are below \(Y\).

## A point shared across the full array

At \(x\in\mathbb F_p^\times\) put \(a=x^Y\). The monomial at each
negative target evaluates to 1 and at each positive target to \(a^2\)
because Frobenius fixes \(x\). Put \(s_u=v_2(u-1)\) for a neighbor.
The sum at a regular point is
\[
 G(x)=\sum_u 2^{\mathrm{position}(u)} c_u
  \sum_{j=0}^{2^{23}-1}\frac{(2^{33})^j}{1-a x^{5u}(x^{6u})^j},
 \qquad c_1=1,\quad c_u=s_u+a^2\quad (u\ne1).
\]
For the inner sum write \(q=x^{6u}, w=2^{33}\). Starting with
\(F_1(Z)=1/(1-Z)\), double via
\(F_{2b}(Z)=F_b(Z)+w^bF_b(q^bZ)\), keeping numerator and denominator
separately. At \(b=4096\) evaluate both polynomials at 2048 points
\(a x^{5u}q^{4096j}\) by multipoint evaluation and sum the quotients
with weights \(w^{4096j}\). Each family costs
\(O(\mathcal M(\sqrt{2^{23}})\log(2^{23}))\) field operations for
polynomial multiplication cost \(\mathcal M\).

The value at \(x=2\) modulo \(p\) was
45903914430954381858189827133104335022150350018708074536879329639210061930271.
The first 64 rows also agreed with a direct loop. At the scaled input
\(Y=2^{337}\operatorname{lcm}(5,11,\ldots,47)^2\), 768 direct
coefficient checks recovered the same six passes as modular tests.

## What the point data lose

Allow Taylor data through degree \(J-1\) at every point, even
substitution of matrices \(X\) of dimension \(h\le16\) over
\((\mathbb Z/p^r)[z]/z^J\). Use \(r=1330885\) from the bitmap.
For \(16J\le p^{Y-r+1}\), **all actual numerator data agree with
an all-zero-output control**. Denominators are identical, so this
includes separate polynomial evaluations at poles.

Indeed, reducing modulo \(p,z\), all eigenvalues of \(X\) belong to
fields of degrees at most 16. Hence \(X^{p^{L_0}}-X\) is nilpotent
of index at most \(h\). Its \(hJ\)-th power vanishes modulo \(p\).
Put \(b=Y-r+1\). Frobenius on commuting matrices gives
\(X^{p^{L_0+b}}=X^{p^b}\bmod p\). Each subsequent \(p\)-th power
gains one level of precision by the binomial theorem. Thus
\(X^{p^a}\bmod p^r\) depends only on \(a\bmod L_0\) once \(a\ge Y\).

Replacing each \(t\) by its representative in \(1,\ldots,L_0\)
preserves the observations and makes every target fail, because
\(p^{L_0}+1<2^{332192815}<n\). These controls change the exponents
while retaining the grid and coefficient index. Arithmetic using the
specific target rules can still distinguish them.

## Combining binary and prime-power samples

At scalar integer points modulo \(2^{276824064}\), multiply the
series by \(1-X\) first. The resulting denominators
\(1+X+\cdots+X^{d-1}\) are units at every point because \(d\) is odd.
Even with all coefficients through Taylor degree \(2^{30}-1\), the
contributions at **181,298,593 neighbor positions** are independent
of the target exponents for \(1\le t\le L_0Y\).

At an even point every numerator vanishes at this precision. At an
odd point any change of \(t\) with fixed sign changes the monomial
exponent by a multiple of \(2^{186964201+2}\) since \(p=1\bmod4\).
For the difference \(b\) of the exponents use
\(\nu_2\binom bj\ge\nu_2(b)-\nu_2(j)\) for positive \(j\), and
\(x^b=1\bmod 2^{\nu_2(b)}\) at odd \(x\). All changes therefore
vanish modulo \(2^{186964174}\) in the truncated ring. Weight \(2^i\)
makes them invisible for \(i\ge89859890\).

There are even pairs of control inputs with arbitrary differing
bitmaps on those neighbors and identical data in both rings. On
these positions give all negative targets exponent \(L_0\). For
the positive one choose \(L_0\) for a miss or \(L_0\varphi(n)\) for
a hit by Euler's theorem. Both are below \(L_0Y\), equal modulo
\(L_0\), and the bitmaps differ as prescribed. This construction
concerns point-based reconstruction with variable exponents. It
uses no factorization of the grid numbers. The replay also compared
84 literal prime-power expansions and 16 scaled binary expansions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_bitmap_sections.py
~~~
