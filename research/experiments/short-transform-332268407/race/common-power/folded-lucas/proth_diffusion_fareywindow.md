# One lattice for a polynomial family of windows

For the [quadratic labels](proth_diffusion_fareyjumprows.md) put
\[
 F(s)=1+As^2,\quad A=29\cdot2^{332\,192\,807},\qquad
 s=3073+6i,\quad 0\le i<2^{26}.
\]
Let the interval center \(C(s)\) be an integer polynomial of degree
\(d\). We seek some \(|e|\le X\) with
\(g=\gcd(F(s),C(s)+e)\ge\sqrt{F(s)}\). A proper gcd supplies
a factor. The [one-label method](proth_diffusion_fareyjump.md)
used a separate lattice for each position. Here one lattice
produces a necessary equation for **every** position.

An [independent elimination](proth_diffusion_fareywindowcurve.md)
used this construction to reject an entire affine-center example
on the original 67,108,864 positions at exponent 2,431.
At the full exponent, [a second representation](proth_diffusion_fareywindowradix.md)
reduces specified structured centers to small determinants.
[Construction and minor checks](proth_diffusion_fareywindow.py)

## Rows and two missing pivots

Use degree limits \(D>d,\ D\ge2,\ K\ge1\). Index the
\(m=(D+1)(K+1)\) columns by \(s^i z^j\) in blocks of increasing
\(j\), then increasing \(i\). Include the following rows.

* \(s^i F(s)\) for \(0\le i\le D-2\).
* For each \(1\le j\le K\), use \(s^i z^{j-1}(C(s)+z)\) for
  \(0\le i\le D-d\), followed by \(s^i z^j F(s)\) for
  \(D-d-1\le i\le D-2\). The latter range is empty for \(d=0\).

Every row evaluates to a multiple of \(g\) at \((s,e)\).
Delete the first two columns \(1,s\). The last nonzero entry
of each row is now a distinct diagonal pivot, in order.
The \(r=m-2\) rows are independent and this minor has absolute
value \(A^{D-1+dK}\).

To control the remaining minors let \(t^2=-1/A\). For each
column write \(t^i(-C(t))^j=u_{ij}+v_{ij}t\). The two vectors
of rational coefficients span the right kernel, since both
defining relations vanish and the first two rows of this
kernel matrix give the identity. The minor omitting any two
columns has absolute value equal to the pivot minor times the
absolute two-by-two determinant of the corresponding kernel
rows. This follows by solving for the final \(r\) columns in
terms of the two free coordinates and expanding in the omitted
pair. With \(B=\max(1,\sum |C_i|)\), each coefficient has
absolute value at most \(B^K\). The coefficient sum norm
is submultiplicative since \(1/A\le1\).

## Width and what it buys

Scale each column by \(S^i X^j\) for \(|s|\le S\). By the
sum-of-squares formula for the Gram determinant, the row
lattice has covolume bounded by
\[
    V=2m A^{D-1+dK}B^{2K}\,S^{mD/2}X^{mK/2}.
\]
This uses at most \(\binom m2\) maximal minors and the product
of all column weights as an upper bound for any subset.
For a conventional LLL reduction with Lovász parameter \(3/4\)
and half-size reduction, the first vector has one-norm at most
\[
          \sqrt m\,2^{(r-1)/4}V^{1/r}.
\]
If this is below the smallest \(\sqrt{F(s)}\) in the pool,
the vector yields a nonzero integer polynomial \(H(s,z)\) that
must vanish exactly at every large endpoint. The replay checks
actual one-norms and divisibility after reduction independently
of the numerical reduction settings.

Take \(K=2,\ S=2^{29},\ B\le2^{332\,192\,812}\), and use
\(\sqrt{F(s)}>2^{166\,096\,417}\). The following are sufficient
exponents \(x\) for \(X=2^x\), rounding intermediate costs up.
An empty cell means the displayed bound gave no positive \(x\).

| \(D\) | Rank | Affine center | Quadratic | Degree five |
|---:|---:|---:|---:|---:|
| 10 | 31 | 5,033,079 | | |
| 16 | 49 | 22,797,309 | 9,770,140 | |
| 32 | 97 | 38,587,573 | 31,876,607 | 11,743,709 |
| 64 | 193 | 46,846,735 | 43,439,629 | 33,218,312 |
| 128 | 385 | 51,071,626 | 49,354,867 | 44,204,591 |

These are existence bounds. A polynomial can specialize to zero
identically at exceptional labels or impose a common curve
with many integer points. The [branch analysis](proth_diffusion_fareywindowcurve.md)
handles these cases separately. General LLL with full-width
coefficients still needs a feasible implementation. At rank
97 even one dense array of 97 by 99 entries allowing a full
332,192,812 bits each would take about 399 GB, before extra
precision, growth or scratch space. The representation has
substantial structure and sparsity initially.

## Controls

Across 42 small lattices of different bidegrees, all 4,711
maximal minors matched the direct determinant calculation,
including the scaling factors. At exponent 511 a rank-37
pilot gave 28 independent rows certified at \(|s|\le32,\ X=256\).
The other replay checked the consequences on full label ranges
at smaller exponents. Final low-priority M4 time for the minor
and pilot checks was 0.508896 internal CPU seconds, 0.90 elapsed,
44,498,944 peak resident bytes. Earlier exploratory runs were
additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareywindow.py
~~~
