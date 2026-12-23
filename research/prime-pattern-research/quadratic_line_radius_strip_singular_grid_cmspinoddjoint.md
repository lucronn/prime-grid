# The strike at seven and seventeen under a common prime step

## Protocol · 2026-12-19

Test whether the single-strike annihilators of the
[block transfer](quadratic_line_radius_strip_singular_grid_cmspinoddskip.md)
control both strikes simultaneously. Work on the full
projective product and use the **same** neighbor in
both components. Start at the smallest good inert step
three, compare with independent transitions on the two
sets, and test a second step if it can change the price
or check a new exact assertion. Use a tensor permutation
calculation and a direct sparse iteration as a control.

Compute the first binary dependence of the complete
joint indicator. Check commutation with the other small
good operators on its orbit. Test the candidate
\(a=4095\cdot256\) and find an exact obstruction for
all \(1\le a\le1150000\) if possible. For an annihilating
polynomial factor \(g\), take the least exponent from
a root of the quadratic \(t+t^{-1}=z\) over the
corresponding finite field, or exclude short orders by
a direct recurrence. Compare to the product of the
individual periods. This is a test of the universal
mask identity, before summing the arithmetic shell.
Use low-priority small local runs, no production powers.

## Exact periods for the probe at three

Take the tensor \(f=f_7\otimes f_{17}\) of the two survival
indicators in the [projective spaces](quadratic_line_radius_strip_singular_grid_cmspinoddcommute.md).
The two signs are removed independently. The first step
is \(\sum_i L_{7,i}\otimes L_{17,i}\). Using the product
of the separate sums changes 588 of 3,808 output entries
at \(p=3\).

Compute the first relation \(P(D_3)f=0\) by eliminating
columns over \(\mathbb F_2\), carrying their polynomial
labels along with the elimination. Its degree is **396**.
Of its 17 distinct irreducible factors the largest have
degrees 24 and 18, each simple. Bit \(j\) records the
coefficient of \(z^j\). The factors are respectively
hexadecimal 1cfd0b9 and 7e481. The origin has multiplicity
14, and one has multiplicity 26.

For a nonzero root of a factor \(g\) of degree \(d\),
find the least odd order \(r\) of \(t\) satisfying
\(z=t+t^{-1}\). It divides \(2^d-1\) or \(2^d+1\).
Test the possibilities with \(U_j\bmod g\), using
\(zU_j=t^j+t^{-j}\). Remove each unnecessary prime
factor. For multiplicity \(e\) in \(P\), the condition
that \(g^e\) divide \(G_a=F_a+F_{a-1}\) is
\[
                r\mid a,\qquad 2^{v_2(a)+1}\ge e.
\]
For \(F_a+1\) a **single** member \(n\) of
\(\{a,a+1\}\) must have \(r\mid n,\ 2^{v_2(n)}\ge e\).
These follow from the [two factorizations](quadratic_line_radius_strip_singular_grid_cmspinoddskip.md)
and the nonzero derivative of \(t+t^{-1}\) away from
one. At \(z=0\) take \(r=1\) and replace the respective
bounds by \(2^{v_2(a)}\ge e,\ 2^{v_2(n)}\ge2e\).

The struck condition therefore gives a single least common
multiple. For the unstruck identity assign each required
prime-power product to one of the two consecutive integers.
Take least common multiples \(u,v\) on the two sides,
discard pairs with a common prime and solve
\(a=0\bmod u,\ a=-1\bmod v\). Keep the least positive
solution over both orientations, including an empty side.
Requiring both operations forces every nontrivial odd
order onto \(a\). The zero-root constraint here also
forces \(a\) even.

| \(p=3\) mask | Least \(a\) for \(G_a=0\) | Least for both | Least for \(F_a=1\) |
|---|---:|---:|---:|
| Seven | 12 | 24 | 23 |
| Seventeen | 720 | 1,440 | 575 |
| Both synchronized | 34,625,755,841,040 | 69,251,511,682,080 | 69,251,511,682,079 |

The separate polynomials are 28 and 38d6000 in the
same packing convention. The first two rows give
\(\operatorname{lcm}(12,720)=720\) when checked separately.
In the synchronized computation even the degree-24 factor
alone requires an order of 16,777,215. The degree-18 order
is 37,449.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddjoint.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddjoint.py)
checked the bit permutations against a direct sparse loop
on five orbit vectors, and commutation with 11 and 13
on three vectors each. It evaluated the polynomials again
at all three minima and at half the first. At \(2^{20}\),
1,048,320 and 1,150,000 the counts of unstruck differences
and additional-strike ones were respectively
\((1880,1774),(1728,1908),(1914,1882)\).
Including the initial run and the separate period check
using the single-modulus relation routine, cost **.52 M4
CPU seconds**, .66 summed wall, 33,030,144 bytes peak RSS.

These calculations apply to the small prime three.
The [row probe](quadratic_line_radius_strip_singular_grid_cmspinoddprobe.md)
uses the two simple factors to test the actual supplied
prime before drawing a conclusion for that case.
