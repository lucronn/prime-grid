# Can one Fourier sample recover prime-count parity?

Both exact sums below recognized three primes and six composites on
reduced [grid labels](grid_parallel_pelldiskmiddenserectangle.md).
I tried replacing the sum by a doubling recurrence with two registers.
Reading the predicted prime bit gave **three false positives** among
the six composites. The [replay](grid_parallel_pelldiskmiddenserectfold.py)
also checked a limit on decoding arbitrary symmetric inputs. No new
prize-size label was classified.

## An exact fold

In the binary ring \(\mathbf F_2[X]/(X^n-1)\), put
\[
 T_n(X)=\sum_{x^2=1\bmod n} X^x,\qquad m=(n-1)/2.
\]
Opposite roots give one pair each. Their number is
\(2^{\omega(n)-1}\), odd exactly at prime grid positions because the
[grid excludes proper prime powers](grid_parallel_pelldiskmiddenserectmoment.md).
Let \(b_n\) be this parity and \(U_n\) the units modulo n. Then
\[
 \sum_{j=1}^{m} T_n(X^j)=b_n\sum_{j=1}^{n-1}X^j,\qquad
 \sum_{j\in U_n/\{\pm1\}} T_n(X^j)=b_n\sum_{j\in U_n}X^j.
\]
Indeed, multiplying either set of j representatives by any one
root gives another full set of representatives. The opposite root
supplies their negatives. Either coefficient at one therefore
gives \(b_n\). Evaluating either sum at a primitive n-th root in
characteristic two also gives \(b_n\), since at a prime both
right-hand sums run over all nonzero exponents. XOR across any
mask gives the parity of its prime count.

## Trying to fold all pairs at once

For \(u=Y+Y^{-1}\) define the polynomials \(E_j(u)\) by
\(uE_j(u)=Y^j+Y^{-j}\) as a Laurent polynomial identity.
They start at \(E_0=0,\ E_1=1\), and satisfy
\[
 E_{2r}=uE_r^2,\qquad E_{2r+1}=E_r^2+E_{r+1}^2,\qquad
 F_m(u)=1+E_m+E_{m+1}=\sum_{j=1}^m(Y^j+Y^{-j}).
\]
The final equality follows by multiplying by u and cancelling
adjacent terms. Doubling the index needs only the current pair of
E values. For any single root pair \(Y=X^x\), this computes its
contribution to the first exact sum.

Replacing u by the full \(T_n(X)\) would let one fold all pairs at
once. Odd exponents introduce mixed terms, so this shortcut fails.
For example, at 3,073 the full sum is zero. The replacement has
1,388 nonzero coefficients including the one at exponent one.
An independent linear recurrence with \(D_0=0,\ D_1=u,\)
\(D_{j+1}=uD_j+D_{j-1}\) confirmed this example by summing the D values.

| Label | FLINT prime bit | Nonzero coefficients of \(F_m(T_n)\) | Coefficient at one |
|---:|---:|---:|---:|
| 13 | 1 | 12 | 1 |
| 193 | 1 | 192 | 1 |
| 973 | 0 | 400 | 0 |
| 3,073 | 0 | 1,388 | 1 |
| 15,553 | 0 | 7,492 | 0 |
| 49,153 | 0 | 21,800 | 1 |
| 78,733 | 0 | 38,492 | 1 |
| 248,833 | 0 | 114,608 | 0 |
| 786,433 | 1 | 786,432 | 1 |

The replay tested the root condition at 1,182,957 residues and
checked both exact identities coefficient by coefficient. Even
obtaining the input \(T_n\) cheaply remains open.

## The exact sample cost for arbitrary symmetric inputs

Suppose an algorithm sees only samples \(T(\zeta^j)\) for unit j,
where \(\zeta\) is a fixed primitive n-th root in characteristic two.
It must return the parity of the number of pairs in **any** input
\[
 T(X)=\sum_{x\in U_n/\{\pm1\}} b_x(X^x+X^{-x}),\qquad b_x\in\mathbf F_2.
\]
This is a stronger requirement than working only on the actual
\(T_n\). It lets us test whether a compression follows from
symmetry alone, even allowing nonlinear or adaptive decoding.

Let \(d\) be the first positive exponent for which \(2^d=\pm1\bmod n\).
Symmetry and squaring give all frequencies \(\pm2^rj\) from a single
sample. Each such class contains d opposite pairs. Its sample lies
in \(\mathbf F_{2^d}\). If n is squarefree, **exactly**
\(\varphi(n)/(2d)\) samples are necessary and sufficient, one per
class.

To prove this, the full matrix \((\zeta^{jx})_{j,x\in U_n}\) is
invertible for squarefree n. At a prime the columns are consecutive
powers from one through \(n-1\) of distinct nonzero points, giving
a Vandermonde matrix with scaled rows. For a product of distinct
primes the Chinese remainder theorem gives a tensor product of
these matrices, up to permutations and choices of primitive roots.
Consequently a symmetric input is determined by the samples at
one representative per class. The input and this sample list both
have binary dimension \(\varphi(n)/2\), so **every** combination
of sample values occurs.

The sum of all powers of \(\zeta\) at unit exponents is one for
squarefree n, by the same product decomposition. Thus summing the
absolute field traces of the class representatives gives the desired
parity. If any class is skipped, changing only its value by a field
element of trace one changes the answer while preserving every
observation. This applies on any adaptive path.

When \(p^2\mid n\), take the p opposite pairs with representatives
\(1+k n/p\), \(0\le k<p\). These are distinct unit pairs because
they all reduce to one modulo the odd prime p. At any primitive
frequency each of the two geometric sums vanishes, yet the pair
count is odd. Even the complete primitive sample list misses that bit.

## Sizes and independent checks

For a prime on this grid, write \(n=1+3t^2\) with \(6\mid t\).
Two is a square since \(n=1\bmod8\). It is also a cube. In the
Eisenstein integers \(\pi=1+t\sqrt{-3}\) has norm n, \(-\pi\)
is primary and \(-\pi=1\bmod2\). Cubic reciprocity gives
\((2/(-\pi))_3=((- \pi)/2)_3=1\). Thus the order of two divides
\((n-1)/6\). This latter integer is even. An even order halves
when passing to opposite pairs, and an odd order already divides
\((n-1)/12\). There are at least **six** classes. Nine reduced
primes of the same exponent classes gave between six and 162.

On the [5,997,837-position mask](grid_parallel_pelldiskmiddenserectwheel.md)
each prime divisor exceeds \(2^{26}\). Hence for any squarefree survivor
\[
 \frac{\varphi(n)}n\ge 1-\frac{\omega(n)}{2^{26}}
 >1-\frac{332277508}{26\cdot 2^{26}}>0.8 .
\]
The complete list of independent samples for an arbitrary symmetric
input has dimension above \(2^{332192810}\) bits per such label.
This measures the full field values. A direct computation of
their traces or a formula specific to the actual root sets could
avoid representing these values.

The replay independently formed binary matrices in finite fields for
all odd periods from 3 to 95, plus 193 and 433. For **41 squarefree
periods**, deleting any one of 72 classes across the tests made
the parity row independent of the remaining rows. For **eight
nonsquarefree periods** that row was already independent of the full
sample matrix.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectfold.py
~~~
