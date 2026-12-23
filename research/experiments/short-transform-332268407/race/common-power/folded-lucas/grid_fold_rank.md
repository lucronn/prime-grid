# Exact matrix rank after the first reduction

At the 29-bit prefix \(k=365764697\) of the [common power](grid_layers_fold.md),
there is a placement of 5,683,456 unresolved labels in a \(2384\times2384\)
matrix for which **every choice of signed lifts has rank at least 2,296**.
This holds separately in all 32 layers. A sum of row functions times
column functions therefore needs at least 2,296 terms on this placement.
The functions can use arbitrary features of their respective coordinates.
The proof uses the actual moduli and survivor masks, with no randomness
or primality assumptions. [Replay](grid_fold_rank.py)

For an exact entrywise ratio \(x=P/Q\) of integer matrices, require
nonzero denominators everywhere and \(2917\nmid Q_{ii}\) on the selected
diagonal. Then

| Maximum \(\lvert Q_{ij}\rvert\) | Lower bound on \(\operatorname{rank}P+\operatorname{rank}Q\) |
|---:|---:|
| 1 | 2,297 |
| \(2^{4096}\) | 2,296 |
| \(2^{65536}\) | 2,277 |
| \(2^{1048576}\) | 2,117 |

The first assertion takes \(Q\) identically one, of rank one.
These are restrictions on exact representations of the indicated
intermediate state. They leave open changes of coordinates, other
scales, approximations and direct calculations of the final bit.

## A dense diagonal on surviving labels

Use \(A_j=6j+5\) for \(0\le j<2^{23}\) and set \(p=2917\),
\(j_0=2430\), so \(p\mid A_{j_0}\). Start with the affine board
\[
             j_{uv}=j_0+(p-1)u+v,\qquad 0\le u,v<2874 .
\]
The row stride exceeds every column offset, so the labels are distinct.
Exactly the diagonal offsets \(A\) are divisible by \(p\).
Discard any diagonal with \(p^2\mid A\). The remaining \(A_{ii}/p\)
are distinct modulo \(p\) since they advance by six.

In layer zero, the [updated mask](grid_proth_windows.md) leaves 2,443
admissible diagonal positions. Select the first 2,384 and their rows
and columns. Keep the surviving cells and replace each of the 839,158
holes (14.765%) by an unused survivor in the same residue class of
\(j\bmod p\). In each row at most one cell requests any one class.
All classes have at least 2,384 survivors, so the requests fit.
The replay checks availability even after reserving all retained cells.
The diagonal stays intact. The same construction works for each higher
layer using its divisor-table exclusions.

Each higher layer also has a completely affine surviving subboard
of side at least 1,639. Connect coordinates \(u,v\) when either
orientation is excluded. Keep only admissible diagonals and greedily
select vertices in increasing initial degree order whenever they have
no selected neighbor. The 31 resulting sizes range from 1,639 to 1,687.
On each such subboard of side 1,639 the rank bound extends farther
along the common power.

| Prefix bits | Exponent \(k\) | Degree \(J\) below | Maximum defect | Rank of \(x\) at least |
|---:|---:|---:|---:|---:|
| 28 | 182,882,348 | 1 | 50 | 1,589 |
| 29 | 365,764,697 | 2 | 50 | 1,588 |
| 30 | 731,529,395 | 4 | 50 | 1,586 |
| 34 | 11,704,470,324 | 56 | 50 | 1,534 |
| 37 | 93,635,762,596 | 447 | 53 | 1,140 |
| 38 | 187,271,525,193 | 894 | 56 | 690 |

## Reducing the large exponent to one scalar

Write \(m=186964201,\ M=m+2t,\ H=L^2,\ Y=2^M H,\ B=2^{166096448+2t}\)
as in the shared fold. For every cell put \(n=1+Y/A\), \(Z=B^2 3^k\).
A signed lift satisfies
\[
 |x|<Y,\qquad A^2x=Z+nz,\qquad z=\frac{A^3 x-AZ}{Y+A}.
\]
Since \(A^2\mid H\), \(n=1\bmod A\) and \(z=-Z\bmod A\).
Choose \(J\ge1\) with \(Z<Y^{J+1}\), checked using the bit length
of \(H\) and \(3^{1000}<2^{1585}\). Set
\[
  P_0(A)=\sum_{a=1}^J(-1)^a\lfloor Z/Y^a\rfloor A^a
       =cA+A^2T(A),\qquad w=z-P_0(A).
\]
The geometric expansion of \(-AZ/(Y+A)\) has remainder of magnitude
below \(A^{J+1}\), rounding contributes below \(2A^J\), and the term
involving \(x\) contributes below \(A^3\). Thus
\[
 |w|<4A^{\max(3,J+1)},\qquad w=-Z\bmod A,\qquad
 x-T(A)=w/A^2+c/A \pmod{2^m}.
\]
The last equality uses \(2^m\mid Z\), \(n=1\bmod 2^m\) and odd \(A\).
At 29 bits \(T\) is constant, so filling holes as above costs at
most one rank. On an affine board \(A\) is a row term plus a column
term. The binomial theorem gives rank at most \(J-1\) for \(T(A)\),
including zero rank when \(J=1\).

## A determinant with distinct roots

Let the side be \(r\), and use \(\circ\) for entrywise products.
For any \(Q\) satisfying the diagonal condition define
\[
 f(X)=\Big(\prod_{ij} A_{ij}^2\Big)
       \det\Big[Q_{ij}(w_{ij}+XA_{ij})/A_{ij}^2\Big].
\]
This is an integer polynomial. The polynomial \(f(X/p)\) is integral
as well. To see this, distribute \(p^{2r}\) from the prefactor as
\(p^2\) to each matrix entry. Off-diagonal entries then vanish modulo
\(p\), and the diagonal entries reduce to
\[
 Q_{ii}\frac{-Z+X(A_{ii}/p)}{(A_{ii}/p)^2}.
\]
The remaining prefactor is a unit at \(p\). These \(r\) linear factors
have distinct roots since \(p\nmid Z\). Thus \(f\) has degree \(r\)
and the integer \(\operatorname{Res}(f,f')\) is nonzero.

Let \(\Delta=r-\operatorname{rank}(P-Q\circ T(A))\), with \(P=Q\circ x\).
The matrix defining \(f(c)\) agrees modulo \(2^m\) with this rank-deficient
matrix. In the coefficient of \(U^i\) in \(f(c+U)\), choose \(i\) columns
from the linear part. Of the other columns, at least \(\Delta-i\) must
come from the error divisible by \(2^m\) for the determinant to be nonzero.
All denominators are odd. Hence that coefficient is divisible by
\(2^{m\max(\Delta-i,0)}\).

Translation preserves the resultant. In the Sylvester matrix for
\(f(c+U)\) and its derivative, place coefficients in ascending order.
In column \(j\) starting at zero, a row shifted by \(s\) contributes
valuation at least \(m(\Delta-j+s)\) for the polynomial and
\(m(\Delta-j+s-1)\) for the derivative. When \(\Delta\ge2\), use
the first \(2\Delta-2\) columns. The smallest available row offsets
are \(-1,0,0,1,1,\ldots,\Delta-3,\Delta-3,\Delta-2\)
with sum \((\Delta-2)^2-1\), taking just \(-1,0\) when \(\Delta=2\).
Summing the bounds in any determinant term gives
\[
         2^{m\Delta(\Delta-1)}\mid\operatorname{Res}(f,f').
\]

For \(\lvert Q_{ij}\rvert\le2^b\) put \(a=\operatorname{bitlength}(r)\).
The sum of absolute coefficients of \(f\) is below \(2^D\), with
\[
 D=52r^2+r\big(3+26\max(3,J+1)+b+a\big).
\]
This covers the product of denominators, the numerator factors and
\(r!\) permutations. Each derivative coefficient costs at most \(a\)
extra bits. The Sylvester determinant of size \(2r-1\) gives
\[
 m\Delta(\Delta-1)<(2r-1)(D+2a+1).
\]
Finally \(\operatorname{rank}(P-Q\circ T(A))\le
\operatorname{rank}P+\operatorname{rank}Q\operatorname{rank}T(A)\)
by expanding both matrices in rank-one terms. This gives both tables.

## Verification

The replay checked 18 small lifted matrices across three layers, directly
formed each determinant polynomial, checked the simple roots by a second
resultant modulo seven and verified the determinant congruence. Four
constructed examples forced each possible positive rank defect on a
four-by-four matrix and passed the resultant divisibility bound. Checking
the full-size input uses the shared \(H\) and the survivor files. One run
took 1.33 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_fold_rank.py
~~~
