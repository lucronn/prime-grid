# Interpolating a whole band of the dense grid

For the [dense search](grid_parallel_pelldiskmiddense.md) one equation
can cover every label in a band, with at most t individual exceptions
for label degree t. The construction needs **\(2^{102213202}\) bands**
with a 15-dimensional lattice. Increasing the dimension to 1,625
reduces that bound to **\(2^{88698447}\)**. Either version still
requires work per label inside each band. The
[two-quadratic sweep](grid_parallel_pelldiskmiddensejump.md) has
\(2^{103810269}\) bands and can sum a whole band directly.

There is a limit to the improvement from increasing degree.
The determinant estimate here cannot certify the necessary
smallness at or below **\(2^{83048203}\) bands**. This limit
is specific to the coefficientwise divisibility conditions and
the determinant guarantee. It leaves open direct ways of summing
many bands or finding unexpectedly short relations.

[Implementation and checks](grid_parallel_pelldiskmiddensebranch.py)

## Coordinates and a single analytic branch

Write \(q=332192812,\ Q=2^q,\ H=2^{27}\) and take \(0\le j<H\).
Representations of \(1+Q(1+30j)\) by \(5x^2+12y^2\) have exactly
one choice of signs with \(x=4u+1,\ y=10v+1\).
The equation becomes
\[
 G(u,v)=10u^2+5u+150v^2+30v+2=2^{q-3}(1+30j).               \tag{1}
\]
Both coordinates satisfy \(|u|,|v|<L=2^\ell\) for
\(\ell=q/2+13\) by the norm bound \(N_j<2^{q+32}\).

Choose \(B=2^b\) and group v by \(v=v_0+Bz\), \(0\le v_0<B\).
The integer function \(10u^2+5u\) permutes every dyadic modulus
because differences equal the input differences times odd integers.
Let \(u_0\) solve (1) at \(v=v_0,j=0\) over the 2-adic integers.
The increment \(w=u-u_0\) obeys
\[
 (20u_0+5)w=30\cdot2^{q-3}j-(300v_0+30)Bz-150B^2z^2-10w^2.
\]
Its constant term is zero. Compute other coefficients recursively
using the odd linear coefficient. Thus
\[
       2^{bs+(q-2)h}\mid[z^s j^h]w .                        \tag{2}
\]
Every integral z and j can be substituted, since the valuations
grow with both degrees. For fixed j take \(u_0\) at that same j
and drop the first term on the right. This removes all label powers.

## Constructing one equation

For integers \(d\ge1,\ t\ge1\) take the \(n=(2d+1)(t+1)\) monomials
\[
  u^i v^k j^a,\qquad i=0,1,\quad 0\le k\le d-i,\quad 0\le a\le t .
\]
At \(t=0\) use the fixed-label construction. Put \(p=2db,\ M=2^p\).
Require the integer coefficient vector of P to give zero modulo M
in **every** coefficient after substitution of the branch.
Only finitely many coefficients have to be checked. By (2), the
coefficient of \(z^s j^h\) is already divisible by
\(2^{bs+(q-2)\max(0,h-t)}\). Hence the log base two of the index
of the allowed coefficient lattice is at most
\[
 A=(t+1)d(2d+1)b+E,\qquad
 E=\sum_{h\ge1}\sum_{s=1}^{2d}\max(0,sb-h(q-2)).              \tag{3}
\]
For fixed j use \(E=0\). Indeed, for \(h\le t\) the sum of the
remaining precisions over \(s=0,\ldots,2d-1\) is
\(b(1+\cdots+2d)\). The other powers give E by reversing the order.
The product of the individual indices bounds the combined index.

For each nonzero coefficient of the truncated substitutions, form
the column of its values on the monomials. Adjoin M times every
unit vector. A row basis C of this span, obtained by Hermite
normal form, gives the allowed lattice with row basis \(M C^{-T}\).
The replay checks integrality, the index and every original
congruence on the selected vector.

Scale the monomial coordinates by \(L^{i+k}H^a\). This adds
\[
 W=(t+1)d(d+1)\ell+27(2d+1)t(t+1)/2
\]
to the log determinant. LLL with adjacent squared orthogonalized
length ratio at least \(1/2\) returns a vector of Euclidean norm
at most \(2^{(n-1)/4}\det^{1/n}\). Its scaled absolute sum is at
most \(\sqrt n\) times this. A sufficient condition for that sum
to be less than M is
\[
 (t+1)d(2d+1)b >
 W + E + n\left(\lceil(n-1)/4\rceil+
        \lceil\log_2(n)/2\rceil+1\right).                    \tag{4}
\]
The replay uses the actual coordinate bounds and checks the
strict inequality on the returned vector itself. A value of P
at a grid solution is now divisible by M and smaller than M in
absolute value. Therefore P vanishes over the integers.

## Finite recovery and the amount of work

At a fixed j write \(P=C(v)+uA(v)\). Both polynomial coefficients
can vanish identically for at most t distinct labels because at
least one coefficient is a nonzero polynomial in j of degree
at most t. Use the fixed-label construction on those exceptions.
Condition (4) for the joint calculation implies its fixed-label
counterpart after dividing by \(t+1\) and dropping the extra costs.

If \(A=0\), take the integer roots of C. Otherwise put
\(K_j(v)=150v^2+30v+2-2^{q-3}(1+30j)\). Every possible v is a root of
\[
             10 C^2-5AC+K_j A^2=0 .
\]
The degree is at most \(2d\). An identity would give the rational
function root \(-C/A\) of (1) in u. Its discriminant
\(25-40K_j(v)\) has negative leading coefficient, excluding
a square in \(\mathbb Q(v)\). Recover u by (1) even at simultaneous
zeros of A and C. Test the band, norm and auxiliary equation.
Toggle each accepted label. This also permits accumulating
\(X^j\bmod R\) for the [27-byte result](grid_parallel_pelldiskmiddense.md#the-216-coefficients).

Each band uses one lattice of dimension n, up to t replacements
of dimension \(2d+1\), and up to H integer-root calculations.
The fixed-label version builds a separate lattice at each label.
For fixed degrees, the work per band and label is polynomial in q.
One may restrict the labels to the 16,448,519 possible contributors
found by the [trial checks](grid_parallel_pelldiskmiddensecheck.md).
For comparison, even charging \(2^{27}\) label specializations
adds just 27 to the log base two count of those calls. The matrix
and integer-root costs increase with degree.

| Coordinate degree d | Label degree t | Dimension | Sufficient b |
|---:|---:|---:|---:|
| 2 | 2 | 15 | 102,213,202 |
| 3 | 4 | 35 | 99,657,879 |
| 4 | 8 | 81 | 96,443,122 |
| 8 | 32 | 561 | 90,795,173 |
| 12 | 64 | 1,625 | 88,698,447 |
| 2 | fixed | 5 | 99,657,854 |
| 4 | fixed | 9 | 92,275,790 |
| 16 | fixed | 33 | 85,564,823 |
| 64 | fixed | 129 | 83,691,995 |
| 8,192 | fixed | 16,385 | 83,053,279 |

These are calculated sufficient exponents. The large lattices
in this table were never constructed.

## Why the determinant bound stops at a quarter

Take the unreduced 2-adic coefficient matrix, including the
column at \(s=2d\) even though it vanishes modulo M. Select
\(0\le s\le2d,\ 0\le h\le t\). Ordering by label degree makes
the matrix block triangular. Each diagonal block is the
fixed-label map at j zero, or the chosen j in the fixed case.
Factoring \(B^s\) from each column contributes \(bd(2d+1)\)
to its determinant valuation.

It remains to compute the Taylor determinant in \(w=v-v_0\)
before scaling by B. Translate the v monomials to powers of w,
a unit triangular change. Eliminate the pure powers through
degree d. Reverse the remaining monomials in u. What remains
is the Hankel matrix
\[
              ([w^{2+i+k}]u)_{0\le i,k<d}.
\]
Put \(r(w)=(u(v_0+w)-u_0)/w,\ a=-(300v_0+30)/(20u_0+5)\) and
\(c=-10/(20u_0+5)\). Then \(a\) is even, \(v_2(c)=1\), and
\(r=a+cw(r^2+15)\). Write \(r(w)=J(cw)\).
Each entry has a factor \(c^{1+i+k}\), giving \(c^{d^2}\)
in the determinant. The remaining determinant is odd.

Indeed, modulo two \(S(z)=J(z)/z\) satisfies \(S=1+z^2 S^2\).
Its coefficients count nonnegative unit up-and-down walks returning
to zero, by splitting at the first return. The matrix with entries
\([z^{i+k}]S\) is \(L_0 L_0^T\), where \(L_{0,i,h}\) counts
nonnegative walks of length i ending at height h. Split the walk
after i steps and reverse the last k. The matrix \(L_0\) is lower
triangular with ones on its diagonal.

Thus the chosen determinant has valuation exactly
\((t+1)(bd(2d+1)+d^2)\). Multiplying this matrix by any basis
of the allowed lattice gives entries divisible by M. Taking
determinants bounds the log index from below by
\[
                 (t+1)(bd(2d+1)-d^2).
\]
After scaling, the log determinant per dimension exceeds
\(\log_2 M\) by at least
\[
   \frac{d}{2d+1}\big((d+1)\ell-(2d+1)b-d\big)+27t/2 .
\]
For \(b\le q/4\) this is positive for all d and t. A short
vector could still occur, but the determinant guarantee cannot
supply it. This confines the result to this particular interpolation
and rules out reaching the time target by tuning only these degrees.

## Experimental checks

Direct enumeration and interpolation returned identical signed
points for five complete smaller grids, 36 pairs in total. The
replay also checked the exact Hankel valuation at 72 combinations
of center, exponent and degree through 16.

| q | Labels | d | t | Bands | Pairs | Interpolation CPU ms | Direct CPU ms |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 16 | 2 | 2 | 128 | 17 | 83.3 | 0.419 |
| 16 | 16 | 2 | 2 | 128 | 4 | 84.7 | 1.987 |
| 20 | 16 | 2 | 2 | 256 | 10 | 173.9 | 5.712 |
| 20 | 4 | 3 | 2 | 256 | 2 | 414.6 | 0.850 |
| 12 | 4 | 4 | fixed | 64 | 3 | 89.3 | 0.044 |

At full label width and \(q=768,896,1024\), Euclidean descent
on independently checked prime labels 85, 180 and 132 supplied
known points. A single joint equation with \(d=t=2\) recovered
each from its specified band and label. The cuts were 267, 306
and 345 bits. No complete large grid or prize-size band was run.
