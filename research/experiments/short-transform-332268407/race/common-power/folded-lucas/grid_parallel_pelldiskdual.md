# Direct recovery of a disk coefficient by the trace dual

A single product gives each dual basis element at arbitrary depth.
The resulting formula can read any requested coefficient directly
from the representation parities. It explains both sides of the
[mirror rule](grid_parallel_pelldisksecond.md). It also exposes a
circularity if used to compute those parities. At the earlier cutoff,
one direct row-zero reading for a prize label includes the original
query and at least \(2^{166096388}\) distinct parity slots.

[Replay](grid_parallel_pelldiskdual.py) ·
[Binary basis](grid_parallel_pelldiskmix.md) ·
[Conjugate orders](grid_parallel_pelldisklowrank.md) ·
[Scalar tower](grid_parallel_pelldisklowlog.md)

## Telescoping the relative duals

Fix \(h\ge1,\ L=2^h,\ t=\Delta(z)=z\psi(z)^8\) and a finite scale set S.
Write \(p(n)=[z^n]G_S(\Delta(z))\), the parity for the selected scales
of positive \(x^2+8y^2=n\), and
\(R_h=\sum_{s<L}C_s(t)\mathcal B_s\), with
\(\mathcal B_s=\prod_{i:s_i=1}B_i\). Put \(w(s)=\operatorname{popcount}(s)\).
The field \(E_h\) and its trace here are over
\(\overline{\mathbf F}_2(t)\).

Let \(c_0=1,\ c_i=t^{2^{i-1}-1}B_{i-1}\) for \(i\ge1\).
At a single step \(B_i^2+B_i/c_i+t=0\), so the relative traces of
\(1,B_i,B_i^2\) are \(0,1/c_i,1/c_i^2\). The dual of \(1,B_i\) is
\[
 (1+c_iB_i,c_i)=(1+c_iB_i)(1,B_i/t).
\]
Taking successive relative traces gives the product of the duals.
Since \(1+c_i B_i=tc_i/B_i\), the common factor telescopes to
\(t^{L/2}/B_{h-1}\). Hence
\[
 \boxed{D_s=t^{L/2-w(s)}\mathcal B_s/B_{h-1},\qquad
        C_s(t)=\operatorname{Tr}(D_s R_h).}                 \tag{1}
\]
This holds for arbitrary \(R_h\) in the field. The following conversion
to parities uses the specific normalized disk series.

## A formula valid at all powers

For \(0\le k<L\), write
\[
 b_k=2k+1,\quad k(k+1)/2=Lu_k+r_k,\quad 0\le r_k<L,\qquad
 M_k(z)=\sum_{n\ge0}p(1+8r_k+8Ln)z^n .
\]
For \(0\le i<h\), put
\[
 m_i=2^{i+3},\quad d_i=\min(\pm b_k\bmod m_i),\qquad
 Z_{i,d}=\sum_{n\in\mathbf Z} z^{m_i n^2/2+dn}.
\]
Here \(d_i\) is the smaller nonnegative residue. Set
\(Z_i=Z_{i,d_i},\ Z'_i=Z_{i,m_i/2-d_i}\), both units, and
\(v_i=2^i-(d_i-1)/2\). Primes on the Z symbols indicate the sibling
root class.

Under conjugation k the ratio of the projected numerator and denominator
in [the normalized tower](grid_parallel_pelldisklowlog.md#normalization-retains-the-degree)
has \(8L\)-th root \(z^{-u_k}M_k/Z_{h-1}\). Indeed the projection
of t has leading power \(z^{b_k^2}\) times \(Z_{h-1}^{8L}\).
The corresponding \(2m_i\)-th root of the sibling theta ratio in the
[order calculation](grid_parallel_pelldisklowrank.md#the-orders-at-zero)
gives \(B_i(k)=z^{v_i}\psi^4 Z'_i/Z_i\). Substitution in (1) yields
\[
 \boxed{\displaystyle
 C_s(\Delta)=\psi^{4(L-1-w(s))}
 \sum_{k=0}^{L-1} z^{E_{s,k}}\frac{M_k}{Z'_{h-1}}
       \prod_{i:s_i=1}\frac{Z'_i}{Z_i},\qquad
 E_{s,k}=k-w(s)-u_k+\sum_{i:s_i=1}v_i .}                    \tag{2}
\]
Finally \([t^a]C_s=[z^a]\psi^{-8a}C_s(\Delta)\) since
\(z\Delta'/\Delta=1\). Formula (2) also covers requests where later
coefficients of the normalized theta units contribute.

## A nonnegative filter for individual masks

Write \(g(k)=k\mathbin{\rm XOR}(k\gg1)\). The condition \(v_i\le0\)
holds exactly at the one bits of \(g(k)\). Thus, by the diagonal order
of the basis monomial,
\[
 E_{s,k}=\frac{k-w(g(k))}{2}-u_k+
 \sum_{i:(s\mathbin{\rm XOR}g(k))_i=1}|v_i-1|.             \tag{3}
\]
This excludes a mask at place k if the right hand side exceeds a.

For nonnegativity put \(d=\min(k,L-1-k)\) and
\(F=d(L-1-d)/L\ge d/2\). The first two terms of (3) together equal
\(\lceil(F-w(g(k)))/2\rceil\). Reflection changes only the top Gray
bit, so \(w(g(k))\le1+w(g(d))\). For \(d\ge8\) this is at most
\(1+d/2\) by bit length. For \(d=0,\ldots,7\) the upper bounds are
\(1,2,3,2,3,4,3,2\), respectively. In all cases \(w(g(k))<F+2\),
using \(L\ge8\) at \(d=2\). Thus no negative powers are needed
in (2).

## Factoring the trace into local matrices

At precision W start an array at positions \(g(k)\) with
\(z^{e_k}M_k/Z'_{h-1}\), where \(e_k=(k-w(g(k)))/2-u_k\).
At bit i, put \(J=2^i\). The lower i Gray bits specify a unique
\(0\le j<J\) by \(g(j)\) on those bits. The next bit, zero or one,
then specifies \(d_i=2j+1\) or \(4J-(2j+1)\). This follows because
reflection in \(4J-1\) preserves the lower \(i+1\) Gray bits and
reflection in \(2J-1\) reverses bit i. In particular \(v_i\) is
\(v=J-j\) or \(1-v\), respectively, and the ratios \(Z'_i/Z_i\)
on the two branches are reciprocals.

For \(\rho=Z_{i,4J-2j-1}/Z_{i,2j+1}\) the local factor of (2) and
(3), with rows indexed by the new bit of s and columns by the bit
of \(g(k)\), is
\[
 \begin{pmatrix} 1 & z^v \\ z^{v-1}\rho & 1/\rho \end{pmatrix}.
\]
Process bits from high to low. The lower bits still contain their
original Gray values when needed. Finally multiply each output by
\(\psi^{4(L-1-w(s))}\). This replaces the \(L^2\) input-output pairs
by \(hL/2\) two-by-two transforms of series, with \(L-1\) distinct
choices of matrix parameters across all stages. Every block has a
unit determinant since \(v\ge1\). The initial shifts require additional
precision when recovering projections in the opposite direction.
For fixed W one can skip inputs with \(e_k\ge W\). Indeed
\(e_k\ge d/4-(1+\operatorname{bitlength}(d))/2\), so the possible
inputs lie within \(O(W)\) of the endpoints. Both W and L can be
exponential in the size of a requested index.

## Reading both sides of the first block

Set \(s=g(I)\) and \(b=L(2a+w(s))-I(L-1-I)\).
If \(0<b\le2L\), take the XOR of \(p(1+4(b-D))\) over the following
indices k with \(D<b\), counting \(k=I\) once.

| Range | D | Required agreement of \(g(k)\) with \(g(I)\) |
|---|---|---|
| \(0\le k\le I\) | \((I-k)(I+k+1)\) | All zero bits of I |
| \(I\le k<L\) | \((k-I)(2L-1-k-I)\) | All one bits of I |

The result is \([t^a]C_s\). To verify this, let
\(\lambda_I(k)=\sum_{i:s_i=1}v_i\).
A mark entering (2) with a unit correction at degree j must have
index
\[
 1+4\left(b-2L(\lambda_I(k)-\lambda_I(I)+k-I)
                +k(k+1)-I(I+1)-2Lj\right).
\]
The [order inequality](grid_parallel_pelldisklowrank.md#the-orders-at-zero)
gives \(\lambda_I(k)-\lambda_I(I)\ge\max(0,I-k)\).
Equality on the two sides has exactly the stated bit conditions by
the [Gray-word test](grid_parallel_pelldisklead.md#an-explicit-inverse-for-the-whole-block).
Any strict excess or \(j>0\) removes at least \(2L\) from the
parenthesis. The remaining mark would be at or below 1, where all
positive-representation counts vanish. The constant coefficient of
every unit is one. This proves the rule.

## What a direct trace would cost

For \(s=0,\ E_{0,k}=k-u_k\). For every
\(0\le k\le\min(a,L-1)\) the leading unit term in the reading of
\([t^a]C_0\) selects
\[
             p\big(1+8L(a-k)+4k(k+1)\big).
\]
Each of these slots occurs once. Distinct k have different residues
modulo \(8L\) because \(k(k+1)/2\bmod L\) is a permutation.
Thus this formal linear transform uses at least \(\min(a+1,L)\)
slots. At \(h=166096417,\ a=(N-1)/(8L)\) for the
[fixed grid](grid_parallel_pelldisklog.md#exact-cutoff-on-the-fixed-grid)
one has \(a\ge2^{166096388}\). The slot at k zero is the original
\(p(N)\). A full substitution and cancellation therefore cannot supply
a missing mark by itself. The slot count allows dependencies among
actual marks and gives no lower bound on algorithms exploiting those
dependencies or computing the coefficient from other inputs.

## Reduced round trip

For heights 1 through 8, the replay starts from direct counts of
\(x^2+8y^2\) and includes one still-delayed scale per height.
The trace and coefficient conversion matched the forward butterfly on
17,040 coefficient bits, including 2,667 set bits beyond \(b=2L\).
Evaluating the recovered rows back at every root reproduced 6,120
projected bits. The two-sided rule matched all 510 masks using 1,411
summands. The factored and literal trace formulas agreed on all
17,040 series bits for the representation data and another 17,040
bits for fixed-seed arbitrary input series. The arbitrary series also
passed the 6,120-bit inverse check. These are identity checks on
reduced inputs.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskdual.py
~~~
