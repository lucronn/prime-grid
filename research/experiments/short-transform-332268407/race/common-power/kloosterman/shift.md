# Exact dependence of the unit eigenvalues on the carry index

Work over \(\mathbb F_2[[v]]\), with valuation \(\operatorname{ord}_v\).
Use zero-based rows and columns in this proof, and retain the one-based
subscripts of the eigenvalues in the [carry calculation](unit.md).
Write the eigenvalues of its matrix \(M\) as
\[
 v^{j-1}\sigma_j(v),\qquad j\ge1,\quad \sigma_j(0)=1.
\]
Including the outside factor \(v\) from the trace formula gives the
modes \(v^j\sigma_j\).

**Shift theorem.** For every power of two \(d\ge1\) and every \(j\ge1\),
\[
 \boxed{\quad \sigma_{j+2d}(v)=\sigma_j(v)+v^d\pmod{v^{d+1}}.\quad}
\]
In particular, for distinct indices of the same parity,
\(\operatorname{ord}_v(\sigma_i-\sigma_j)=2^{v_2(i-j)-1}\), by adding
an odd number of the indicated shifts. At precision \(v^n\), \(n\ge2\),
the sequence has least positive period \(2\cdot 2^{\lceil\log_2 n\rceil}\).
Indeed this length works, and half that length changes a coefficient
below the cutoff. A smaller period would give a proper divisor of the
stated period by taking their gcd. The shift also applies to any fixed
odd power of the units, since their constant terms are one.

## Factoring the carry matrix

Let \(E(x)\) be the binary Artin–Hasse series, the reduction of
\(\exp(\sum_{m\ge0}x^{2^m}/2^m)\). Write
\[
 Q(x,v)=E(x)R(x,v),\qquad
 M_{ij}=v^j[x^{2j-i+1}]Q(x,v),\quad i,j\ge0.
\]
All that is required of \(R=\sum_l R_l(v)x^l\) is \(R_0=1\) and
\(v^l\mid R_l\). This holds for the product in the carry calculation.
Each remaining factor has the form \(E(x^n v^{2^b-n})\) with
\(2^b\ge2n\), using the trace coefficient valuation there.

Set \(E(x)=A(x^2)+xB(x^2)\), and
\(\theta(t)=t+t^2+t^4+\cdots\), so \(\theta+\theta^2=t\).
Taking the even part of \(xE'(x)=\theta(x)E(x)\) gives
\(\theta(t)A(t)+tB(t)=0\), hence \(A=(1+\theta)B\) with \(B(0)=1\).
Define unit triangular matrices
\[
 L_{ik}=\binom{\lceil i/2\rceil}{i-k}\quad(k\le i),\qquad
 U_{kj}=[t^j]\theta(t)^k B(t)\quad(j\ge k),
\]
with other entries zero and binomial coefficients reduced modulo two.
The row-generating series for \(([x^{2j-i+1}]E(x))_{ij}\) at \(i=2a+e\),
\(e\in\{0,1\}\), is
\[
 t^a(1+\theta)^e B=\theta^a(1+\theta)^{a+e}B.
\]
Thus that matrix is \(LU\).

Let \(D=\operatorname{diag}(v^i)\) and let \(T_R\) be upper triangular
Toeplitz with entry \(R_{j-i}\). Convolution gives \(M=T_R L U D\).
Cyclically moving \(T_R\) to the right leaves the Fredholm determinant
unchanged. Indeed one can first truncate both factors \(T_R\) and \(LUD\)
to their leading \(N\) rows and columns and use \(\det(1+sXY)=\det(1+sYX)\).
Both products have column \(j\) divisible by \(v^j\), so any fixed
precision needs only principal minors with bounded indices. Their entries
stabilize since \((LU)_{ij}=0\) for \(i>2j+1\) and \(T_R\) is upper triangular.

Now \(D T_R=C D\), where \(C_{ij}=R_{j-i}/v^{j-i}\) for \(i\le j\).
This gives a matrix with the same determinant and a convenient order
of its triangular factors,
\[
 M'=L W D,\qquad
 W_{ij}=[t^j]\theta(t)^i H(t),\qquad
 H(t)=B(t)\sum_{l\ge0}(R_l/v^l)t^l.
\]
Here \(W=UC\), \(H(0)=1\), and \(H\) can depend on \(v\).

## Padding by negative indices

For a matrix \(L W D\) on a half-line starting at zero, let \(P_n\)
be the coefficient of \(s^n\) in \(\det(1+s L W D)\) divided by
\(v^{\binom n2}\). The unit triangular factors give \(P_n(0)=1\):
the leading \(n\) indices attain the unique minimum of the column
costs, and their principal determinant before scaling is one.

Keep the index set \(i,j\ge0\) but compare the actual \(L,W\) to
\(\widetilde L,\widetilde W\) formed by substituting
\(i-2d,j-2d\) in their formulas. Use the full triangular definitions
on integer indices, so negative binomial exponents refer to the series
\((1+t)^a\) at zero, and negative powers of \(\theta\) are Laurent
series. Each entry of a triangular product still involves only
finitely many terms on this half-line. Keep \(D_{ii}=v^i\) in both cases.

The first \(2d\) indices of the padded matrices represent the negative
indices. For \(i\ge2d,\ j<2d\), \(\widetilde L_{ij}=0\) since
\(i-j>i-2d\ge\lceil(i-2d)/2\rceil\). Thus
\(\widetilde L\widetilde W D\) is block upper triangular, with bottom
diagonal block exactly \(v^{2d}M'\). The first block has slopes
\(0,\ldots,2d-1\) by its unit triangular factors. In particular for
every \(k\ge2d\) the unit part of its padded slope-\(k\) eigenvalue
is \(\sigma_{k-2d+1}\). This boundary argument permits the theorem
to start at \(j=1\).

## The first difference between the two determinants

Write \(\widetilde P_n\) for the padded coefficients. As
\((1+x)^d=1+x^d\), the entries of \(L,\widetilde L\) agree at distances
below \(d\) from the diagonal and differ by one at distance \(d\).
The entries of \(W,\widetilde W\) agree below distance \(2d\), because
the ratio of their row series after adjusting the starting power is
\((\theta(t)/t)^{2d}=1+O(t^{2d})\).

For an increasing set \(I\) of \(n\) indices write
\(c(I)=\sum_{i\in I}i-\binom n2\ge0\). Cauchy–Binet gives
\[
 P_n=\sum_{|I|=|J|=n}v^{c(I)}
       \det L_{I,J}\ \det W_{J,I}.
\]
Triangularity requires \(J\) componentwise at most \(I\).
In a nonzero determinant product, the sum of distances from the
diagonal in each of the two permutations is \(c(I)-c(J)\).
Consequently \(P_n-\widetilde P_n\) has order at least \(d\).
A difference at degree \(d\) requires \(c(I)=d\), \(c(J)=0\), and
one \(L\)-entry at distance \(d\) with all other \(L\)-entries diagonal.
Thus \(J=[0,n)\), and \(I\) replaces just one \(i<n\) by \(i+d\ge n\).
The differing entry contributes one.

Set \(W_0=\widetilde W\bmod v\). The surviving \(W_0\) determinant
replaces column \(i\) of its leading block by column \(i+d\).
By the column replacement formula and upper triangularity, the bit
\(a_n=[v^d](P_n-\widetilde P_n)\) is
\[
 a_n=\sum_{i\ge0}\sum_{h<n}(W_0^{-1})_{ih}(W_0)_{h,i+d}.
\]
Indices \(i\ge n\) automatically vanish. For \(i+d<n\) the inner sum
vanishes by the inverse identity, so their inclusion is harmless.
For \(k\ge2d\) this gives
\[
 a_k+a_{k+1}=\sum_{i=k-d}^k (W_0^{-1})_{ik}(W_0)_{k,i+d}=1.
\]
To verify the last equality, use the downshift \(S_d\) with
\((S_d)_{i+d,i}=1\). The sum is the diagonal entry of \(W_0 S_d W_0^{-1}\)
at \(k\). In the original integer coordinates (subtract \(2d\) from
each index), \(W_0\) acts on a row series by
\(f(t)\mapsto f(\theta(t)) H(t)|_{v=0}\).
The inverse uses substitution \(t+t^2\) with the corresponding inverse
unit. The downshift multiplies by \(t^{-d}\); row \(k\) has room for
that shift even on the padded half-line. Conjugation therefore multiplies
this row by \((t+t^2)^{-d}\), as the two units cancel. The diagonal
entry is \([t^d](1+t)^{-d}=1\) since \(d\) is a power of two.

## Passing from determinants to eigenvalues

At slope \(k\), substitute \(s=v^{-k}Y\) in the determinant and
multiply by \(v^{k(k+1)/2}\). The resulting series is
\[
 \sum_{n\ge0}v^{(n-k)(n-k-1)/2} P_n Y^n .
\]
It reduces to \(Y^k(1+Y)\) modulo \(v\), with a simple root at one.
This gives a unique lifted root \(Y=\sigma_{k+1}^{-1}\), and likewise
for the padded series. The series agree modulo \(v^d\). At degree \(d\)
their difference at a unit argument is \(a_k+a_{k+1}=1\), since all
other terms have an extra positive power of \(v\). The two lifted
roots consequently differ first at degree \(d\), by the unit derivative.
Inversion preserves that first difference. Taking \(k=j-1+2d\) proves
the shift theorem.

## Numerical controls and scope

The [checker](shift.py) works directly with \(M\) from the carry
calculation. For slope \(k\) it writes eigenvector coordinate \(i\)
as \(v^{\max(k-i,0)}z_i\), fixes \(z_k=1\), and solves each degree
by binary elimination. At precision \(b\) the columns \(i\ge k+b\)
disappear from this scaled equation modulo \(v^b\), so the first
\(k+b\) coordinates suffice. The [record](shift.json) contains
64 unit series through 32 bits and checks all 258 available pairs
at shifts 2, 4, 8, 16 and 32. It also compares the first unit with the
direct unit iteration and reconstructs the traces at powers 1, 3, 5 and 9.

The period allows reuse when the required precision is small compared
with the mode index. The theorem alone leaves the cost of the high
precisions needed by the early modes at isolation unresolved.

~~~sh
rtk proxy nice -n 19 python3 -B shift.py
~~~
