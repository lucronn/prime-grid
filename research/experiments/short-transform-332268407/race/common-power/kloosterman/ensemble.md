# A common rank bound for torsion filters

Consider the [Mersenne endpoint](unit.md) at \(p=2h+3\),
\(q=2^{p-2}\). Index its possible traces by \(t_m=1+4m\).
The [7-torsion construction](torsion.md) reduces the required
resolution by weighting curves and certifying the remaining
competing traces separately. Here is a bound for combining such
weights across levels, resolutions and shifts.

Let \(D=2^K\) be the finest resolution used by any table, and allow
every entry of every table. For binary trace weights of representations
of dimension at most nine containing the \(\mathrm{SL}_2\) action
specified below, the combined sequence space has dimension at most
**\(55D\)**, even with arbitrarily many odd torsion levels. With
no exceptional offsets, the filters can save at most **six** bits of
precision \(h-K\) in pointwise isolation. The ten-bit bound below
requires only binary odd-period linear weights of rank at most nine.

The bounds concern separation by the weights themselves, or decoding
parity queries for otherwise unrestricted input bits. An arithmetic
identity among actual trace counts can escape that model. The number
of offsets that need additional information is a support bound.
A single theorem could settle many of them together.

## An actual curve at every offset

Use the symmetric interval \(-H\le m\le H\), where
\[
 H=\left\lfloor 2^h/\sqrt2-1/4\right\rfloor.
\]
Then \(|t_m|<2\sqrt q\), and \(H>(7/10)2^h\) for \(h\ge10\).
At each trace choose a curve whose endomorphism ring is
\(\mathbb Z[\pi]\), where \(\pi\) is its Frobenius. This order
contributes its positive class number to the ordinary
[Deuring count](proof.md), so such a curve exists.

On this curve Frobenius is conjugate at every odd level \(n\) to
\[
 A(t_m)=\begin{pmatrix}0&-q\\1&t_m\end{pmatrix}.
\]
Indeed if its action on \(\ell\)-torsion were scalar \(k\), then
\((\pi-k)/\ell\) would be an endomorphism by the separable quotient
by \(E[\ell]\), contradicting the basis \(1,\pi\). Each nonscalar
two-dimensional action has a cyclic vector. Lift this vector to
\(\ell^e\)-torsion. It and its image under Frobenius remain a basis
since their determinant is nonzero modulo \(\ell\). Combining by CRT
gives the stated matrix.

This restriction tests a necessary condition on a filter intended
to keep every target curve and remove every other curve outside an
exceptional set. Use weights invariant under change of basis, or
otherwise prove the required sequence law on the chosen representatives.
For example at \(q=512,t=-23\) one has \(4q-t^2=49\cdot31\).
The companion at 7 is nonscalar and receives weight zero in the
nine-state filter, while the scalar case receives one. The selector
must handle the companion even though other curves at the same
trace can contribute. A choice sensitive to symplectic orientation
requires separate justification.

## One recurrence for the entire collection

Write \(S\) for forward shift in \(m\). For each weight \(f_i(m)\)
suppose \(P_i(S)f_i=0\) with \(P_i(0)\ne0\). This holds in particular
for the trace of a characteristic-two representation at odd level:
\[
 A(t_m)=A(1)U(4)^m,\qquad
 U(x)=\begin{pmatrix}1&x\\0&1\end{pmatrix},\qquad
 f_i(m)=\operatorname{tr}(B_i V_i^m).
\]
Here \(V_i=\rho_i(U(4))\) and \(B_i=\rho_i(A(1))\). A scalar
normalization independent of \(m\) can be included in \(B_i\).
The characteristic polynomial of \(V_i\) suffices, of degree the
representation dimension. The same reasoning covers matrix
coefficients, arbitrary fixed affine shifts and strides in \(m\)
by changing \(B_i,V_i\), and products by tensoring the representations.
The dimension of a product is charged after tensoring.

At resolution \(D_i=2^{K_i}\), any binary linear readout of a table
gives a row \(g_i(m)f_i(m)\) where \(g_i\) is \(D_i\)-periodic.
Indeed the index \((1-t_m)/4=-m\) is reduced modulo \(D_i\).
A deterministic relabeling of its classes has the same property.
Frobenius makes every exponent of \(S\) in \(P_i(S)^{D_i}\) a
multiple of \(D_i\). This operator therefore commutes with multiplication
by \(g_i\) and kills the product. All rows together obey the recurrence
\[
 P=\operatorname{lcm}_i P_i^{D_i},\qquad
 R=\deg P\ \le\ \sum_i D_i\deg P_i .
\]
The same weight at smaller resolutions adds no degree. Since
\(P(0)\ne0\), any \(R\) consecutive values determine the entire
two-sided sequence. Thus row-space dimension is at most \(R\).
For odd-period weights one can take squarefree \(P_i\), since the
polynomial \(X^n-1\) is separable for odd \(n\). Each distinct root
then costs only the largest resolution at which it occurs.

## How many exceptions are necessary?

Let a row combination \(f\) equal one at zero and vanish outside
the target and at most \(E\) other offsets in the symmetric interval.
No block of \(R\) consecutive zeros is possible. Partition the
positive and negative sides into disjoint blocks to obtain
\[
 \boxed{E\ \ge\ 2\lfloor H/R\rfloor,\qquad R(E+2)>2H.}
\]
This can be tight. At \(H=59\) the indicator of zero modulo 20 has
rank 20 and exactly the four other hits \(\pm20,\pm40\).

Even a nonlinear decoder using parities of otherwise free binary
inputs must admit such a row combination. Restrict the measurement
matrix to the unexceptional coordinates. If the target unit vector
lies outside its row span, a vector in the kernel has target bit one.
Adding it to the input leaves all answers unchanged and flips the
desired bit. For adaptive queries use the rows on that execution
path. The alternative input follows the same path inductively.
Known offsets can be removed before applying this argument. If the
input consists of one free bit per curve, restrict first to the
companion representatives. Actual class-number parities need not be
free variables, which is why a collective number-theoretic cancellation
remains a possible approach.

## Three bounds independent of the number of queries

**Bounded odd level.** Allow arbitrary functions of the companion
matrix modulo every odd \(n\le L\). Such a weight has period dividing
\(n\). Primitive roots of different odd orders are disjoint, giving
\[
 R\le D\sum_{\substack{m\le L\\m\ {\rm odd}}}\varphi(m)
 \ \le D\,\lceil L/2\rceil^2.
\]
This covers arbitrary functions of each level separately. For a joint
function of several levels, use their least common multiple as its level.

**Bounded binary rank.** Suppose each underlying binary odd-period
weight has a recurrence of degree at most \(d\) over the binary field.
Every active root then has field degree at most \(d\).
The counts \(c_j\) of nonzero elements of exact degree \(j\) satisfy
\(c_j=2^j-1-\sum_{k\mid j,\ k<j}c_k\).
Consequently \(R\le D\sum_{j\le d}c_j\), giving \(975D\) at \(d=9\).
This allows unrelated weights without a common torsion group.

**Bounded representation dimension.** Assume each binary weight is
a matrix coefficient or trace as above in dimension at most \(d\)
over a characteristic-two field. Require that the representation
contains the action of every \(\operatorname{diag}(u,u^{-1})\)
for units \(u\bmod n\), as in a representation of
\(\mathrm{SL}_2(\mathbb Z/n)\) or its projective quotient.
It suffices that the resulting conjugacies hold for \(V_i\).

The order of \(V_i\) is odd, so it is diagonalizable over the algebraic
closure. An active frequency \(\lambda\) of order \(m\mid n\) is
an eigenvalue. Conjugating \(U(4)\) by these diagonals replaces it by
\(U(4u^2)\). The same holds for every fixed stride. Thus every
\(\lambda^{u^2}\) is also an eigenvalue, since units modulo \(n\)
surject onto the units modulo \(m\). There are
\[
 J(m)=\varphi(m)/2^{\omega(m)}
\]
such values, as each odd prime power has just two square roots of one.
Moreover \(\lambda^2\) is active because the output is binary,
by squaring the unique expansion into distinct exponentials.
If 2 is a nonsquare modulo \(m\), this doubles the required orbit.
This is an eigenvalue count for each representation, even when
the coefficient suppresses some of its eigenvalues.

The enumeration is finite since
\[
 \frac m{J(m)^2}=\prod_{\ell^e\parallel m}
 \frac{4\ell^{2-e}}{(\ell-1)^2}\le 15/4 .
\]
Only the first powers of 3 and 5 can give factors greater than one.
Enumerating the allowed orders through \(15d^2/4\) gives

| \(d\) | Necessary list of possible orders | Sum of \(\varphi\) |
| ---: | --- | ---: |
| 3 | 1, 3, 7 | 9 |
| 9 | 1, 3, 5, 7, 9, 15, 17, 21 | 55 |

The last column bounds \(R/D\). More generally it is
\(O_\epsilon(d^{2+\epsilon})\) for every \(\epsilon>0\). Indeed for
\(s=2+\epsilon\), summing \(\varphi(m)(d/J(m))^s\) over all odd
\(m\) bounds the column. Its Euler product after removing \(d^s\)
has factors \(1+2^s\sum_{e\ge1}\varphi(\ell^e)^{1-s}\), whose excess
over one is \(O_s(\ell^{1-s})\).

## Scale and controls

With \(R\le CD\) and \(E=0\) one must have \(7\cdot 2^{h-K}<10C\).
For \(D\le2^{30}\) the exception bound gives
\(E+2>2^{h-30-\lceil\log_2 C\rceil}\). The table lists the resulting
minimum \(K\) for pointwise isolation without exceptions and the
exponent in that lower bound for \(E+2\) at the smaller resolution.

| Family | \(p=332268407\) min \(K\) | \(p=337223773\) min \(K\) | First exponent | Second exponent |
| --- | ---: | ---: | ---: | ---: |
| Every odd level through \(2^{64}\) | 166134076 | 168611759 | 166134046 | 168611729 |
| Binary rank at most 9 | 166134192 | 168611875 | 166134162 | 168611845 |
| Representation dimension at most 9 with diagonal action | 166134196 | 168611879 | 166134166 | 168611849 |
| Representation dimension at most 3 with diagonal action | 166134199 | 168611882 | 166134168 | 168611851 |

If both the rank and the exceptional offsets are enumerated explicitly,
\(R+E+2\ge2\sqrt{R(E+2)}>2^{1+h/2}\). This exceeds \(2^{83067102}\)
and \(2^{84305943}\) respectively. The bound permits compression of
either set and gives no wall-clock estimate for an implicit algorithm.

The [checker](ensemble.py) enumerates square orbits independently
and uses binary elimination on residue indicators. At \(D=8\) all
odd periods through 15 together have rank 392. The level-3 and
level-5 projective fixed-point masks and the level-7 single and
tensor traces give cyclic ranks 2, 4, 3 and 7. At the mixed
resolutions 8, 4, 8 and 2 their translated rows have rank 64,
versus a sum of 70. For level 7 the checker labels the finite
projective points by consecutive powers in \(\mathbb F_8^\times\)
and infinity by zero, then verifies directly that the permuted
labels act affinely. A decoder check compares binary elimination
with indistinguishable assignments for all 256 subsets of eight
queries on nine bits. Exactly 116 subsets permit recovery.
[Recorded checks](ensemble.json)

    rtk proxy nice -n 19 python3 -B ensemble.py
