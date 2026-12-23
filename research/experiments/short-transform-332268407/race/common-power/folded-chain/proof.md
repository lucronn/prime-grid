# Exact separation rank for an even section of the cubic chain

Work over \(\mathbb F_2\). Put \(x_j=\Delta(q^{3^j})\), where
\(\Delta(q)=\sum_{n>0,\ n\ {\rm odd}}q^{n^2}\), and write \(U\) for keeping
the even coefficients and halving their indices. For even \(a\ge4\), set
\[
 G_a=x_0^4x_1x_a .
\]
If \(3^a<2^m k<9\cdot3^a\), only the first term of \(x_a\) contributes
to \([q^k]U^m G_a\). This bit counts positive odd solutions to
\(4u^2+3v^2=2^m k-3^a\), modulo two.

The first three sections have a short product formula. A single further
section can be propagated by two-component vectors. Repeating that
contraction to represent the whole intermediate function requires
exponentially many terms across a middle cut in the model proved below.

## Local coordinates

Use the [Lambert coordinate](../folded-lambert/proof.md) at each site,
with \(s_i=s(q^{3^i})\) and \(z_i=x_i+x_{i+1}\). Then
\[
 s_i+s_i^2=z_i,\qquad Us_i=s_i,\qquad
 x_i=s_i(1+s_i)^3,\quad x_{i+1}=s_i^3(1+s_i).
\]
For \(0\le i\le a-2\) let
\(b_i=s_i/(1+s_{i+1})\), \(t_i=b_i/(1+b_i)\).
The two expressions for \(x_{i+1}\) give \(b_i^3=s_{i+1}/(1+s_i)\).
Solving the two linear equations in \(s_i,s_{i+1}\) gives
\[
 1+s_i=(1+t_i)^3,\qquad s_{i+1}=t_i^3 .
\]
Also \(x_{i+1}=s_i^2z_i=(1+s_{i+1})^2z_{i+1}\), so
\[
 z_{i+1}=b_i^2z_i,\qquad x_{i+2}=b_i^8x_i .
\]
Set \(T=t_0^2(1+t_0)^4(1+t_0^3)=b_0z_0(1+s_0)\).
Since \(z_1^4=x_1x_2\), one has \(T^8=x_0^4x_1x_2\). Consequently
\[
 U^3G_a=T\prod_{i=2,4,\ldots,a-2}b_i .
\]

For an individual section, write a local factor as \(A^2+z_i B^2\)
and its suffix as \(C^2+z_{i+1}D^2\). Their product equals
\(E^2+z_i H^2\) with
\[
 \binom{E}{H}=
 \begin{pmatrix}A&z_i b_i B\\B&b_i A\end{pmatrix}\binom{C}{D}.
\]
Then \(U\) returns \(E\) because \(z_i\) has only odd powers. For example
\(b_i=t_i^2+z_i/(1+t_i)^4\). A square plus \(z_i\) times a square is
available throughout the relevant function field by the basis argument below.

## The cut and the rank theorem

Take an even \(2\le c\le a-2\) and define the two function fields
\[
 L=\mathbb F_2(s_0,\ldots,s_c),\qquad
 R=\mathbb F_2(s_c,\ldots,s_{a-1}),\qquad K=\mathbb F_2(s_c).
\]
The separation rank of an element of \(LR\) is the smallest number of
products \(\ell r\), \(\ell\in L,\ r\in R\), summing to it. Arbitrary
rational functions on either side are allowed.

**Theorem.** Put \(d=2^h\), with \(h\ge1\). If
\[
 3^c\ge24696d^2,\qquad 3^{a-1-c}\ge8d^2,
\]
then \(U^{3+h}G_a\) has separation rank exactly \(d\).

### The fields are linearly disjoint

The extension from \(s_i\) to its right neighbor adjoins \(t_i\)
via \((1+t_i)^3=1+s_i\), and \(s_{i+1}=t_i^3\) recovers the neighbor.
Conversely \(b_i\) recovers \(t_i\) from the two neighbors. Starting
at any \(s_j\) the successive extensions to the right each have degree
three. At the place \(1+s_j=0\) its valuation is one. The cubic for
\(1+t_j\) is Eisenstein there, and \(1+t_j\) has valuation one at the
resulting totally ramified place. At that place
\(1+s_{j+1}=(1+t_j)(1+t_j+t_j^2)\) also has valuation one. This
continues by induction. In particular reversal
\[
 s_i\longmapsto1+s_{a-1-i},\qquad
 t_i\longmapsto1+t_{a-2-i}
\]
is an automorphism of the chain field. It takes the initial transcendental
element to a transcendental element and satisfies all the successive
irreducible cubic relations. It sends \(x_i\) to \(x_{a-i}\).

From \(s_c\) going left there are at most \(c\) cubic steps, so
\([L:K]\le3^c\). Every element of \(R\) has a Laurent expansion in
\(q^{3^c}\), while \(s_0\) has valuation one in \(q\). The first \(3^c\)
powers of \(s_0\), starting at exponent zero, are therefore independent
over \(R\). This proves \([LR:R]=[L:K]=3^c\), the claimed linear
disjointness. In particular the multiplication map \(L\otimes_K R\to LR\)
is an isomorphism, so ordinary matrix rank over \(K\) computes separation rank.

### Section matrix

Write \(s=s_c\) for this part of the proof. In either field \(E=L,R\)
the powers \(1,s,\ldots,s^{d-1}\) form a basis over the field \(E^d\)
of \(d\)-th powers. Their valuations are distinct modulo \(d\), since
\(3^c\) is odd. The dimension is \(d\) by
\([E^d:\mathbb F_2(s^d)]=[E:K]\). The same argument works with \(z_i\)
in the full field for \(d=2\).

Split the product for \(U^3G_a\) as \(A B\) at \(i=c\), putting \(b_c\)
on the right. Thus \(A\in L,\ B\in R\) and
\[
 A^8=x_0^4x_1x_c,\qquad B^8=x_a/x_c .
\]
Write \(A=\sum_{i<d}s^i A_i^d\), \(B=\sum_{j<d}s^j B_j^d\).
As \(U(s^k)=s^{\lceil k/2\rceil}\), we have
\[
 U^{3+h}G_a=\sum_{i,j<d} A_i H_{ij} B_j,\qquad
 H_{ij}=s^{\lceil(i+j)/d\rceil}.
\]
The matrix \(H\) has determinant \(s^{d-1}(1+s)^{d-1}\). Subtract
each preceding row from the next, working from bottom to top.
Row 1 then has only \(1+s\) in column 0. Each row \(2\le i<d\)
has only \(s+s^2\) in column \(d+1-i\), leaving \(s\) in column 1
of row 0 for the determinant. It remains to show independence of
the two families of coefficients.

### A short support window detects independence

Let \(S\in\mathbb F_2[[q^J]]\) have valuation \(J\) odd. Suppose
\(Y=\sum_{i<d} S^i Y_i^d\) is a Laurent series with first exponent \(n_0\).
If every residue modulo \(d\) occurs in the support of \(Y\) in
\([n_0,n_0+J)\), then the \(Y_i\) are independent over \(\mathbb F_2(S)\).

To see this, choose one such \(n\) per residue and put \(Q=q^J\).
Read each column \(S^iY_i^d\) at powers \(q^{n+kJ}\) as a Laurent
series in \(Q\) indexed by \(k\). This projection is linear over
\(\mathbb F_2((Q))\). In the projected \(Y_i^d\) only
\(k\equiv-nJ^{-1}\bmod d\) can occur. Multiplication by \(S^i\) raises
the first \(Q\)-index by \(i\). Thus the nonzero projected columns have
distinct initial indices modulo \(d\). Their sum starts at index zero
by the choice of the window, so none can have negative index, and
only column \(i\equiv nJ^{-1}\bmod d\) has constant one. The matrix
of projected series reduces to a permutation modulo \(Q\). Its columns
are independent, which implies independence of the \(Y_i\) by raising
any proposed dependence to the \(d\)-th power.

For \(A\), take \(J=3^c\) and \(S=s_c\). The leading exponent is
\((J+7)/8\). In the first \(J\) positions of \(A\) we may replace
\(x_c\) by \(q^J\) in \(A^8\), since its second term is \(q^{9J}\).
For every \(u\) coprime to 42, the coefficient of \(x_0^4x_1\)
at \(7u^2\) is one. Indeed the prime 7 splits in the Eisenstein ring
and occurs once. Every other prime has even exponent and 2,3 are absent.
The number of ideals of norm \(7u^2\) is twice an odd number, by unique
factorization. Each has two generators \(1\bmod2\), yielding the signed
pairs for \(X^2+3v^2=7u^2\). The residue \(7\bmod8\) forces \(X\)
twice an odd number and \(v\) odd. Dividing by four signs gives an odd
count, as in the [prime case](../folded-lambert/proof.md).

The odd squares modulo \(8d\) are exactly the residues \(1\bmod8\).
This follows by lifting an odd square root one bit at a time, toggling
bit \(j-1\) of the root to change bit \(j\ge3\) of its square.
For each desired residue of \((J+7u^2)/8\bmod d\), choose a root modulo
\(8d\) and impose \(u\equiv1\bmod21\) as well. We may take
\(1\le u\le168d\). Then \(7u^2\le8J\), so every witness lies in
the required window.

For \(B\), reverse the chain. Now \(B^8\) maps to \(x_0/x_{a-c}\).
Put \(J=3^{a-1-c}\) and \(S=s_{a-1-c}\). The reciprocal denominator
starts at exponent \(-3J\) with a gap of \(24J\) to its next term.
The exponents \((u^2-3J)/8\) with \(u\) odd and \(1\le u\le8d\)
therefore give all residues in the window starting at \((1-3J)/8\),
using \(u^2\le8J\). Under reversal the expansion uses \(1+S\)
instead of \(S\). Changing these basis powers is an invertible triangular
binary transformation, preserving independence. The rank theorem follows.

## Scope and checks

For \(m=332192808,\ a=209590328,\ k=13\), the integer \(2^m k-3^a\)
has 100,000,001 digits, is \(7\bmod24\), and meets the one-term
condition. With \(c=104795168\) and \(h=83048197\), the separation
rank after 83,048,200 sections is exactly **\(2^{83048197}\)**.
This is an intermediate-function bound. A direct computation of one
coefficient, a different representation, or cancellation in later
sections could bypass it. The example serves only to set the scale.

The [checker](check.py) verifies the chain identities through degree
8191, constructs support witnesses on both sides for \(d=2,\ldots,128\)
in powers of two, and checks full rank of the section matrices by
specializing \(s\) to a primitive cube root in \(\mathbb F_4\).
The large inequalities and digit count use 160-bit Arb intervals.
[Record](result.json)

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check.py
~~~
