# Doubling a Farey word and extracting only the odd positions

## Protocol · 2026-12-19

Use the [single real cycle](quadratic_line_radius_strip_singular_grid_cmspindetpath.md)
for \(D=2^{K+1}\) and the [coprime sum](quadratic_line_radius_strip_singular_grid_cmspinprimjoin.md).
First test whether conjugating a basis removes the small-norm
comparison from the **full** sum. Next try to lift the word
at \(D\) to the word at \(2D\) by the four reduced matrices
of determinant two. Predict that one pass followed by
reflection suffices, and that only internal vertices of
two-letter emissions can have odd label. Seek direct formulas
for their two norms and signed label from the old triple.
Keep selection at five, both signs and all common factors.

For \(K=1,\ldots,5\) then \(6,\ldots,10\) lift to \(K+1\).
Check each word against a separate greedy walk, every odd
position and every complete signed divisor pair against
integer enumeration, and every signed child difference
against the spin words for the primitive count. Check the
coprime count modulo two, and try removing the selector,
the mixed emissions or the gcd. Reject an exact formula at
any discrepancy. For several successive lifts check whether
the input copy boundaries have distinct residual classes
after arbitrary unimodular row subtraction. Bound work for
this explicit procedure, leaving weighted quotients open.
Use tiny integers and a low-priority core.

## No real cutoff in the complete cycle

Use the notation of the [Farey cycle](quadratic_line_radius_strip_singular_grid_cmspindetpath.md).
The two columns in the basis \(1,D\sqrt2\) have norms
\(d,-e\), with \(d,e>0\), and their negative inner product
is \(z\), so \(de+z^2=2D^2\). At every odd \(z\) the
positive norm is one modulo eight and the other magnitude
is seven. The involution on columns
\((A,B)\mapsto(\bar A,-\bar B)\) preserves determinant,
orientation and the lattice, sending \(z\) to \(-z\).
It is a bijection on cycle vertices.

Consequently the full cycle at **\(z=1\bmod4\)** already
contains exactly one pair from each complementary split
of \(N=2D^2-z^2\). The first norm is the divisor one modulo
eight. For the selected labels \(\chi_{-40}(N)=1\), so
\(\chi_{-40}(d)=\chi_{-40}(e)\), and the common-factor
correction is symmetric. This removes the norm comparison
and its real clipping from the full sum. The earlier short
divisor omissions would require keeping \(\min(d,e)\)
for the cut. Here all the terms are included.

For exact parity alone one need only add one for each such
vertex with \(N=2,3\bmod5\) and \(\gcd(d,e)=1\), by the
[coprime formula](quadratic_line_radius_strip_singular_grid_cmspinprimjoin.md).
For its integer \(U\) keep the factor \(\chi_{-40}(d)\).
For integer \(R\) replace the gcd condition with the
[full product](quadratic_line_radius_strip_singular_grid_cmspindivstrip.md)
\(\prod_{p\mid\gcd(d,e)}(1-\chi_{-40}(p))\).
The signed addresses and the two child weights use only \(z\).

## A lift with four residual matrices

In this section \(A,B\) denote **letters**, acting from the
right. Set
\[
 A=\begin{pmatrix}1&1\\0&1\end{pmatrix},\quad
 B=\begin{pmatrix}1&0\\1&1\end{pmatrix},\quad
 H=\begin{pmatrix}2&0\\0&1\end{pmatrix},\quad
 J=\begin{pmatrix}1&0\\0&2\end{pmatrix},\quad
 C=\begin{pmatrix}2&0\\1&1\end{pmatrix},\quad
 E=\begin{pmatrix}1&1\\0&2\end{pmatrix}.
\]
Write \(W_D\) for the greedy cycle word starting at the
identity and \(G_D\) for its product. In terms of
\(U_n+V_n\sqrt2=(3+2\sqrt2)^n,\ n=D/2\), we have
\[
 G_D=\begin{pmatrix}U_n&2D V_n\\ V_n/D&U_n\end{pmatrix},
 \qquad G_{2D}=H G_D^2 H^{-1}.
\]
These words are unique by subtraction of the larger column.
Reflection in the anti-diagonal is an anti-involution
fixing \(A,B,G_D\) and interchanging \(H,J\). Thus \(W_D\)
is a palindrome.

Process **one** copy of \(W_D\) starting at \(H\).
Each entry is (emission, next residual), with \(1\) the
empty emission. If the current residual is \(R\), input
letter \(a\), output \(w\) and new residual \(S\), the
identity is \(Ra=wS\).

| Residual | \(A\) | \(B\) |
|---|---|---|
| \(H\) | \(AA,H\) | \(1,C\) |
| \(J\) | \(1,E\) | \(BB,J\) |
| \(C\) | \(AB,J\) | \(B,H\) |
| \(E\) | \(A,J\) | \(BA,H\) |

Each identity follows by multiplication. The final
residual is \(E\). Indeed the rows of \(HG_D\) modulo two
span the line of \((1,1)\), since \(U_n,V_n/D\) are odd.
Only \(C,E\) have that row space and \(W_D\) ends in \(A\)
by column dominance, ruling out \(C\).

Let \(P\) be the emitted word, with products identified
with words. We have \(HG_D=PE\). Reflecting gives
\(G_DJ=AH\,\mathrm{rev}(P)\) since the reflection of
\(E\) is \(AH\). Then \(EA=AJ\) and \(JH=2I\) give
\(EG_D=A\,\mathrm{rev}(P)H\). Hence
\[
             \boxed{W_{2D}=P A\,\mathrm{rev}(P).}
\]
Reflection of the cycle sends the vertex at position \(t\)
to that at \(|W_{2D}|-t\bmod |W_{2D}|\). In fact the
column involution above conjugates each letter to its
inverse, fixes the starting vertex, and the word is a
palindrome. The initial label is zero. The vertices at
positions 1 through \(|P|\) therefore contain one of each
pair \((d',e',\pm z')\) with odd \(z'\). Choose the sign
one modulo four to get the full signed contribution.

### Pulling an odd position back to the input edge

At a boundary, write the input basis matrix as \(F\) and
output matrix as \(F'=HF R^{-1}\). The top row of \(F'\)
has one even entry by the four explicit inverses, and the
other must be odd by unimodularity. The label is even since
it is minus the product of those entries modulo two.
Thus only a two-letter emission has an eligible vertex.
Its interior vertex has both top entries odd, since the
first letter adds the odd entry to the even one in all
four cases.

If \((d,e,z)\) are the form data **before** the input
letter, the data for this interior vertex, prior to choosing
the signed representative, are as follows.

| Emission | \(d'\) | \(e'\) | \(z'\) |
|---|---:|---:|---:|
| \(AA\) | \(d\) | \(4e+4z-d\) | \(2z-d\) |
| \(BB\) | \(4d-4z-e\) | \(e\) | \(2z+e\) |
| \(AB\) | \(d-e+2z\) | \(e-d+2z\) | \(-d-e\) |
| \(BA\) | \(d-e-2z\) | \(e-d-2z\) | \(d+e\) |

Indeed \(H\) scales the form by four in changing \(D\)
to \(2D\). In old column coordinates \(u,v\), multiply by
\(2R^{-1}\) and then by the first emitted letter. The four
pairs are \((u,u+2v),(2u+v,v),(u-v,u+v),(u+v,v-u)\).
Taking norms and negative inner products gives the table.
In particular one can accumulate the desired sum directly
while reading \(W_D\), with no storage of the lifted word.

## What the recursion costs

A literal last pass at the production height still reads
\(W_{2^K}\), longer than \(2^K\) letters by the size of its
returning unit. Even allowing one letter per T4 operation
cannot buy that pass in one year. The four residual matrices
enable a one-level transformation. They do not bound the
number of possible residuals when composing many levels.

For example take \(m\) levels at once, with \(Q=2^m\).
The direct conjugation uses \(Q\) copies of \(W_D\).
At boundary \(t\), \(0\le t<Q\), the matrix
\(\operatorname{diag}(Q,1)G_D^t\) has row span modulo \(Q\)
generated by \((V_{tn}/D,U_{tn})\). Subtracting any
unimodular output prefix on the left preserves this row
module. Its slope \(V_{tn}/(D U_{tn})\) has pairwise
differences of valuation \(v_2(t-t')\), by the unit
subtraction identity and \(v_2(V_b)=1+v_2(b)\) for positive
\(b\). Hence there are **\(2^m\) distinct residual classes**
already at these boundaries. This applies to explicitly
caching the residual matrices of the concatenated lift.
It leaves open a recurrence for the weighted sum that
identifies many of those states or uses the reflection.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinwordlift.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinwordlift.py)
checked eight matrix identities and 5,110 residual classes.
The two ranges used 37,862 input letters and matched 81,794
lifted letters. There were 9,032, 4,940, 509 and 499 odd
interior records from \(AA,BB,AB,BA\) respectively. Of
8,978 selected records, 3,247 used the larger positive
norm and 362 had a common prime. Independent enumeration
matched every signed divisor pair, all 4,092 spin words,
5,787 labels and 8,174 parent differences. Removing the
selector changed 997 labels and dropping the mixed emissions
changed 511. Dropping the gcd produced 104 wrong parity bits.
Independent review checked the complementary orientation
and the residual row invariant. Cost **.24 M4 CPU seconds**,
.25 wall, 36,798,464 bytes peak RSS. No production powers,
prime searches, accelerator or cloud use.
