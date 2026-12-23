# A determinant crossing formula for the whole remaining triangle

The [unshifted coordinate below \(28N\)](proth_diffusion_borrowtheta.md)
in the first candidate's calculation is \(1+\mathcal T(8T)\).
Here \(h=83\,048\,201,\ L=h+2,\ Y=2^L=512T\).
This note replaces the triangle by a quadratic expression on
paths of fractions. The [layer formula](proth_diffusion_fareylayers.md)
uses only one intermediate vertex. The [eight simultaneous
translations](proth_diffusion_fareycorrelate.md) then sum a full
bilinear part across every layer of the actual triangle.
[Crossing replay](proth_diffusion_fareycross.py)

## A positive determinant with two independent exchanges

For \(p=1,3,5,7\) consider positive odd \(a,b,c,d\) with
\[
 ab+cd=pY^2,\qquad Y\mid c+d,\qquad c\equiv1\bmod32 .
\]
Then \(\mathcal T(8T)\) is the XOR over these solutions of
\[
                 [a<b]\oplus[a=b,\ a\equiv3\bmod4].                \tag{1}
\]
Indeed the [positive product substitution](proth_diffusion_telescope.md)
with spacing \(8T=Y/64\) gives
\(c=32(n-j)+1,\ d=32(n+j)-1\). Conversely \(n=(c+d)/64\)
and \(j=n-(c-1)/32\) satisfy \(-n<j\le n\). The argument
of the two-square count is \(s=pY^2-cd\equiv1\bmod64\).
The usual two-square formula gives twice the number of positive
odd-first representations as
\(\sum_{ab=s}\chi_4(a)-[s\text{ square}]\), where \(\chi_4\)
takes values \(1,-1\) on \(1,3\bmod4\). Pair opposite divisors
using \(\chi_4(a)=\chi_4(b)\). After division by two modulo
two, the strict pairs and the possible diagonal give (1).

Put \(k=c/a\bmod Y\), so \(b\equiv k^2a\). Interchanging
\(a,b\) in the unrestricted tuple sends \(k\) to \(k^{-1}\).
Interchanging \(c,d\) sends it to \(-k\). The latter exchange
also reverses the sign of the class \(c\bmod32\). For \(Y\ge64\)
the [four exceptional residues](proth_diffusion_fareyfixed.md)
with \(k^2=1\bmod Y\) contribute one per height and zero combined.
The congruence \(k^2=-1\bmod Y\) is impossible.

In each remaining orbit of four choose a single \(k\).
Count **all** positive tuples at that \(k\) with
\(c\equiv\pm1\bmod32\), allowing either order of \(a,b\).
Each such tuple has exactly one exchange choice satisfying the
original \(c\) test and \(a<b\). A diagonal would force a fixed
residue. A convenient transversal is
\[
   k=1+gu,\qquad g=2^r,\qquad 2\le r\le L-2,\qquad
   W=Y/g,\quad 0<u<W,\quad u\equiv1\bmod4 .                    \tag{2}
\]
First choose the sign \(k\equiv1\bmod4\). Inversion preserves
\(r=\nu_2(k-1)\) and negates the odd quotient modulo four.

## Forms and sign changes

Use primitive columns \(V=(1,0)^\mathsf T,\ X=(k,Y)^\mathsf T\).
Let \(Q\) be any integral matrix of determinant \(p\), with
\(Q_{11}\) odd, writing \(Q(v,w)=v^\mathsf T Q w\).
Each tuple at the chosen \(k\) has a unique expression
\[
              [V,X]^\mathsf T Q[V,X]=
                  \begin{pmatrix}a&c\\-d&b\end{pmatrix}.
\]
For the converse construction, both off-diagonal entries
of \(Q\) are integral by the congruences. Its last entry has
denominator dividing \(Y^2\), and \(aQ_{22}\) is integral by the
determinant. Oddness of \(a\) suffices. The mark is
\(Q_{11}\equiv\pm k^{-1}\bmod32\).

All columns considered below have odd first and even second
entry. No pairing on these columns can be zero. For two ordered
pairs \(E,F\) of independent columns define \(I_Q(E,F)\) as the
XOR of the four negative-entry indicators in \(E^\mathsf T Q F\).
Take determinants of the two bases positive by negating columns
as needed. Such sign changes preserve the XOR. If it is one,
the diagonal product is positive and the off-diagonal product
negative, by the positive determinant. Their magnitudes sum to
\(p\det E\det F\), proving finiteness of the nonzero terms.

For the same pair in both positions, the sign XOR is unchanged
by negating or transposing \(Q\). A symmetric \(Q\) has zero
self XOR and a skew matrix is excluded by \(Q_{11}\) odd.
Every nonzero orbit has a unique choice making the diagonals and
the upper off-diagonal positive. Summing the self XOR over
nonsymmetric matrices modulo sign and transpose, keeping one
absolute \(Q_{11}\) class at a time, therefore counts exactly
the required tuples for \(E=F=[V,X]\). Denote the resulting
eight-bit mask by \(H(V,X)\). Bit \(j\) marks
\(\pm(2j+1)\bmod32\).

For any intermediate primitive \(Z\) of the same parity, put
\(E=[V,Z]\), \(F=[X,Z]\) when both pairs are independent.
Then
\[
 H(V,X)=H(V,Z)\oplus H(X,Z)\oplus B(E,F)\oplus S(E,F).            \tag{3}
\]
Here \(B\) sums \(I_Q(E,F)\) modulo overall sign, and \(S\)
is the restriction of that sum to symmetric matrices. Indeed
each endpoint sign cancels twice at an intermediate column,
so the sign XOR is additive on splitting either path. Expand
in both slots. The two cross terms for one transpose orbit
are the two choices of \(Q,Q^\mathsf T\) in \(B\). Symmetric
matrices enter \(B\) once and require removal by \(S\). This
last correction can affect even the selected bit.

## Direct computation on a path

Join any two allowed columns up to sign by edges of absolute
determinant two. From \((a,2i)\) with \(i>0\), take
\((b,2j)\) with \(aj-bi=1\), \(b\) odd and \(|j|<i\).
The possible \(j\) are spaced by \(i\), alternating the parity
of \(b\), and exactly one qualifies. This also holds at \(i=1\).
Walking toward smaller absolute second entry ends at \(V\).
There are no edges at equal absolute height, since the first
entries are odd. A cycle would have two descending edges at a
highest vertex. Thus the graph is a tree.

Choose determinant \(+2\) on each edge. For two edges
\(E=((a,2i),(b,2j))\), \(F=((u,2s),(v,2t))\), a crossing
up to overall sign is
\[
 E^\mathsf T Q F=\begin{pmatrix}A&\epsilon C\\-\epsilon D&B\end{pmatrix},
 \qquad AB+CD=4p,\quad A,B,C,D>0\ \text{odd},\quad \epsilon=\pm1.
\]
Every such row pulls back integrally. The first coefficient is
\[
 Q_{11}=Ajt+Bis+\epsilon(Dit-Cjs)
\]
and is odd because the two lower indices on each edge have
opposite parity. The off-diagonals are integral since the
numerators in the half-integral change of basis are even.
The remaining denominator divides four and disappears by
the determinant. There are 4, 24, 48, 80 positive rows before
choosing \(\epsilon\), in height order. For a self edge take
only \(\epsilon=1\). For a pair of distinct edges, write
\(E^{-1}F=(e,f;g,h')\). Symmetry of \(Q\) is equivalent to
\[
              Bg-Af+\epsilon(Ce+Dh')=0,
\]
by multiplying the displayed crossing matrix by \(F^{-1}E\).
Sum all self edges and all unordered pairs with this symmetric
subset omitted. Paths can still be long. The intermediate-column
identity (3) permits a different cut without listing edges.

## Independent checks

For \(Y=64,128\), the replay compared direct positive divisor
enumeration to the edge formula for all 384 masks over the four
heights. It checked 88 nonfixed representative orbits across
these heights and the eight full positive two-square counts in
the original triangle modulo two. The symmetric correction
changed the selected bit on 172 of the 384 slope-height checks.
At \(Y=512,\ k=125\) the four-height uncorrected mask is db
and the symmetric correction is 20 in hexadecimal. The selected
mask is 20. Independent divisor counts 10, 47, 84 and 128
give the corrected odd result.

The final low-priority single-thread M4 replay used 1.6623
internal CPU seconds, 2.14 seconds elapsed and 17,678,336
peak resident bytes. Pilots were additional, including one
uncompressed path scan at 8.13 user CPU seconds and a second
test at 9.81 user CPU seconds. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_fareycross.py
~~~
