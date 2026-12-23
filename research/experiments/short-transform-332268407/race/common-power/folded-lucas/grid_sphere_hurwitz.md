# A closed-word trace for the fixed ternary prime grid

One finite-field trace per new trit recovers every class at that
precision. At the actual exponent \(D=209590369\) I obtained 1,073
odd groups among **2,187** at depth eight. Through depth seven all
729 groups took **0.067058 CPU seconds**. A separate binary calculation
took 2.772766 seconds for the central answers through that depth,
a 41.35× difference in these runs. Both methods gave the same central
answers. The ratio measures the cost of the coarse parity calculation.

The [candidate and proof construction](grid_sphere_hurwitzproof.md)
requires a first answer at depth **104,795,170**. There the field
alone requires over \(2^{166096412}\) bits per general element, and the
explicit state vector over \(2^{332192824}\) bits. Increasing the
precision one level at a time cannot meet the prize budget using
this representation. The useful remaining question is whether the
single requested coefficient has a direct calculation that avoids
materializing the field.

[Field replay](grid_sphere_hurwitzfield.py) ·
[Field arithmetic](grid_sphere_hurwitzfield.cpp) ·
[Binary checks and matrix construction](grid_sphere_hurwitz.py) ·
[Binary kernel](grid_sphere_hurwitz.cpp)

## From the prime mark to a palindrome

Take an odd exponent \(D=2k+1\). For positive odd t prime to three
with \(N=4\cdot3^D-t^2>0\), one wants the parity of positive
solutions of \(x^2+2y^2=N\). The same bit counts positive solutions of
\[
                      3A^2+8b^2=N.                              \tag{1}
\]
Indeed \(N=11\bmod24\). In a solution of \(3A^2+2B^2=N\),
A is odd and B even. The ring of integers of \(\mathbf Q(\sqrt{-6})\)
has class number two, by the reduced forms \((1,0,6),(2,0,3)\).
Every ideal of norm N is nonprincipal by reduction modulo three.
Multiplying by the ramified nonprincipal ideal of norm two gives
a principal ideal with generator \(2B+A\sqrt{-6}\) up to sign.
Conversely every such generator gives an ideal of norm N by division
by the ideal over two. Conjugation pairs the ideals. The positive
count in (1) equals half the number of ideals of norm N.

As in the [original mark](grid_sphere_three.md#what-a-mark-means),
the ideal count is zero if an inert prime has odd multiplicity.
Otherwise it is the product of one plus the exponents of split primes.
In either field the positive count is odd precisely at
\(N=p s^2\) with p prime and \(\nu_p(s)\) even. For sufficiency
\(p=11\bmod24\) since \(s^2=1\bmod24\), so p splits in both fields.

In Hamilton quaternions with basis \(1,I,J,K\), set
\[
 U=I+J+K,\quad V=I-K,\quad \Omega=(1+U)/2,
 \quad H_0=1+I-K,\quad H_1=1-I+J,\quad H_2=1-J+K.
\]
The H's have norm three. Conjugation by \(\Omega\) cycles them,
and \(\Omega^3=-1\). Write \(\mathrm{tr}(G)=G+\bar G\).
For **all** length-D words G in the H's, take the absolute value of
\(\mathrm{tr}(G\Omega)\). The parity of its multiplicity at t equals
(1).

To see this, reflect the imaginary space in the plane spanned by U
and V. The reflection is an anti-automorphism fixing \(H_0,\Omega\)
and exchanging \(H_1,H_2\), since it reverses the cross product.
Reversing each word and exchanging the last two letters of the
alphabet preserves the trace by cyclicity. Only the reflection-fixed
words survive modulo two. Their product has the form
\(G=a+cU+bV\) for integers \(a,b,c\). Hence
\[
 a^2+3c^2+2b^2=3^D,\quad t'=a-3c,\quad A'=a+c,\quad
 (t')^2+3(A')^2+8b^2=4\cdot3^D.
\]
The first equation makes \(t',A'\) odd. There are exactly \(3^k\)
fixed words before grouping.

## Why the inverse exists

Use the following matrix embedding over the 3-adic integers with
\(l^2=-2,\ l=1\bmod3\).
\[
 a+bI+cJ+eK\ \mapsto\
 \begin{pmatrix}
 a+c-el & -b+cl+e\\
 b+cl+e & a-c+el
 \end{pmatrix}.
\]
It preserves norm as determinant, trace and multiplication, and is
invertible as a linear map modulo three. The letters reduce to
matrices with zero bottom row and top rows \((2,1),(2,2),(2,0)\),
respectively. They have common image line \(L=(1,0)\) and the three
other lines as distinct kernels. Every product has image L and kernel that of
its rightmost letter. The unit \(\Omega\) preserves L. Thus the
twisted trace is a unit.

Here integral means all four coefficients are integers (the Lipschitz
order). Every integral quaternion of norm \(3^D\) with image L
and kernel different from L modulo three is such a product up to
overall sign, uniquely. The kernel determines the last letter H.
The entries of \(G\bar H\) vanish modulo three since the image of
\(\bar H\) is the kernel of H. Therefore \(G\bar H/3\) is integral
and has norm \(3^{D-1}\). Its image contains L and it cannot kill L.
This preserves the condition at positive remaining length. At length
zero, the only integral quaternion units preserving L are \(1,-1\).

Given positive \(t,A,b\) in (1), take the sign \(t'=1\bmod3\),
choose \(A'=\pm A\) to agree with \(t'\bmod4\), and choose the sign
of b giving \(b=1\bmod3\), possible by (1). Put
\(a=(t'+3A')/4,\ c=(A'-t')/4\). Then \(a=b=1\bmod3\).
The matrix of \(G=a+cU+bV\) has lower row zero and upper left
entry \(2a\ne0\bmod3\). By the inverse just proved it comes from
a unique word up to product sign. Reflection fixes G, forcing the
word to be fixed by reversal and letter exchange. Conversely the
image condition on any fixed word gives \(a=b\ne0\bmod3\), so after
the overall sign normalization these same choices are forced.
This proves the multiplicity formula.

## Closed lines and the threefold reduction

For depth \(1\le d\le D\), put \(q=3^d\). Take line representatives
\((1,w)\) with \(3\mid w\bmod q\). When a matrix maps this column
to \(u(1,w')\), send the basis vector at w to the one at \(w'\)
weighted by the group element \([u]\) of
\(C_d=(\mathbf Z/q)^\times/\{\pm1\}\).
Work in the binary group algebra. The first coordinate is always a
unit on these lines, so composition multiplies the weights.

Write B for the sum of the three letter operators and O for the
operator of \(\Omega\). The histogram of mark parities is
\[
                          F_d=\mathrm{Tr}(B^D O).                 \tag{2}
\]
Indeed, for each word the matrix of \(G\Omega\) has determinant
zero modulo q and unit trace z. By Cayley–Hamilton its quotient by z
is an idempotent, with a rank-one image reducing to L.
This is the unique invariant line with unit multiplier, and its
multiplier is z. Thus taking the trace of the line action gives one
term for that word, with the required weight.

At \(d\ge2\), O permutes lines in triples. The fractional linear
action adds a fixed nonzero multiple of three to w modulo nine,
so \(w=0\bmod9\) gives one representative per triple. Also
\(O^3=1\) after identifying opposite units. Over a field with a
primitive cube root \(\omega\), split B by the three O eigenvalues.
This works because B commutes with O. The matrix of V is invertible
and preserves L. It conjugates O to its inverse and swaps the last
two letters while fixing the first, so the two nontrivial blocks
are similar. Their traces cancel in the untwisted sum, while
\(\omega+\omega^2=1\) in (2). In the untwisted word sum the same
swap cancels all words except \(H_0^D\). Its unit eigenvalue is
\((1+l)^D\). Consequently at any character \(\chi\),
\[
             \chi(F_d)=\chi((1+l)^D)+\mathrm{Tr}(T_\chi^D),     \tag{3}
\]
where \(T_\chi\) is the block at eigenvalue \(\omega\). The letter
\(H_0\) has characteristic polynomial \(X^2-2X+3\), which gives
the unit root used here.

## One primitive character gives the entire new row

Write \(n=3^{d-2}\). Four generates \(C_d\) of order \(3n\)
by \(\nu_3(4^{3^j}-1)=j+1\). Choose \(\chi(4)=X\) in
\[
              E=\mathbf F_2[X]/(X^{2n}+X^n+1),\quad \omega=X^n .
\]
This is a field, since two has order \(2n\) modulo \(3n\) by the
same valuation identity. A basis of the O block is indexed by
\(w=0\bmod9\), giving **n states**. For each H, apply it to a
representative and then apply \(\Omega\) exactly j times
(\(0\le j\le2\)) to return to a representative. If the total
multiplier equals \(\pm4^a\bmod q\), enter \(X^{a-jn}\) at the
destination. Indeed the final j steps multiply the eigenprojection
by \(\omega^j\). There are three entries per starting column before
combining duplicates.

For a target \(4^s\) up to sign, the field trace to \(\mathbf F_2\)
of \(X^{-s}\chi(F_d)\) is exactly the XOR of the desired bit and
its parent. The conjugates sum over the units modulo \(3n\).
Subtracting the sum over multiples of three from the full geometric
sum gives
\[
 \operatorname{Tr}_{E/2}(X^a)=[3n\mid a]+[n\mid a]\pmod2.
\]
In coordinates this reads the two positions \(s+n,s+2n\bmod3n\)
of the field element, padding the top third by zeros. Add the
known singleton in (3) in both rows. Start at depth one with its
only bit set. All positions at a given depth therefore share one
power calculation.

## Two independent calculations of the power trace

The [field method](grid_sphere_hurwitzfield.cpp) takes the first
\(2n\) terms of \((T_\chi^i)_{00}\). Division-free Berlekamp–Massey
returned order n at each tested depth. A sequence generated by an
n-dimensional map has recurrence degree at most n. With \(2n\)
terms this determines its minimal recurrence, and at full degree
it is the characteristic polynomial by Cayley–Hamilton. The code
requires this equality of degrees.

For the reversed recurrence \(P(z)=\det(1-zT_\chi)\) up to nonzero
scale, the positive power traces have generating function
\(zP'(z)/P(z)\) in characteristic two. To read coefficient D, put
\(R=zP'\). At each step retain the even or odd coefficients of RP
according to the low bit of D, halve the indices, square the
coefficients of P and halve D with rounding down. This follows by
multiplying numerator and denominator by P, since \(P^2\) has only
even powers. Divide the constant terms at the end.

The [binary method](grid_sphere_hurwitz.cpp) instead expands the
same matrix into dimension \(m=2n^2\) over the binary field. It uses
\(2m\) one-bit samples. At each tested depth through seven a projection
gave a squarefree polynomial of degree \(m-2n+1\) containing \(x+1\).
Since the matrix is E-linear, the multiplicity of one in its binary
characteristic polynomial is a multiple of \(2n\). Therefore adding
exactly \(2n-1\) more copies of \(x+1\) gives that polynomial.
All copies of one disappear from the binary power trace.

The remaining roots give the change in the central bit from the
nontrivial block. The singleton contribution at depth d is
\([3^{d-1}\mid D]\), since \(1+l=\pm4\bmod9\).
This is the power sum of the roots of \(x^{3^{d-1}}+1\). Combine
roots across depths by symmetric difference, implemented with
polynomial gcds. For the resulting monic squarefree polynomial P
of degree m, the bit equals
\[
                  [x^{m-1}]\, (x^D P'(x)\bmod P(x)),
\]
by interpolation. Its degree is also the **exact minimum binary
recurrence order** for the central bit as k varies with \(2k+1\ge d\).
Indeed each remaining nonzero root a contributes \(a(a^2)^k\),
and the squared roots are distinct. The corresponding Vandermonde
matrix is invertible even after shifting the starting k. This
establishes the listed orders only at the depths calculated.

## Measurements and verification

| d | Bins | Odd | Central bit | Binary projection order | Central order | Cumulative field CPU seconds |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | | 1 | |
| 2 | 3 | 1 | 0 | 1 | 3 | 0.000118 |
| 3 | 9 | 1 | 0 | 13 | 21 | 0.000205 |
| 4 | 27 | 9 | 0 | 145 | 183 | 0.000394 |
| 5 | 81 | 39 | 1 | 1,405 | 1,641 | 0.001012 |
| 6 | 243 | 129 | 1 | 12,961 | 14,763 | 0.005331 |
| 7 | 729 | 367 | 0 | 117,613 | 132,861 | 0.067058 |
| 8 | 2,187 | 1,073 | 1 | | | 2.903159 |

For an independent enumeration take \((t,y,x)=(1,-1,3)\) at level zero
and apply the three moves
\[
  (t-4y,2t+y,3x),\qquad(\pm x-4y,\pm2x+y,3t).
\]
Here \(t^2+2y^2+x^2=12\cdot9^k\), all coordinates are odd,
\(3\mid x\), and \(y=2t\bmod3\). At positive level the last
condition holds modulo nine by signs. For a child \((T,Y,X)\)
the inverse gives \((a,b,c)=((T+4Y)/9,(Y-2T)/9,X/3)\).
For each positive triple, fix the sign of Y relative to T by
\(Y=2T\bmod3\). The norm then forces \(Y=2T\bmod9\), so a and b
are integral. The parent norm and \(3\nmid T\) imply b and exactly
one of a,c are units modulo three. If a is a unit, the absolute
parent is \((|a|,|b|,|c|)\). The first move recovers the child since
\(T=a-4b\) being a unit forces \(b=-a\bmod3\). Otherwise the
absolute parent is \((|c|,|b|,|a|)\). For its signed representative
in the recursion, exactly one switch makes the sign of the first
input relative to b agree with that of a. The last output has the
required absolute value either way. Induction from the unique
absolute triple \((1,1,3)\) gives all triples exactly once.

* Direct positive square enumeration gave all 1,093 triples through
  level six and matched the alternate form parity. The uncompressed
  closed trace agreed at all 214 reduced bins checked.
* The field replay matched the independent rotations on 61 complete
  rows with 12,147 bin comparisons, including every depth-eight bin
  at \(D=23\). The independent finite graph also gave the same
  central recurrences through depth five, with additional checks
  using actual powers through level 59 at depths six and seven.
* At \(k=6,b=1\), five reads gave bits \(0,0,0,0,1\). The decoder
  selected \(j=3\) and proved **4,248,611** using norm 37. Both Lucas
  calculations and FLINT agreed.
* Two runs at \(D=209590369\) produced the same depth-eight histogram.
  Its SHA-256, stored as 411 little-endian bytes with bin i at bit i, is
  `07211b855a3c94c68e86791fd94f158d1c700e0198de8108261dc60bca7d3816`.
  The program prints the entire histogram. Each row projected exactly
  to its predecessor.

On the M4, the field replay used 1.882798 CPU seconds for controls
and 2.903159 for the actual exponent through depth eight. The
binary replay took 2.772766 CPU seconds through depth seven. Wall
times including compilation and controls were 6.03 and 5.64 seconds,
respectively, with Python peak resident sizes of 105,463,808 and
242,745,344 bytes. Both used one low-priority CPU thread. Initial
development experiments and other replays were additional.

The matrix for the first needed depth would have \(3^{104795168}\)
rows. Its characteristic polynomial has the same length scale. The
dense-field implementation and a direct materialization of the
transition table are both retired as full-size options. The current
direct comparison remains [165,480 T4 GPU-years](grid_inspector.md)
before confirmation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_hurwitzfield.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_hurwitz.py
~~~
