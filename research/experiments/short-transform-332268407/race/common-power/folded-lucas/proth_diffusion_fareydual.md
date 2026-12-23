# Changing the orientation of an entire slope class

Take \(h\ge7\) and \(p=1,3,5,7\). In the
[strict divisor calculation](proth_diffusion_unfold.md), temporarily
allow **both** inequalities on \(v\). For every positive solution
\[
 i^2+mv=p4^h,\qquad v-4m\equiv\pm1\bmod32
\]
define \(a\) by \(0\le a\le2^{h-1}\),
\(2i/v\equiv\pm a\bmod2^h\). All \(a\) are even.
After summing the four heights, the parity at each slope is
\[
 \boxed{\begin{cases}
 1 & a=0\text{ or }2^{h-1},\\
 [\,\operatorname{oddpart}(a)\equiv\pm3\bmod8\,] & \text{otherwise}.
 \end{cases}}                                                    \tag{1}
\]
This handles any union of slope classes. The unrestricted parity is
one. Consequently the coordinate \(1+\sum_p F_p(h)\) is exactly
the parity of the **opposite side** \(v<4m\). The separate strict
counts are still open. [Replay](proth_diffusion_fareydual.py)

## Two new cuts of the positive tree

Use \(S_\ell,H_k\) from the [four-height formula](proth_diffusion_fareywall.md).
In each triple write \(D=x+y,\ E=y+z,\ q=y/D\bmod16\).
The coordinate above equals either of
\[
\begin{split}
 &\bigoplus_{\substack{S_h\\y<z}}\left(
   H_1+[q\in\{6,10\}]+[D\bmod16\in\{9,13\},\ q\not\equiv4\bmod8]\right),\\
 &\bigoplus_{\substack{S_{h-1}\\y<z}}\left(H_2+[y\equiv4\bmod8]\right).
\end{split}                                                      \tag{2}
\]
The three mixed-row lists for \(k=1,2,3\) have sizes 80, 202, 502.
Before residue filtering, relative to the number of nodes in
\(S_{h-2}\), the three full scans visit about 320, 404, 502 rows
per node respectively. This change of cut retains exponential growth.

## Two adjacent sign tests

Put \(P=2^\ell,\ k=h+1-\ell\) and
\[
 G=\begin{pmatrix}D&y\\ y&E\end{pmatrix},\qquad
 Q_0=\begin{pmatrix}A&s\\ s&C\end{pmatrix},\qquad
 \rho=\operatorname{tr}(GQ_0).
\]
Assume \(G\) is positive definite integral with \(D\) odd, \(y\) even
and \(\det G=P^2\), \(\ell\ge3\). Take all integral symmetric
\(Q_0\) of determinant \(-p4^k\). For a primitive column \(t\)
congruent to \((1,0)\bmod2\), count the forms with
\(Q_0(t)>0,\ \rho<0,\ \rho\) odd. Here \(Q_0(t)=t^\mathsf{T}Q_0t\).
Record the eight parities in a mask, bit \(j\) for
\[
                 \rho/D\equiv\pm(2j+1)\bmod32,\qquad 0\le j<8 .
\]
Write the mask as \(J(t)\). For \(t=(1,0)\) this is the row rule
of \(H_k\) before selecting an offset, since \(B=A+C+2s\).
The sum is finite. Complete \(t\) to a unimodular basis. In that
basis the positive first coefficient and the off-diagonal entry
are both bounded by the first square identity in the
[interval calculation](proth_diffusion_fareycap.md).

Choose an even integer lifting \(q=y/D\bmod32\). Subtracting \(q\)
times the first row and column from the second normalizes \(G\)
modulo 32 to \(\operatorname{diag}(D,0)\), since \(DE-y^2=P^2\).
In detail, for \(U=\left(\begin{smallmatrix}1&0\\q&1\end{smallmatrix}\right)\)
replace \(G,Q_0,t\) by \(U^{-1}GU^{-\mathsf T},U^\mathsf TQ_0U,U^{-1}t\).
Henceforth in these normalized coordinates a mark is the absolute
odd class of \(Q_0(1,0)\).

Only the **difference** between two sign orientations is needed.
On a pair of opposite forms \(\pm Q_0\) it is one exactly when
the signs differ. The trace is odd, so it cannot be zero.
Consider two neighboring primitive columns of determinant \(\pm1\)
on which the form takes odd values. Their second coordinates are
one even \(e\) and one odd \(o\) whenever one column is congruent
to \((1,0)\bmod2\). Specify that column first. Orient the form
to have its first value positive and the second negative. Its
matrix in this basis is then
\(\left(\begin{smallmatrix}A&s\\s&-b\end{smallmatrix}\right)\)
with \(A,b>0\) odd and \(Ab+s^2=p4^k\).
The coordinates of \((1,0)\) in the basis are \(\pm(o,-e)\).
Thus the discrepancy at this edge is the mask
\[
 R(e,o)=\bigoplus_{A,b,s}
        \mathrm{bit}\left(Ao^2-2seo-be^2\right),                  \tag{3}
\]
where \(\mathrm{bit}(w)\) places a one in the position for
\(\pm w\bmod32\). The mask depends only on \(e,o\bmod16\).

## Four edges and a potential

Take \(t=(a,e)\), \(u=(b,o)\), with \(a\) odd, \(e\) even and
\(\det(t,u)=\pm1\). The two even-second-coordinate endpoints are
\(t,t+2u\). Their form values are odd. Exactly one of \(u,t+u\)
has odd value because evaluation modulo two is linear.
For each form, passing through that one intermediate column adds
two sign changes modulo two. Summing gives
\[
 J(t)+J(t+2u)=R(e,o)+R(e+2o,o)+R(e,e+o)+R(e+2o,e+o).             \tag{4}
\]
Every primitive column with odd first and even second coordinate
is connected to \(\pm(1,0)\) by these steps. For \(e>0\) choose
\(-e<o<0\) with \(ao\equiv1\bmod e\), then \(b=(ao-1)/e\).
The new second coordinate has smaller absolute value. Negating
both coordinates preserves the tests.

The right side of (4) is precisely the difference of the following
potentials at its endpoints. Masks are hexadecimal, with zero
in every unlisted case.

| \(k\) | \(p\) | condition on \((a,e)\) | potential |
|---:|---:|---|---:|
| 1 | 1 | \(8\mid e,\ a\equiv\pm3\bmod8\) or \(e\equiv\pm6\bmod16\) | ff |
| 1 | 1 | \(e\equiv4\bmod8\) | c3 |
| 1 | 3 or 5 | \(e\equiv4\bmod8\) | 66 |
| 1 | 7 | \(e\equiv4\bmod8\) | ff |
| 2 | 1 | \(e\equiv4\bmod8\) | ff |

For \(1\le k\le4\) the replay verifies (4) against this table
by enumerating \(a,e,b\bmod16\) with \(a\) odd, \(e\) even and
\(o=(eb\pm1)/a\bmod16\). At \(k=4\) every edge mask itself
vanishes. The [reversal recursion](proth_diffusion_fareywall.md)
propagates this to all larger \(k\) separately at each height
and offset, since it preserves \(p\) and the absolute trace.
To apply it to (3), use the signed basis whose columns correspond
to the two odd endpoints, changing the second basis vector to
their difference. In the new Gram matrix the first or second
vertex weight is odd and the third is even. Exchange the first
two if needed. The transformed odd norm remains one modulo four
for actual Gaussian lattices, since its real coordinate is odd
and imaginary coordinate even. More generally negating all
weights sends any odd norm three modulo four to one modulo four
and preserves absolute marks. The two signed substitutions in
the recursion preserve the determinant condition. Thus the zero
table applies throughout.

In particular \(J(t)\) differs from the value at any other allowed
column by the XOR of their two potentials in normalized coordinates.
For \(k\ge3\) all such orientations give identical parities.

## Applying the two coordinate axes

With \(P=2^\ell\), fix an even slope \(0<a<P/2\).
Use the columns of \(M=\left(\begin{smallmatrix}1&0\\a&P\end{smallmatrix}\right)\)
as a basis of the lattice \(v\equiv au\bmod P\). Write
\(G=M^\mathsf T M,\ Q=M Q_0 M^\mathsf T\).
Then \(\operatorname{tr} Q=\rho,\ \det Q=-p4^{h+1}\), and
\(Q_{12}\equiv aQ_{11}\bmod P\).
Conversely any integral matrix with this determinant and congruence
and with odd \(Q_{11}\) pulls back integrally. For the last
entry use
\[
 Q_{11}(Q_{22}-2aQ_{12}+a^2Q_{11})
             =\det Q+(Q_{12}-aQ_{11})^2\equiv0\bmod P^2 .
\]

With \(\rho<0\), the condition \(Q_{11}>0\) gives
\((Q_{11},Q_{22})=(v,-4m)\), so \(v<4m\). The condition
\(Q_{22}>0\) gives \((-v,4m)\), so \(v>4m\).
Here \(v,m>0\), since \(Q_{12}\) is even and \(Q_{22}\)
is divisible by four. In both cases \(i=|Q_{12}|/2\) and
\(i^2+mv=p4^h\). Exactly one sign of \(Q_{12}\) is selected
by the lattice for a given positive solution of slope \(\pm a\),
since the two slopes are distinct. The two primitive columns of
these axis tests are \((1,0)\) and \((a/g,P/g)\), where
\(g=\gcd(a,P)\). For \(\ell\ge5\), \(G\) is already normalized
modulo 32, with \(D=1+a^2\). The first potential vanishes.

Now set \(\ell=h,\ k=1\). Summing the four potentials gives ff
for \(8\mid P/g,\ a/g\equiv\pm3\bmod8\). At \(P/g=4\) it gives
3c, which excludes offset one since \(D\equiv1\bmod32\)
at \(a=P/4\). This proves the nonexceptional part of (1).

For \(a=0,P/2\), write \(i=2^{h-2}w\) with \(w\) even or odd,
respectively. Then \(w^2<16p\) and \(v\) is an odd divisor of
\(16p-w^2\). Here \(32\mid4m\), and these solutions all have
\(v<4m\). The two raw masks for \(\rho\bmod32\) are

| \(p\) | 0 | \(P/2\) |
|---:|---:|---:|
| 1 | 03 | 8e |
| 3 | 23 | db |
| 5 | 60 | bd |
| 7 | 55 | a5 |
| XOR | 15 | 4d |

Both contain bit zero. Over the other slopes, for each
\(1\le j=\nu_2(a)\le h-4\), the allowed odd parts below
\(2^{h-1-j}\) include an even number in the two marked classes
modulo eight. At \(j=h-3\) the lone hit is three. This gives the
claimed total parity one.

## Back to the reduced lattice and its angles

By the [lattice correspondence](proth_diffusion_farey.md) the
distinct triples of \(S_\ell\) represent the nonexceptional
slopes modulo \(P\), up to sign. Indeed the horizontal period
\(d'=P/g\), vertical step \(g\), and generator \((-u,g)\)
give \(a/g\equiv-u^{-1}\bmod d'\). The case \(d'=2\) is
the equal-even root and \(d'=1\) is rectangular.

Take reduced Gaussian basis vectors \(\beta,\gamma\) with
\(|\beta|^2=D,\ |\gamma|^2=E,\ \overline\beta\gamma=y+\mathrm iP\).
The real part of \(\beta\) is odd, its imaginary part even,
and both parts of \(\gamma\) are even. Use those vectors in \(M\).
For a row let
\[
 Z=A\beta^2+2s\beta\gamma+C\gamma^2,\qquad
 |Z|^2=\rho^2+4p(P2^k)^2 .
\]
In fact \(Z=Q_{11}-Q_{22}+2\mathrm iQ_{12}\). Thus each row
specifies a Gaussian norm representation. It determines its
lattice by \(a\equiv Q_{12}/Q_{11}\bmod P\).
For \(\lambda=\gamma\) or \(\beta\) and \(I=A\) or \(C\)
respectively,
\[
            2P^2 I=\rho|\lambda|^2-\operatorname{Re}
                         (Z\overline\lambda^{\,2}).
\]
For negative trace the angular test for \(I>0\) centers
\(\arg Z\) at \(\pi+2\arg\lambda\), with half-width
\(\arctan(2\sqrt p P2^k/|\rho|)\). The two ambient diagonal
conditions correspond to vertical and horizontal directions.
Both diagonals can be nonpositive when an inclined orientation
is positive. The endpoint potential sums these changes of sign.

For the \(Q_{11}\) orientation in the reduced basis take
\(t=(b,c)=(\operatorname{Re}\beta,\operatorname{Re}\gamma)\).
Its coordinates have gcd one, since the gcd divides \(P\) and
\(b\) is odd. Normalization sends it to \((b,c-qb)\), with
\(Dc-yb=-P\operatorname{Im}\beta\), so its second entry is zero
modulo 32 at both cuts in (2). The original orientation is
\((1,-q)\). At \(k=1\) the first potential is ff exactly when
\(b\equiv\pm3\bmod8\), equivalent to \(D\equiv9,13\bmod16\).
The second is ff at \(q\equiv\pm6\bmod16\) and 3c at
\(q\equiv4\bmod8\). At the latter positions the selected
offset \(\pm D^{-1}\bmod32\) is in 3c exactly for
\(D\equiv9,13\bmod16\). At \(k=2\) the only correction is
\([q\equiv4\bmod8]=[y\equiv4\bmod8]\).
The omitted slopes at the first cut together give zero. At the
second cut the additional omitted slope \(2^{h-2}\) from the first
cut gives zero by (1) and only has \(v<4m\) solutions, since
\(2^{h-3}\mid i\) implies \(4m^2\ge2^{4h-10}>p4^h\).
This proves both formulas (2).

## Independent checks

The replay tested 32,768 four-edge identities and 288 direct
sign changes on actual Gram matrices. It enumerated 43,409
original positive triples at \(h=7,8,9\) and checked 1,532
complete slope masks. Both new cuts agreed with these direct
totals and with the previous \(H_3\) cut at \(10\le h\le13\).
Using the \(H_3\) cut at \(h=8\) in an exploratory check gave
a different bit outside its stated range.

A low-priority single-thread replay used 0.2698 internal CPU
seconds, 0.56 elapsed seconds and 41,107,456 bytes peak resident
memory. GPU and Colab use was zero.
Exploratory calculations were additional.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareydual.py
~~~
