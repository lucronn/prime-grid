# Ambiguity bound for triples of labels

Of the \(\binom{5,262,516}{3}\) triples of distinct eligible labels, fewer
than **0.7861%** have a different triple in \([0,2^{26})\) with the
same residue multiset at every [histogram modulus](proth_eta_histogram.md).
This is a deterministic count. The competing labels may be ineligible.
It also applies to equal parity tables whenever the triples have equal
sums. A row with three odd bins gives all residues. For a single odd
bin \(t\), the other two residues both equal \((S-t)/2\bmod q\), using
the sum \(S\) and odd modulus \(q\). In particular, if the product of
the three-bin moduli exceeds \(3\cdot 2^{26}\), these rows determine
the sum by Chinese remaindering.

[Integer replay](proth_eta_alias.py)

## From permutations to a small determinant

Write \(T=2^{26}\), \(L=5,262,516\), and
\(P=5\cdot7\cdot9\cdot11\cdot13\cdot19\cdot23\cdot29\cdot31\cdot37
\cdot41\cdot43=1,154,361,293,970,885\).
The moduli are pairwise coprime. If the triples \(x,a\) agree in every
multiset then they have the same sum \(S\), since \(P>3T\).
They also agree modulo \(P\) in their second elementary symmetric
function \(e_2\). If they share a label, cancel it. The remaining
pairs have the same sum and congruent products modulo \(P\), hence
their squared differences agree modulo \(4P>T^2\). The pairs are
then identical. Thus different triples are disjoint.

Label both triples by indices in \(\mathbb Z/3\). For each modulus,
choose a permutation matching the residues. It takes one of the six
forms \(j=i+k\) or \(j=l-i\). Let \(r_k,s_l\) be the products of
moduli assigned to the corresponding groups, with empty product one.
Each of the nine differences occurs once in
\[
 E_{kl}=x_{k-l}-a_{-k-l}.
\]
The matched indices here are at the intersection of the two permutations.
Thus \(r_k s_l\mid E_{kl}\), all entries are nonzero and every row
and column sums to zero.

Put \(N(x)=S^2-3e_2(x)\). For a sorted triple with offsets \(0,d,D\)
from its minimum, \(N=D^2-d(D-d)<T^2\). Direct expansion gives
\[
 E_{00}E_{11}-E_{01}E_{10}=e_2(a)-e_2(x),\qquad
 \|E\|_F^2=2(N(x)+N(a))<4T^2 .
\]
The minor is a multiple of \(P\) with absolute value below
\(T^2/3<2P\).

## A pair of plane lattices

For \(r=(r_0,r_1,r_2)\) define
\[
 \Lambda_r=\{u\in\mathbb Z^3:\ \textstyle\sum u_i=0,\ r_i\mid u_i\},
 \qquad d_r=\sqrt3\,r_0r_1r_2 .
\]
Its basis in the first two coordinates, writing \((a,b,c)=r\), is
\((ac,0),(-at,b)\) where \(t=b a^{-1}\bmod c\) (zero for \(c=1\)).
Indeed, for a given second coordinate \(by\), the first coordinate
divided by \(a\) must be \(-ty\bmod c\). The projected determinant
has magnitude \(abc\), and the map \((x,y)\mapsto(x,y,-x-y)\)
multiplies areas by \(\sqrt3\). Thus \(d_r\) is the covolume.

Take Gauss-reduced bases \((u,U)\) and \((v,V)\) for
\(\Lambda_r,\Lambda_s\). There are unique integers \(A,B,C,F\) with
\[
 E=Auv^\top+B uV^\top+C Uv^\top+F UV^\top.
\]
Indeed, column \(l\) divided by \(s_l\) belongs to \(\Lambda_r\)
by coprimality, so its original coefficients in \(u,U\) are multiples
of \(s_l\). The two coefficient rows each sum to zero by independence,
and therefore belong to \(\Lambda_s\). Taking projected determinants
now gives \(|AF-BC|\le1\), since the projected basis determinants
multiply to \(\pm P\).

In orthonormal coordinates in the two planes write
\[
 (u,U)=\sqrt{d_r}
 \begin{pmatrix}\alpha&\rho\alpha\\0&1/\alpha\end{pmatrix},\qquad
 (v,V)=\sqrt{d_s}
 \begin{pmatrix}\beta&\sigma\beta\\0&1/\beta\end{pmatrix}.
\]
Reduction ensures \(\|u\|\le\|U\|\) and
\(2|u\cdot U|\le\|u\|^2\). The angle has sine at least \(\sqrt3/2\)
so \(\alpha^2,\beta^2\le2/\sqrt3<M=7/6\). In these coordinates
\(E/\sqrt{d_r d_s}=E/\sqrt{3P}\) has matrix
\[
 \begin{pmatrix}
 \alpha\beta(A+\sigma B+\rho C+\rho\sigma F)&
 (\alpha/\beta)(B+\rho F)\\
 (\beta/\alpha)(C+\sigma F)& F/(\alpha\beta)
 \end{pmatrix}
\]
of Frobenius norm below \(h=7/3\), since \(2T/\sqrt{3P}<h\).

## Counting matrices

For **nonzero \(F\)**, \(|F|<hM<3\).
Twice the absolute product of the right-hand entries is below \(h^2\).
Consequently
\[
 |B+\rho F|< h^2 M/(2|F|),\qquad
 |C+\sigma F|< h^2 M/(2|F|),
\]
using the bottom row for the second bound.
Each interval contains at most seven integers for \(|F|=1\) and
four for \(|F|=2\). Choosing \(AF-BC\) from \(-1,0,1\) fixes \(A\).
This gives at most \(6(7^2+4^2)=390\) matrices per assignment.

For **\(F=0\)** define \(J_r=1/\alpha^2\) if \(u\) has all entries
nonzero and zero otherwise. Define \(J_s\) likewise using \(v,\beta\).

* If \(B\ne0\) and \(u\) has all entries nonzero, there are at most
  \(2h\beta/\alpha\) choices of \(B\), three choices of \(C\) since
  \(|BC|\le1\), and \(1+2h/(\alpha\beta)\) choices of \(A\). The
  product is at most \((6hM+12h^2)J_r\).
* Swapping sides gives \((6hM+12h^2)J_s\) for \(C\ne0\) and all
  entries of \(v\) nonzero. Together these cover every matrix with
  \(B\) or \(C\) nonzero. A zero coordinate of \(u\) would require
  \(C\ne0\) and all entries of \(v\) nonzero to avoid a zero in that
  row. The same argument holds for \(v\).
* If \(B=C=0\), both \(u,v\) must have all entries nonzero. There
  are at most \(2h/(\alpha\beta)\le h(J_r+J_s)\) nonzero choices of \(A\).

Altogether the \(F=0\) count is at most
\((6hM+12h^2+h)(J_r+J_s)=84(J_r+J_s)\).

## Summing assignments

For \(J_r\) the three choices on the opposite side all have the same
effect. Name the first occupied group on this side in three ways,
the second in two and the third in one. Permuting coordinates
transports the reduced basis, so one may make the same basis choice
within each orbit even in a tie. This leaves 2,798,251 cases, with
weights summing to \(6^{12}\).

The replay reduces the two basis vectors by swapping to put the shorter
one first and subtracting the nearest integral multiple whenever the
dot product violates the reduction condition. Each subtraction strictly
decreases the second squared length. If \(a\ge2bc\), then
\((0,bc,-bc)\) is shorter than any vector with first coordinate nonzero,
so the score is zero. This shortcut also applies after permuting the
coordinates. A reduced first vector is shortest since
\(\|pu+qU\|^2\ge(p^2-|pq|+q^2)\|u\|^2\).

For each nonzero score the replay rounds
\(173206\,abc/\|u\|^2\) up to an integer, bounding \(10^5J_r\)
since \(173206>10^5\sqrt3\). The weighted sum is 271,940,986,601,070.
Dividing by \(10^5\cdot6^{12}\) gives a mean below \(5/4\). The
same bound holds for \(J_s\) by symmetry. Hence the average matrix
count is at most \(390+2\cdot84\cdot5/4=600\).

Each matrix determines both ordered triples up to common translation,
and the first eligible label has at most \(L\) choices. Every ambiguous
eligible triple contributes at least \(3!^2\) orderings of itself and
one competing triple. Even if a row admits several matchings this
gives the upper bound
\[
 \frac{600\cdot6^{12}L}{36\binom L3}
 =\frac{190922531195289600}{24290071311658863060}
 <0.007861 .
\]

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_alias.py
~~~
