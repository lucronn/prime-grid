# Testing an elliptic trace by a grid of small maps

For the eight [Gaussian cases](cm_coverage.md), the trace condition in the [cofactor certificate](cm_certificate.md) can be expressed as a commutation test on six copies of the curve. I implemented the complete grid of local lattice checks on small supersingular examples, including two cases with known factors removed. The model includes the cost of exact lattice arithmetic on these examples. Extending it to a modulus of unknown primality would also require constructing and verifying the corresponding maps of abelian varieties.

At \(p=332196427\), the explicit grid has **110,354,466,111,566,329 squares** for a single candidate. A year would require over 3.49 billion checks per second, even with construction free. Below I give a lower bound for local proofs of this particular identity. The result directs the search toward global tests and arithmetic that helps select a candidate.

[Matrix and Smith checks](cm_reflection.py) · [Grid implementation](cm_grid.py)

## Turning the trace into an equality

Use \(q=2^p\), \(E:y^2=x^3+x\), \(i(x,y)=(-x,iy)\), and an endomorphism \(F\) of degree \(q\). Work fiberwise, with the product polarization and adjoint denoted by \(\dagger\). Also require the original differential and \(\operatorname{tr}(Fi)=0\) conditions. The latter means \(Fi=-(Fi)^\dagger\). For a cyclic two-power kernel one can compare those chains through the unique intermediate subgroups and check the terminal isomorphism.

Put \(t=\operatorname{tr}F\). Reject odd trace by checking the matrix trace on \(E[2]\). Define
\[
 J=F-[t/2],\qquad
 U=\begin{pmatrix}t/2&J\\J&t/2\end{pmatrix}.
\]
This notation describes the map without needing to know \(t\). With \(H=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\),
\(2U=H\operatorname{diag}(F,F^\dagger)H\). It has integral half because \(F+F^\dagger=[t]\). In particular \(U^\dagger U=qI\).

Take Gaussian integers \(u,v\) with \(|u|^2+|v|^2=q-1\), possible by four squares, and set
\[
 B=\begin{pmatrix}u&-\bar v\\v&\bar u\end{pmatrix},\quad
 L=\begin{pmatrix}I&-B\\B^\dagger&I\end{pmatrix},\quad
 G=\operatorname{diag}(U,L).
\]
Then \(G^\dagger G=qI\). Set \(a=e_1-e_3,\ b=e_1+e_3,\ A=I-aa^\dagger,\ R=I-bb^\dagger\). Both reflections are signed permutations. With \(z=Gb\),
\[
 S=GRG^\dagger=qI-zz^\dagger,\quad
 z^\dagger z=2q,\quad a^\dagger z=[t/2-1].
\]
The test is \(AS=SA\). Orthogonality gives commutation immediately. Conversely apply \(aa^\dagger zz^\dagger=zz^\dagger aa^\dagger\) to \(a\). If \(t/2-1\ne0\), cancellation in the rational endomorphism algebra forces \(z\) proportional to \(a\). This is impossible since the last two components of \(z\) are \(\bar u,-v\) and \(q>1\).

A separate test on all 170 cyclic returns uses \(2G\) even for odd trace. At \(p=11\) the four-square tuple is \((45,3,3,2)\). In a basis of the 2-adic Tate module, \(i\) acts by a quarter turn and \(\pi_{23}\) by the off-diagonal matrix with both entries \(\sqrt{-23}\) in \(\mathbb Z_2\). These preserve the maximal-order parity conditions. The [replay](cm_reflection.py) computes full matrix products modulo \(2^{30}\), cross-checks the observed answers with independent quaternion coefficients and checks both diagonal Smith profiles. Twenty returns satisfy the trace-two condition and four of these satisfy the second trace condition as well. This finite precision is a control on known examples.

## The exact grid

Let \(\Lambda=T_2(E^6)\). Use column lattices
\[
 X=G\Lambda,\qquad Y=AG\Lambda,\qquad Z=S\Lambda,\qquad
 W=\{v\in\Lambda:qv\in Z\}.
\]
On a correct instance \(AS=SA\), hence \(AZ=Z\). The diagonal \(Z\) has elementary-divisor exponents \(0,0,p,\ldots,p,2p,2p\) with eight middle entries. In fact the column \(z\) has an identity component, so \(z\) is split injective and \(z^\dagger\) split surjective. Modulo \(q\), the image of \(S\) is therefore a free rank-two summand. Exponents pair to \(2p\) by \(S^\dagger S=q^2 I\). Also \(W=\ker(z^\dagger\bmod q)\). The other diagonal \(G^\dagger A G\) has the same profile by the identity component of \(G^\dagger a\).

When \(t=2\), both \(U\) and \(L\) have a leading identity block, with Schur complement \(qI\). Thus \(X,Y\) each have six exponents 0 and six \(p\). We have \(Z+q\Lambda\subset X,Y\subset W\) and \(qW\subset Z\). Fill the square for \(0\le i,j\le p\) by
\[
 \Lambda_{ij}=Z+2^j X+2^iY+2^{i+j}\Lambda+2^{\max(i,j)}W .
\]
The boundary paths are \(X+2^i\Lambda,\ Y+2^j\Lambda,\ Z+2^jX,\ Z+2^iY\). Adjacent lattices nest, with the smaller containing twice the larger.

To verify indices, choose a Smith splitting \(\Lambda=U_0\oplus V\oplus U_1\) with \(Z=U_0\oplus qV\oplus q^2U_1\) and \(W=U_0\oplus V\oplus qU_1\). Both outside spaces have rank two. In \(i\ge j\) the \(Y\) term is absorbed by \(2^i W\). Split \(X\) using \(Z+q\Lambda\subset X\subset W\). On \(V\) its exponents are four zeros and four \(p\)'s. Thus the grid exponents on the three spaces are respectively 0, four \(j\)'s and four \(i\)'s, and \(i+j\). For \(j\ge i\) use \(Y\) instead. The index is \(2^{6(i+j)}\). All pairings are divisible by \(2^{i+j}\) using \(\langle W,Z\rangle\subset q\mathbb Z_2\), \(\langle Z,Z\rangle\subset q^2\mathbb Z_2\), and \(\langle X,X\rangle,\langle Y,Y\rangle\subset q\mathbb Z_2\). This and the index give self-duality after scaling the form.

Over the prime examples all these lattices correspond to polarized quotients. Frobenius squared is scalar, so the subgroups descend to the quadratic field. In a geometric certificate one must check the maps and the endpoint identifications. In particular matching lattice shapes alone cannot detect a changed sign. Every square must commute as maps and the boundary must represent \(G,AG,RG^\dagger,RG^\dagger A\) with consistent corner identifications. Composing the two paths then gives \(S=ASA\).

## Local proof cost

On homothety classes of lattices let distance be the spread between largest and smallest relative elementary-divisor exponents. Equivalently it is the least \(h\) for which some relative scaling gives \(2^h L\subset M\subset L\). Composing such inclusions proves the triangle inequality. Each neighboring step here has distance one. Opposite corners are each \(2p\) apart, by the two diagonal profiles, and the four sides each have length \(p\). Any points on opposite sides are at least \(p\) apart, by adding the two triangle inequalities using the diagonals.

In any disk proof with those boundary paths, map each vertex to its two distances from adjacent sides truncated at \(p\). Interpolate across a triangulation of each cell. The boundary covers the square boundary with winding number one, so the image covers its interior. If the vertices of a cell have diameter at most \(c\), its image fits inside a box of area \(c^2\). Hence at least \(p^2/c^2\) cells are necessary. With \(H\) on each side of the \(F\) block one may instead supply paths of length \(p+2\) for \(2G\), padding the \(L\) block by \(1+i,1-i\). In that case opposite sides are separated by at least \(p-2\) and the bound becomes \((p-2)^2/c^2\). The argument applies to local rewrites with the indicated lattice boundary. Global identities and different certificates remain open.

## What the timed replay checks

The implementation uses the full quaternion order of a known supersingular curve. Its basis is \(1,i,(1+i\pi)/2,(i+\pi)/2\) with \(\pi^2=-r\) and \(\pi i=-i\pi\). Left multiplication gives exact rank-24 integral matrices on six copies, doubling the Tate indices. Each lattice is an actual sum of right submodules, computed by Hermite normal form. The generator computes the scaled trace forms and changes of basis. The checker verifies the index, doubled containment and polarization of each arrow, both products around every square, corner isomorphisms and all four boundary products. A streaming run keeps at most \(2(p+1)\) grid vertices in the two rows. Each vertex still contains integers that grow with \(p\). This replay uses the known endomorphism ring and a four-square decomposition at small sizes. A composite-ring implementation using geometric maps remains open.

The table gives a second run on an Apple M4, one thread at nice level 19. CPU totals include generating the lattices. The verification column is the CPU subset for checking arrows, squares and boundary marks on supplied data. Elapsed time also reflects scheduling. At \(p=11\), \(r=23\) and \(f=89=5^2+8^2\). At \(p=29\), \(r=1103\) and \(f=486737=521^2+464^2\). The other controls use \(r=2^p-1\) and \(f=1\).

| \(p\) | Squares | Edges | Total CPU seconds | Verification CPU seconds | Elapsed seconds |
|---:|---:|---:|---:|---:|---:|
| 3 | 9 | 24 | 0.0332 | 0.0059 | 0.0644 |
| 5 | 25 | 60 | 0.0761 | 0.0148 | 1.5787 |
| 7 | 49 | 112 | 0.1427 | 0.0278 | 2.0303 |
| 11 | 121 | 264 | 0.3422 | 0.0650 | 4.7449 |
| 13 | 169 | 364 | 0.4580 | 0.0852 | 7.4741 |
| 17 | 289 | 612 | 0.7643 | 0.1387 | 7.4190 |
| 19 | 361 | 760 | 0.9767 | 0.1794 | 11.6436 |
| 29 | 841 | 1,740 | 2.5638 | 0.4188 | 31.0508 |
| 31 | 961 | 1,984 | 3.1364 | 0.6150 | 39.1524 |

This is a total of 2,825 squares and 5,920 edges. The wrong-trace map \(-45+\pi_{23}\) passed the input degree and differential constraints but failed the lattice index check. Reversing the sign of a single internal arrow preserved its degree and polarization, then failed the adjacent square.

In the first \(p=31\) run the same grid took 3.0685 CPU seconds including 0.5963 seconds of checking and 19.8055 seconds elapsed. Even freezing the cost at 0.5963/961 CPU seconds per square and granting free generation gives about 2.17 million CPU-years at the first pending exponent. That extrapolation describes the tested implementation. The \(p^2\) count and the local proof bound are independent of hardware. A different shortcut would have to avoid carrying out the individual comparisons or radically reduce their cost.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B cm_reflection.py
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B cm_grid.py
~~~
