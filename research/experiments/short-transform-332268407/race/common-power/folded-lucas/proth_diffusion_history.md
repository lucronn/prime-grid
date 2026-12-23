# Exact dimension for labelled graph histories

For the [bounded overlap calculation](proth_diffusion_overlap.md)
the smallest linear space that can retain **every prescribed degree
history against every continuation** has dimension
\[
 R_D=2^{3D-2w(D)},\qquad w(D)=\operatorname{popcount}(D).
\]
At cap three this reduces the histogram dimension from 64 to 32.
At cap eight the reduction is from \(2^{32}\) to \(2^{22}\).
Without a cap, a split of \(N\) vertices into \(n\) and \(N-n\)
has exact rank \(\binom{N}{n}\). These statements use the fixed
graph and mark weights, and also hold with all costs set to one.
A direct contraction that only needs a single weighted coefficient
can exploit additional cancellation outside the rank model.
[Replay](proth_diffusion_history.py)

## The matrix at a cut

Work over \(\mathbf F_2(z)\) or specialize \(z=1\). The degree at
a labelled vertex counts incident edges plus an optional mark.
Write
\[
 G(X)=\prod_i(1+zX_i)\prod_{i<j}(1+z^8X_iX_j).
\]
For two sets of variables \(X,Y\), use the coefficient matrix of
\[
 G(X,Y)=G(X)G(Y)\prod_{i,j}(1+z^8 X_iY_j).
\]
Rows prescribe the degrees in \(X\), columns those in \(Y\).
When capped at \(D\), discard powers above \(D\) in each variable.
The internal factors are invertible in the truncated rings because
they have constant term one. Thus multiplication by them performs
invertible changes on rows and columns. Scaling \(X_i\) by a
nonzero scalar also preserves rank. It suffices to study
\(\prod_{i,j}(1+X_iY_j)\). Variables here record degrees only.

**Finite unrestricted split.** Take \(n\) and \(m\) variables.
Truncation at \(N=n+m\) already contains every marked graph.
In the cross product each row is determined by an unordered list
of \(n\) degrees in \([0,m]\), giving at most \(\binom{N}{n}\)
distinct rows. Index a square submatrix by partitions
\(\lambda,\mu\) fitting in the \(n\)-by-\(m\) rectangle, using
row degrees \(\lambda\) and column degrees \(\mu'\), the transpose.
An entry counts binary matrices with these margins modulo two.
The totals must agree and the first \(k\) rows can contain at most
\(\sum_j\min(k,\mu'_j)=\sum_{i\le k}\mu_i\) ones.
This gives triangularity in dominance order within each total.
On the diagonal equality at every \(k\) forces the unique matrix
whose column \(j\) has ones in the first \(\lambda'_j\) rows.
The bound follows with equality. A balanced cut consequently
requires \(\Theta(2^N/\sqrt N)\) dimensions in this model.

## The stable cap

For \(1\le j\le D\), write \(j=d2^r\) with \(d\) odd and set
\[
 L_d=1+\lfloor\log_2(D/d)\rfloor,\qquad B_j=2^{L_d},\qquad
 H_D=\sum_{j=1}^D(B_j-1).
\]
If each side has at least \(H_D\) vertices, the rank is \(R_D\).
For shorter sides this is still an upper bound.

A row of the cross product is a product of elementary symmetric
polynomials \(E_j(Y)\), one for each prescribed degree \(j\).
Use \(E_0=1\). In the ring \(Y_i^{D+1}=0\), change generators to
\[
 W_j=E_{2^r}(Y_1^d,Y_2^d,\ldots).
\]
Indeed, with \(E(t)=\sum_i E_i t^i\),
\[
 W_j=[t^j]\prod_{\zeta^d=1} E(\zeta t).
\]
Take the roots in a splitting field. They are distinct since \(d\)
is odd. Multiplying first for each \(Y_i\) proves the formula.
The term linear in \(E_j\) has coefficient \(d=1\bmod2\).
All other factors have smaller positive indices. This triangular
change is defined over \(\mathbf F_2\) by symmetry of the roots.

Frobenius gives \(W_j^{B_j}=0\) since \(d B_j>D\). The resulting
\(\prod_j B_j\) bounded monomials are independent for sufficiently
many \(Y\) variables. Write each exponent in binary. A monomial
is a product of selected factors
\[
 W_{d2^r}^{2^s}=E_{2^r}(Y^{d2^s}),
 \qquad 0\le r,s<L_d .
\]
The terms using the most distinct positions have all selections
disjoint. At most \(\sum_d L_d(2^{L_d}-1)=H_D\) positions are
needed, summing over odd \(d\). Part \(d2^s\) then appears in the
exponent partition with multiplicity \(\sum_r b_{d,r,s}2^r\),
where \(b\) records the selections. Each multinomial for assigning
these positions to the selected factors is odd by Lucas because
the sizes are distinct powers of two. The partition recovers all
selection bits. Taking maximal support in any proposed dependence
therefore rules it out.

The original bounded products of \(E_j\) also span. Replace each
\(E_j^{B_j}\) using \(W_j^{B_j}=0\), reducing the highest index
first. Each resulting product uses at most \(H_D\) row labels,
so all occur among the rows when padded with zeros. Finally
\[
 \log_2 R_D=\sum_{d\ {\rm odd}\le D} L_d^2
 =\sum_{j=1}^D(2\nu_2(j)+1)
 =3D-2w(D)
\]
by summing the odd numbers within each odd-part class and using
the valuation of \(D!\).

## Power reductions that preserve marks and internal edges

The change of generators above concerns a cut with the internal
factors removed. To apply it directly in the overlap transfer,
let \(e_j\) now denote a vertex of prescribed total degree \(j\).
Let \(F\) evaluate a monomial as its full marked-graph cost
polynomial. A valid relation \(p=0\) must satisfy \(F(pq)=0\)
for every continuation \(q\). These relations form an ideal.
With \(W_j(e)\) the same triangular polynomial as above,
the full relations are
\[
 \boxed{\bigl(W_j(e)+z^{4j}+z^{4j-3d}\bigr)^{B_j}=0.}
\]
They have the correct dimension by triangular reduction and the
rank lower bound. Indeed the row map \(p\mapsto(q\mapsto F(pq))\)
has exactly this ideal of valid relations as its kernel.

To prove the formula, put \(B=B_j\). Expand \(W_j(e)^B\) by the
root product, taking the \(B\)-th power of each coefficient while
retaining the original exponent of \(t\). Frobenius permutes the
roots. Each root \(\zeta\) now indexes a block of \(B\) vertices
of the same prescribed degree \(a\), weighted by \((\zeta t)^a\).
Terms with \(a>j\) cannot affect the extraction at degree \(j\).
Act independently on each block by the automorphisms of a full
binary tree. Orbits of size larger than one cancel. In a fixed
graph every mark is constant within a block, and an outside
vertex is adjacent to all or none of it.

* For each continuation variable \(Y_i\), all its connections
  to the blocks contribute
  \(\prod_\zeta(1+z^{8B}\zeta tY_i^B)
     =1+z^{8Bd}t^dY_i^{Bd}=1\)
  after truncation, since \(Bd>D\).
* Between two blocks there is either a complete bipartite graph or
  no edge. The product over unordered pairs of distinct roots is
  \((1+z^{8B^2 d}t^{2Bd})^{(d-1)/2}\).
  For each possible root product there are \(d\) ordered pairs,
  exactly one equal pair and \((d-1)/2\) distinct unordered pairs.
  Raising the root products to \(B\) permutes them.
* Inside a block the tree orbits allow every internal degree from
  zero to \(B-1\) exactly once. The block factor is
  \((1+z^B\zeta t)\sum_{a=0}^{B-1}(z^{4B}\zeta t)^a\).
  Multiplication over all roots gives
  \[
   \frac{(1+z^{Bd}t^d)(1+z^{4B^2d}t^{Bd})}{1+z^{4Bd}t^d}.
  \]

Here \(j=d2^r<Bd\). The coefficient of \(t^j\) in the product
is just \(z^{4Bj}+z^{B(4j-3d)}\), multiplying the untouched
continuation. This proves the identity for every context.

For \(D=3\), \(W_3=e_3+e_1e_2+e_1^3\), so
\[
 e_3^2=e_1^2 e_2^2+e_1^6+z^6+z^{24},
 \qquad e_1^4=z^4+z^{16}.
\]
The transfer can keep ordinary histogram monomials with
multiplicities below \(B_j\), using these substitutions when a
counter fills. This lowers the maximum carry and histogram keys
at cap three from 192 to 96. Reductions can branch, so the rank
improvement alone gives no timing guarantee. The largest block,
at \(j=1\), still has the size used for the middle-run denominator.

## Reproduction

Run `python3 -B proth_diffusion_history.py` with the standard
library. Literal multiplication at \(z=1\) checked nine unrestricted
cuts through six labelled vertices. Vertex deletion with no block
reductions gave ranks 2, 16 and 32 for caps 1, 2 and 3.
The script computed the root products as determinants of
multiplication by \(E(tU)\) modulo \(U^d-1\). It checked 374
relations through cap seven with the entire cost polynomial,
including all old residual contexts at caps one through three.
A low-priority run used 0.0132 CPU seconds inside Python,
0.06 seconds elapsed and 16,433,152 bytes peak resident memory.
