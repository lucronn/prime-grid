# A product tree for the remaining continued-fraction pairs

For a common prefix of \(L\) triples the \(L(5L+1)/2\) pairs involving
the middle column have one exact product. The [implementation](product.py)
computes it in \(\widetilde O(L)\) ring operations. A second version packs
both conjugate orientations into a single integer norm product depending
only on \(L\). The [prefix check](prefix.json) found zero hits on all
94 original inputs through 32 triples. Full-length evaluation is still
impractical at the target digit count.

## Five determinants at each gap

Use the [projective coordinates](../cubic-period/proof.md), with
\(X^2=X-1,\ \lambda=2X-1,\ d_j=1+(2\cdot3^j-1)\lambda\).
Choose representatives
\[
 A_j=(2(j+1)-X,2),\qquad B_j=((j+1)d_j-1,d_j),\qquad C_j=(j+1,1).
\]
There are \(L+1\) columns of type \(A\) and \(L\) each of types \(B,C\),
numbered from zero. Always put a \(B\) column first in a determinant.
For two \(B\) columns put the higher index first.

For each gap \(1\le r<L\), let \(z=3^r\) and put
\[
 U=1+(2zY-1)\lambda,\qquad V=1+(2Y-1)\lambda .
\]
The polynomial
\[
 \begin{split}
 F_r(Y)={}&(rU-1)((X+2r)U-2)\\
          &{}\cdot(-rV-1)((X-2r)V-2)\\
          &{}\cdot(rUV+U-V)
 \end{split}
\]
has degree at most six. At \(Y=3^j\) its factors are the determinants
of \(B_{j+r}\) against \(C_j,A_j\), of \(B_j\) against \(C_{j+r},A_{j+r}\),
and of \(B_{j+r}\) against \(B_j\), respectively. This accounts for
\(5L(L-1)/2\) pairs. The remaining \(3L\) pairs are the two same-index
determinants and \(B_j\) against \(A_L\). Thus the entire product is
\[
 P_L(X)=
 \prod_{j=0}^{L-1}(2-Xd_j)\big((X+2(j-L))d_j-2\big)
 \prod_{r=1}^{L-1}\ \prod_{j=0}^{L-r-1} F_r(3^j).
\]
This formula uses no division by a column coordinate. It includes the
case where some \(d_j\) vanishes modulo a factor. The gcd of this product
with a candidate \(N\) detects whether any of these pairs collide at a
prime divisor of \(N\). If the gcd is all of \(N\), recovering a proper
factor can require subdivision.

## One tree with geometric evaluation

Write \(\ell=L-r\). A node \([a,b]\) returns the row polynomial
\(\prod_{\ell=a}^b F_{L-\ell}(Y)\) and the numerical product for
\(a\le\ell\le b,\ a-1\le j<\ell\). A leaf evaluates one polynomial
at \(3^{a-1}\). Split at \(m=\lfloor(a+b)/2\rfloor\). The child
products cover both small triangles. The missing rectangle has rows
\(m+1,\ldots,b\) and columns \(a-1,\ldots,m-1\), so it is the product
of the right child's row polynomial evaluated at those powers of three.
The root is \([1,L-1]\). The boundary factor costs \(O(L)\) operations.

For \(f(Y)=\sum_{k=0}^d f_kY^k\), put \(T(n)=n(n-1)/2\). Then
\[
 f(3^j)=3^{-T(j)}\sum_{k=0}^d f_k3^{-T(k)}3^{T(j+k)}.
\]
For columns starting at \(s\) with count \(c\), reverse the array
\((f_k3^{-T(k)})_{k=0}^d\) and convolve with
\((3^{T(s+i)})_{i=0}^{d+c-1}\). Entry \(d+i\), scaled by
\(3^{-T(s+i)}\), gives \(f(3^{s+i})\). All the scalings are units
for any modulus coprime to 3. This works for composite moduli, repeated
geometric points, and zero leading coefficients. Only 3 needs inversion.

With polynomial multiplication cost \(M(n)\), a node of width \(n\)
takes \(O(M(n))\) operations for its product and rectangle. The whole
tree takes \(O(M(L)\log L)\) under the usual superlinear cost model,
and stores \(O(L)\) coefficients with depth-first traversal. The
quasilinear claim assumes fast polynomial multiplication.

## A shared integer norm

For any coefficient pair, conjugation sends \(X\) to \(1-X\), giving
\(\mathcal N(a+bX)=a^2+ab+b^2\). This applies also to polynomial
coefficient pairs. Take norms of the five factors at each leaf to obtain
a polynomial of degree at most 12. Apply the same tree and take the
norm of the boundary terms, using \(\mathcal N(2-Xd_j)=12\cdot3^{2j}\).
The resulting integer
\[
 H_L=P_L(X)P_L(1-X)
\]
depends solely on the prefix length. It can be computed modulo any
integer coprime to 3, even in the absence of a root \(X\) in that ring.
One residue modulo a product of input moduli specializes to each modulus,
including when they have common factors.

A gcd of 1 with \(H_L\) excludes all original collisions. A positive hit
may come from the conjugate orientation alone. Either orientation can
find a valid factor, and the oriented tree can resolve which one fired.
Using the product of many moduli also increases coefficient width.

## Checks and scale

The [replay](check.py) compared 61,470 determinants on 150 inputs
against the explicit rays, then checked their aggregate gcd by direct
continued-fraction digit extraction. This included 89 nonunit denominators
and 97 inputs with proper gcds. Fifteen shared norm computations each
covered ten inputs, with four additional conjugate-only hits.

The [timings](result.json) are one low-priority CPU run using Python
loops for direct pairing and FLINT for tree polynomial operations.
The modulus was \(2^{61}-1\), with a nonzero product at each length.

| \(L\) | Pairs | Direct seconds | Oriented tree seconds | Norm tree seconds |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 41,024 | 0.006481 | 0.002123 | 0.003973 |
| 512 | 655,616 | 0.103604 | 0.009362 | 0.018726 |
| 2,048 | 10,486,784 | 1.759402 | 0.049441 | 0.092756 |

For a prize-size check, [independent integer arithmetic](prefix.py)
built \(H_{32}\) from the original rays, matching the norm tree modulo
\(2^{61}-1\) and \(2^{127}-1\). Its 177,294 bits reduced to 168,313
after stripping factors of 2 and 3, both coprime to all candidates.
Evaluating the 94 candidates modulo that one integer excluded 242,144
oriented pairs. The result covers the specified prefix only.

The 35.6-fold timing ratio at \(L=2048\) compares two implementations of
a factor screen at one word-sized modulus. For \(L=78{,}118{,}912\),
a dense degree-\(6(L-1)\) polynomial of 332,192,810-bit residues would
require roughly 19.46 decimal petabytes for packed coefficients alone.
The method provides no demonstrated reduction in the time to find a prime.

Run from the parent directory with Python 3.12 and python-flint.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B cubic-product/check.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B cubic-product/prefix.py
