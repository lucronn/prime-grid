# Can alternating signs make the global denominator small?

On any selection J of at least 36 [packed positions](grid_axis_packed.md),
take nonzero integers \(w_j\) of either sign. Assume
\(\max|w_j|/\min|w_j|\le3/2\), and write \(B=\max|w_j|\). Then
\[
 H=\operatorname{den}\left(\sum_{j\in J}\frac{w_j}{n_j}\right),
 \qquad \log_2 H>5,459,782,932-36\log_2 B.
\]
In particular any combination of \(0,1,-1\) with at least 36 nonzero
terms costs over **1.10008 T4-years** in the
[three-convolution traffic model](grid_axis_gram.md). This covers
signs chosen after seeing the labels. With at least 41 selected
positions the bound also holds for a weight magnitude ratio up to 3.
Direct evaluation of the prime count by another algorithm remains open.

The [reciprocal test](grid_axis_reciprocal.md) still returns exactly
the product of selected prime labels for unit signs. Each such prime
appears in just one denominator, with a numerator coprime to it.
The same statement holds whenever the weight of each prime label is
coprime to that label. For rational weights, applying the size bound
to integer weights obtained by clearing a common denominator also
bounds the original denominator from below, since multiplying a
rational by an integer can only reduce its denominator or preserve it.

## Why the signed determinant suffices

Use \(x_j=t_j^2\), \(u_j=T/x_j\), \(T=(t_0t_{M-1})^2\),
\(N=QF^2\), \(C=NT\), and \(n_j=1+Nx_j=1+C/u_j\).
The full-grid extrema satisfy \(Nx_{\min}\ge2^{332192810}\),
\(N\ge2^{332184760}\) and \(\max(x_j,u_j)<2^{8396658}\).
The two lists in increasing order each more than double at every step.

Make the 36-entry column \(f_j\) by taking \(u_j^2,\ldots,u_j^{19}\)
followed by \(x_j^3,\ldots,x_j^{20}\). Write
\[
 G=\sum_{j\in J}\frac{w_j}{n_j}f_j f_j^\top,
 \qquad S=\sum_{j\in J} w_j/n_j.
\]
Modulo \(n_j\), \(u_j\equiv-C\) and \(x_j\equiv-N^{-1}\).
Choose the latter inverse modulo the LCM of all selected labels.
Substituting these two constants in the column formula gives one
integer vector c with \(G-Sc c^\top\) integral. In the determinant's
column expansion any two columns from \(Sc c^\top\) are dependent,
so \(H\det G\) is integral. The LCM is used here only for the proof.

Set \(Y=[\sqrt{|w_j|/n_j}\,f_j]_{j\in J}\) and let D be the diagonal
matrix of signs. Then \(G=YDY^\top\). Cauchy–Binet bounds
\(|\det G|\) by \(\det(YY^\top)\) because each squared minor
acquires just a sign. Hadamard's inequality bounds the latter by
the product of the squared row norms. For an exponent i in the
first block the norm squared is below
\(2B x_{\max}^{2i}/(Nx_{\min})\), and for i in the second block
it is below \(2B x_{\max}^{2i-1}/N\), by summing geometric series.
The aggregate power of \(x_{\max}\) is \(378+396=774\).
Once nonsingularity is established we get
\[
 \log_2 H>18(332192810+332184760)-774(8396658)-36-36\log_2 B.
\]

## Controlling the signed determinant

Normalize each 18-row block by multiplying on the left by the inverse
of its own first 18 columns when ordered by **decreasing** base
coordinate. The first block uses u and the second x. Each square
matrix is invertible by the Vandermonde formula. These two sets of
columns are disjoint because the orders are opposite. Put the 36
chosen columns first, ordered to give an identity matrix on those
two diagonal blocks. The normalized Y then has the form
\[
              [\,I+K,\ L\,],\qquad E=[\,K,\ L\,].
\]
An entry outside the identity block in one block of rows equals,
up to sign, a ratio of determinants by Cramer's rule. It replaces
one chosen column of rank \(r\le18\) by a later column of rank
\(k>18\) in that block's ordering. We claim its square is at most
\[
                    \frac32 q^{k-r},\qquad q=\frac{257}{2048}.
\]

First omit the factors \(\sqrt{|w_j|}\). Replacing r by k can be
done in \(k-r\) single advances of the ordered column ranks. Move
rank 18 to k, then rank 17 to 18 and so on down to r, with each
individual advance increasing one rank by one. At each advance
the moving coordinate y becomes \(\theta y\) for \(0<\theta<1/2\).
All larger coordinates stay larger and all smaller ones stay smaller.

The determinant magnitude is the product of the factors
\(y^p/\sqrt{n_j}\) and the absolute Vandermonde differences,
where \(p=2\) in the u block and \(p=3\) in the x block. On the u
side the squared ratio from the moving factor is
\[
 \theta^4\,\frac{1+C/y}{1+C/(\theta y)}
 =\theta^5\frac{1+y/C}{1+\theta y/C}
 \le \frac{257}{256}\theta^5
\]
since \(C/y\ge256\). On the x side it is
\(\theta^6(1+Ny)/(1+N\theta y)\le\theta^5\).

Differences with smaller coordinates decrease. If there are \(\ell\)
larger coordinates, the h-th one is at least \(2^h y\).
The squared ratio including all differences is at most
\[
 \frac{257}{256}\theta^5
 \prod_{h=1}^{\ell}\left(\frac{1-\theta 2^{-h}}{1-2^{-h}}\right)^2.
\]
Its logarithmic derivative in \(\theta\) is
\(5/\theta-2\sum_{h=1}^{\ell}(2^h-\theta)^{-1}>0\), since the sum is
at most 2. At \(1/2\) the unsquared product telescopes to less than
2. The bound is therefore at most q per advance. Restoring the
weights gives a single factor \(|w_k|/|w_r|\le3/2\) for the
complete replacement in that ordering.

Summing over replacements in the two blocks gives
\[
 \|E\|_F^2\le 3\sum_{r\le18<k}q^{k-r}
 \le \frac{3q}{(1-q)^2}
 =\frac{526336}{1069227}<\frac12.
\]
For any real nonzero column vector z let \(a=K^\top z\) and
\(b=L^\top z\). Since
\(\|a\|^2+\|b\|^2\le\|E\|_F^2\|z\|^2<\|z\|^2/2\), we have
\[
 \|z+a\|^2-\|b\|^2
 =2\|a+z/2\|^2+\|z\|^2/2-\|a\|^2-\|b\|^2>0.
\]
Thus \(I+K\) is invertible and \(R=(I+K)^{-1}L\) has operator
norm below one. After this last normalization the signed Gram
matrix becomes \(D_1+R D_2 R^\top\), splitting D after the first
36 columns. The first summand is an isometry and the second has
norm below one. Their sum has trivial kernel, proving the claim.

### Wider range of weights

Suppose there are at least 41 positions and the ratio of magnitudes
is at most 3. Then \(\|L\|_F^2\le A=6q/(1-q)^2\). The columns
contributing to K in each block are the 18 selected by the opposite
block. They have ranks at least 24, so \(\|K\|_F^2\le A q^5\).
As \(160^2 q^5<1\) and \(A(161/160)^2<1\), we get
\(\|K\|_F+\|L\|_F<1\). This again gives
\(\|(I+K)^{-1}L\|_2<1\), as required.

## Exact checks

The [replay](grid_axis_signed_gram.py) uses two rows in each block
on the eight-label grid with off value one and \(Q=2^{36}\).
It checks all 5,984 masks in \(\{-1,0,1\}^8\) with at least four
selected labels, once with unit magnitudes and once with magnitudes
alternating between two and three. All 11,968 cases gave a nonzero
determinant with \(H\det G\) integral and the correct prime product
against FLINT. Exactly 5,984 determinants were negative.

For the full 18 rows per block the replay checks every one of
1,656 replacement inequalities on each of two 64-position lists.
One uses the original multiplier generator at depth six. The other
uses exact doubling \(x_j=2^j\) and \(N=256\) to stress the bound.
The respective pairs of unweighted squared perturbation norms were
approximately \((0.000416,0.000416)\) and \((0.134146,0.134146)\).
The run took 0.32 CPU seconds after imports on one local thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_signed_gram.py
~~~
