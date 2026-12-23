# How far can the one-bin recurrence shrink?

For \(p=337223773\), every binary subsequence encountered when extracting the [binomial sum](principal_phase_table.md) at \(r=(2^p-2)/p\) needs a monic linear recurrence of order at least **336,647,409** modulo \(M=2^p-1\). That is over 99.82% of the initial order \(p-1\). Storing even one dense vector of this length at p bits per entry takes 14.19 decimal PB. The bound concerns constant-coefficient recurrence order. It allows compressed representations, nonlinear algorithms and methods specific to one index.

[Integer checks and independent matrix ranks](principal_phase_rank.py)

## Exact order at one prime divisor

Take p an odd prime at least 5. For \(q\mid M\) prime, 2 has order p, so it is a quadratic residue and \(q\equiv1,7\bmod8\). At least one such q is 7 modulo 8 because M is 7 modulo 8. Fix any such q and put
\[
 H=\langle2\rangle\subset\mathbf F_q^\times,\qquad
 N=\#\{h\in H:1-h\in H\}.
\]
Consider the values \(c_\ell(2^a n+b)\) for integer \(n\ge1\), with \(a\ge1\), \(b\ge0\). Fourier inversion in \(\mathbf F_q\) writes p times this sequence as
\[
 \sum_{h\in H\setminus\{1\}}h^{-\ell}(1-h)^b
                       \left((1-h)^{2^a}\right)^n .
\]
Since \(q-1\) is twice an odd number, at most the pair \(h,2-h\) can share a base. The count of h with \(2-h\in H\) is N by dividing by 2 in H. The fixed point \(h=1\) has already been removed. There are exactly \((N-1)/2\) pairs and \(p-N\) unpaired terms.

For even b, no pair cancels because \(-1\notin H\). For odd b the two weights cancel exactly when \(\ell=0\bmod p\), since every ratio of two distinct elements of H has order p. Thus the number of surviving distinct nonzero bases is
\[
 L=\begin{cases}
 p-N & b\text{ odd and }\ell=0\bmod p,\\
 p-(N+1)/2 & \text{otherwise}.
 \end{cases}
\]
This is the exact minimal order over \(\mathbf F_q\). A recurrence polynomial must vanish on every surviving base by the invertible Vandermonde matrix on the first L terms, and the product of the L linear factors suffices. The argument holds for any tail. For \(a=0\) the order is \(p-1\). A monic recurrence modulo M reduces to one of the same order modulo q. The constant-coefficient denominator of any rational generating function with unit constant term gives such a recurrence on a tail. At the extraction index r the offsets \(b=r\bmod 2^a\) are even at every step.

The N elements counted above are disjoint from the h with \(h-1\in H\) since \(-1\notin H\). Inversion bijects the two sets, and both exclude 1. Hence \(2N\le p-1\). If M itself is prime, choosing \(q=M\) gives \(N=1\) since two powers of 2 in \(2,4,\ldots,2^{p-1}\) cannot sum to 2 modulo M. The actual sum lies between 4 and \(2^p=M+1\).

## Stronger bound using a short factor screen

The following auxiliary polynomial argument gives an explicit upper bound on N. Choose positive integers \(A,B,C,D\) with
\[
 AC\le p,\quad A-1+p(C-1)<q,\quad D<q,\quad
 AD+D(D-1)/2<ABC.
\]
Use indeterminate coefficients in \(\mathbf F_q\) to form
\[
 F(X)=\sum_{0\le i<A,\ 0\le j<B,\ 0\le k<C}
             u_{ijk} X^{i+pj}(1-X)^{pk}.
\]
For \(0\le t<D\) evaluate \([X(1-X)]^t F^{(t)}(X)\) at the N points. The product rule gives terms proportional to
\(X^{i+pj+t-s}(1-X)^{pk+s}\) with \(0\le s\le t\). Removing the factors \(X^{pj}(1-X)^{pk}\), which equal 1 there, leaves a polynomial of degree at most \(A-1+t\). Force its coefficients to vanish via at most \(A+t\) homogeneous equations. The total equation count leaves a nonzero solution for the u.

For this solution F is a nonzero polynomial. Otherwise choose the smallest j with a nonzero coefficient and divide out \(X^{pj}\). The terms in that block must sum to a multiple of \(X^p\). Set \(Y=1-X\); the block is a sum of \(Y^{pk}(1-Y)^i\). Its expansion is nonzero because the exponent intervals \([pk,pk+A-1]\) are disjoint and the powers of \(1-Y\) are independent within each block. It uses at most AC distinct monomials with exponents less than q. At \(Y=1\) the derivative matrix through order one less than the number of monomials is Vandermonde in the falling-factorial basis. Its determinant is nonzero, so the multiplicity there must be less than \(AC\le p\), a contradiction.

Each of the N points avoids 0 and 1 and has multiplicity at least D as \(D<q\). Therefore
\[
 N\le\left\lfloor\frac{A-1+p(B+C-2)}D\right\rfloor .
\]

## Target arithmetic and checks

Every prime divisor is \(2jp+1\). Direct powering at \(1\le j\le499\) excluded every such divisor for both exponents below. This verifies the required q bounds without relying on a historical factor database. The large linear systems are used only to prove existence.

| p | A | B | C | D | Unknowns minus equations | N at most | Order at least |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 332,268,407 | 381,041 | 1,744 | 872 | 760,949 | 881,753 | 1,141,403 | 331,697,705 |
| 337,223,773 | 384,958 | 1,753 | 876 | 768,514 | 171,371 | 1,152,727 | 336,647,409 |

At the second exponent a single sequential transfer of the dense vector at 320 decimal GB/s would take 44,346 seconds, compared with the [modeled budget](../../broad-screen/cuda/summary.json) of 20.39 seconds per candidate. This cost applies to implementations moving that explicit vector.

The replay generates coefficients by Pascal's recurrence with cyclic indices. It computes ranks of \(p\times p\) Hankel matrices directly for 18 fields from prime exponents 5 through 61. All 810 ranks agreed at strides 1, 2, 4 and 8, all offsets in each stride and three choices of bin. It used 0.35 user CPU seconds and 30.7 MB peak resident memory with Python 3.12 and python-flint 0.9.0.
