# Summing Catalan paths with two states

At a cut in the [Catalan descent](descent.md), every path contributes a pair
of integers. The entire transfer between layers has a two-state matrix
product over formal series. This combines exponentially many paths
symbolically. Computing one requested coefficient of that product
at prize size remains open.

## The path polynomial

In the notation of the [tower](proof.md), stop at layer \(i\). Let
\(a_j\) be the Catalan choice at layer \(i+1+j\), with \(j\ge0\).
The descent makes the largest-index choices first. Define
\[
 n=\sum_j 2^j a_j,\qquad r=\sum_j a_j .
\]
Starting from \([t^N]Y_I\), the resulting child request is
\[
 [t^{N-2^{i+1} n+r}]Y_i^{1+2r}.
\]
Negative indices give zero. For nonnegative final indices every step fits
the available budget, since each step has a nonnegative cost.
Let \(H_r(z)\) count paths of total \(r\) by weight \(n\), modulo two.
Allow all finite paths, padding with zeros. For \(n<2^{I-i}\) this gives
the same coefficients as the finite descent from \(I\), since an extra
layer with a positive choice costs at least that much weight.

Write \(a\subseteq b\) if every set bit of \(a\) is also set in \(b\).
The final choice \(a=a_0\) has incoming power \(1+2(r-a)\). Lucas'
criterion for its Catalan coefficient is \(a\subseteq 2r+1\). Removing
this choice halves the weights of all remaining layers, giving
\[
 H_0=1,\qquad
 H_r(z)=\sum_{0\le a\le r,\ a\subseteq 2r+1} z^a H_{r-a}(z^2).
 \tag{1}
\]
These equations have a unique solution with each \(H_r(0)=0\) for
\(r>0\). The \(a=0\) term squares \(H_r\), which doubles the order
of a nonzero difference.

## Product formula

Use \(\alpha_0=\beta_0=z\). For each \(j\ge0\) take
\(h_j\in z\mathbf F_2[[z]]\) satisfying
\[
 h_j+h_j^2=\alpha_j,\qquad
 \alpha_{j+1}=\beta_j h_j^2,\qquad
 \beta_{j+1}=\beta_j(h_j+1)^2 .
\]
The solution is \(h_j=\sum_{\ell\ge0}\alpha_j^{2^\ell}\). Induction gives
\(\alpha_j\beta_j=z^{2^{j+1}}\) since the next product is the square
of the previous product. Each \(\beta_j\) starts with \(z\), so the
order of \(h_j\) is \(2^{j+1}-1\).

For the bits \(r_j\) of \(r\) the result is
\[
 \boxed{\displaystyle H_r(z)=\prod_{j:r_j=1}(h_j+r_{j+1}).}
 \tag{2}
\]
Equivalently, for any \(b\ge1\), with the factors in increasing \(j\),
\[
 \sum_{r<2^b} A^r H_r(z)=
 (1,1)\ \prod_{j=0}^{b-1}
 \begin{pmatrix}1&1\\ A^{2^j}h_j&A^{2^j}(h_j+1)\end{pmatrix}
 \binom{1}{0}.
\]
The row records the current bit and the column records the next bit.
For the application use \(z=t^{2^{i+1}}, A=t^{-1}Y_i^2\) and multiply
by \(Y_i\). Although \(A\) has a pole, the weight always satisfies
\(n\ge r\), so the substitution is locally finite. Taking \(b\) with
\((2^{i+1}-1)2^b>N\) makes omitted powers irrelevant for this coefficient
of the infinite tower.

There is also an exact Lambert description. With \(z=\Delta(q)\), the
relation \(\beta_{j+1}(\beta_{j+1}+\beta_j)=z^{2^{j+2}}\)
and leading term \(z\) identify \(\beta_j=x_j\) from the
[Lambert product](../tower.md). Hence \(\alpha_j=x_j+x_{j-1}\)
with \(x_{-1}=0\). Since \(w/(1+w)+(w/(1+w))^2=w/(1+w)^2\),
\[
 h_j(\Delta(q))=
 \sum_{\substack{d>0\\ d\equiv 2^{j+1}\pm1\bmod 2^{j+2}}}
 \frac{q^d}{1+q^d}.
\]

## Proof of the product formula

Call the proposed right side of (2) \(P_r\). Use the linear functional
\(L\) on Laurent polynomials in \(X\) with \(L(X^s)=P_s^2\) for
\(s\ge0\) and zero otherwise. Then
\[
 R_r=L\big((1+z/X)(X+z^2/X)^r\big)
\]
equals the right side of (1) with \(H\) replaced by \(P\), since the
argument expands as \(X^r(1+z/X)^{2r+1}\).

For any integer \(s\) put \(g_j(s)=L(X^{2^j s})\) and
\(D_j(s)=L((1+z/X)X^{2^j s})\). Write \(b=s\bmod 2\). From (2),
\[
 g_j(2s+1)=(h_j^2+b)g_j(2s),\qquad
 D_j(s)=g_j(s)+
 \begin{cases}
   \alpha_j g_j(s-1)&s\text{ odd},\\
   \beta_j g_j(s-1)&s\text{ even}.
 \end{cases}
\]
For the second relation, \(2^j s-1\) has \(j\) trailing ones followed
by the digits of \(s-1\) when \(s>0\). Their factors, including the
outer \(z\), give \(\beta_{j-1}h_{j-1}^2=\alpha_j\) if \(s\) is odd,
or \(\beta_{j-1}(h_{j-1}+1)^2=\beta_j\) otherwise. For \(j=0\)
both factors are \(z\). Negative exponents vanish under \(L\).

It follows that
\[
 D_j(2s+1)+z^{2^{j+1}}D_j(2s-1)=(h_j+b)D_j(2s).
 \tag{3}
\]
Indeed the first term is \((h_j+b)g_j(2s)\). The second is
\(\alpha_j\beta_j(h_j+b+1)g_j(2s-2)\), which equals
\((h_j+b)\beta_j g_j(2s-1)\) because
\(\alpha_j=(h_j+b)(h_j+b+1)\).

Take \(j\) to be the lowest set bit of \(r\), and write
\(r=2^j(2k+1)\). In the expansion of
\((X+z^2/X)^{2^{j+1}k}\) every exponent has the form
\(2^{j+1}s\) with \(s\equiv k\bmod2\). Multiplication by the remaining
factor \(X^{2^j}+z^{2^{j+1}}X^{-2^j}\) now gives (3) term by term.
Therefore \(R_r=(h_j+r_{j+1})R_{r-2^j}\). Since \(R_0=1\), this
proves \(R_r=P_r\), and uniqueness in (1) proves (2).

## A finite rank limit on separating the two aggregates

Set \(G_r=\prod_{j:r_j=1}h_j\). The expansion of (2) is unit triangular
in the \(G_s\) for \(s\le r\). The leading degree of \(G_r\) is
\(2r-\operatorname{popcount}(r)\), strictly increasing in \(r\).
Consequently the matrix with entries \([z^n]H_r\) for \(0\le r<2^b\),
\(0\le n<2^{b+1}\) has **rank exactly \(2^b\)**. This rules out a
short sum of terms \(f(r)g(n)\) over this rectangle. The two-state
product instead keeps the neighboring bits coupled and its entries
are themselves formal series.

The rectangle occurs even for the XOR of any nonempty set of odd
transformed positions \(u<2^{28}\). Take \(m=332192808\), \(I=m+26\),
\(i=m/2\), \(b=m-i-3=166096401\). Let \(u_*\) be the largest position.
The term with shift 16 starts at \(N=2^{m-1}u_*-8\) after taking the
square root \(V_I=Y_I^2\). Examine the requests
\((1+2r,N-2^{i+1}n+r)\) over the stated rectangle. They fit the budget,
since \(2^{i+1}n\le2^{m-1}-2^{i+1}\). Also \(b+1\le I-i\), so the
finite descent contains all contributing paths.

A contribution from another initial term \(2^{m-1}u'-2^{2a'-1}\)
must have the same \(r\) to match the power. Congruence of its
coefficient index modulo \(2^{i+1}\) forces \(2^{2a'-1}\equiv8\),
hence \(a'=2\). Its weight must be
\(n'=n+2^{m-i-2}(u'-u_*)\), negative for every smaller \(u'\).
Thus the rank on this slice of the XOR-merged requests is exactly
\(2^{166096401}\). The slice uses the shifted index \(N-2^{i+1}n+r\)
in each row. This bound concerns the transfer **before** multiplying
by the child coefficients and summing. The cost of that final scalar
evaluation remains open.

## Checks

[Run the checks](merged.py) with Python 3 and the standard library.
[Recorded results](merged.json) compare integer Catalan expansions
with every matrix entry through \(b=7\), including 128 rows at 256
terms, and verify eight Lambert series through degree 511. The checks
also compare 5,600 entries of actual descent slices for 28 small
weighted cases. Independently, the minimum attainable degree among
paths with total \(r\) was unique for \(1\le r\le4095\) and agreed
with the sum of \(2^{j+1}-1\) over the top set bits of runs in \(r\),
as predicted by (2) for the merged parity.
