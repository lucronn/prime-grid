# Prime probabilities for up to five independent cube vertices

## Statement · 2026-12-19

Use the [wheel and base label](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband.md)
with
\[
 \begin{gathered}
 k=166096404,\quad X=2^{2k},\quad d=k-2047,\quad D=2^d,\\
 W=\prod_{3\le p\le1129}p,\quad m=2DW,\qquad
 0<c_0<2W,\quad c_0\text{ odd},\quad Dc_0=2\bmod W,\\
 A_0=m\lceil3X/(4m)\rceil+Dc_0-1,\qquad
 K=2^{k+300},\qquad Y=2^{k+180}.
 \end{gathered}
\]
The product is over primes. Draw \(a\) uniformly from
\([0,K)\) and \(\Delta_1,\ldots,\Delta_{24}\) independently
and uniformly from \([0,Y)\), all integers. The labels are
\[
        N_\epsilon=A_0+m\left(a+\sum_{j=1}^{24}
                     \epsilon_j\Delta_j\right),
                     \qquad\epsilon\in\{0,1\}^{24}.
\]
Let \(1\le r\le5\) and choose \(r\) vertices affinely
independent over the rationals. Choose any \(r-1\) bit
columns giving a nonsingular square matrix with the
leading column of ones. Hold the other shifts fixed
at **any** allowed values. Define
\[
             \rho=\frac{m/\varphi(m)}{\log(3X/4)},\qquad
             \lambda=\frac{m/\varphi(m)}{\log X}.
\]
Under Dirichlet GRH the conditional probability \(P\)
that all \(r\) labels are prime satisfies
\[
 \boxed{\quad
       (1-2^{-52})\rho^r \le P\le(1+2^{-52})\rho^r .
       \quad}                                                \tag{1}
\]
In particular
\[
       (1-2^{-52})\lambda^r\le P\le(1+2^{-25})\lambda^r .
\]
The bounds include all coincidences of labels that can
occur under the draw. They require no independence
assumption about primality. Averaging over the frozen
shifts gives the same bounds for every such tuple.

## The real region and the image lattice

Let \(M\) be the chosen matrix, \(\delta=|\det M|\), and
write the index vector of the labels as
\[
          z=b+Mx,\qquad x\in E=[0,K)\times[0,Y)^{r-1}.
\]
The vector \(b\) of fixed contributions is integral.
The map is one-to-one. The possible \(z\)'s are exactly
the points of \(\Lambda=b+M\mathbb Z^r\) in the real
parallelotope \(P_0=b+ME\). Its volume is \(\delta K Y^{r-1}\).

Subtract the first column from twice each other column
of \(M\). The result has entries \(\pm1\), so Hadamard's
inequality gives \(\delta\le r^{r/2}/2^{r-1}<4\).
Every cofactor has absolute value at most three as well.
For a square binary matrix of side \(s\le4\), border it
by an initial column of ones and an initial row consisting
of one followed by zeros. Expansion in that row gives
the original determinant, and the same bound applies
at side \(s+1\). The empty minor is one. Consequently
\[
                  \|M^{-1}\|_\infty\le 3r/\delta\le15
\]
in maximum row-sum norm.

The adjugate identity gives
\(\delta\mathbb Z^r\subset M\mathbb Z^r\). The lattice
has index \(\delta\), so the coset \(\Lambda\) is a
disjoint union of exactly \(\delta^{r-1}\) residue vectors
modulo \(\delta\). For each such vector the coordinate
conditions separate. In coordinate \(i\), residue \(v_i\)
gives the label progression
\[
                N_i=A_0+mv_i\bmod m\delta .
\]
The class is reduced since \(A_0\) is odd and equals
one modulo \(W\), and every prime dividing \(\delta\)
already divides \(m\). In particular
\[
                   \varphi(m\delta)=\delta\varphi(m).
\]
This accounts explicitly for the nonunit determinants
two and three. A new prime in the determinant could
change both this totient and the allowed residue vectors.

## Inner and outer boxes

Tile \(\mathbb R^r\) by half-open axis-aligned boxes of
side \(H=2^{k+120}\), with lower corners in \(H\mathbb Z^r\).
Let \(P_-\) be the union of boxes contained in \(P_0\),
and \(P_+\) the union of boxes meeting \(P_0\). Within a
box each coordinate of the inverse changes by less than
\(15H\). Therefore the image of \(E\) with each face
inset by \(15H\) lies inside \(P_-\). The outer union is
contained in the image of \(E\) expanded by the same
amount at each face. In particular
\[
  (1-30H/Y)^r\le\frac{\operatorname{vol}(P_-)}
                         {\delta K Y^{r-1}}
     \le1\le\frac{\operatorname{vol}(P_+)}
                         {\delta K Y^{r-1}}\le(1+30H/Y)^r .
\]
Since \(H/Y=2^{-60}\) and \(r\le5\), the deviations
are below \(151\cdot2^{-60}\) by the binomial expansion.
No lattice-point rounding of these volumes is needed.
Each is exactly the number of whole boxes times \(H^r\).

## Uniform prime count in one coordinate

For a coordinate interval \([h,h+H)\) of any outer box,
the exact integer-label interval is
\[
                  (A_0+mh-1,\ A_0+m(h+H)-1].
\]
The index endpoints lie in \([-H,K+24Y+H]\). We have
\(W<2^{1590}\), \(m<2^{k-456}\), \(mK<2^{-156}X\) and
\(0<A_0-3X/4<2m\). Thus both label endpoints lie
within \(2^{-154}X\) of \(3X/4\) and inside \((X/2,X)\).
This leaves the logarithmic integral over those endpoints
within relative \(2^{-150}\) of \(mH/\log(3X/4)\), by
the derivative of \(\log\) on that interval.

Use the existing [explicit cyclotomic estimate](quadratic_line_radius_strip_grh.md)
from [Lee, Appendix A, equation (39)](https://arxiv.org/pdf/2301.13457v2#page=24).
Here \(m\delta<X\), the endpoint logarithms exceed
\(\log(X/2)\), and \(\log X<2^{28}\). At either endpoint
\(y\) the error from \(\operatorname{Li}(y)/\varphi(m\delta)\)
is at most
\[
 \sqrt y\left(\frac{\log y}{8\pi}+\frac1{4\pi}
       +\frac6{\log y}
       +\left(\frac1{2\pi}+\frac3{\log y}\right)\log(m\delta)
       \right)<\sqrt X\log X .
\]
This uses Dirichlet GRH via cyclotomic factorization.
The difference of endpoints therefore costs less than
\(2^{29}\sqrt X\). The main term in one residue is
\(\rho H/\delta\). Relative to this term the last error
is below \(3\cdot2^{29+28-120}=3\cdot2^{-63}\).
Including the logarithmic integral variation gives
\[
        (1-2^{-61})\frac{\rho H}{\delta}
           \ \le\ \#\{\text{primes in the class}\}
           \ \le\ (1+2^{-61})\frac{\rho H}{\delta} .
\]
The endpoints implement half-open integer boxes even
when \(H\) is not a multiple of \(\delta\).

## Multiplication and cancellation

Within a fixed box and residue vector the exact count
of prime tuples is the product of the coordinate counts.
Summing the \(\delta^{r-1}\) choices gives bounds
\[
           (1\pm2^{-61})^r\frac{\rho^r H^r}{\delta}
\]
per box. Summing the lower over \(P_-\) and the upper
over \(P_+\), the volume factor \(\delta\) cancels the
remaining denominator. Divide by the exact number
\(KY^{r-1}\) of random inputs. The combined relative
error is at most
\[
           (1+151\cdot2^{-60})(1+2^{-61})^5-1<2^{-52}.
\]
This proves (1). The version at \(\lambda\) follows
from \(1<\rho/\lambda<2k/(2k-1)<1+2^{-28}\).

For factorial moments, multiply these probability bounds
by the number of **ordered affinely independent** tuples.
The dependent tuples require separate estimates. This
proof counts boxes analytically. Enumerating them or
replacing the independent integer shifts by a compressed
draw would require a separate cost or transfer argument.
No arithmetic jobs or timing measurements were used.
