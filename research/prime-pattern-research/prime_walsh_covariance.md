# Covariance for deterministic Walsh rankings

## Question

Use the [common-length overlap signs](prime_reflection_weights.md)
on \(t=2^{24}\) slots. For \(H_{se}=(-1)^{s\cdot e}\), write
\[
 X_s=t^{-1/2}\sum_e H_{se}v_e .
\]
Take the six largest \(X_s^2\), with any tie resolution. The
correlation between *different* squared coordinates matters when
bounding the chance of fewer than six entries above a threshold.
The calculation below also allows distinct row polynomials,
subsets of rows and any real sign matrix with orthogonal rows.
Choose the matrix and row weights independently of the new anchor,
possibly using the public grid.

Write \(\mathbb E_0\) for independent fair input signs and
\(\mathbb E_a\) for the actual sign vector on a uniform anchor with
the grid fixed. The exact threshold example uses the fair law.
The polynomial estimates below transfer to the physical labels.

## A diagonal covariance calculation

On the lattice of \(X_s\) define
\[
 K_j(X_s)=\binom tj^{-1/2}
             \sum_{|A|=j}\prod_{e\in A}H_{se}v_e .
\]
The generating polynomial before normalization is
\((1+z)^{(t+\sqrt t X_s)/2}(1-z)^{(t-\sqrt t X_s)/2}\).
Thus \(K_j\) is a degree-\(j\) polynomial in its argument. The
functions \(K_0,\ldots,K_t\) are an orthonormal basis of the
one-coordinate law by orthogonality of the sign monomials. For
distinct rows \(s,r\) only identical monomials survive in the
cross moment. Half of the signs \(H_{se}H_{re}\) are positive and
half negative, giving
\[
 \mathbb E_0 K_j(X_s)K_k(X_r)
 ={\bf1}_{j=k}\lambda_j,\qquad
 \lambda_j=\frac{[z^j](1-z^2)^{t/2}}{\binom tj}.
\]
In particular \(\lambda_{2a}=(-1)^a\binom{t/2}a/\binom t{2a}\),
all odd entries vanish and
\[
 \lambda_2=-1/(t-1),\quad \lambda_4=3/((t-1)(t-3)),\quad
 \left|\frac{\lambda_{2a+2}}{\lambda_{2a}}\right|
                      =\frac{2a+1}{t-2a-1}.
\]
Since \(4\mid t\), \(\lambda_{t-j}=\lambda_j\).

For functions \(P_s=\sum_j c_{s,j}K_j\), use zeros for absent rows.
The exact variance is
\[
 \operatorname{Var}_0\sum_s P_s(X_s)
 =\sum_{j=1}^t\left[
 (1-\lambda_j)\sum_s c_{s,j}^2+
             \lambda_j\left(\sum_s c_{s,j}\right)^2\right].     \tag{1}
\]
For \(1\le j<t\) the largest eigenvalue is at most
\(C=1+3/(t-3)\). Indeed the eigenvalues are \(1-\lambda_j\)
and \(1+(t-1)\lambda_j\). The ratio formula gives
\(-1/(t-1)\le\lambda_j\le\lambda_4\) in this range.
At degree \(t\) all rows have the same \(K_t\), since their
products of matrix signs agree. This contributes exactly
\((\sum_s c_{s,t})^2\).

Consequently for degrees below \(t\) an upper bound is
\(C\sum_s\operatorname{Var}_0 P_s(X_s)\).
For the same polynomial \(P\) of degree at most \(t-4\) on every
row, the degree-two contribution cancels exactly. A sharper bound is
\[
      V=Ct\left(\operatorname{Var}_0 P(X)-c_2^2\right),\qquad
      c_2=\mathbb E_0 P(X)\frac{X^2-1}{\sqrt{2(1-1/t)}}.        \tag{2}
\]
This cancellation also follows from \(\sum_s X_s^2=t\).

## Exact fair-cube benchmark at \(A=20.25\)

Take \(P={\bf1}_{X^2\ge A}\) including both endpoints. With
\(m=t/2,\ j=9216,\ b=m-j\), its mean and degree-\(t\) coefficient are
\[
 p=2^{1-t}\sum_{r=0}^b\binom tr,\qquad
 c_t=(-1)^b2^{1-t}\binom{t-1}b.
\]
The alternating sum follows by Pascal's identity. It gives
\(|c_t|=(1+j/m)p_b\) for \(p_b=2^{-t}\binom tb\).
For the number \(D\) of qualifying coordinates, (1) gives
\[
     \mu=tp,\qquad
     \operatorname{Var}_0D\le Ctp(1-p)+t^2c_t^2 .
\]
The last summand accounts for the shared input parity even in
the exact discontinuous test.

Here are elementary bounds with room for rounding. Wallis' bounds
put the central mass between \(1/\sqrt{\pi(m+1/2)}\) and
\(1/\sqrt{\pi m}\). The ratio to central mass is
\(\prod_{r=1}^j(1-(2r-1)/(m+r))\). Bounding \(\log(1-x)\)
between \(-x/(1-x)\) and \(-x\) puts that ratio between
\(\exp(-j^2/(m-j+1))\) and \(\exp(-j^2/(m+j))\).
Thus \(7.6\cdot10^{-9}<p_b<8\cdot10^{-9}\), using
\(3.14<\pi<22/7\) and
\(3.94\cdot10^{-5}<e^{-10.14}<e^{-10.11}<4.07\cdot10^{-5}\).
The latter inequalities follow by summing the exponential series
for the positive arguments through degree 44 and bounding the
remaining tail by the first omitted term times \(1/(1-10.14/46)\).

Put \(\rho=b/(t-b+1)\). The ratio
\(\binom t{b-k}/\binom tb\) lies between
\(\rho^k(1-k(k-1)/b)\) and \(\rho^k\). For the lower bound, after
extracting \(\rho^k\) each successive factor is
\((1-h/b)/(1+h/(t-b+1))\), \(0\le h<k\), so the total loss
is at most \(\sum_h 2h/b\). Extend by zero after \(k=b\).
Summing gives
\[
 432<\frac{1}{1-\rho}
       \left(1-\frac{2\rho^2}{b(1-\rho)^2}\right)
       \le\frac{p}{2p_b}\le\frac{1}{1-\rho}<456.
\]
Indeed \(455<1/(1-\rho)<456\) and \(2\cdot456^2/b<.05\).
It follows that \(110<\mu<123\), \(t^2c_t^2<.019\) and
\(\operatorname{Var}_0D<\mu+.02\). The one-sided variance inequality
gives \(\Pr_0(D\le5)<.01\). This benchmark includes ties. The
degree-\(t\) calculation alone does not transfer this probability
to a rounded grid.

## Transfer of a centered polynomial square

For \(d\ge1\) put \(D_d=\sum_{i=0}^d\binom ti\).
If \(W(v)\) has multilinear degree at most \(d\), its Walsh
coefficients on the input cube satisfy
\[
 \|\widehat{W^2}\|_1\le\|\widehat W\|_1^2
                     \le D_d\,\mathbb E_0 W^2.                 \tag{3}
\]
The first step uses convolution and the second uses Cauchy–Schwarz.
This handles an arbitrary centering constant inside \(W\).

Use the [rounded grid and prime-pool assumption](prime_reflection_runs.md).
Outside the first five exceptional grid events, of combined
probability below .025977, every nonempty even product of at most
332 signs has correlation at most \(2^{27+9-3207}=2^{-3171}\)
at any additive phase of the anchor. Odd products have the stronger
[leading-bit bound](prime_reflection_grid.md). Since
\[
 D_{166}\le167(3t/166)^{166}<2^{3038},
 \qquad (3t/166)^4<2^{73},
\]
on every such grid
\[
 \left|\mathbb E_a W^2-\mathbb E_0 W^2\right|
                \le 2^{-133}\mathbb E_0 W^2,\qquad d\le166.    \tag{4}
\]
The bound uses the degree of the unsquared polynomial in the
signs. For \(W\) built from polynomials in \(X_s^2\), degree 83
in that argument is allowed.

Let \(L_s(X_s)\le{\bf1}_{w_sX_s^2\ge A}\) on the entire attainable
lattice and \(\deg L_s\le166\). Set \(M=\sum_s L_s(X_s)\),
\(\nu=\mathbb E_0 M>5\), and bound its fair variance by \(V\)
from (1) or (2). Whenever at most five qualify, \(M\le5\).
Use (4) with \(W=M-\nu-V/(\nu-5)\). The resulting bound is
\[
  \Pr_a(\text{at most five qualify})
       \le (1+2^{-133})\frac{V}{V+(\nu-5)^2}.                  \tag{5}
\]
This uses the fair variance directly, avoiding a subtraction of
two large approximate moments.

## A separate degree allowance for the prime tail

Use a majorant \(U_s(X_s)\ge{\bf1}_{w_sX_s^2\ge A}\) on the
lattice, with \(U_s\) nonnegative on the whole real line. A
univariate polynomial of degree at most \(2d\) with this sign
condition is a sum of squares of polynomials of degree at most
\(d\), by pairing conjugate roots and splitting the complex
square modulus. Thus (3) gives
\(\|\widehat U_s\|_1\le D_d\mathbb E_0 U_s\). If nonnegativity
is guaranteed only on the lattice, the direct bound
\(D_{2d}\mathbb E_0 U_s\) follows by bounding each coefficient
separately.

The [Ramanujan square calculation](prime_reflection_weights.md)
with exponent \(z\) has absolute nonconstant mass times \(G\)
at most \(2^{2z+48}\). Below are sufficient choices for the
sum-of-squares case. The product bound includes carry intervals
and the additive phase conversion.

| Maximum degree \(2d\) in \(X\) | \(D_d\) below | Nonempty product bound | \(z\) |
| ---: | ---: | ---: | ---: |
| 8 | \(2^{99}\) | \(2^{-15261}\) | 7,500 |
| 28 | \(2^{312}\) | \(2^{-9625}\) | 4,550 |
| 86 | \(2^{909}\) | \(2^{-5963}\) | 2,450 |
| 110 | \(2^{1106}\) | \(2^{-3543}\) | 1,140 |

Each row follows from \(D_d\le(d+1)(3t/d)^d\) and the
[guard table](prime_reflection_runs.md). Multiplying the second
and third entries by \(2^{2z+48}\) costs below \(2^{-105}\).
The empty Walsh term at a nonconstant primitive frequency costs
at most \(2^{2z-n}\) before this multiplication, with
\(n=166096853\). At the constant sieve frequency the same
nonempty product bound applies without the mass factor.
Since \(1/G\le12.59690/(z\log2)\), on every good grid
\[
 \mathbb E_a\sum_s U_s(X_s){\bf1}_{N_s\ {\rm prime}}
  \le (1+2^{-100})\frac{12.59690}{z\log2}
                                   \sum_s\mathbb E_0 U_s.      \tag{6}
\]
Each term is priced relative to its own mean. There is no
additional factor of \(t\) beyond the sum displayed.

When six or more scores meet the inclusive threshold, every
top-six slot meets it for any tie rule. Hence one may add (5),
(6) and the exceptional grid probability once. The covariance
and transfer estimates support separate choices of the two
polynomial degrees. Achieving a useful numerical ceiling also
requires minorants and majorants with suitable fair moments.
All computations of the features, the transform, sorting,
training and proofs are granted free in these upper bounds.
