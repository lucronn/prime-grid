# A common series for the Proth grid and one midpoint coefficient

The raw screen for \(1+29\cdot2^{332192807}\) is one coefficient of
\(fU^2\), at an index whose low 166,096,402 base-four digits are all
two. After reading 166,096,404 binary digits it is a single coefficient
of a polynomial in theta roots and Laurent powers of \(X\). The
remaining index still has 166,096,404 bits. The direct expansion grew
from 200 to 10,358 terms between steps six and nine.
[Replay](proth_diffusion_alternating.py) · [Group queries in a different coordinate](proth_diffusion_pascal.md)

## Shared change of variable

Use binary series. Put \(E(q)=\prod_{n>0}(1+q^n)\),
\(\Delta(q)=qE(q)^{24}\), \(Q=\Delta^{-1}\) under composition,
\(f(X)=E(Q(X))\), and
\[
 U=1+XU^4=\sum_{j\ge0}X^{(4^j-1)/3},\qquad
 F(q)=E(q^3)^6/E(q).
\]
The [level-three identity](grid_inspector_mersenne_cubic.md) gives
\(U(\Delta)=E(q^3)^3/E(q)^9\). Write \(D=4^r,\ m=2r+3\),
\(e=2(D-1)/3\), and let \(S_{b,c}\) keep coefficients numbered
\(bn+c\) and move them to \(n\). The [two-square identity](proth_eta.md)
gives the entire raw row
\[
 H=S_{D,e}F,\qquad
 H_t=\#\{x,y>0:x^2+16y^2=1+(2+3t)2^m\}\pmod2.
\]
The same row comes from a repeated section of a fixed second series.
\[
 V=S_{D,e}(fU^2),\qquad \boxed{H(q)=E(q)^{16} V(\Delta(q)).}
\]
Indeed the change \(X=\Delta(q)\) preserves the logarithmic
differential. For a formal justification the constant term of
\(\Delta^b\) vanishes for nonzero integers \(b\), since removing
the power of two in \(b\) by Frobenius leaves only odd degrees.
Consequently
\[
 V_t=[q^{Dt+e}]F(q)E(q)^{-D(16+24t)}
     =[q^t]H(q)E(q)^{-16-24t}.
\]
Applying the same change to \(E(Q)^{-16}H(Q)\) proves the claim.

At \(t=9\), \(V_9=H_9+H_1\) because the multiplier \(E^{-232}\)
is \(1+q^8\) through degree nine. At \(m=332192807\) the number
\(1+5\cdot2^m\) is 21 modulo 49. A single factor of the prime
seven precludes a sum of two squares. Therefore \(H_9=V_9\).

## The even and odd pieces of f

Let \(\Lambda_b=S_{2,b}\), \(f_i=\Lambda_0^i f\), \(N=2^i\),
\(M=4N\), \(j=i+2\). Take the [theta roots](proth_diffusion_scalar.md)
with subscript \(a\) read up to sign modulo \(2^j\).
\[
 C_i=A_{j,1/3},\qquad C_0=1,\qquad
 C_{i+1}^2+C_i C_{i+1}=X^{2N-1}.
\]
Here \(1/3\) denotes the inverse of three. The least absolute
representative at level \(j\) is \(c=(M+(-1)^{i+1})/3\).
At the next level \(A_{j+1,c}=B_{i+1}\) is the lower lift.
The other lift is \(C_{i+1}\) and their sum is \(C_i\).
The section multiplier is
\[
                  g_i=\frac{\Lambda_1 f_i}{f_{i+1}}
                      =\frac{C_{i+1}}{X^N}.                     \tag{1}
\]

Here is a proof using a norm-preserving involution. Write \(q=s^3\).
Even sections commute with substitution of \(\Delta\) since its
powers of odd exponent have only odd degrees. Euler's pentagonal
formula gives
\[
 s f_i(\Delta(s^3))^{8N}
   =\sum_{x\equiv1\bmod M,\ 3\nmid x}s^{x^2}=:L_j.
\]
Indeed the exponent test is \(x^2=1\bmod 8N\), equivalent to
\(x=\pm1\bmod M\), and exactly one sign remains. The first
absolute representative after 1 coprime to three is \(M+(-1)^i\).
Thus \(f_i=1+X^{c_i}+\cdots\) with \(c_i=(2N+(-1)^i)/3\).

Write \(Y_{j,a}(q)=\sum_{y\equiv a\bmod 2^j}q^{y^2}\).
Then
\[
 \frac{L_{j+1}}{L_j}=\frac{Y_{j+1,c}(s^3)}{Y_{j,c}(s^3)} .
\]
To verify this equality cross-multiply. Sign \(z=\pm3y\) to be
one modulo \(M\). The numerator lift on the right has
\(z=1+M\bmod 2M\), and that on the left has \(x=1\bmod 2M\).
After cancellation the pairs left have \(x=z\bmod 2M\),
both one modulo \(M\), \(3\nmid x,\ 3\mid z\). The involution
\[
 (x,z)\longmapsto ((x+z)/2,(3x-z)/2)
\]
preserves these conditions and \(3x^2+z^2\). A fixed point would
have \(x=z\), impossible modulo three. Taking the \(8N\)-th root
and using the theta ratio now gives \(f_{i+1}^2/f_i=B_{i+1}/C_i\).
Since \(f_i=f_{i+1}^2+X(\Lambda_1 f_i)^2\), the square of the
left side of (1) is \(C_{i+1}/(X B_{i+1})=C_{i+1}^2/X^{2N}\).

## Alternating sections and a stopping point

Read the digits \(0,1,0,1,\ldots\) from the low end of the index.
After \(i\) steps the result is \(f_i(U^2+p_i)\) for even \(i\)
and \(f_i(U+p_i)\) for odd \(i\). Starting with \(p_0=0\), the
product rule for binary sections and \(U=1+XU^4\) give
\[
 p_{i+1}=
 \begin{cases}
 \Lambda_0p_i+Xg_i\Lambda_1p_i,& i\ {\rm even},\\
 \Lambda_1p_i+g_i(1+\Lambda_0p_i),&i\ {\rm odd}.
 \end{cases}                                                   \tag{2}
\]
For even \(r\ge2\), stop at \(i=r+2\). The remaining index for
\(V_9\) is
\[
 b=\left\lfloor\frac{29\cdot 4^r-2}{3\cdot2^i}\right\rfloor
   =\frac{29\cdot2^{r-2}-2}{3}<c_i=\frac{32\cdot2^{r-2}+1}{3}.
\]
Thus \(f_i\) is one to the required precision. A term of \(U^2\)
at \(b\) would require \(29\cdot2^{r-2}=2\cdot4^j\). This proves
\(V_9=[X^b]p_i\).

One can even drop the last insertion \(g_{i-1}\) at prize size.
Writing \(J=2^r\), its contribution equals
\([X^{2b+4J+1}]X C_i^2\) by squaring. The index is
\(I=(53J/2-1)/3\). The [Lambert expression](proth_diffusion_scalar.md)
for \(X C_i^2\) after substitution counts products of odd positive
integers, with one operand congruent to \(\pm1/3\bmod 16J\).
Only the product \(1\cdot(16J-1)/3\) fits through \(I\). The
change-of-variable factor \(E^{-24I}=E^{8-212J}\) agrees with
\(E^8\) through that index. An Euler pentagonal term would require
\(1+3(I-(16J-1)/3)=1+21\cdot2^{r-1}\) to be a square.
The first odd square above one congruent to one modulo \(2^{r-1}\)
is \((2^{r-2}-1)^2\), already too large for \(r\ge10\).
The [coordinate bound](proth_diffusion_swap.md) also removes
this level in the square representation.

## What the experiment costs

For a monomial in (2), process the highest root first, replacing an
odd factor \(C_j\) by \((C_j^2+X^{2^j-1})/C_{j-1}\). This works
for negative exponents too. The accumulated power of \(X\) selects
the binary section. Cancel identical monomials after every step.

| Binary steps | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Terms | 1 | 4 | 19 | 56 | 200 | 690 | 2,672 | 10,358 |

The literal expansion of a single isolated insertion \(C_j/X^{2^{j-1}}\)
in the next step already branches \(2^j\) ways before merging. Each
odd root passes a minus one to the next lower root. Both choices
occur at every level and both section parities are used. This
cost applies to separate expansion. The counts give no general
lower bound on an implicit evaluation of the sum.

A separate reversion of the pentagonal series through 16,384
coefficients checked 288 multiplier coefficients and 320 alternating
coefficients. Transforming back to the label row agreed with 160
direct square counts. At \(r=2,4,6\) the midpoint indices 9, 38,
154 all gave one. The direct pairs \((H_1,H_9)\) were \((1,0)\),
\((0,1)\), \((1,0)\), so dropping the correction without its
arithmetic witness would give two wrong answers. The replay took
0.3000 CPU seconds in the [combined run](proth_diffusion_pascal.md).
