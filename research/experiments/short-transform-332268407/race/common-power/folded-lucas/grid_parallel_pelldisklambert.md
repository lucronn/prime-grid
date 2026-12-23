# A cyclic tower for the disk’s binary sections

An individual odd residue strip modulo \(4L\) has **exact algebraic
degree \(2L\)** over the [disk coordinate](grid_parallel_pelldisketa.md)
\(u=\lambda(z)\), for every power of two \(L\). The strips here are
Lambert series for divisors and arise as logarithmic derivatives of
the square lists. Their equations can be generated together. The
[replay](grid_parallel_pelldisklambert.py) certifies 63 polynomial
coefficients of the common equation using 24,641 terms in z.

The result limits calculations that store an entire field basis.
It leaves open how much work a single selected coefficient requires.
The replay does not evaluate the [prize input block](grid_parallel_pelldiskseries.md).

## The first sections of the disk

All reductions are binary. Use
\[
 C=1+u+u^2,\qquad Q=1+u^3,\qquad Z=(1+u)C^5=QC^4,\qquad
 \Delta=\sum_{a>0,\ a\ \mathrm{odd}}z^{a^2}=uZ.
\]
To verify the last equality, write \(E=\prod_{j>0}(1+z^j)\) and
\(\psi=\sum_{j\ge0}z^{j(j+1)/2}=E^3\) by Jacobi. In the notation
of the [product derivation](grid_parallel_pelldisketa.md#from-products-to-the-sparse-coordinate),
\(R=E^2/A_1=A_1^4(1+u)\) with \(A_1\) the product at residues
\(\pm1\bmod 5\). Hence \(R^5=E^8(1+u)\). Using the formula there
for \(zR^{15}\) gives \(uZ=zE^{24}=z\psi^8\).
The Jacobi identity follows by differentiating the sine series
at zero. [DLMF 20.2.1](https://dlmf.nist.gov/20.2.E1) ·
[DLMF 20.4.2](https://dlmf.nist.gov/20.4.E2)

For any odd r modulo \(4L\), define the strip
\[
 H_{L,r}=\sum_{d>0,\ d\equiv\pm r\bmod 4L}\frac{z^d}{1+z^d}.
\]
The triple product shows that this equals the logarithmic derivative
\(z\partial_z\log\sum_{n\in\mathbb Z}z^{2Ln^2+(2L-r)n}\) for
\(0<r<2L\). The multiples of \(4L\) in the product drop out under
differentiation. [DLMF 20.5.9](https://dlmf.nist.gov/20.5.E9)

For the link to the progression, let \(\mathcal L(u)=u/z\) and
\(\Psi(u)=\psi(z)\) with \(u=\lambda(z)\). Put
\[
 S=K+B,\quad a=S/15,\quad \beta=-(S+7)/120,\quad
 F_*=(1+u)^{98/15} C^{14/3}\mathcal L^a,\qquad G=\Psi^a Z^\beta .
\]
Write \(\Lambda_{n,r}\sum f_j u^j=\sum_{j\ge0}f_{nj+r}u^j\).
By \(\Psi^8=\mathcal L Z\) one has \(QF_*=(QG)^8\).
Since \(\Lambda_{8,0}(1/Q)=1/Q\), this gives
\(\Lambda_{8,0} F_*=G\) exactly. Write \(w=H_{1,1}\), \(h=H_{2,3}\).
Then
\[
 w^2+w=\Delta,\qquad h^2+h=\Delta w^2.                         \tag{1}
\]
The first equation follows by counting divisors of odd n modulo two.
The second follows below from the first two polynomial rows.

At the prize parameters \(S=1\bmod32\), so \(a=-1\bmod4\) and
\(\beta=1\bmod4\). Since \(z\partial_z\log\psi=w\) and
\(z\partial_z\log u=Q\),
\[
 uG'/G=(w+u^3)/Q,\qquad
 G_2^2=G(1+w)/Q,\qquad G_2=\Lambda_{16,0} F_* .
\]
Indeed the even part of G is \(G+uG'\). Also
\(\psi(1+w)=(\sum_{n\in\mathbb Z}z^{4n^2+n})^2\) by retaining
the even triangular exponents. Thus
\[
 G_2=\left(\sum_{n\in\mathbb Z}z^{4n^2+n}\right)
     \psi^{(a-1)/2} Q^{(\beta-1)/2} C^{2\beta},
 \qquad
 (\Lambda_{32,16} F_*)^2=\frac{G_2(h+w)}{uQ}.
\]
The second equation takes the odd section of \(G_2\) via its
derivative. All required indices \((S-17)/15+Bt\) are \(16\bmod32\).

## Encoding all residues

Now put \(M=4L,\ t=1+X,\ b_j=(-3)^j\bmod M\) in \([1,M)\),
\(0\le j<L\). Work modulo \(X^L\), where \(t^L=1\).
The \(b_j\) run through the residues \(1\bmod4\) by
\(v_2((-3)^{2^i}-1)=i+2\). Define
\[
 A=\sum_{j=0}^{L-1}t^j H_{L,b_j},\qquad
 D=t\sum_{j=0}^{L-1}\left\lfloor-3b_j/M\right\rfloor t^j,\qquad
 F=D+XA,\quad U=F/D.
\]
The sum of the floors is \(-4\sum b_j/M=-(2L-1)\). Consequently
\(D(0)=1\), \(U(0,z)=1\) and \(U(X,0)=1\) in the variable order
\((X,z)\). The floor term comes from the constant of a weight-one
series and ensures modular covariance under a shift of j.

Use \(\theta=z\partial_z\), and let \(\Phi\) square coefficients
while fixing X. The resulting identities hold for every L.
\[
 \begin{aligned}
 R(X)&=\theta F/F\ \in\mathbf F_2[\Delta][X]/X^L,\\
 \Phi(U)&=(1+R)U,\\
 U&=\prod_{i\ge0}(1+R(X,\Delta^{2^i}))^{-1}.
 \end{aligned}                                                   \tag{2}
\]
The symbol R from here on denotes this logarithmic derivative.
Indeed \(\theta A=A+\Phi(A)\) by separating odd and even multiples
of each odd d. This gives the second equation, and iteration gives
the last since each coefficient of R vanishes at \(z=0\).
The proof of polynomiality follows below.

For a single positive exponent k, residue substitution using
\(z\Delta'/\Delta=1\) gives a finite expression
\[
 [\Delta^k]R=[z^k]\psi^{-8k}\sum_{r=1}^{\min(k,L-1)}
                       (X/D)^r A^{r-1}\theta A .
\]
Here \(A\) and \(\theta A\) each start in degree one, so no
higher powers contribute.

In increasing X order the second equation is triangular with one
equation \(y^2+y=\text{known terms}\) per coefficient. For \(L\ge4\),
the two lowest X coefficients of A are w and h since odd j correspond
to \(\pm3\bmod8\). Comparing coefficients of \(\theta F=RF\) at
\(X,X^2\), with \(D=1+X+\cdots\) and \(R_1=\Delta,\ R_2=\Delta+\Delta^2\),
gives (1). Length four suffices. Reducing from doubled length preserves
A and D because paired residues \(b,b+M\) have identical weights modulo
\(X^L\), and their two floors at modulus \(2M\) sum to the old floor
minus two.

## An integral lift

Write \(z=e^{2\pi i\tau}\). For \(1\le b<M\) use
\[
 E_b(\tau)=\tfrac12-b/M+\sum_{d>0}
   \big([d=b\bmod M]-[d=-b\bmod M]\big)\frac{z^d}{1-z^d}.
\]
These are weight-one forms on \(\Gamma_1(M)\).
Here are details to fix the constants and the character.
For the Jacobi function \(\vartheta(v,\tau)=\theta_1(\pi v\mid\tau)\)
let \(J=(2\pi i)^{-1}\partial_v\log\vartheta\).
The quasi-periodicity and two modular generators give
\[
 J(v+n\tau+m,\tau)=J(v,\tau)-n,\qquad
 J\!\left(\frac{v}{c\tau+d},\gamma\tau\right)
       =(c\tau+d)J(v,\tau)+cv
\]
for \(\gamma=\left(\begin{smallmatrix}a&b'\\c&d\end{smallmatrix}\right)
\in\mathrm{SL}_2(\mathbb Z)\).
Thus \(f_{r,s}=-J(r\tau+s,\tau)-r\) transforms by
\((r,s)\mapsto(r,s)\gamma\) under the weight-one slash action.
It depends on the pair modulo integers and negates under sign reversal.
For rational pairs outside \(\mathbb Z^2\) it is holomorphic on the
upper half-plane and bounded at every cusp, by reducing \(0\le r<1\)
in the Jacobi product after each transformation. That product gives
\(E_b(\tau)=f_{b/M,0}(M\tau)\). Scaling the argument preserves
holomorphy at rational cusps, since the matrix carrying infinity
to a given rational cusp differs from an integral cusp representative
by an upper triangular rational change with positive scale.
For \(\gamma\in\Gamma_0(M)\), the corresponding matrix at \(M\tau\)
has entries \(a,Mb',c/M,d\). Thus \(E_b|_1\gamma=E_{ab\bmod M}\).
[DLMF 20.2.6](https://dlmf.nist.gov/20.2.E6) ·
[DLMF 20.5.1](https://dlmf.nist.gov/20.5.E1) ·
[DLMF 20.7.26](https://dlmf.nist.gov/20.7.E26) ·
[DLMF 20.7.30](https://dlmf.nist.gov/20.7.E30)

The lift
\[
 \widetilde F=\sum_{j=0}^{L-1}t^j(E_{b_j}+3E_{b_{j-1}})
\]
uses cyclic indices. Its j-th summand before weighting has constant
\(2+\lfloor-3b_{j-1}/M\rfloor\), hence integral coefficients.
Its reduction is F. Put
\(\widetilde B=\widetilde F(\tau)-\widetilde F(2\tau)\), which
reduces to \(\theta F\). Both are forms on \(\Gamma_1(2M)\).
For each \(\gamma\in\Gamma_0(2M)\), the action on the summands is
a cyclic shift with a common sign, including at \(2\tau\). After
reduction modulo two and \(X^L\), both transforms are multiplied
by the same \(t^k\).

## Why the coefficients are polynomials

We use the following argument also for a second numerator below.
Suppose integral forms B and F on \(\Gamma_1(2M)\), of odd weights
and with integral \(\Gamma_0(2M)\) translates, transform modulo two
by the same factor \(t^k\). Suppose the X-constant of F reduces to
one. We show that each X coefficient of the reduced quotient B/F is
a polynomial in \(\Delta\), to the precision of the transformation law.

Assume this holds below index i. From B subtract F times the known
polynomial rows. Homogenize all terms to a common odd weight using
the classical weight-12 discriminant with reduction \(\Delta\) and
the weight-two form \(P=2E_2(2\tau)-E_2(\tau)\equiv1\bmod2\).
The latter is the logarithmic derivative of the discriminant ratio
at \(2\tau,\tau\), normalized by \(2\pi i\). Its anomalous terms
cancel. The error coefficient W at i transforms to the same
reduction under every \(\Gamma_0(2M)\) translate because all lower
errors vanish. This reduction equals the desired quotient coefficient.

Take the product of the translates of W over
\(\Gamma_1(2M)\backslash\Gamma_0(2M)\). This is an integral form
of even weight and trivial character on \(\Gamma_0(2M)\), reducing
to \(W^M\) since \(\varphi(2M)=M\). Apply \(U_2\), which takes
\(a_{2n}\) to position n, exactly \(\log_2 M\) times. Each step
lowers the level N to \(N/2\) when \(4\mid N\). Explicitly, average
the translates \(f((\tau+j)/2)\) for \(j=0,1\). For
\(\gamma\in\Gamma_0(N/2)\) and \(k=b'+j\bmod2\),
\[
 \begin{pmatrix}1&j\\0&2\end{pmatrix}\gamma
 \begin{pmatrix}1&k\\0&2\end{pmatrix}^{-1}
 =
 \begin{pmatrix}
 a+jc &(b'+jd-k(a+jc))/2\\2c&d-kc
 \end{pmatrix}\in\Gamma_0(N).
\]
The two terms permute and the rational maps preserve cusp holomorphy.
The resulting level-two form reduces to W by Frobenius.

Finally \(J_4=(E_4(\tau)-E_4(2\tau))/240\) is an integral form
of weight four, leading term z and reduction \(\Delta\).
Indeed its coefficient at n counts odd divisors modulo two for
odd n and vanishes for even n. At even weight h, subtract integral
multiples of \(P^{(h-4j)/2}J_4^j\) in order for
\(0\le j\le\lfloor h/4\rfloor\). These have leading terms \(z^j\).
The remainder vanishes modulo two by the level-two Sturm bound
\(h/4\), proving polynomiality. Applying this argument to
\(\widetilde B,\widetilde F\) proves (2).
The congruence bound used here and below is J. Sturm, *On the
congruence of modular forms*, Lecture Notes in Mathematics 1240
(1987), 275–280.

## The degree of a strip

For odd d define a multiplicative operation on units
\[
 P_d(f)(X)=\prod_{\zeta^d=1}f(\zeta X^{1/d})
                \pmod {X^{\lceil L/d\rceil}}.
\]
The product is a polynomial operation on the inputs with integer
coefficients by the resultant with \(Y^d-X\). This precision uses
only original indices below L. In particular \(P_d(t)=t\) since
d is odd. Lift U by multiplying \(\widetilde F\) by an integral
lift of \(D^{-1}\) truncated in X. Its weight is one, and
\(P_d\) of the lift has weight d. Both transform modulo two by
the same \(t^k\). The preceding argument therefore gives
\[
                    P_d(U)/U\in\mathbf F_2[\Delta][X]/X^{\lceil L/d\rceil}.
\]

The coefficients of U generate a finite separable extension of
\(\mathbf F_2(u)\) by (2). For each embedding \(\sigma\) fixing u
put \(T=\sigma(U)/U\). Equation (2) gives \(\Phi(T)=T\), so its
coefficients are binary. All conjugates thus lie in the same
extension. The embeddings act by multiplication by T and form
a subgroup of the binary units. They obey \(P_d(T)=T\) for every
odd d by the rational quotient above.

These conditions force \(T=t^k\). Divide by powers
\(t^{2^i}=1+X^{2^i}\) in increasing i to kill the coefficients
at powers of two, preserving the conditions. If the remaining
unit has a first positive term \(X^{2^i d}\), odd \(d>1\), its
image under \(P_d\) has first positive term \(X^{2^i}\) since
all d factors contribute there. This contradicts invariance.
The group therefore has order at most L.

For \(L\ge2\), the X-linear coefficient of U is w. Its equation
\(w^2+w=uZ\) has no rational solution. Reducing \(uZ\) modulo
\(f^2+f\) leaves \(u+u^3+u^5+u^9\), with an odd pole at infinity.
Thus some automorphism changes w by one, so T starts \(1+X\)
and has order L. The group is cyclic of that order.

To read every strip modulo \(4L\), apply the result at length
**\(2L\)**. The order-two element multiplies F by
\(1+X^L\), hence adds \(X^{L-1}\) to A modulo \(X^L\).
There \(X^{L-1}=(1+t)^{L-1}=\sum_{j=0}^{L-1}t^j\), and the
coefficients in the t basis are exactly the original strips.
Every strip changes by one. Every nontrivial subgroup of a cyclic
group of order \(2L\) contains that order-two element. Each strip
therefore has trivial stabilizer and degree exactly \(2L\).

## Finite check and precision

For \(L=64,\ M=256\), the replay finds degrees at most 32 for
all 63 positive X coefficients of R. Their first eight exponent
sets in \(\Delta\) are
\[
 \{1\},\ \{1,2\},\ \varnothing,\ \{1,2,4\},\
 \{1\},\ \{1,3\},\ \varnothing,\ \{1,2,3,4,8\}.
\]
The last is \(\{9,21\}\) at index 63. To certify these polynomials,
homogenize the first hypothetical wrong row of
\(\widetilde B-\widetilde F R\) to weight \(12\cdot32+1=385\).
Its translate product as above has weight \(385M\), level \(2M\)
and reduction the M-th power of the error. Since the level index
is \(3M\), the first wrong z coefficient would occur by
\(385(3M)/12=24,640\). All rows agree through that index inclusively.

As a separate check, let \(V=1+R\). Factor V by successively
matching each X coefficient with \(1+v_n X^n\). For each of the
31 odd d from 3 to 63 the replay uses \(c=\gcd(n,d)\) and
\[
 P_d(1+v_n X^n)=(1+v_n^{d/c}X^{n/c})^c
\]
to solve \(\Phi(Y)=(P_d(V)/V)Y\) for \(Y=P_d(U)/U\).
Each coefficient equation \(y^2+y=b\) was solved as a polynomial
by cancelling the highest even exponent and checking the residual
exactly. The zero constant in \(\Delta\) fixes the branch at every
positive X index. The largest degree obtained was 31.

The polynomiality proof supplies no comparable uniform degree bound
as L grows. Computing the full Lambert field explicitly doubles its
degree with each additional binary residue bit. A contraction that
uses only the requested indices could bypass this representation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_pelldisklambert.py
~~~
