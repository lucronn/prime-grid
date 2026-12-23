# Exact spectrum of the dyadic norm graph

## Protocol · 2026-12-19

On each oriented branch of the [reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md),
impose the dyadic norm constraint before testing the height.
Determine the exact valuation of the graph Hessian, the
support and magnitude of every primitive Fourier mode,
and the cost of its phase. Keep the small moduli, where
the quadratic approximation alone can change the sign.
The [graph application](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
handles the finite physical input, comparisons and pricing.

## Coordinates and Fourier convention

Let \(D=2^{d_0}\), \(d_0=111490646\), and put
\[
 P=\begin{pmatrix}-1&1\\1&1\end{pmatrix},\qquad
 A=\operatorname{diag}(P,-3P),\qquad
 B=\operatorname{diag}(1,1,3,3).
\]
Fix \(\epsilon,\delta\in\{0,1\}\). On this branch write
\[
 Z=(u,v,c,d)^t=Z_0+4(t_1,t_2,t_3,s)^t,\qquad
 Z_0=(1,2\epsilon,1,2\delta)^t .
\]
The physical outputs and norm polynomial are
\[
 x=Z^tAZ/2,\qquad y=Z^tBZ/2,\qquad
 \Delta=x^2-2y^2,\qquad J=(\Delta-1)/8 .
\]
Here \(x=1\bmod4\), \(y\) is even and \(J\) has
integral coefficients in the four parameters. Work
over \(\mathbb Z_2\) on the graph \(J=-D/8\),
so \(\Delta=1-D\). Its reduction modulo
\(2^{d_0-2}\) gives the condition on \(\Delta\)
modulo \(2D\).

For the unique \(s=s(t)\) proved below, use the
**positive** Fourier sign
\[
 \mathcal S_j(h)=2^{-3j}\sum_{t\bmod2^j}
       \mathrm e\!\left(\frac{\phi(t)}{2^j}\right),
 \qquad \phi(t)=(h')^t t+h_4s(t),\qquad
 \mathrm e(r)=\exp(2\pi i r).
\]
Here \(h=(h',h_4)\in\mathbb Z^4\) is primitive at
two, meaning some component is odd. These frequencies
act on the **parameters**. A phase on \(Z\) also has
the branch offset and the factor four in \(Z-Z_0\).
A negative Fourier sign conjugates every answer.

### Support and magnitude

Write \(\ell=\nabla s(0)\). In branch order
\((0,0),(1,0),(0,1),(1,1)\) the four slopes modulo
eight are respectively
\[
 (5,7,5),\quad (7,5,1),\quad (3,5,5),\quad (1,7,1).
                                                               \tag{1}
\]
For \(j\ge4\),
\[
 |\mathcal S_j(h)|=
   2^{-3(j-3)/2}
     1_{\{h_4\ {\rm odd},\ h'+h_4\ell=0\bmod8\}} .           \tag{2}
\]
In particular at most one branch can contribute to
a fixed primitive parameter frequency. For \(j=1,2\)
the graph is affine modulo \(2^j\) with slope \(\ell\).
For \(j=3\) its affine slope is \(\ell+4(1,1,0)^t\)
modulo eight. At these three levels the answer is
\(\mathrm e(h_4s(0)/2^j)\) if the total linear
coefficient vanishes modulo \(2^j\), and zero otherwise.
When a frequency has common powers of two, cancel
them against the denominator before using these rules.
The constant mode has value one.

## The implicit graph

At any point set
\[
 S=xA-2yB,\quad g=SZ,\quad
 H_0=S+(AZ)(AZ)^t-2(BZ)(BZ)^t.
\]
Differentiation in the **parameters** gives
\(\nabla J=g\) and \(\operatorname{Hess}J=4H_0\).
For any parameter increment \(w\), write
\(l_A=(AZ)^tw,\ q_A=w^tAw\) and similarly for \(B\).
Expanding \(x(Z+4w)=x+4l_A+8q_A\) and its partner
gives the exact identity
\[
 \begin{aligned}
 J(Z+4w)-J(Z)
 ={}&g^tw+2w^tH_0w\\
 &+8(l_Aq_A-2l_Bq_B)+8(q_A^2-2q_B^2).
 \end{aligned}                                                \tag{3}
\]
The notation \(J(Z)\) here means evaluation at the
physical coordinates. At \(Z_0\), \(J\) is odd in
all four branches. Every component of \(g\) is odd
everywhere, since \(AZ\) has four odd entries.
Thus \(J\bmod2\) is affine with all four slopes
one. The target is even and
\[
                  s(t)=1+t_1+t_2+t_3\bmod2 .
\]
Each answer lifts uniquely one bit at a time by
the unit derivative \(g_4\). In particular reduction
of the graph at any finite precision is well defined.

The graph slope at an arbitrary point is
\(\ell_t=-g_{1:3}/g_4\). At \(t=0\) insert
\(Z=(1,2\epsilon,1,4+2\delta)^t\bmod8\) to get
(1). In this substitution
\(2y/x=4(1+\epsilon+\delta)\bmod8\) and
\(g_4/x=1+2\delta\bmod8\).

## The tangent determinant

Let \(L\) have upper block \(I_3\) and last row
\(\ell_t^t\), so \(g^t L=0\). Implicit differentiation
gives
\[
            \operatorname{Hess}s=-4L^tH_0L/g_4 .
\]
The matrix \(B^{-1}A\) squares to \(2I_4\).
In particular \(\det S=36\Delta^2\) and
\(g^tS^{-1}g=Z^tSZ=2\Delta\). For \(E=L^tSL\),
\[
       \det E=\det S\;\frac{2\Delta}{g_4^2}
              =\frac{72\Delta^3}{g_4^2}.
\]
Indeed \([L,Z]\) has determinant \(2\Delta/g_4\)
and the last column is \(S\)-orthogonal to the
first three. These inverse identities can be taken
over \(\mathbb Q_2\).

Writing \(b=L^tBZ\), tangency gives
\(L^tAZ=(2y/x)b\). Hence
\[
 L^tH_0L=E-\frac{2\Delta}{x^2}bb^t,\qquad
 b^t E^{-1}b=(BZ)^tS^{-1}(BZ)-\frac{(2y)^2}{2\Delta}
                         =\frac{x^2}{\Delta}.
\]
The middle equality uses the same orthogonal
decomposition. For the last, use
\(S^{-1}B=(xB^{-1}A+2yI)/(2\Delta)\).
The rank-one determinant multiplier is exactly
\(1-2=-1\). It follows that
\[
        \det\operatorname{Hess}s
                   =4608\,\Delta^3/g_4^5,\qquad
        v_2(\det\operatorname{Hess}s)=9.                     \tag{4}
\]

In fact \(C_t=\operatorname{Hess}s(t)/8\) is an
integral unimodular matrix. Modulo two the image
of \(L\) lies in the sum-zero plane. The two
all-one blocks of \(S\bmod2\) then pair to zero
on this plane, and the rank correction is even.
This proves integrality, and (4) gives the unit
determinant. More precisely the following matrix
is common to all branches and all points,
\[
 C_t\bmod2=
 \begin{pmatrix}1&0&0\\0&1&1\\0&1&0\end{pmatrix}.             \tag{5}
\]
For this calculation \(S=A\bmod4\). Since
\(u,c=1\bmod4\), direct division of
\(-g_{1:3}\) by \(g_4\) gives
\(\ell_t=(\alpha,-\alpha,1)^t\bmod4\),
\(\alpha=(-1)^{\epsilon+\delta}\). Thus
\(L^tAL/2\bmod2\) has rows \((0,0,1),(0,1,1),(1,1,1)\).
Add \(bb^t\bmod2\) with \(b=(1,0,1)^t\bmod2\).

## A global expansion and exact cancellation

At an arbitrary base point \(t\), the increment
of the graph for \(u'\in\mathbb Z_2^3\) is
\[
 s(t+u')=s(t)+\ell_t^tu'+4{u'}^tC_tu'+16F_t(u'),             \tag{6}
\]
where \(F_t\) is an integral restricted power
series with no terms of degree below three. In
particular its coefficients tend to zero 2-adically.
To prove this, set \(w=Lu'+e_4 r\) in (3).
Solve for \(r\) by moving the nonlinear terms
to the right and dividing by \(-g_4\). Their
coefficients are even, so iteration from zero is
a contraction in the coefficient supremum norm
on integral restricted series. The limit agrees
with the unique graph at every argument.

The diagonal of \(H_0\) is even. Thus \(w^tH_0 w\)
is even coefficientwise and \(r\) is a multiple
of four. In \(2w^tH_0w\) all terms involving \(r\)
are now multiples of sixteen. Both \(q_A(Lu')\)
and \(q_B(Lu')\) are even coefficientwise, since
\(Lu'\) lies in the sum-zero plane modulo two.
Consequently the last two terms of (3) are also
multiples of sixteen. The quadratic part of \(r\)
is exactly \(4{u'}^t C_tu'\), proving (6).
In particular all slopes agree modulo eight
within a branch, and the small-modulus statements
follow from (5) and (6).

For shifts \(a,b'\) let \(k,l\) denote the minimum
valuations of their components. With \(\nabla_a\)
now denoting a finite forward difference, (6) gives
\[
       \nabla_{b'}\nabla_a s(t)
                  =8a^t C_t b'\pmod{2^{4+k+l}}.             \tag{7}
\]
Every mixed difference of a monomial in \(F_t\)
has a factor from each shift, and the series
converges. The leading bit in (7) is independent
of \(t\) by (5).

If \(h_4\) is even, translate by half a period
in an odd component of \(h'\). The graph is
congruence-preserving, so the summand changes sign.
Now take \(h_4\) odd and \(j\ge4\). The squared
magnitude of the normalized sum is the mean over
shifts \(a\bmod2^j\) of the correlations
\[
      2^{-3j}\sum_{t\bmod2^j}
                    \mathrm e(\nabla_a\phi(t)/2^j).
\]
For \(k<j-3\) choose a component \(i\) where
\(C_t a/2^k\) is odd, using (5), and translate by
\(b'=2^{j-k-4}e_i\). Equation (7) changes the sign
of this correlation's summand everywhere, so the
correlation is zero. For \(a=0\bmod2^{j-3}\),
(6) gives \(\nabla_a\phi=(h'+h_4\ell)^ta\bmod2^j\).
Here \(2+2(j-3)\ge j\). Orthogonality on those
remaining shifts proves (2).

## Critical point and scalar fourth root

Assume \(j\ge4\) and the survival condition in (2).
Use any fixed integral representatives of \(h\).
The equation \(\nabla\phi/8=0\) has a unique
solution \(t_*\) over \(\mathbb Z_2\). Indeed (6)
at zero gives
\[
 \nabla\phi(t)/8=(h'+h_4\ell)/8+
                   h_4(C_0t+2\nabla F_0(t)).
\]
After solving for the \(C_0t\) term this is a
contraction, as \(h_4\) and \(\det C_0\) are units.
Here \(C_0,F_0\) refer to the base point \(t=0\).

At this point \(h=\lambda g\) with
\(\lambda=h_4/g_4\) odd. Let
\[
 U=\tfrac14 h^tB^{-1}AB^{-1}h,\qquad
 V=\tfrac14 h^t B^{-1}h.
\]
Multiplying out with \((B^{-1}A)^2=2I\) gives
\[
 (U,V)=\lambda^2\Delta(x,-y),\qquad
 \lambda^4=\frac{U^2-2V^2}{\Delta^3},\qquad
 \lambda=\frac{h_4}{1+2\delta}\bmod4.                        \tag{8}
\]
In particular the displayed divisions by four
are exact in \(\mathbb Z_2\). The scalar root
determines the critical phase directly,
\[
    \phi_*=\phi(t_*)=\frac{2\lambda\Delta-h^t Z_0}{4},        \tag{9}
\]
because \(h^t Z=\lambda Z^t S Z=2\lambda\Delta\).
The sign of the fourth root in (8) is fixed by
\(g_4=1+2\delta\bmod4\).

Choose \(\sigma=1\) or \(-1\) in that residue class
and write \(\lambda=\sigma(1+4z)\). Then
\[
 z+6z^2+16z^3+16z^4
         =\frac{(U^2-2V^2)/\Delta^3-1}{16}.                  \tag{10}
\]
Existence follows from the critical point, and
the left side is the identity modulo two with
everywhere odd derivative. Scalar Newton lifting
therefore determines the unique required root in
\(O(\log j)\) precision-doubling stages. To obtain
(9) modulo \(2^j\), it suffices to compute the
undivided quadratic forms in (8) modulo \(2^{j+5}\),
\(U,V,\Delta\) modulo \(2^{j+3}\), the right side
of (10) modulo \(2^{j-1}\), and \(\lambda\) modulo
\(2^{j+1}\). Use \(h^tZ_0\bmod2^{j+2}\) before the
last division. These operations are on long integers.
They give a cost per surviving mode.

## Terminal sums

At the critical point put \(C=h_4 C_{t_*}\) and
\(R=h_4 F_{t_*}\). By (6),
\[
      \phi(t_*+u')=\phi_*+4{u'}^t C u'+16R(u').             \tag{11}
\]
After extracting the constant phase, consider
\(\psi(u')={u'}^t C u'+4R(u')\) at denominator
\(2^{j-2}\). At any intermediate denominator \(2^n\)
with \(n\ge4\), the contribution of each nonzero
parity class vanishes. In that class choose \(i\)
with \((C u')_i\) odd and translate by
\(2^{n-2}e_i\). The quadratic cross term changes
the sign, the pure shift square is a multiple of
\(2^n\), and so is the change of \(4R\).

Restricting to \(u'=2v'\) costs the normalized
factor \(2^{-3}\) and reduces \(n\) by two. The
new remainder \(R(2v')/4\) is integral and even
because every term has degree at least three.
After \(k\) steps write \(R_k(v')=4^{-k}R(2^k v')\).
It is even for \(k\ge1\).

* For \(j=4+2k\) the last denominator is four.
  The phase is constant on binary classes and
  the original sum is
  \[
  2^{-3k-3}\mathrm e(\phi_*/2^j)
                   \sum_{a\in\{0,1\}^3} i^{a^t C a}.       \tag{12}
  \]
* For \(j=5+2k\) the last denominator is eight.
  Split \(u'=a+2b'\) with both vectors binary,
  since the period divides four. The sum over
  \(b'\) vanishes unless \(Ca=\operatorname{diag}C\bmod2\),
  which fixes \(a=(1,0,1)^t\) by (5). The answer is
  \[
   2^{-3k-3}\mathrm e\!\left(\frac{\phi_*}{2^j}
                  +\frac{a^tCa+4R_k(a)}8\right)
    =2^{-3k-3}\mathrm e\!\left(\frac{\phi(t_*+2^ka)}{2^j}\right).
                                                                 \tag{13}
  \]

## Closed phases

The terminal factors depend only on \(\lambda\bmod8\)
and the parity of \(j\), with one exceptional sign.
For the same \(a=(1,0,1)^t\),
\[
        a^t C a=-\lambda\bmod8,\qquad
        \det C=\lambda\bmod8 .                              \tag{14}
\]
The determinant follows from (4),
\(\det C=9\lambda^3\Delta^3/g_4^2\).
For the first identity put \(w=La=(1,0,1,\rho)^t\)
at the critical point. From (1), \(\rho=2\bmod8\)
when \(\epsilon=\delta\), and zero modulo eight
otherwise. Also \(x=5\bmod8\) in the first case
and \(x=1\bmod8\) in the second. Indeed at \(Z_0\)
one has \(x=1+4\epsilon-12\delta\), and the shift
to the graph adds four modulo eight because the
four parameters have odd sum.

Now \(w^t BZ=u+3c+3d\rho=0\bmod4\), so the
rank correction in \(w^tH_0w\) vanishes modulo
sixteen. The term \(2y w^t B w=2y(4+3\rho^2)\)
also vanishes modulo sixteen. Thus
\[
  a^t C a=-\frac{\lambda}{2}w^t H_0 w
   =-\lambda x(1-3\rho-3\rho^2/2)\bmod8 .
\]
The factor multiplying \(-\lambda\) is one modulo
eight in both cases, proving (14).

Since \(a^tCa\) is odd, split off its orthogonal
line over \(\mathbb Z_2\). Its complement is an
even binary plane by \(Ca=\operatorname{diag}C\bmod2\).
Its determinant is \(-1\bmod8\) by (14), since
a change of integral basis multiplies by a unit
square. Write the plane as
\(\left(\begin{smallmatrix}2b&c'\\c'&2d'\end{smallmatrix}\right)\).
Then \(c'\) is odd and \(bd'\) even. Its binary
sum at denominator four is
\(1+(-1)^b+(-1)^{d'}+(-1)^{b+d'+c'}=2\).
This reduces (12) to a single line factor.

For (13) only \(k=0\) can retain the remainder.
In (3) at the critical point use \(w=La+e_4r\)
with \(r=s(t_*+a)-s(t_*)-\ell_{t_*}^ta\). Now
\(r/4\) is odd by (6) and (14). Both \(q_A,q_B\)
are even and \(l_A\) is divisible by four, as
\(L^tAZ=(2y/x)L^tBZ\). Thus the two terms with
coefficient eight in (3) vanish modulo 32. The
remaining correction to the tangent quadratic
term is \(4r(La)^tH_0e_4\bmod32\). This is
sixteen modulo 32 since
\((La)^t H_0 e_4=1\bmod2\) by the two all-one
blocks of \(S\) and tangency. Dividing by the
unit \(g_4\) proves \(R(a)\) odd, producing the
extra sign at \(j=5\).

Combining (8)–(14), on the support in (2) the
positive-sign normalized Fourier value is
\[
 \boxed{\displaystyle
 \mathcal S_j(h)=\mathrm e(\phi_*/2^j)
 \begin{cases}
  2^{-3k-2}(1+i^{-\lambda}),&j=4+2k,\\[2pt]
  (-1)^{[k=0]}2^{-3k-3}\mathrm e(-\lambda/8),&j=5+2k .
 \end{cases}}                                                \tag{15}
\]
The single scalar lift gives the phase without
enumerating graph values. Formula (2) still leaves
many different frequencies, and (15) alone does
not price their aggregate or the final parity.
