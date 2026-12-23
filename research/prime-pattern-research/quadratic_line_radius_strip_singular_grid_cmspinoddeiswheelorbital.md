# One scalar frequency summed over the fixed-output centers

## Protocol · 2026-12-19

For the [unsigned linear bin](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheellinear.md),
sum all centers of a chart at one fixed additive frequency.
Seek a phase formula with a constant number of scalar lifts.
Then transform that answer in the two output coordinates,
and separately in the address at the exact height. Count
the nonzero characters before and after imposing the
physical high window. Test the possibility of representing
the remaining kernel by few products of separate weights
on the two factors. Distinguish complete center averages
from an arbitrary choice of a single extension per label.

The complete two-output transform below needs only rational
arithmetic on binary residues. At fixed height the address
transform needs one scalar stationary point, and all
frequencies in one class modulo four survive. A diagonal
minor gives a separate obstruction on genuine monomials
before the height extraction.

## Definitions

Use one compatible chart from the
[dyadic graph](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcurvature.md).
Write \(j=2m+4,\ P=2^j,\ n=j-2,\ Q=2^n\).
At production \(j=111490644\). Fix the outputs
\(x_*=x_0,\ y\), with \(x_*=1\bmod4\), \(y\) even.
Keep \(A=\operatorname{diag}(P_0,-3P_0)\),
\(P_0=\left(\begin{smallmatrix}-1&1\\1&1\end{smallmatrix}\right)\),
\(B=\operatorname{diag}(1,1,3,3)\) and \(S_*=x_*A-2yB\).
For an input \(Z\) in that chart set
\[
 x=Z^tAZ/2=x_*+4v,\qquad y_Z=Z^tBZ/2=y+4w.
\]
Thus \(w=0\) at the exact height. Write
\(\pi=\sqrt2,\ \xi_*=x_*+y\pi,\ \xi=x+y_Z\pi\),
and \(\Delta=\xi_*\bar\xi_*=x_*^2-2y^2\). In
\(\mathcal O=\mathbb Z_2[\pi]\), \(\operatorname{Re}\)
denotes the constant coefficient and the bar changes
the sign of \(\pi\).

Use the positive additive sign
\(e_N(t)=\exp(2\pi i t/N)\), reading a dyadic integer
modulo \(N\) in this notation. For an odd \(h\) at
reduced denominator \(N=2^\ell\mid Q\) define
\[
 \Omega_{\ell,h}(v,w)=Q^{-2}
   \sum_{Z_*} e_N\!\left(h\, Z_*^t S_*(Z-Z_*)/4\right),     \tag{1}
\]
where the sum runs over all \(Q^2\) center parameters
in this chart with the prescribed outputs modulo \(4Q\).
The chart minor gives a unique lift of the other two
coordinates at each precision given the last two.
One may take exact dyadic lifts of all center outputs.
At precision \(N\) the same normalized sum uses only
\(N^2\) centers. The constant-frequency average is one.

The [isometry of the two outputs](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheellinear.md)
acts transitively on each chart fiber and preserves
the bin phase by polarization. Hence (1) depends only
on \(v,w\bmod N\). The same argument applies to all
outputs congruent to \(x_*,y\bmod4\), as the first
coordinate of each output pair is odd. We use the
quadratic representation
\[
 U=u+v_1+v_1\pi,\quad V=c-d+c\pi,\qquad
 U^2+3V^2=2(1+\pi)\xi,\qquad Z=(u,v_1,c,d)^t.
\]
These two linear coordinate changes are unimodular.

## The two-output transform has no root lift

For \(\ell\ge5\) take the normalized negative-sign
transform
\[
 \widehat\Omega(a,b)=N^{-2}
    \sum_{v,w\bmod N}\Omega_{\ell,h}(v,w)e_N(-av-bw).
\]
Its support is exactly
\[
                     a=h x_*\bmod4,\qquad b=-2hy\bmod8 .
                                                                  \tag{2}
\]
On this support put
\(\tau=a+(b/2)\pi,\ \lambda=h\bar\xi_*/\tau\).
Then \(\tau\) is a unit, \(\lambda=1\bmod4\), and
\[
 \boxed{\displaystyle
   \widehat\Omega(a,b)=-2^{5-2\ell}\,
          e_N\!\left(\frac{\operatorname{Re}
                      [\xi_*\tau(\lambda-1)^2]}4\right).}    \tag{3}
\]
The formula uses \(N^2/32\) nonzero pairs. For a
single pair the phase needs an inverse of one odd
norm, ordinary ring arithmetic and exact shifts.
For example, fix integer representatives of \(a,b\)
and work with two extra binary digits before the
division by four. The exponent is independent of
these representatives by the derivation below.

### Direct quadratic proof

Each output pair has \(N^2\) parameter lifts modulo
\(N\). Consequently averaging over the outputs
and then the inputs in each fiber is just averaging
uniformly over all four parameters. For a fixed
center write \(Z=Z_*+4D\). The resulting phase is
\[
      r^tD-2D^t T D,\qquad
      T=aA+bB,\qquad r=(hS_*-T)Z_*.
\]
Translation by \(2^{\ell-2}\) in each coordinate
forces \(4\mid r\), hence \(a=h x_*\bmod4\) and
\(b=-2hy\bmod4\) by the odd minor. In particular
\(a\) is odd and \(4\mid b\). Now translate by
\(2^{\ell-3}(1,1,0,0)^t\). The direction is in
the kernel of \(T\bmod2\). The quadratic change
vanishes modulo \(N\) for \(\ell\ge5\), and the
linear change forces the second congruence in (2).
Indeed the first two entries of \(AZ_*\) sum to
an even number and those of \(BZ_*\) sum to an odd one.

Identify \(B^{-1}A\) with \(\pi\) since its square
is \(2I\). Then \(T=A\tau\) and \(hS_*=A h\bar\xi_*\)
in this action. The integral stationary point
\(D_*=(\lambda-I)Z_*/4\) solves \(4TD_*=r\).
Completing the square leaves the constant
\(2D_*^tTD_*\) in (3), since
\(Z_*^tA(\alpha I+\beta B^{-1}A)Z_*
=2\operatorname{Re}(\xi_*(\alpha+\beta\pi))\).
This is the same at every center.

For any odd \(d\) write
\[
 G_t(d)=2^{-t}\sum_{z\bmod2^t}e_{2^t}(dz^2)
 =\begin{cases}
  2^{-t/2}(1+i^d),&t\ge2\ \text{even},\\
  2^{-(t-1)/2}e_8(d),&t\ge3\ \text{odd}.
 \end{cases}
\]
The formulas follow from the sums at four and eight
by canceling odd arguments at \(t\ge4\) with a
quarter-period shift and halving the even ones.
At \(t=1\) the sum vanishes.

Diagonalize each binary block of \(T\) with its odd
first diagonal entry \(d\), respectively \(b-a\)
and \(3(b+a)\). The second entry is \(2d'\) with
\(d'=-d\bmod8\), since \(4\mid b\) and an odd
square is one modulo eight. The corresponding two
Gauss sums are \(G_{\ell-1}(-d)G_{\ell-2}(d)\)
and give \(2^{5/2-\ell}\chi_8(d)\), where
\(\chi_8\) is \(+1\) at \(1,7\) and \(-1\) at
\(3,5\bmod8\). The combined sign is
\(\chi_8(3(b^2-a^2))=-1\). This proves (3) directly.

## Closed orbital phase at the input

Let \(\chi_{-2}\) equal one at \(1,3\bmod8\),
minus one at \(5,7\bmod8\) and zero on even inputs.
For \(\ell\ge5\), (1) vanishes if either \(v\) or \(w\)
is odd. Otherwise set
\[
 L=\sqrt{1+4(v+w\pi)/\xi_*}=1\bmod4,\qquad
 E=\Delta L=A_0+B_0\pi,\qquad \Phi=(A_0-\Delta)/2 .
\]
Here \(L=1+4z\) is obtained from
\(z+2z^2=(v+w\pi)/(2\xi_*)\). Its derivative is a unit
and its reduction modulo two is the identity, giving
a unique root. With \(\epsilon_\ell=(-1)^{[\ell=5]}\),
\[
 \boxed{\displaystyle
 \Omega_{\ell,h}(v,w)=
       \epsilon_\ell i\,\chi_{-2}(-3A_0h)\,
              2^{7/2-\ell}\,e_N(h\Phi).}                    \tag{4}
\]
For \(w=0\) the lower levels are as follows. At even
\(v\), the answer is \(e_N(h\Phi)\) for \(\ell\le2\)
and zero for \(\ell=3,4\). At odd \(v\), it is
\(e_N(h(x_*v-2))\) for \(\ell\le3\) and zero at four.

### Parametrizing the orbit

Fix the input and one center. Write the center pair
as \((aU-3bV,bU+aV)\). Then
\[
  a=(U_*U+3V_*V)/(2(1+\pi)\xi),\quad
  b=(V_*U-U_*V)/(2(1+\pi)\xi),\quad
                         a^2+3b^2=\xi_*/\xi.
\]
The common chart implies \(a=1+2a_1,\ b=2b_1\)
with integral coefficients. In \(\mathcal O/2\)
one has \(U=1,\ V=1+\pi\), so \(a_1=b_1(1+\pi)\).
The norm equation modulo eight gives
\(a_1+a_1^2+b_1^2=v+w\pi\bmod2\), whence
\[
           a_1=v+w\pi,\qquad b_1=v+(v+w)\pi\bmod2.
\]
For equal outputs the transition between any two
centers thus has \(a=1,\ b=0\bmod4\). All centers
are obtained by rotating the chosen one with
\[
               (c,d)=\left(\frac{1-12t^2}{1+12t^2},
                           \frac{4t}{1+12t^2}\right),
                         \qquad t\in\mathcal O .
\]
Indeed the change of the center's second element
divided by four is
\((U_*t-6V_*t^2)/(1+12t^2)\), a bijection at
every precision by the unit linear part modulo
two and unique lifting. This also gives the uniform
center measure on the two coordinates of \(t\).

Polarization gives the phase numerator at the
initial center as
\((\operatorname{Re}(\bar\xi_*\xi a)-\Delta)/2\).
The rotation changes it by
\[
 -12\operatorname{Re}\!\left(
         \bar\xi_*\xi\,\frac{a t^2+b_1t}{1+12t^2}\right).    \tag{5}
\]
Write \(t=p+q\pi\). At odd \(v\) the derivative
inside the real part in \(p\) is odd, so a half-period
shift at denominator \(2^{\ell-2}\) kills the average
for \(\ell\ge4\). For even \(v\) and odd \(w\) the
derivative in \(q\) is twice a unit. A quarter-period
shift kills it for \(\ell\ge5\), since the coefficient
of a squared \(q\)-increment is even. At odd \(v\),
\(w=0\), the phase modulo eight is \(x_*v-2\).
Indeed for \(D=(Z-Z_*)/4\) the height fixes
\(D_1=D_3\bmod2\) and odd \(v\) forces \(D_2,D_4\)
of opposite parity. Then \(D^tAD=1\bmod4\), and
the phase is \(x_*v-2D^t S_*D\bmod8\).

At even \(v,w\), use the radial center
\((U/L,V/L)\) in the same chart. Here \(b_1=0\)
and \(a=1/L\), so the stationary phase is \(\Phi\)
and (5) becomes
\(-12\operatorname{Re}(E t^2/(1+12t^2))\).
The remaining average, for \(r=\ell-2\), has
denominator \(2^r\) and numerator
\[
 -3h\operatorname{Re}(Et^2)+
                  36h\operatorname{Re}(Et^4/(1+12t^2)).
\]
At \(r=1,2\) the first and second variables
respectively give zero. At \(r=3\) the correction
is \(4p\bmod8\), reversing the sign because only
odd \(p\) contribute to \(G_3(-3hA_0)\).
At \(r=4\) a quarter-period shift forces \(p\)
even. Then \(4\mid t^4\) in \(\mathcal O\), so
the correction vanishes. At \(r\ge5\) the shifts
\(2^{r-2}\) in \(p\) and \(2^{r-3}\) in \(q\)
kill the classes with odd \(p\) and odd \(q\)
respectively. Here \(4\mid B_0\), the cross term
in the quadratic form is a multiple of \(16pq\),
and the derivative of the correction in \(q\)
is divisible by eight. Substitution \(t=2t'\)
lowers \(r\) by two and increases the correction's
relative divisibility by four. Induction therefore
gives the ordinary quadratic average except for
the initial \(r=3\) sign.

The quadratic form has diagonal entries \(A_0\)
and \(2\,\mathrm N(E)/A_0\) after an integral shear.
Since \(\mathrm N(E)/A_0=A_0\bmod8\), the normalized
average is \(\epsilon_\ell G_r(-3hA_0)G_{r-1}(-3hA_0)\).
The explicit Gauss sums give (4).

### What a single extension of each low label misses

Write \(\theta(t)\) for the phase numerator in (5)
including its constant. Under the orbit bijection the
low center labels are exactly \(t\bmod2^m\). For
\(m\ge2\), \(n=2m+2\), the conditional average over
all upper digits at a fixed \(t_0\bmod2^m\) is
\[
 e_N(h\theta(t_0))\,
       [\,2^m\nabla\theta(t_0)=0\bmod 2^\ell\,].             \tag{5a}
\]
Indeed (5) is four times an integral restricted
series plus a constant. All nonlinear terms in
the increment \(2^m t'\) vanish modulo \(2^{2m+2}\).
The remaining two linear sums give (5a).

Every extension thus works through \(\ell=m+2\).
This is sharp for odd \(v\), since the \(p\) derivative
has valuation two. On the exact height at even \(v\)
the radial formula gives
\[
 \theta_p=-24\operatorname{Re}H(t),\qquad
 \theta_q=-48\operatorname{Im}H(t),\qquad
 H(t)=Et/(1+12t^2)^2 ,
\]
with \(\operatorname{Im}\) the coefficient of \(\pi\).
Here every extension works through \(\ell=m+3\),
sharp at odd \(p\). In either sharpness example
changing only \(p\) by \(2^m\) reverses the sign
at the next level.

At the top precision \(\ell=n\), odd \(v\) has no
surviving label. At even \(v\) exactly **eight**
low labels survive the conditional averaging,
\[
           p=0\bmod2^{m-1},\qquad q=0\bmod2^{m-2}.
\]
In fact (5a) imposes these same divisibilities
on the two coefficients of \(H(t)\), and the
indicated lattice is preserved by multiplication
by any unit of \(\mathcal O\) and its inverse.
The labels are relative to the radial center of
this particular input. Giving every label just
one extension discards the vanishing factor in
(5a) precisely where it is needed.

### Checking the sum over scalar frequencies

At the exact height, the complete center average
of the bin count divided by the central multiplicity
is \(\tfrac14\) times the sum of (1) over all
frequencies, including one constant. For even \(v\)
the levels through two give \([4\mid v]\) after this
division. At odd \(v\) the low levels sum to zero.
For \(\ell\ge5\) the odd-character sum of (4)
vanishes unless \(v_2(\Phi)=\ell-3\), using
\[
 \sum_{h\bmod 2^\ell,\ h\ {\rm odd}}\chi_{-2}(h)e_N(h\Phi)
 =i\sqrt8\,2^{\ell-3}\chi_{-2}(\Phi/2^{\ell-3})
                      [2^{\ell-3}\mid\Phi].
\]
The expression on the right is zero when the division
is inexact. For \(e=v_2(v)\ge2\), expansion of the root
at \(w=0\) gives \(v_2(\Phi)=e\) and
\[
 \Phi/2^e=x_*(v/2^e)-2^e(v/2^e)^2\bmod8 .
\]
At \(e=2\) the second term reverses the character,
canceled by the exceptional sign at five. Thus the
entire high-frequency contribution is
\(\chi_{-2}(x_*v/2^e)\) at \(2\le e\le n-3\),
and zero elsewhere. Together with the low levels
this gives exactly the earlier \(0,1,2\) fiber
multipliers. The scalar trace therefore returns
a known coarse mask when taken before the input sum.

## Transform at the exact height

Put \(\omega(v)=\Omega_{\ell,h}(v,0)\) and define
\(\widehat\omega(a)=N^{-1}\sum_{v\bmod N}\omega(v)e_N(-av)\).
For \(\ell\ge5\),
\[
 \boxed{\displaystyle
 |\widehat\omega(a)|=2^{4-3\ell/2}[a=h x_*\bmod4].}           \tag{6}
\]
Summing the height frequencies in (3) thus leaves
\(N/4\) active address characters. The following
one-variable calculation also gives their phases.

Write \(v=2u\) and define
\[
 L(u)=\sqrt{1+8u/\xi_*}=1\bmod4,\qquad
 R(u)=\Delta\,\operatorname{Re}(L(u)-1)/4 .
\]
Since \(A_0=\Delta\operatorname{Re}L(u)=1+4u\bmod8\),
the character in (4) contributes the sign
\((-1)^u\) times \(\chi_{-2}(-3h)\). Put
\(\psi(u)=hR(u)-au\). The derivative condition is
\[
          h\operatorname{Re}(\bar\xi_*/L(u_*))=a .
\]
If \(a=h x_*\bmod4\) it has exactly one dyadic
solution. Indeed \(R'(u)=x_*-4cu+8F(u)\) with
\(c=\Delta\operatorname{Re}(\xi_*^{-2})\) odd
and \(F\) an integral restricted series. Dividing
the derivative equation by four after subtracting
its constant gives a bijective affine map modulo
two with unit derivative. Otherwise a shift by
\(2^{\ell-3}\) in \(u\) kills the sum, since the
linear part then changes the phase by a fixed
nonintegral quarter turn or half turn and the
higher changes are integral.

At the stationary point put
\[
              d=-h\Delta\operatorname{Re}
                            (\xi_*^{-2}L(u_*)^{-3}).
\]
It is odd. The exact transform is
\[
 \widehat\omega(a)=
   i\chi_{-2}(-3h)2^{5/2-\ell}(-1)^{u_*}
                 e_{2^{\ell-1}}(\psi(u_*))G_{\ell-2}(d).     \tag{7}
\]
To verify the terminal sign, expand at \(u_*\).
The first terms after the constant are
\(2dz^2+8c_3z^3-40c_4z^4\), with \(c_3,c_4\) odd,
and higher coefficients divisible by sixteen.
This follows from the binomial expansion of
\(L(u_*+z)=L(u_*)\sqrt{1+8z/(\xi_*L(u_*)^2)}\).
After dividing the phase by two, the correction
to \(dz^2\) vanishes modulo eight since
\(z^3=z^4\bmod2\). At modulus eight the sign
\((-1)^z\) reverses the Gauss sum, canceling the
exception at \(\ell=5\) in (4). At higher moduli
a quarter-period shift forces even \(z\) and
the same halving argument reduces to the quadratic
sum. This proves (7), whose magnitude is (6).
As a check, Parseval gives \(2^{6-2\ell}\) on
both sides of (6).

### One scalar lift for the stationary point

The stationary equation also admits a direct
polynomial lift. Write \(\tau=a+c\pi\) with
\(c=-hy+4z\), and \(\lambda=h\bar\xi_*/\tau\).
Then \(\lambda=1\bmod4\) by the support condition.
Require that \(\xi_*(\lambda^2-1)\) have zero
coefficient of \(\pi\). Clearing the odd norm
denominator gives
\[
 F(c)=h^2\Delta\big(2acx_*+y(a^2+2c^2)\big)
                        +y(a^2-2c^2)^2=0 .
\]
The polynomial \(F(-hy+4z)/8\) is integral and
affine with odd slope modulo two. Its constant
term is integral since \(\lambda^2=1\bmod8\)
at \(z=0\), its derivative is \(F'(c)/2\) with
odd leading residue \(h^2\Delta a x_*\), and
all coefficients of degree at least two are
even by expansion. After a single scalar Newton
lift put
\[
 u_*=\operatorname{Re}\big(\xi_*(\lambda^2-1)\big)/8,
 \qquad \psi(u_*)=\operatorname{Re}
                         \big(\xi_*\tau(\lambda-1)^2\big)/8.
\]
Indeed \(\lambda=L(u_*)\) and the constant
coefficient of \(h\bar\xi_*/\lambda\) is \(a\).
These formulas suffice for (7), including the
unit in the Gauss factor. Computing \(c\) modulo
\(2^{\ell+3}\) suffices for the displayed divisions.
The lift uses \(O(\log\ell)\) precision doublings
on long integers. Formula (3) already specifies
both output frequencies, so it omits this lift.

## Applying the physical height and window

At the requested degree \(Y=y/2-1\), let
\(A_y(g)\) count the terms of the chart in
\(G(U,V)G(U^3,V^{-3})\) at address \(g=e-3f\).
Here \(G\) is the [reflected theta series](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
restricted separately in each input to its chosen
chart. At the root \(g_0=(x_0-1)/4,\ J=R'/4\).
For a high window with retained offsets
\(\mathcal V\subseteq[0,P)\) and unit step,
the fixed-frequency full-center contribution
before its outer factor \(1/4\) is
\[
         \sum_{i\in\mathbb Z}\sum_{v\in\mathcal V}
                    A_y(g_0+iJ+v)\,\omega(v).               \tag{8}
\]
A child restricts the signed index \(i\) further.
The root sum is finite by the real cone bound.
Without the high window, one character in (6)
can be implemented by replacing \(V\) by \(e_N(a)\)
in both factors with their prescribed dilations
and charging \(e_N(-ag_0)\). The exact coefficient
in \(U\) still has to be obtained. The joint
transform (3) additionally weights each term
at height degree \(Y'\) by \(e_N((b/2)(Y'-Y))\)
because \(w=(Y'-Y)/2\). This phase is one on the
desired height, so imposing it by itself does
not select that height.

### Rank of separate-factor expansions

On a complete cyclic address space of length \(N\)
the matrix \(\omega(e-3f-g_0)\) has complex rank
\(N/4\), exactly the number of nonzero Fourier
coefficients. Three is a unit at this period.
At \(\ell=n=111490642\) this is \(2^{111490640}\)
separate products, even before the high window.

At the root let \(K_J\) on the cyclic address of
length \(J\) be \(\omega(v)\) on the retained offsets
and zero otherwise. For any choice including zero,
\(\sum_{v\in\mathcal V}\omega(v)X^v\) is a nonzero
polynomial of degree at most \(P-2\), since \(P-1\)
is odd. At most \(P-2\) of the \(J\)-th roots can
annul it. Thus the rank of \(K_J(e-3f-g_0)\) is
at least \(J-P+2\), since \(3\nmid J\). This applies
to the raw window and to the unit-class guard in
the linear test. It bounds exact complex expansions
as sums of functions of the first input times
functions of the second input on arbitrary arrays.

### A large minor on available input monomials

A pre-height expansion of the actual orbital kernel
on all admissible input monomials also has large
rank. Use \(T=2^K,\ K=166490646,\ T/2<T'<T\),
\(J=T'/2^{18}\), and production \(P=2^j\).
In a compatible chart fix the third coordinate
\(c=1\). Choose the first odd coordinate either
one or five to make \(y_Z=y\bmod8\) for all terms
in the construction. Changing one to five adds
twelve to \(y_Z\), and changing either even coordinate
by four preserves \(y_Z\bmod8\).

For an even input coordinate \(b\) with fixed positive
odd companion \(a\), its address is
\((b^2+2ab-a^2+1)/8\). On the positive half line
it grows monotonically. Moving \(b\) by four
changes the address by \(b+a+2\), odd, and moving
by eight changes it by \(2(b+a)+8=2\bmod4\).
Thus each residue modulo four occurs in one of
the four allowed subclasses modulo sixteen.
At addresses below \(2J\) a prescribed subclass
has successive gaps \(O(\sqrt T)\), less than
\(P/100\) here even with a factor three.

Choose targets for the second addresses \(3f_i\)
in \([J/8,J/4]\) at spacing \(2P\), taking a
monomial within \(P/100\) of each. Choose first
addresses \(e_i\) within \(P/100\) of
\(g_0+3f_i+P/2\), imposing
\(e_i-3f_i-g_0=2\bmod4\). Every diagonal pair is
inside the window with valuation-one offset, so
it passes the additional unit-class mask as well.
Both that offset and the height displacement are
even, so (4) is nonzero there. Every crossing pair
misses the window modulo \(J\), by the spacing and
the span of the target interval. This gives a
diagonal minor of size greater than
\[
                2^{54999978},
       \qquad J/(16P)>2^{54999979}.
\]
All terms have total degree below \(Y\). Indeed
\((a^2+b^2-1)/4\le 2e_i+(a^2-1)/2\) for the first
term, likewise for the second, so the total is
below \(6J\) in this construction. The sampled
height gives \(Y>6J\). This minor concerns separating
the kernel **before** the coefficient extraction.
An algorithm using only the final exact-height
slice can change its off-slice values freely.

## Scope and cost

Each phase above is specified by a dyadic residue
and a small Gauss factor. This representation avoids
an explicit sum over the \(Q^2\) centers per chart
at one scalar frequency and one input. It cannot
be substituted for the sum over just one center
per low label. Those representatives need not be
a uniform orbit. The earlier choice of one extension
gives \(2^{111490641}\) labels across two charts.
The full-center calculation has \(2^{2n+1}\)
centers across them before taking the average.

Even a single operation per product in the displayed
physical minor takes over \(2^{54999928}\) seconds
at \(10^{15}\) operations per second. This prices
a particular separation strategy. The
[404-request plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
allows 38,646–43,595 seconds per scalar, including
input generation and decoding. No method here
obtains (8) at that price. No prime tests or changes
to the modeled discovery probability enter these
analytic results.
