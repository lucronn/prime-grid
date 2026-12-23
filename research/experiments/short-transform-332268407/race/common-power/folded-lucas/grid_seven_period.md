# An exact period for the first coefficients after rotation

Use the [seven-grid rotation](grid_seven_rotation.md) and its notation.
Over the binary power series ring put
\[
 D_m=T_{m+4}+a^4T_m,\qquad B_m=W^{-m}D_m,\qquad
 (\Delta B)_m=B_{m+6}+B_m .
\]
The rotation theorem gives \(B_m(0)=1\) for \(m\ge3\). The repeated
differences beyond that leading coefficient satisfy
\[
         \boxed{v(\Delta^n B_m)=n\quad(n\ge1,\ m\ge2n+3).}        \tag{1}
\]
Thus for any positive \(k\), writing \(P=2^{v_2(k)}\),
\[
                v(B_{m+6k}+B_m)=P\quad(m\ge2P+3).               \tag{2}
\]
Indeed \(\Delta^P\) is the shift by \(6P\) plus the identity by
Frobenius. Telescope an odd number of such steps. Each contributes
one at degree \(P\).

For a power of two \(P\), the first \(P\) coefficients of \(B_m\)
can therefore be read at
\[
            m'=2P+3+((m-2P-3)\bmod6P),\qquad m\ge2P+3.
\]
For \(P\ge2\) the smallest eventual period is exactly \(6P\).
These statements give sufficient starting indices. They concern the
difference after dividing out \(W^m\).

To see minimality, first use \(P=2\), giving period twelve from
\(m=7\). Period six fails by (2). Period four also fails, since
\(B_7=1\) and \(B_{11}=1+W\bmod W^2\). For this small check use
\(\delta=11,\ \gamma=25\bmod64\), so \(a^4=1+W^8\bmod W^{16}\).
For each signed label at depths \(7,11,15\) with \(3\mid x\) and
odd divisor-pair count, take \(0\le i<16\) with \(5^i=-11x\bmod64\)
and XOR the coefficients of \((1+W)^i\). Packing \(W^j\) as bit \(j\)
gives \(T_7,T_{11},T_{15}\) in hexadecimal as
\(\mathtt{ce59},\mathtt{1fd9},\mathtt{ded9}\), respectively. The
disagreement repeats at every shift by twelve. Since the gcd of two
eventual periods is an eventual period, this rules out every proper
divisor of twelve. Any longer prefix must therefore have eventual
period divisible by twelve, and (2) forces the factor \(6P\).

## The normalized transfer

Retain the functions \(F_j,G_j\), colors \(X,Y,Z\), permutations
\(J,K\), substitutions \(p,q_\pm\), and operators \(P,Q\) of the
[rotation proof](grid_seven_rotation.md#cancellation-off-the-axis).
In this section \(P\) denotes the one-step operator. Put \(o=(1,0)\).
Write \(\mathcal B\) for the vector functions \(f\) vanishing at
\((0,0)\) whose values are power series and whose variation on
arguments congruent modulo \(2^\nu\) has order at least \(2\nu\).
Thus \(f\in W^i\mathcal B\) requires both value order at least \(i\)
and variation order at least \(i+2\nu\). Use the same convention for
scalar functions.

Set
\[
 H_j=W^{-j-1}G_j,\qquad M=aP/W,\qquad N=aQ/W^2,\qquad
 \phi=\frac{a}{W^2}\big(\chi(L_+)+\chi(L_-)\big).
\]
The rotation proof gives \(H_j\in\mathcal B\) and
\[
 H_j=MH_{j-1}+NH_{j-2}\quad(j\ge2),\qquad
 H_j(o)\bmod W=K^{\lfloor j/2\rfloor}e_X.
\]
The operator \(M\) sends \(\mathcal B\) to \(W\mathcal B\) since
\(p\) gains one digit and preserves the origin. The scalar \(\phi\)
belongs to \(\mathcal B\) by the paired character estimate, and
\[
 [W^0]\phi(s,b)=s\bmod2,\qquad
 \phi(o)=a(\chi(9)+1)/W^2=1\bmod W^2.
\]
For the second identity \(a\) and \(\chi(9)\) are series in \(W^2\)
and \(v(\chi(9)+1)=2\).

The two-digit gain in \(q_\pm\) gives the stronger operator identity
\[
              Nf-\phi K f(o)\in W^2\mathcal B.                 \tag{3}
\]
In fact, before applying \(K\) the difference is
\[
 \phi\big(f(q_+)+f(o)\big)
  +\frac{a\chi(L_-)}{W^2}\big(f(q_+)+f(q_-)\big).
\]
Both \(q_\pm\) agree with \(o\) modulo four and with each other
modulo eight. The first parenthesis has order at least four and
the second at least six. Each has variation order at least
\(4+2\nu\), and \(\chi(L_-)\) has variation order at least \(2\nu\).
The whole difference vanishes at the origin. This proves (3).

Two further identities hold pointwise modulo \(W^2\). For
\(f\in\mathcal B\),
\[
 (Mf)(s,b)\equiv\phi(s,b)(Mf)(o),\qquad
 (M(\phi u))(o)\equiv W Ju                                      \tag{4}
\]
for any constant vector of series \(u\). Indeed \(p(s,b)\) agrees
modulo four with the origin for even \(s\) and with \(p(o)\) for odd
\(s\). For the second identity the ratio \(L_+/L_-\) at
\(p(o)=(2/\gamma,0)\) differs from one by a number of 2-adic
valuation four. The character sum there has order exactly four,
so \(\phi(p(o))\) has order two.

## One difference and its leading coefficient

Take any sequence \(g_j\in\mathcal B\) for \(j\ge0\) satisfying
\(g_j=Mg_{j-1}+Ng_{j-2}\) for \(j\ge2\). Write \(Y_j=g_j(o)\).
For \(j\ge2\), (3) and the gain in \(M\) give
\[
 g_j\equiv\phi K Y_{j-2}\pmod{W\mathcal B},\qquad
 Y_j\equiv K Y_{j-2}\pmod W.
\]
In particular \(g_j-\phi Y_j\in W\mathcal B\) and
\(\Delta g_j\in W\mathcal B\) for \(j\ge2\), since \(K^3=I\).
Using (3) and the first identity in (4) also gives
\(g_j(s,b)\equiv\phi(s,b)Y_j\bmod W^2\) pointwise for \(j\ge2\).

For \(j\ge3\) apply \(M\) to the congruence for \(g_{j-1}\)
in the function space. Equations (3) and (4) give
\[
                    Y_j\equiv K Y_{j-2}+W J Y_{j-1}\pmod{W^2}.
\]
Applying this three times, for \(j\ge2\) we get
\[
 Y_{j+6}+Y_j\equiv W(K^2J+KJK+JK^2)Y_{j+1}
                       = W E Y_{j+1}\pmod{W^2}.
\]
Here \(E\) is the three-by-three all-ones matrix, because \(JKJ=K^{-1}\)
and \(I+K+K^2=E\). Thus
\[
 \frac{\Delta g_j(s,b)}W\bmod W
          =(s\bmod2)E(Y_{j+1}\bmod W) \qquad(j\ge2).             \tag{5}
\]

Apply this argument repeatedly, restarting at index two each time.
The operators are linear over power series and a difference satisfies
the same recurrence. Hence \(W^{-n}\Delta^n H_j\in\mathcal B\) for
\(j\ge2n\), with its recurrence valid from \(2n+2\). At \(o\), the
original leading vector is a coordinate vector, and \(E\) sends any
coordinate vector to \(\mathbf1=(1,1,1)^t\), which it fixes in
characteristic two. Formula (5) proves
\[
 \begin{aligned}
 W^{-n}\Delta^n H_j(s,b)&\equiv(s\bmod2)\mathbf1\pmod W
                                   &&(n\ge1,\ j\ge2n),\\
 \Delta^n H_j&\in W^{\min(n,\lfloor j/2\rfloor)}\mathcal B
                                   &&(n,j\ge0).
 \end{aligned}                                                   \tag{6}
\]
For the second line apply the first \(\lfloor j/2\rfloor\) differences
if \(j<2n\). Further differences preserve that bound since they only
use later indices.

## Including all axis terms

With the seed notation of the
[axis computation](grid_seven_rotation.md#the-axis-supplies-the-remaining-colors),
write
\[
 \ell_j(f)=c_{j+2}f_X(p_{j+2})+a^2 c_j f_X(p_j),\qquad
 \kappa_0=2,\qquad \kappa_j=\min(4j+4,2^{2j-1})\quad(j\ge1).
\]
For \(f\in\mathcal L_i\) the variation bound and the seed congruences
give \(v(\ell_j(f))\ge i+\kappa_j\). In particular
\[
    W^{-2}\ell_1(f)\equiv f_X(p_1)\pmod W\qquad(f\in\mathcal B),
\]
because \(p_3,p_1\) agree modulo sixteen and
\(v(c_3+a^2c_1)=2\). Expanding \(D_m\) and normalizing gives
\[
 \begin{aligned}
 B_m={}&c_*\big(W^2 H_{m+1,Y}(p_*)+a^2H_{m-1,Y}(p_*)\big)\\
       &+c_0 W H_{m,X}(p_0)+c_1 H_{m-1,X}(p_1)\\
       &+\sum_{j=0}^{m-2} W^{-1-j}\ell_j(H_{m-2-j})
          +W^{-m}\ell_m(F_0).
 \end{aligned}                                                   \tag{7}
\]

Take \(\Delta^n\) with \(n\ge1,\ m\ge2n+3\). In the first two
lines exactly the two \(H_{m-1}\) terms contribute at order \(n\),
each with coefficient one by (6) and the odd seed arguments.
In the sum put \(r_j=\kappa_j-1-j\). Then \(r_0=1,\ r_1=0,\ r_2=5\)
and \(r_j=3j+3\) for \(j\ge3\). For each \(j\le m-2\) the common
part of the shifted sums has order at least
\[
           r_j+\min(n,\lfloor(m-2-j)/2\rfloor).
\]
This exceeds \(n\) except at \(j=1\), since the floor is at least
\(n-\lfloor j/2\rfloor\). For \(j=1\), (6) applies at \(m-3\ge2n\)
and the formula for \(\ell_1\) gives one at order \(n\).
Any extra terms in the shifted sums have \(j\ge m-1\), hence order at
least \(r_j>n\) even separately. Each final term at a shifted index
\(l\ge m\) has order at least \(\kappa_l-l>n\) because
\(F_0\in\mathcal L_0\). The three contributions add to one, proving (1).
