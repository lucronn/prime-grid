# A rotation for three signed rows of the prime grid

Let \(m\ge1,\ e=2m+3\). Use the signed representatives \(t=1\bmod4\)
with \(3\nmid t\) and \(N=2^e-t^2>0\). Mark \(t\) when the number
of positive divisor pairs of \(N\) is odd. This is equivalent to
\(N=p s^2\) with \(p\) prime and \(v_p(s)\) even. In particular
all primes give marks. The [square correction](grid_record_level7_sphere.md)
recovers prime parity in small examples.

Take any power of two \(P\ge4\), put
\(\delta=\sqrt{-7}=3\bmod8,\ \gamma=-(3+\delta)/2\) in the 2-adics,
and tabulate the parity \(T_{m,c}(a)\) of marks in
\[
      2^{-m}t=c\bmod7,\qquad t=a\bmod4P,\qquad a=1\bmod4 .
\]
The three signed rows \(c=0,2,5\) satisfy
\[
 T_{m+4,c}(\gamma^4a)+T_{m,c}(a)=
 \begin{cases}
 [m=P-1] & c=0,\quad m\ge P-1,\\
 [m=P]   & c=2,5,\quad m\ge P .
 \end{cases}                                                     \tag{1}
\]
Here and below parity addition is XOR. Thus one step flips every
column at the transition, and all subsequent steps repeat the rows
after the indicated permutation. For \(P=8\) the permutation is the
identity. The [replay](grid_record_level7_sphere.py) checked 4,245,388
entries at widths through 1,024 with an independent integer tree.

## Changing the quadratic form

On these rows \(N=7\bmod24\) and \(N=2^{2m}(1-c^2)\bmod7\)
is a nonzero square modulo seven. In the maximal order of discriminant
\(-7\), which has class number one by the Minkowski bound, the
ideal count of norm \(N\) vanishes if an inert prime has odd exponent.
Otherwise it equals the product of \(1+v_p(N)\) over split primes.
Every generator of odd norm is 1 modulo two, since two splits and
the unit group modulo two is trivial. It is therefore in
\(\mathbf Z[\sqrt{-7}]\). The units are the two signs. Neither
coordinate vanishes since \(N\) is nonsquare and prime to seven.

Thus the number of positive representations by \(7x^2+z^2\) is
half the ideal count. It has exactly the desired parity. Indeed the
inert primes occur to odd exponent an even number of times, by
\((-7/N)=(N/7)=1\). If any occur, both parities are zero.
Otherwise the inert factors in the divisor count are odd.

Use the [oriented tree](grid_seven_rotation.md#a-tree-with-jumps-of-one-and-two)
for \(7x^2+y^2+z^2=2^e\), with \(x=1\bmod4,\ y=3x\bmod8\) and
the two signs of \(z\) identified. Now the desired label is **\(t=-y\)**.
The coordinate \(z\) is a multiple of four. The branches are
\[
  P_1(x,y,z)=(-(3x+y)/2,(7x-3y)/2,2z),\qquad
  Q_\sigma(x,y,z)=(-3x-\sigma z,7x-3\sigma z,4y).
\]
The first increases \(m\) by one and the second by two. Use both
signs on the second branch except on the axis \(z=0\), where there
is one child. At \(m=1\) start from \((1,-5,0),(1,3,4)\), and
include \((-3,7,4)\) at \(m=2\).

Record the normalized pair \((Y,Z)=(-y,-z)2^{-m}\bmod7\).
The first branch fixes it and the second sends it to \((\sigma Z,Y)\).
The branch from \((1,3,4)\) consequently gives precisely the rows
\(Y=\pm2\). All other points have one zero in the pair and the
other entry \(\pm1\). Row zero comes from the extra seed or a first
jump off the axis, then an even number of additional jumps.

Exactly one coordinate of the triple vanishes modulo three. In the
order \(x,y,z\) the terminal acceptance vector for \(3\nmid y\)
is \(E=(1,0,1)^t\). The two branches pull back the colors by
\(J(v)=(v_y,v_x,v_z)^t\) and \(K(v)=(v_y,v_z,v_x)^t\).

## Paired and single branches

Use \(v\) for the order in \(W\) over \(\mathbf F_2\), and set
\(\chi(c)=(1+W)^{\log_5 c}\) for \(c=1\bmod4\). Write \(a_*=\chi(\gamma)\).
We divide each depth-\(m\) sum of \(\chi(-y)\) by \(a_*^m\).
Use the [multiplicative coordinates](grid_seven_rotation.md#multiplicative-coordinates)
\[
 u=(y+\delta x)/2,\quad s=z/(4u),\quad b=2^{e-5}/u^2,\quad
 A=1+4s^2-8b,\quad B=2-A,\quad L_\sigma=A+4\sigma s .
\]
Since \(\delta x=uA,\ y=uB\), the terminal factor after removing
\(\chi(-u)\) is \(\chi(B)\). The normalized pullbacks on functions
of \((s,b)\) are
\[
 \begin{aligned}
 p&=(2s/\gamma,4b/\gamma^2),&
 q_\sigma&=(B/(\gamma L_\sigma),16b/(\gamma L_\sigma)^2),\\
 \mathcal P f&=Jf(p),&
 U_\sigma f&=a_*^{-1}K\chi(L_\sigma)f(q_\sigma),\qquad
 \mathcal Q=U_++U_- .
 \end{aligned}
\]
Write \(o=(0,0)\), \(q_*=(1/\gamma,0)\). Let \(\mathcal L_i\)
require order at least \(i\) and variation at least \(i+2\nu\)
on arguments congruent modulo \(2^\nu\). Let \(\mathcal M_i\)
require the same order and variation at least \(i-1+2\nu\)
for \(\nu\ge1\). In particular
\[
 \mathcal Q\mathcal M_i\subseteq\mathcal L_{i+2},\quad
 [W^{i+2}]\mathcal Qf=(s\bmod2)K[W^i]f(q_*),\quad
 U_\sigma\mathcal L_i\subseteq\mathcal L_i .                  \tag{2}
\]
For detail, the character difference has order
\(2^{v_2(c-c')-2}\). Both \(L_\sigma\) are 1 modulo eight,
and their character variation is at least \(2^\nu\) for \(\nu\ge1\).
Their ratio \(1+8s/L_-\) gives a character sum of order at least
two with variation at least \(2+2\nu\) and degree-two coefficient
\(s\bmod2\). Split the paired expression into this sum times
\(f(q_+)\) and a single weight times \(f(q_+)+f(q_-)\).
The maps \(q_\sigma\) gain two digits, agree with each other
modulo eight and with \(q_*\) modulo four. Thus the second
difference has order at least \(i+5\) and variation at least
\(i+3+2\nu\), giving (2). The map \(p\) gains one digit and fixes \(o\).

For any terminal vector \(F_0=\chi(B)E'\) and any extra color
permutation incorporated into \(K\), put
\(F_1=\mathcal P F_0,\ F_j=\mathcal P F_{j-1}+\mathcal Q F_{j-2}\)
for \(j\ge2\). Write \(\Delta F_j=F_{j+2}+F_j\). Then
\[
 G_j=\Delta F_j\in\mathcal L_{j+1},\quad G_j(o)=0,\qquad
 [W^{2t+1}]G_{2t}=(s\bmod2)K^tE'.                             \tag{3}
\]
At \(o\) the paired term vanishes and \(J^2=I\).
For \(G_0\), the terminal character contributes \(s\bmod2\) at
degree one, with variation at least \(2^{\nu+1}\) for \(\nu\ge1\).
The paired term starts at degree two. For \(G_1=\mathcal P G_0+
\mathcal Q F_1\) the first term starts at degree three. Induct
using (2) and the two orders gained by \(\mathcal P\) on functions
vanishing at \(o\). Only the paired term can contribute the leading
coefficient in the even steps.

## Row zero

Use a second color, indicating which of \(Y,Z\) vanishes. Every
\(Q\) interchanges the two states, so replace \(K\) in (3) by
\(K'=K\otimes\mathrm{swap}\), and use \(E'=E\otimes e_0\) for
\(Y=0\). Evaluate at color \(x,0\) for every seed in this paragraph.
The seed at depth \(i+2\) is the first jump from the axis at depth
\(i\ge1\), or the extra seed when \(i=0\). They all have odd \(s\).
Let \(p_i\) and \(c_i=a_*^{-i-2}\chi(-u_{\rm seed})\) denote their
arguments and normalized weights. For \(i\ge1\) put
\(u_i=\gamma^{i-1}(-5+\delta)/2,\ b_i=2^{2i-2}/u_i^2\).
Then
\[
 p_i=\left(\frac{1+8b_i}{\gamma(1-8b_i)},
       \frac{16b_i}{\gamma^2(1-8b_i)^2}\right),\qquad
 c_i=a_*^{-2}\chi(-u_1)\chi(1-8b_i).
\]
In particular \(p_i\equiv q_*\bmod 2^{2i+2}\) and
\(v(c_{i+2}+c_i)=2^{2i-1}\). At \(i=0\) the two arguments
\(p_0,p_2\) agree modulo two and the weight difference has order
at least two by direct substitution.

The normalized row is \(S_m=\sum_{i=0}^{m-2} c_i F_{m-2-i}(p_i)\)
with the stated color evaluation. As \(F_{1,x,0}=0\),
\(\Delta S_m=\sum_{i=0}^{m-2}c_iG_{m-2-i}(p_i)+c_mF_0(p_m)\).
In \(\Delta^2 S_m=S_{m+4}+S_m\) the overlapping summands at
\(i,i+2\) have order at least
\[
       m-1-i+\min(4i+4,2^{2i-1})\quad(i\ge1)
\]
and at least \(m+1\) at \(i=0\). The final \(F_0\) pair cancels
past order \(m\) for \(m\ge3\). The two new unpaired terms have
orders at least \(m+1,m\). Thus the difference has order at least
\(m\). When \(m=P-1\), put \(t=(m-1)/2=P/2-1\). The coefficient
at \(m\) is the \(x,0\) entry of
\[
                 ((K')^t+(K')^{t-1})E'.
\]
The first term comes from the unpaired \(i=1\) seed, and the second
from its overlap. Since \(t\) is odd, only the second survives the
extra color. As \(t-1=0,2\bmod6\), the entry is one.

## Separating the two signs

For the branch from \((1,3,4)\), keep the sign of \(z\) produced
by the maps. Let \(\epsilon_Y,\epsilon_Z\) be the bits indicating
the negative signs of the normalized pair in \(\{\pm2\}^2\).
The contribution from distance \(j\) for one of the two terminal
signs is affine in those bits, say
\[
             D_j+\epsilon_Y B_j+\epsilon_Z C_j .
\]
Here \(B_j,C_j\) denote vector functions, distinct from the scalar
\(B\). Initially \(B_0=\chi(B)E,\ C_0=0\) and \(D_0=0\) or \(B_0\).
At one step apply \(\mathcal P\) to all components. At all larger
distances the linear pair \((B_j,C_j)\) follows the paired recurrence
with \(K'=K\otimes\mathrm{swap}\). The constant component satisfies
\[
 D_j=\mathcal P D_{j-1}+\mathcal Q D_{j-2}+U_- B_{j-2},
\]
because the minus choice flips the new \(Y\) bit. All components
are in \(\mathcal L_0\). Write \(g_j=\Delta B_j\) and
\(b_j=[W^{j+1}]g_j(q_*)\). Equation (3) gives
\(b_{2t}=[t\text{ even}]K^tE\).

Put \(H_j=\Delta^2D_j\). We need the following estimates
\[
 H_j\in\mathcal M_j,\qquad
 H_j(o)=a_*^{-1}(JKg_{j-1}(q_*)+Kg_j(q_*))\quad(j\ge1).        \tag{4}
\]
At the origin the paired term vanishes. Apply the recurrence for
\(\Delta D\) twice there to obtain the equality. For \(j=1\)
use \(H_1=\mathcal P H_0+\mathcal Q D_3+U_- B_3\).
The last term has variation at least \(2\nu\), enough for (4).
For \(j\ge2\),
\[
 H_j=\mathcal P H_{j-1}+\mathcal Q H_{j-2}
                           +U_-(g_j+g_{j-2}).                  \tag{5}
\]
The three terms have variation at least \(j+2\nu,\ j+2\nu,\
j-1+2\nu\), respectively, by induction. The second has order
at least \(j\). For the third, at arbitrary arguments the difference
from its value at \(o\) has order at least \(j+1\) since
\(L_-=1\bmod8\) and \(q_-\equiv q_*\bmod4\).
For the first that difference has order at least \(j\) by the gain
in \(p\). Together with the value at \(o\) this proves (4).

For odd \(j\) let \(h_j=[W^j]H_j(q_*)\). These coefficients are
the same at all arguments with odd \(s\), by (5) and the following
calculation. At \(j=1\) the variations from \(o\) have order at
least two, hence \(h_1=JKE\). For odd \(j\ge3\),
\[
        h_j=JKb_{j-1}+Kh_{j-2}+JKb_{j-3}.                      \tag{6}
\]
The first term is the origin value in (4) and the second is (2).
To see the last term, evaluate \(H_{j-1}\) at \(p(s,b)\) and
subtract its origin value. At this input the new slope is 2 modulo
four and the second argument is 0 modulo four. In (5) at \(j-1\),
the first two terms vary only at order \(j+1\) or higher. In the
remaining term \(L_-=1+8\bmod16\), so its character changes at
order two with coefficient one. The change of argument in \(g_{j-3}\)
costs at least four orders. The contribution at degree \(j\) is
therefore \(K b_{j-3}\) before applying the outer \(J\).

For \(j=1,3,5,7,9,11\), recurrence (6) gives
\(101,110,110,110,011,000\) in order \(x,y,z\), repeating every
twelve steps because the even \(b\)'s repeat and the last state is
zero. At the original seed the depth remaining is \(j=m-1\).
The two linear terms of \(\Delta^2\) have order at least \(j+1\)
by (3). The seed has odd slope and color \(y\), and its normalized
weight has constant one. At \(m=P\), \(m=4,8\bmod12\), so the
\(y\) entry at degree \(m-1\) is one. For \(m>P\), (4) already
gives order at least \(P\).

Finally, modulo \(W^P\) the basis \((1+W)^i\) for \(0\le i<P\)
records the individual signed columns. Since
\(W^{P-1}=\sum_{i=0}^{P-1}(1+W)^i\), the boundary term flips
all columns. Removing the normalization rotates by \(\gamma^4\).
This proves (1).
