# Opposite parity in every column

Take \(e=2m+3\), and for each odd absolute label divisible by three
use the sign giving \(x=1\bmod4\). Retain positive values
\(n=2^e-7x^2\). Mark a label if it has an odd number of positive
representations \(n=y^2+z^2\) with \(y\) odd. Let \(b_m(t)\) be the
parity of the marks at \(x=t\bmod4d\), with \(d\) a power of two
at least four. Put
\[
 \delta=\sqrt{-7}\equiv3\bmod8,\qquad
 \gamma=-(3+\delta)/2\equiv1\bmod8
\]
in the 2-adic integers, where the root choice determines all digits.
For **every** column \(t=1\bmod4\) and every positive multiple \(k\)
of four,
\[
 \boxed{b_{m+k}(\gamma^k t)+b_m(t)=
 \begin{cases}1&m=d-1,\\0&m\ge d\end{cases}\pmod 2.}
\]
The two exponents differ by \(2k\). In particular the first pair
with \(k=4\) compares exponents eight apart. Taking \(k=d\)
also gives the theorem with the same column on both sides.

[Integer, residue and viewer checks](grid_seven_rotation.py) ·
[Grid plot](<../../../../../figures/When every column flips.png>) ·
[Exact period](grid_seven_period.md) ·
[Search implications](grid_seven_search.md)

## What counts as a match

Here \(n=17\bmod24\). Squares are excluded. In the Gaussian integers,
prime factors 3 modulo 4 are inert, and those 1 modulo 4 split. If
an inert prime occurs to an odd exponent, at least two do, so both
the representation count and \(\tau(n)/2\) are even. Otherwise
the count is \(\prod_{p=1\bmod4}(1+v_p(n))/2\) with the division
applied once after taking the product. This follows by distributing
split factors between conjugates and allowing for signs and order.
Inert factors have even exponents and preserve this parity. A mark
therefore means \(n=p s^2\) with \(p\) prime and \(v_p(s)\) even.
For an exact prime require one representation and \(\gcd(y,z)=1\).
One representation allows just one split prime to exponent one,
and any extra inert factor divides both coordinates.

## A tree with jumps of one and two

First allow every odd \(x\). Orient triples \(7x^2+y^2+z^2=2^e\)
by \(x=1\bmod4,\ y=3x\bmod8\), identifying opposite signs of \(z\).
Indeed \(4\mid z\), and for \(e\ge5\) the norm modulo 16 gives
\(y^2=9x^2\bmod16\). The following maps increase \(m\) by one
and two respectively.
\[
 \begin{aligned}
 P(x,y,z)&=(-(3x+y)/2,(7x-3y)/2,2z),\\
 Q_\sigma(x,y,z)&=(-3x-\sigma z,7x-3\sigma z,4y),\quad \sigma=\pm1.
 \end{aligned}
\]
Use one \(Q\) child if \(z=0\). At \(m=1\) the two seeds are
\((1,-5,0),(1,3,4)\). At \(m=2\) include the extra seed
\((-3,7,4)\) alongside the two \(P\) children.

For a child \((X,Y,Z)\) with \(8\mid Z\), the inverse \(P\) is
\(((-3X+Y)/8,(-7X-3Y)/8,Z/2)\). For \(4\parallel Z\) the inverse
\(Q\) has \(x=(-3X+Y)/16,\ \sigma z=(-7X-3Y)/16,\ |y|=|Z|/4\).
To check the divisions, put \(Y=3X+8j\). Modulo 32 the norm gives
\(j\) odd in the first case and even in the second. In the second
case the other numerator divided by 16 is integral as well.
For \(m\ge3\) the first inverse has odd first two coordinates and
even last coordinate. In the second inverse the middle coordinate
is odd, forcing \(x\) odd and \(4\mid z\) by the norm modulo eight.
Orient the parents by signs. The inverses can give \(x=3\bmod4\)
before orientation, in which case one must check the signs in the
forward map. For \(P\), the recovered \(y=-2X-3x\) satisfies
\(y^2=9x^2\bmod16\). If \(x=3\bmod4\), it would give
\(y\equiv-3x\bmod8\), contradicting \(2X\ne0\bmod8\).
For \(Q\), \(X=-3x-\sigma z\) gives \(x=1\bmod4\) and the sign of
\(y\) is fixed by its required residue. These inverses give a
unique parent, with the two seeds at level one and the extra seed
verified by enumeration.

Exactly one of \(x,y,z\) vanishes modulo three. Denote that coordinate
by the color \(X,Y,Z\), respectively. The map \(P\) interchanges
\(X,Y\) and fixes \(Z\). Both \(Q\) maps send \(X,Y,Z\) to
\(Y,Z,X\). Only color \(X\) counts in the desired sum.

## Multiplicative coordinates

Use binary power series with order \(v\) in \(W\) and the character
\(\chi(c)=(1+W)^{\log_5 c}\) on \(1+4\mathbf Z_2\). It satisfies
\[
 v(\chi(c)+\chi(c'))=2^{v_2(c-c')-2}\qquad(c\ne c').
\]
Indeed five generates the cyclic group modulo every power of two
on this domain, with \(v_2(5^{2^j}-1)=j+2\). Define
\[
 T_m=\sum_{\text{color }X}\chi(-\delta x),\qquad a=\chi(\gamma).
\]
We prove the stronger identity
\[
                  v(T_{m+4}+a^4T_m)=m \quad(m\ge3).              \tag{1}
\]
Use \(u=(y+\delta x)/2,\ s=z/(4u),\ b=2^{e-5}/u^2\). Here
\(u=3\bmod4\). Write \(A=1+4s^2-8b,\ B=2-A\). The norm gives
\(\delta x=uA,\ y=uB\). A \(P\) step multiplies \(u\) by \(\gamma\)
and a \(Q_\sigma\) step multiplies it by \(\gamma L_\sigma\)
where \(L_\sigma=A+4\sigma s\). Their maps on \((s,b)\) are
\[
 p=(2s/\gamma,4b/\gamma^2),\qquad
 q_\sigma=(B/(\gamma L_\sigma),16b/(\gamma L_\sigma)^2).
\]
The sign of \(s\) is immaterial on summing both \(Q\) steps.

Use vectors of functions of \((s,b)\) indexed by initial color.
Let \(J,K\) pull back by the respective color permutations. In
particular \(Je_X=e_Y,\ Ke_X=e_Z,\ Ke_Y=e_X\) for the coordinate
vectors. Write
\[
 Pf=J f(p),\qquad Qf=K\sum_{\sigma=\pm1}\chi(L_\sigma) f(q_\sigma).
\]
For a nonzero \(z\) it stays nonzero at every descendant. The
weighted sum of descendants at distance \(j\), after removing the
factor \(\chi(-u)\), is
\[
 F_0=\chi(A)e_X,\qquad F_1=aPF_0,\qquad
 F_j=a(PF_{j-1}+QF_{j-2}) \quad(j\ge2).
\]
The recurrence extends to all \(s,b\in\mathbf Z_2\), using the
two-child rule formally even at \(s=0\). The true axis is handled
separately below.

## Cancellation off the axis

Say \(f\in\mathcal L_i\) if \(vf\ge i\) everywhere and arguments
congruent modulo \(2^\nu\) give outputs agreeing through all orders
below \(i+2\nu\), component by component. The character estimate
puts \(F_0,F_1\) in \(\mathcal L_0\). A \(P\) substitution gains
one digit on the arguments, so \(P\) sends \(\mathcal L_i\) to
\(\mathcal L_{i+2}\) when \(f(0,0)=0\).

For every \(f\in\mathcal L_i\), \(Qf\in\mathcal L_{i+2}\), with
\[
 [W^{i+2}]Qf=(s\bmod2)\,K[W^i]f(1,0).
\]
To see this, split the sum before \(K\) into
\[
  (\chi(L_+)+\chi(L_-))f(q_+)
        +\chi(L_-)(f(q_+)+f(q_-)).
\]
The ratio \(L_+/L_-=1+8s/L_-\) gives order at least two in
the first weight, with coefficient \(s\bmod2\) at degree two.
When the inputs agree modulo \(2^\nu\), the ratio agrees modulo
\(2^{\nu+3}\), so its character difference has order at least
\(2^{\nu+1}\ge2+2\nu\). The separate \(\chi(L_\sigma)\) have
variation of order at least \(2^\nu\ge2\nu\). Each \(q_\sigma\)
gains two digits on the arguments, and \(q_+,q_-\) at a given
point agree modulo eight. Thus the second term has order at least
\(i+6\), and its variation has order at least \(i+2+2\nu\).
This proves the claim.

Put \(G_j=F_{j+2}+a^2 F_j\). All \(G_j(0,0)=0\) since \(Q\)
vanishes there, \(p(0,0)=(0,0)\), and \(J^2=I\). We get
\[
 G_j\in\mathcal L_{j+1},\qquad
 [W^{j+1}]G_j=(s\bmod2)\,K^{\lfloor j/2\rfloor}e_X .          \tag{2}
\]
For \(G_0\), the difference \(a^2(P^2F_0+F_0)\) gives the
coefficient \(s e_X\) at order one and \(a QF_0\) starts at
order two. The character of \(A\) varies at order at least
\(2^{\nu+1}\) between inputs agreeing modulo \(2^\nu\) for
\(\nu\ge1\), which proves the required variation bound.
For \(G_1=a(PG_0+QF_1)\) only \(QF_1\) contributes at order two.
Thereafter apply the same recurrence to \(G_j\). Only \(QG_{j-2}\)
contributes at the first allowed order.

## The axis supplies the remaining colors

Let \(p_*\) denote \((s,b)\) of the seed \((1,3,4)\) of color \(Y\),
and \(c_*=\chi(-u_*)\). At level \(j\ge1\) the unique axis point
has \(u_j=\gamma^{j-1}u_1,\ u_1=(-5+\delta)/2\) and
\(v_2(b_j)=2j-2\). Its single \(Q\) child is color \(X\) at level
\(j+2\), with arguments and weight
\[
 p_j=\left(\frac{1+8b_j}{\gamma(1-8b_j)},
           \frac{16b_j}{\gamma^2(1-8b_j)^2}\right),\qquad
 c_j=a^j\chi(-u_1)\chi(1-8b_j).
\]
Use \(p_0,c_0\) for the extra seed \((-3,7,4)\).
All the indicated seeds have \(s\) odd. The axis itself is
color \(Z\), hence
\[
 T_m=c_*F_{m-1,Y}(p_*)+\sum_{j=0}^{m-2}c_j F_{m-2-j,X}(p_j).
\]
Set \(R_m=T_{m+2}+a^2T_m\). As \(F_{1,X}=0\), this gives
\[
 R_m=c_*G_{m-1,Y}(p_*)+\sum_{j=0}^{m-2}c_jG_{m-2-j,X}(p_j)
                 +c_m F_{0,X}(p_m).
\]
In \(R_{m+2}+a^2 R_m\) the overlapping terms compare \(j+2\)
against \(j\) at the same remaining distance. For \(j\ge1\),
\(p_j\) agrees with \((1/\gamma,0)\) modulo \(2^{2j+2}\), and
\(v(c_{j+2}+a^2c_j)=2^{2j-1}\). For \(j=0\) the arguments agree
modulo two and the weight difference has order at least two,
since \((7-3\delta)/2=u_1\bmod8\).

By (2) the overlaps have order at least
\(m-1-j+\min(4j+4,2^{2j-1})\) for \(j\ge1\), and at least
\(m+1\) for \(j=0\). Only \(j=1\) contributes at order \(m\).
The final \(F_0\) terms cancel past that order as well.
Write \(v_*=K^{\lfloor(m-1)/2\rfloor}e_X\). The three
contributions at order \(m\) are
\[
  (v_*)_Y,\qquad (v_*)_X,\qquad (K^{-1}v_*)_X=(v_*)_Z .
\]
They come from the seed of color \(Y\), the unpaired child at
\(j=1\), and the \(j=1\) overlap respectively. Their sum is one.
This proves (1).

## Reading the columns

Telescoping (1) in steps of four proves
\(v(T_{m+k}+a^k T_m)=m\) for every positive multiple \(k\) of four,
since the successive leading orders are distinct. Modulo \(W^d\),
the powers \((1+W)^i,\ 0\le i<d\), represent the \(d\) columns
in the coordinate \(\log_5(-\delta x)\). Multiplying by \(a^k\)
rotates the column by \(\gamma^k\). At \(m=d-1\) the difference
is exactly
\(W^{d-1}=\sum_{i=0}^{d-1}(1+W)^i\), giving opposite parities
in every column. At \(m\ge d\) the difference vanishes.
