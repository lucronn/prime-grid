# A conditional bound on the length of a Lucas certificate

Let \(p\ge3\) be odd, \(M=2^p-1\), and \(h\ge8192\) be an integer. Suppose every prime divisor of M is 7 modulo 24. If M is composite and every prime divisor is \(1\) or \(-1\) modulo \(2^h\), then
\[
                      p>\frac{59h}{12}-40.
\]

Thus, given independent evidence for the condition modulo 24, take
\(h=\max(8192,\lceil12(p+40)/59\rceil)\).
A supplied residue reaching zero after \(h-2\) updates \(x\mapsto x^2-2\bmod M\) proves primality. Indeed, for any prime divisor q the two roots of \(Z^2-xZ+1\) over the quadratic extension of the residue field have order exactly \(2^h\). The updates square the roots and take their sum. At zero the squared-up roots are inverses with sum zero and therefore have order four. Frobenius fixes or interchanges the original roots, giving \(q\equiv\pm1\bmod2^h\).

For the large prime exponents in the census, this reduces verification from [about a quarter of the chain](../../cofactor/reuse/transfer/quarter.md) to about \(12p/59\) updates under the extra hypothesis. Producing the starting residue by Lucas–Lehmer still incurs the prefix cost. Establishing the condition on **every** prime divisor is a separate requirement. A single Jacobi sign supplies only parity information.

## Three factors and the first two digits

Write \(A=2^h\). Suppose, for a contradiction, that M is composite and \(p\le59h/12-40\). All its prime divisors are \(-1\bmod A\), since they are \(7\bmod8\). There are an odd number with multiplicity, since \(M\equiv7\bmod8\). Group them into three groups of odd size, each nonempty. Their products are each \(7\bmod24\) and \(-1\bmod A\). Order them to obtain
\[
              M=(Ax-1)(Ay-1)(Az-1),\qquad 1\le x\le y\le z.
\]
In particular \(x,y,z\equiv2/A\bmod3\), using the inverse of A modulo three. Since \((A-1)^3>A^2\), expansion modulo \(A^2\) gives an integer \(t=(x+y+z)/A\). It is divisible by three, so \(t\ge3\).

Put \(R=2^{p-4h}\). Since \(z\ge At/3\),
\[
 R>\left(1-\frac1A\right)^3\frac{xyz}{A}
 \ge \left(1-\frac1A\right)^3\frac{xyt}{3}>\frac{xyt}{4}.
\]
Thus \(R>1/2\), and odd p gives \(p\ge4h+1\). In particular R is a power of two with positive odd exponent. Our contradiction hypothesis gives the positive integer \(g=A/R\), and with \(b=2^{-38}\) we have
\[
            2\le R\le 2^{-40} A^{11/12},\qquad xyt<b A^{11/12}.
\]

Modulo each \(A v-1\) for \(v=x,y,z\), the relation \(A^4R=2^p\) gives \(v^4\equiv R\). Since R is a nonsquare and \(R<A-1\), the difference \(v^4-R\) is a positive multiple of \(A v-1\). Hence \(v^4\ge A v-1+R>A v\), so \(x>A^{1/3}\).

Define
\[
 H=x^2+xy+y^2,\qquad U=(H+t)/A,\qquad i=(x^4-R)/(Ax-1).
\]
Substitution of \(z=At-x-y\) into the product gives
\[
 A^2R=A^2xyt-A(x+y)(xy+t)+H+t.
\]
Thus U is an integer. Rearranging this equality gives
\[
 i=R-xyt+xU=(x^3-yt+U)/A.
\]
Indeed multiplying the middle expression by A gives \(x^3-yt+U\), and multiplying it by \(Ax-1\) gives \(x^4-R\). Modulo three, \(H\equiv t\equiv0\) and \(x\not\equiv0\). Hence \(3\mid U\) and \(3\nmid i\).

We first have \(t<b A^{1/4}\) from \(xyt<b A^{11/12}\) and \(xy>A^{2/3}\). The inequality \(A\le H+t\le3y^2+t\) gives \(y>\sqrt A/2\). Substituting back yields
\[
 y<b A^{7/12},\quad t<2b A^{1/12},\quad
 \frac{y^2}A\le U\le\frac{4y^2}A<y,\quad 0<i<x^3/A<xU.
\]
In particular \(R=xyt-xU+i<xyt\). Set \(G=gU\). These bounds imply
\[
 \frac{y}{xt}\le G\le\frac{16y}{xt},\qquad
 G>\frac{A^{1/12}}4,\qquad
 \frac tG\le\frac{(xyt)^2}{xy^3}<8b^2 .
\]

## Integer relations from the two smaller factors

Use the integers
\[
 J=Gt-1,\qquad V=Jx-y,\qquad W=JV-x-gU^2,\qquad
 Z=JW-V,\qquad \Delta=UW-i.
\]
Here \(W\not\equiv0\bmod3\), since \(J\equiv-1\), \(V\equiv-x-y\equiv x\), and \(W\equiv-V-x\equiv x\bmod3\). Also both \(\Delta\) and \(UZ-\Delta\) are nonzero modulo three.

The relation \(AU=x^2+xy+y^2+t=gU(xyt-xU+i)\) first gives \(yV=x^2+t+gU^2x-Gi\). Substituting in the definitions successively gives
\[
 xW=V^2+t-Gi,\qquad VZ=W^2+t+G\Delta.
\]
Substitute \(V=JW-Z\) in the second identity. Then
\[
             G(tWZ-\Delta)=W^2+WZ+Z^2+t\ge G.                 \tag{1}
\]
The inequality follows because the right side is positive and the multiplier of G is an integer.

Compare these integers with
\[
  V_0=x^2/y,\qquad W_0=x^3/y^2,\qquad Z_0=x^4/y^3.
\]
Using \(J+1=(H+t)t/R\), direct subtraction gives
\[
 0<E=V-V_0=\frac{xt^2+(xU-i)(x^2/y+x+y)}R
 <4t/y+12U/t<13U/t.
\]
Here \(4t^2<y\) by the preceding size bounds. Since \(Gi/x<8Ux/(yt)\), the formula for \(xW\) implies
\[
 \begin{aligned}
 F=|W-W_0|
 &\le 2xE/y+E^2/x+t/x+Gi/x\\
 &\le 34Ux/(yt)+169U^2/(xt^2)+t/x\\
 &\le 136A^{-1/12}+2704 b^4+2A^{-1/4}<2^{-120}.
 \end{aligned}
\]
The last line uses \(U\le4y^2/A\), \(xy\le A^{11/12}\), \(y<bA^{7/12}\), \(x>A^{1/3}\), and \(h\ge8192\). Since W is a nonzero integer, \(W\ge1\) and \(W_0>1/2\). Hence \(x^3>y^2/2\), and \(y^{5/3}<2^{1/3}xy\) implies \(y<A^{11/20}\).

Another exact subtraction gives
\[
 0<UW_0-i=\frac{x^5/y^2+x^4/y+x^3t/y^2+yt-U}{A}
 \le\frac{3x^4}{Ay}+\frac{yt}A.
\]
In particular,
\[
 |\Delta|\le\frac{3x^4}{Ay}+\frac{yt}A+UF,\qquad
 UF\le\frac{544xy^3}{A^2t}+\frac{10816y^6}{A^3xt^2}+\frac{4y^2t}{Ax}.       \tag{2}
\]

## Using the positive integer in (1)

We show \(|Z|\le2W+\sqrt G/10\). Since \(V\ge V_0\) and \(W<2W_0\le2V_0\), the identity for \(VZ\) gives
\[
 |Z|\le2W+\frac{t}{V_0}+\frac{16y^2}{x^3t}|\Delta|,\qquad
 \frac{t}{V_0}=\frac{xyt}{x^3}<A^{-1/12}.
\]
The five terms from (2), after multiplying by \(16y^2/(x^3t)\), satisfy the bounds below. They use \(x^3>y^2/2\), \(G\ge y/(xt)\), \(y<A^{11/20}\) and \(t\ge1\).
\[
\begin{aligned}
 \frac{48xy}{At} &\le 48 A^{-1/12},\\
 \frac{16y^3}{Ax^3} &\le 32 y/A,\\
 \frac{8704y^5}{A^2x^2t^2\sqrt G}
 &\le \frac{2^{14}y^{7/2}}{A^2}\le2^{14}A^{-3/40},\\
 \frac{173056y^8}{A^3x^4t^3\sqrt G}
 &\le \frac{2^{19}y^{31/6}}{A^3}\le2^{19}A^{-19/120},\\
 \frac{64y^4}{Ax^4} &\le 2^8 A^{-4/15}.
\end{aligned}
\]
The third and fourth lines include division by \(\sqrt G\). The other lines already have the required small size since \(G>1\) and \(h\ge8192\). This proves the asserted estimate on Z.

If \(W\le\sqrt G/4\), then \(|Z|\le3\sqrt G/5\), and the right side of (1) is at most
\[
              G(1/16+3/20+9/25+8b^2)<G,
\]
a contradiction. Consequently \(W_0>W/2>\sqrt G/8\), so
\[
 x^7 t>y^5/64,\qquad
 y^{12}<64(xyt)^7,\qquad y<A^{77/144}.
\]
Here the second inequality uses \(t\ge1\) and the last uses \(64b^7<1\).

## Final contradiction

With this sharper bound on y, (2) gives
\[
 UF\le544 A^{-1/72}+10816 A^{-1/8}+4A^{-13/72}<2^{-53}.
\]
Indeed \(xy^3/(A^2t)\le A^{11/12+154/144-2}=A^{-1/72}\). The other terms use \(x>A^{1/3}\) and \(t<2b A^{1/12}\). Since \(yt/A<A^{-5/12}\) and \(|\Delta|\ge1\), (2) now gives \(|\Delta|<4x^4/(Ay)\).

Use \(V_0Z_0=W_0^2\), subtract it from \(VZ=W^2+t+G\Delta\), and divide by \(V\ge V_0\). We obtain
\[
\begin{aligned}
 U|Z-Z_0|
 &\le \frac{U}{V_0}\big((W+W_0)F+t+G|\Delta|+EZ_0\big)\\
 &\le3UF+32 R/A+256 A^{-1/72}+208 A^{-1/6}<2^{-45}.
\end{aligned}
\]
For the second term, \(Ut/V_0\le4y^3t/(Ax^2)\le32R/A\) by \(x^3\ge y^2/2\) and \(xyt<4R\). For the third, substitute \(G\le16y/(xt)\) and the new bound on \(|\Delta|\) to get \(256xy^3/(A^2t)\). The last uses \(E\le13U/t\) and \(xy<A^{11/12}\).

Finally,
\[
 U(Z_0-W_0)+i=\frac{x^6}{Ay^3}+\frac{t}{A}(Z_0-W_0-y)+\frac UA.
\]
The right side has absolute value at most
\[
 2^9 b^6+2 A^{-5/12}+4 A^{-10/12}<2^{-100}.
\]
The first term follows from \(xy<b A^{11/12}\) and \(y>\sqrt A/2\). For the other terms use \(0<Z_0\le W_0\le y\) and \(y<A^{7/12}\). It follows that
\[
      |UZ-\Delta|\le U|Z-Z_0|+UF+|U(Z_0-W_0)+i|<1 .
\]
But this integer is nonzero modulo three, completing the proof.

## Prime exponents and the condition modulo eight

For prime p the same bound and verification implication hold if every prime divisor of M is \(7\bmod8\). Keep \(h\ge8192\) and the requirement that every prime divisor be \(\pm1\bmod A\). The same grouping gives three factors \(Ax-1,Ay-1,Az-1\) and \(p>2h\). None of \(x,y,z\) equals one, since \(2^h-1\) is coprime to \(2^p-1\) for \(1<h<p\) and p prime. Now \(t\ge1\) by integrality and positivity. The first size estimate gives \(R>xyt/4\ge1\). All subsequent size estimates use only \(t\ge1\), including \(U<y\le yt\) and \(y^{12}<64(xyt)^7\).

Replace the nonvanishing checks modulo three by calculations modulo p. Every prime divisor q of M has \(\operatorname{ord}_q(2)=p\), so all three grouped factors are 1 modulo p. By Fermat's theorem \(2^p\equiv2\bmod p\). Substituting in the definitions gives the following congruences modulo p, where division uses inverses.
\[
\begin{aligned}
 x,y,z&\equiv2/A,& t&\equiv6/A^2,& R&\equiv2/A^4,\\
 U&\equiv18/A^3,& i&\equiv14/A^4,& g&\equiv A^5/2,\\
 J&\equiv53,& V&\equiv104/A,& W&\equiv5348/A,\\
 Z&\equiv283340/A,& \Delta&\equiv96250/A^4,& UZ-\Delta&\equiv5003870/A^4.
\end{aligned}
\]
The three required numerators factor as
\[
 5348=2^2\cdot7\cdot191,\qquad
 96250=2\cdot5^4\cdot7\cdot11,\qquad
 5003870=2\cdot5\cdot617\cdot811.
\]
Since \(p>2h\), all three integers \(W,\Delta,UZ-\Delta\) are nonzero modulo p. The final inequality \(|UZ-\Delta|<1\) again gives a contradiction.
