# Excluding a binomial square in the sextic window

Let \(s\) be any positive odd integer through \(402\,656\,251\), and
\[
 D=928s^2,\qquad \theta^6=-1/D,\qquad
 C(T)=\sum_{i=1}^5 c_i T^i,\qquad c_i\in\mathbb Z,\quad |c_i|<2^B .
\]
For **\(B\le1\,000\,000\)** there is no identity
\[
                (b+C(\theta))^2=\alpha+\beta\theta,\qquad
 b,\alpha,\beta\in\mathbb Q,\quad \beta\ne0.                 \tag{1}
\]
The constant \(b\) is unrestricted. For \(c_i=a_i+b_i s\),
coefficients \(|a_i|,|b_i|<2^{64}\) give \(B=93\), and the
analogous 4,096-bit box gives \(B=4125\). In particular the
statement covers a rational translation from completing the square.
The [replay](proth_diffusion_fareywindowelliptic.py) uses the same
finite calculation for all \(s\) and all the indicated coefficients.

## From the sextic to a rational point

The polynomial \(T^6+1/D\) is irreducible over \(\mathbb Q\).
A monic factor of degree \(d\) would have constant term of absolute
value \(D^{-d/6}\), since all complex roots have the same absolute
value. As \(\nu_2(D)=5\), rationality forces \(6\mid d\).
Write \(\xi=\theta^3,\ F=\mathbb Q(\xi)=\mathbb Q(\sqrt{-58})\).
The norm of \(\beta\theta\) to \(\mathbb Q\) is \(\beta^6/D\),
which is nonsquare. Thus (1) requires \(\alpha\ne0\).

Put \(W=b+C(\theta)\). By (1), \(\theta\in F(W)\), so the
minimal polynomial of \(W\) over \(F\) has degree three. Write
it as \(m(Z)=Z^3+uZ^2+vZ+w\). Multiplying the factors for the
three conjugates of \(W\) and their negatives gives
\[
 -m(Z)m(-Z)=(Z^2-\alpha)^3-\beta^3\xi.
\]
Consequently
\[
 2v-u^2=-3\alpha,\qquad v^2-2uw=3\alpha^2,\qquad
 w^2=\alpha^3+\beta^3\xi .
\]
The first two imply \(u\ne0\) and
\(8uw=u^4-6\alpha u^2-3\alpha^2\). For \(z=u^2/\alpha\) this gives
\[
       \frac{(z-1)^3(z-9)}z=\frac{64\beta^3\xi}{\alpha^3}.
\]
The right side is purely imaginary and nonzero. In particular
\(z=t+h\sqrt{-58}\) with \(t,h\in\mathbb Q,\ h\ne0\). Put
\(N=z\bar z\). Taking real parts yields two necessary conditions
\[
 \begin{split}
 &aN^2+dN+9t=0,\qquad a=12-3t,\quad d=4t^3-24t^2+30t-28,\\
 &N-t^2=58h^2>0.                                           \tag{2}
 \end{split}
\]
At \(t=1\) and \(t=4\) the only solution of the first equation
is \(N=1\), impossible in the second. Its discriminant factors as
\[
 d^2-36at=16(t-1)^2(t^4-10t^3+30t^2-34t+49).
\]
Thus some rational \(y\) satisfies
\[
 y^2=t^4-10t^3+30t^2-34t+49,\qquad
 N=\frac{-d\pm4(t-1)y}{2a}.                                \tag{3}
\]
Set \(U=2y+2t^2-10t+5,\ X=U-3,\ V=(2t-5)U-9\).
Expansion gives the elliptic curve
\[
                      E:\quad V^2=X(X^2+24X+36).            \tag{4}
\]
If \(U=0\), the quartic gives \(36t=171\), hence \(t=19/4\).
The possible norms \(-4,19/4\) both fail (2). Otherwise
\[
          t=(V+5U+9)/(2U),\qquad y=(U-2t^2+10t-5)/2 .
\]

## Transfer of height without a bound on the translation

For a rational number in lowest terms write \(H\) for the maximum
absolute numerator or denominator, and use \(H(X)\) for a finite
point on \(E\). Set \(H(O)=1\) at infinity.
The degrees zero, one and two of \(C\) cannot give (1), by
inspection of the highest power of \(\theta\). For
\(j=\deg C\ge3\) the coefficient of \(\theta^j\) must vanish.
There is no wrap from degree \(j+6>2j\). Therefore
\[
 b=L/R,\qquad R=2c_j,\qquad L=-\sum_{i+k=j}c_i c_k,\qquad
 |R|<2^{B+1},\quad |L|<2^{2B+2},
\]
where indices of \(c\) are positive. The trace to \(F\) gives
\(u=-3(b+c_3\xi)\), and the constant term in (1) gives
\(\alpha=b^2-(2c_1c_5+2c_2c_4+c_3^2)/D\). Hence
\[
 t=9\frac{D L^2-R^2 c_3^2}{D L^2-R^2(2c_1c_5+2c_2c_4+c_3^2)} .
\]
Using \(D<2^{68}\) gives \(H(t)<2^{4B+77}\). If \(t=p/q\)
is reduced then \(q^2y\) is an integer by (3) and its absolute
value is at most \(\sqrt{124}\,H(t)^2\). Thus
\[
             H(X)\le38H(t)^2<2^{8B+160}.                    \tag{5}
\]

## An elementary halving argument

Use the chord group law on (4) and put
\[
       P=(-2,4),\qquad T=(6,36),\qquad
       2T=(0,0),\qquad P-T=(-3,-9).
\]
For any point of nonzero abscissa its rational square class
is supported on \(2,3\). Indeed for \(\ell\nmid36\) a positive
valuation of \(X\) makes the valuation on the right of (4)
equal to that of \(X\), and a negative one triples it. Both
must be even. Square classes multiply under addition, with
the trivial class at \(O,(0,0)\). A nonvertical line cutting
three nonzero abscissas has their product equal to the square
of its intercept. For a line through \((0,0)\) the other two
abscissas have product 36. Vertical lines pair opposite points.

The class \(-1\) is impossible. If \(X=-u^2/v^2\) with coprime
integers \(u,v\), (4) would give an integer square
\[
                      -u^4+24u^2v^2-36v^4 .
\]
Modulo three this forces \(3\mid u\), but after division by
nine the residue is \(-v^4\bmod3\), a nonsquare. The known
classes of \(O,P,T,P-T\) are \(1,-2,6,-3\). These form an
index-two subgroup of the eight possible classes. Any extra
class would generate the excluded class \(-1\).

Every point of trivial class is a double. This holds directly
for \(O,(0,0)\). For \((r^2,V)\) with \(r\ne0\) solve
\[
                 j^2-(12+r^2)j+27=0.
\]
The discriminant \((V/r)^2\) gives two positive rational roots.
Each yields a point \((j,rj)\) on the curve
\(v^2=j(j^2-12j+27)\). The same valuation argument restricts
the class of \(j\) to \(1,3\). Their product 27 makes one
root a square \(j=m^2\). Now \(x^2+(24-4j)x+36=0\) has
discriminant \(16r^2j\). For either rational root the point
\((x,2mx)\) on \(E\) doubles to abscissa
\((x-36/x)^2/(16j)=r^2\). Negation supplies either sign.
Thus for any point \(R_0\) on \(E\) one can select
\(S\in\{O,P,T,P-T\}\) so both \(R_0+S\) and \(R_0-S\) are doubles.

## Bounding the indices

For a point \(R_0\) with \(H(R_0)>256\), choose the smaller-height
of \(R_0\pm S\). If \(S=O\) the choice is immediate. Otherwise
write \(x=X(R_0)\), \(x_0=X(S)\), with \(|x_0|\le6\).
The two translated abscissas have quadratic equation coefficients
\[
 (x-x_0)^2,\quad -2\big((x+x_0)(xx_0+36)+48xx_0\big),\quad
 (xx_0-36)^2 .
\]
After clearing the square denominator of \(x\), the sum of the
absolute coefficients is at most
\((49+2(294+288)+1764)H(R_0)^2=2977H(R_0)^2\).
This bounds the product of the two root heights. Indeed the
product of the primitive linear factors divides the integer
quadratic with integer constant quotient by Gauss's lemma.
The two cross-products of numerator and denominator have sum
up to sign equal to the middle coefficient of that product.
The smaller cross-product in magnitude is at most the larger
of the outer coefficients, by taking their geometric mean.
Consequently the chosen double \(2Q\) satisfies
\[
                        H(2Q)\le55H(R_0).
\]

Write \(Q=(u/v^2,w/v^3)\) with coprime \(u,v\), \(v>0\).
This form follows from the valuation of the cubic at every
denominator prime. Doubling gives
\[
                X(2Q)=\frac{(u^2-36v^4)^2}{(2wv)^2}.
\]
The gcd **before squaring** is at most 72. A common prime is
coprime to \(v\). Above three it would force \(X(Q)=\pm6\)
and \(V(Q)=0\) modulo that prime, contrary to (4), whose right
side there is \(1296\) or \(432\). At two or three the numerator
before squaring has valuation at most two unless \(\nu_p(u)=1\).
In those exceptional cases substitute \(u=2a\) or \(u=3a\)
in \(w^2=u(u^2+24uv^2+36v^4)\).

* At two, \(a^2+12av^2+9v^4=2\bmod4\), so \(\nu_2(w)=2\).
* At three the inner factor after removing nine is
  \((a+4v^2)^2-12v^4\). Its valuation must be odd, so it is
  divisible by three and then has valuation one. Thus \(\nu_3(w)=2\).

These give \(2^3\cdot3^2=72\). At the real place,
\[
 \max\big((x^2-36)^2,4x(x^2+24x+36)\big)\ge
                 \max(1,|x|)^4/4
\]
for any abscissa \(x\) on \(E\). Use the first term for
\(|x|\le3\) or \(|x|\ge12\). For \(3\le r=|x|\le12\) the
second term divided by \(r^4\) is at least
\(4(24-r-36/r)/r^2\ge1/4\), by concavity of the numerator.
It follows that
\[
       H(Q)^4\le20736\,H(2Q)<2^{21}H(R_0).
\]

After \(k\) descents the logarithmic height is below
\(7+(8B+160)/4^k\) by (5), unless we already stopped at
height through 256. Choose \(4^k>8B+160\). Enumerating
\(|u|\le256,\ 1\le v\le16\) and testing the integer square
for \(w^2\) finds exactly 20 points including infinity.
They are precisely \(aP+bT,\ |a|\le2,\ 0\le b<4\).
Each reverse step doubles a point and adds or subtracts one
of \(O,P,T,P-T\). Hence all required points have
\[
             R_0=aP+bT,\quad |a|\le3\cdot2^k-1,\quad 0\le b<4.
\]

## Finite exclusion

For each point expression test both signs in (3).

| Coefficient bits \(B\) | Descents | Max \(\lvert a\rvert\) | Point and sign expressions | After modular sieve |
|---:|---:|---:|---:|---:|
| 93 | 5 | 95 | 1,528 | 18 |
| 4,125 | 8 | 767 | 12,280 | 18 |
| 1,000,000 | 12 | 12,287 | 196,600 | 18 |

At primes from 31 through 293 the curve has good reduction
since \(16\cdot36^2(24^2-4\cdot36)\) has only factors two and
three. Reduction of rational points on the smooth projective
cubic is a group homomorphism. The replay walks one complete
period of \(P\bmod p\) for each prime, translates by \(bT\)
and repeats the resulting sign masks by that period.

An expression reducing to infinity is retained at this prime.
This includes every point with a coordinate denominator divisible
by \(p\), since \([u/v^2:w/v^3:1]=[uv:w:v^3]\) then reduces
to \([0:1:0]\). For a finite reduction, retain the expression
if \(U=0\bmod p\) or \(t=4\bmod p\). Otherwise the inverse
formulas for \(t,y,N\) and division by 58 have unit denominators.
Reject only if \((N-t^2)/58\) is a nonzero nonsquare modulo \(p\).
An actual rational square integral at this prime cannot fail.

Of the 196,600 initial expressions, 140,430 remain after 31,
15,003 through 53, 1,290 through 83, 97 through 113, 24 through
151 and 18 through 293. The latter all have \(|a|\le2\).
Exactly two represent infinity. For the others the exact
rational possibilities, including the special checks at \(U=0\)
and \(t=4\), are
\[
 (t,N)\in\{(0,0),(1,1),(4,1),(19/4,-4),(19/4,19/4),(9,81)\}.
\]
Every pair has \(N\le t^2\), contradicting (2). This completes
the exclusion. The coefficient bound enters in the number of
descents and the finite index sweep.

The final nice-19 one-thread M4 replay took 0.03555 internal CPU
seconds, 0.08 elapsed seconds and 16,629,760 peak resident bytes.
An independent direct-list modular calculation also found the
20 small points and the same 18 surviving expressions.
Exploration and independent checks were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_fareywindowelliptic.py
~~~
