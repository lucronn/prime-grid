# How soon can a signed-strip number reappear?

Use the [signed prime family](grid_translate_family.md)
\[
 r=166096393,\quad T=2^r,\quad B=2^{27},\quad
 e=2r+55,\quad D=e-2=332192839,\quad
 t=1+Tj,\quad n=2^e-t^2 .
\]
Here j is odd, \(|j|\le189812531\) and \(3\nmid t\).
Suppose \(u\) is odd and \(2^f-u^2=nv^2\) for integers \(f>e,v\).
Then \(f=kD+2\) for an integer \(k\ge2\). The following bounds
hold for every original label, including the composite ones.

| k | Absolute multiplier |
|---|---|
| 2 | \(\lvert t\rvert\) exactly |
| 3 | \(\lvert t^2-2^D\rvert\) exactly |
| 4 through 5,000,000 | \(>2^{r(k-1)-1}\) |
| Above 5,000,000 | \(>2^{0.4988 f}\) |

In particular **\(\lvert v\rvert>2^{f/3-27}\)** for every \(k\ge3\).
The smallest multiplier for an odd later exponent is
\[
   118490767\,T^2-189812530\,T-1 .
\]
It occurs for \(k=3,\ j=94906265\) in the original label range.
An exact repeat with \(\lvert v\rvert=1\) is impossible. The proof
uses a local polynomial approximation and elementary counting for
the large multipliers. The bounds describe the separation of the
representations. Computing a prime indicator for the original label
remains a separate task. [Numerical checks](grid_sphere_padegap.py)

## The period applies to composite squarefree parts

Write \(n=d s^2\) with \(d>0\) squarefree and \(s>0\). Then
\(d=7\bmod8\) and \(s\) is odd. Work in the ring of half-integers
\((x+y\sqrt{-d})/2\) with x and y of the same parity. An element
of even norm is indivisible by 2 here exactly when both coordinates
are odd. Indeed if both are even, even norm forces \(x/2,y/2\) to
have the same parity. The only elements of norm one are \(\pm1\).
The element \(\alpha=(t+s\sqrt{-d})/2\) has norm \(2^D\) and is
indivisible by 2.

Consider two odd-coordinate elements with norms \(2^a,2^b\),
\(a\ge b>0\), and write their coordinates as \((x,y),(z,w)\).
Conjugate the second if necessary so that \(4\mid xw-yz\). Then
\(\nu_2(xw+yz)=1\). The two norm equations give
\[
 2^{b+2}\mid x^2w^2-y^2z^2,\qquad
 2^{b+1}\mid xw-yz,\quad 2^{b+1}\mid xz+dyw .
\]
The last claim follows by multiplying by w and using
\(w(xz+dyw)=z(xw-yz)+y(z^2+dw^2)\).
Thus the quotient has integral numerator coordinates over 2, and
these have equal parity since its norm is integral. If \(a>b\),
the quotient is still indivisible by 2 since the original numerator
element is. If \(a=b\), the two elements agree up to sign and
conjugation.

The smallest positive exponent l with an odd-coordinate element
therefore divides every such exponent by repeated subtraction.
Every positive power of an element of norm \(2^l\) with odd trace
still has odd trace by the recurrence below. This proves uniqueness
up to sign and conjugation at every multiple of l by elementary
arithmetic. In ideal language, l is the class order of either prime
over 2. Indeed 2 splits since \(d=7\bmod8\), and an element of
norm \(2^l\) is indivisible by 2 exactly when its ideal is a pure
power of one of these two primes.

The [trace proof](grid_sphere_order.md#order-of-a-prime-above-two)
works without primality of d. If \(l<D\) then \(l\le D/11<r\)
by \(D=11\cdot2389\cdot12641\). Take an odd-coordinate element
\((x+y\sqrt{-d})/2\) of norm \(2^l\). Its \(a=D/l\) power is
\(\alpha\) after choosing the conjugate and absorbing a sign,
since a is odd. The trace sequence
\[
 V_0=2,\quad V_1=x,\quad V_i=xV_{i-1}-2^l V_{i-2}
\]
gives \(1\equiv t=V_a\equiv x^a\bmod2^l\), so \(x=1\bmod2^l\).
If \(l\ge3\) then \(|x|<2^{1+l/2}<2^l-1\) forces \(x=1\).
Induction from \(V_2,V_3\) gives \(V_a=1-a2^l\bmod 2^{2l}\).
This contradicts \(\nu_2(t-1)=r\). If \(l=1\) then \(d=7,\ x=\pm1\).
At \(x=1\), the odd terms from index 3 are 3 modulo eight and
the even terms from index 4 are 1 modulo eight. Changing the sign
negates the odd terms. Both violate \(t=1\bmod8\), proving \(l=D\).

For any other \(2^f-u^2=d w^2\) with u odd and \(f\ge3\), the element
\((u+w\sqrt{-d})/2\) has odd coordinates and norm \(2^{f-2}\).
Thus \(f-2=kD\) and this element is \(\pm\alpha^k\) or its conjugate.
In particular \(s\mid w\) automatically. Define
\[
 U_0=0,\quad U_1=1,\quad U_i=tU_{i-1}-2^D U_{i-2}.
\]
Then \(\lvert w/s\rvert=\lvert U_k\rvert\). At \(k=1\) the only
possible \(u\) are \(\pm t\), and a given sign class has a unique
original j since \(t=1\bmod T\). These statements apply also to
collisions identified only by the squarefree part d.

## Multipliers through five million periods

The values \(U_2=t,\ U_3=t^2-2^D\) give the first two cases.
The closest odd absolute j to the minimum of
\(\lvert j^2-2^{53}\rvert\) is 94,906,265. Its square is below
\(2^{53}\) by 118,490,767. The next higher odd square is farther
away. The correction \(2jT+1\) is too small to change that ordering,
and the positive sign minimizes the absolute value there. That sign
is eligible. Since \((118490767-1)^3>2^{80}\), the minimum exceeds
\(2^{(3D+2)/3-27}\).

Regard \(U_k\) as a polynomial in T with
\(t=1+jT,\ 2^D=2^{53}T^2\). Its leading coefficient at degree
\(k-1\) is odd by the recurrence and odd j. Its coefficient
absolute sum is at most \(2^{28(k-1)}\) by induction using
\(1+|j|+2^{53-28}<2^{28}\). Through \(k=5000000\) this is
less than \(T/2\), so the lower powers together have magnitude
below \(T^{k-1}/2\). From \(k=4\) the result exceeds \(2^{f/3}\).

## A two-adic approximation for larger exponents

For \(k>5000000\), put \(S=\lceil f/r\rceil\), so \(S\ge10^7\).
The rest of the argument uses only this lower bound and the equation
for u and v. Set
\[
 G(X)=1+2jX+(j^2-2^{55})X^2,\qquad F(X)=\sqrt{G(X)},\quad F(0)=1.
\]
The power series F has integer coefficients. Indeed it is
\[
 (1+jX)\sqrt{1-4\cdot2^{53}X^2/(1+jX)^2},
\]
and the coefficients of \(\sqrt{1-4Y}\) after the constant term
are minus twice the Catalan numbers. Also
\(\lvert [X^i]F\rvert\le2^{29i}\). The binomial expansion is
majorized by the geometric series with ratio
\(2|j|X+|j^2-2^{55}|X^2\), whose coefficient recurrence gives the
bound since \(2|j|/2^{29}+2^{55}/2^{58}<1\).

We have \(G(T)=-n\), hence \(u^2-v^2 F(T)^2=2^f\).
Both u and v are odd. After choosing the sign of u, this gives
\[
                         v F(T)=u\bmod 2^{f-1}
\]
in the 2-adic integers, since one of the two signed differences
has exact valuation one.

### An asymmetric polynomial pair

Choose the integers
\[
\begin{aligned}
 h&=\lfloor148S/10^6\rfloor,& n_0&=\lfloor499550S/10^6\rfloor,\\
 L&=S+h,& m&=S+2h-3-n_0,& H&=49500 S .
\end{aligned}
\]
There are nonzero integer polynomials P and Q of degrees at most
\(m,n_0\), respectively, such that
\[
 QF-P=0\bmod X^L,\qquad |[X^i]Q|<2^{H+29i}.
\]
To see this, start with all Q whose coefficients are integers from
0 through \(2^{H+29i}-1\). Compare the coefficients of QF in
degrees \(m+1\) through \(L-1\), a total of \(b=n_0-h+2\).
At degree i the number of possible integer values is at most
\(2(n_0+1)2^{H+29i}\). For \(S\ge10^7\),
\(\log_2(2(n_0+1))<S/1000\), for example by grouping S in
successive dyadic intervals starting at \(10^7\).

There are more inputs than lists of compared coefficients. In log
base two the required strict inequality is
\[
 (h-1)H>
 \tfrac{29}{2}\big(b(m+L)-n_0(n_0+1)\big)+ bS/1000 .
\]
After division by \(S^2\) the left side is at least 7.3161 and
the right side at most 7.2722355, using
\(b<S/2,\ m+L<1.501S,\ n_0>0.499S\).
Take the difference of two inputs and truncate the resulting QF at
m to define P. Since \(m\ge n_0\) and \(F(0)=1\), P is nonzero.

### A nonzero comparison at T

Define integer polynomials for \(0\le i\le h\) by
\[
\begin{aligned}
 A_i(X)&=(4G(X))^i [Y^i]P(X+Y),\\
 C_i(X)&=(4G(X))^i [Y^i]Q(X+Y)
                      \sqrt{G(X+Y)/G(X)} .
\end{aligned}
\]
In the second line the coefficient is taken from the entire product
following the operator. Use the square root with constant term 1 in
Y. The binomial expansion through degree i has denominators dividing
\(4^i G(X)^i\). The degrees in X are at most \(m+i,n_0+i\).
The difference \(C_i F-A_i\) is divisible by \(X^{L-i}\), so
\[
            2^{f-1}\mid A_i(T)v-C_i(T)u
\]
since \(r(L-i)\ge rS\).

At least one comparison is nonzero. Consider
\[
        W=2G(P'Q-PQ')-G'PQ .
\]
This polynomial is nonzero because \(P^2/(GQ^2)\) has nonzero
derivative in characteristic zero. A constant ratio is impossible
as G has two simple roots. Its degree is at most \(m+n_0+1\)
and it vanishes to order at least \(L-1\) at zero by substituting
\(P=QF+O(X^L)\). If all comparisons vanished, the series
\[
 P(T+Y)-(u/v)Q(T+Y)\sqrt{G(T+Y)/G(T)}
\]
would vanish to order at least \(h+1\). Substitution gives a zero
of W at T of order at least h, even if P and Q both vanish there.
This is impossible since \(L-1+h=m+n_0+2\).

### Size of the comparison

Write \(\|\cdot\|_1\) for the sum of absolute coefficients.
The coefficient bounds give
\(\|Q\|_1<2^{H+30S},\ \|P\|_1<2^{H+61S}\).
Translation to \(X+Y\) costs at most \(2^{\deg}\) in this norm.
Since \(\|G\|_1<2^{56}\), the first polynomial has norm at most
\(2^{H+61S+m+58i}\). In the second, use
\(\|G(X+Y)-G(X)\|_1<2^{58}\) and bound each of the \(i+1\)
binomial terms separately. This gives
\(\|C_i\|_1\le 2^{H+31S+61i}\).
Thus both norms are below \(2^{H+63S}\).

Suppose \(\lvert v\rvert\le2^{0.4988 f}\). Since
\(\lvert u\rvert<2^{f/2}\), every absolute comparison is bounded by
\[
 2^{49600S}
 \max\big(2^{r(m+h)+0.4988 f},\,2^{r(n_0+h)+f/2}\big).
\]
Using \(m+h<0.500894S,\ n_0+h\le0.499698 S,\ f\le rS\),
the log base two of this bound is below \(0.999997 rS<f-1\).
This contradicts the nonzero multiple of \(2^{f-1}\).
The polynomial pair is used only for existence. The computation
checks uniform inequalities without constructing the huge pair.

## Independent checks

At ten smaller labels, seven with composite squarefree parts, the
replay enumerated the primitive odd-coordinate norm equations at all
divisors of the period. It then tested 445,566 odd multipliers across
all exponents from 3 through the third period plus two. The 30
solutions agreed exactly with the predicted Lucas powers.

For 80 more cases, exact integer linear algebra supplied reduced
polynomial pairs. A common factor \(X-T\) forced the comparison at
order zero to vanish. All 480 derivative congruences held and the
first derivative gave a nonzero comparison in each case. The proof
allows up to h derivatives. The reduced examples check the identities,
while the rational constant checks use the actual target parameters.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_padegap.py
~~~
