# Two half-periods for the first surviving label

For \(t=9\), put \(J=2^r\) with \(r\ge3\), \(L=58J^2\),
\(B=\lfloor\sqrt L\rfloor\) and \(n=4L+1\). Every primitive
positive pair \(x^2+y^2=n\) with odd \(x\) occurs exactly once on
two explicit paths. They take **half as many Gauss steps** as
traversing both viable two-step cycles in the
[full calculation](proth_diffusion_cycles.py).

For each \(h=1,29\) start at the left state and stop on the right:
\[
 \boxed{(h,\ B-[B]_h)\ \longrightarrow\
        (4h,\ B-[B-2h]_{4h})}
\]
where brackets denote least nonnegative residues. At the prize
exponent \(r=166096402\), the [full-size calculation](proth_diffusion_cycles.py)
gives \(B=39\bmod116\). The paths are therefore
\[
        (1,B)\longrightarrow(4,B-1),\qquad
        (29,B-10)\longrightarrow(116,B-97).
\]
Both half-periods still grow exponentially with the exponent.
[Small replay](proth_diffusion_half.py)

## Two reflections

A state \((a,b)\) denotes \(F=aX^2-2bXY-cY^2\), with
\(ac+b^2=L,\ \gcd(a,2b,c)=1\). Reduction means
\(0<b<\sqrt L\) and \(\sqrt L-b<a<\sqrt L+b\). Put
\[
 T(a,b)=(a,ka-b),\quad k=\lfloor(B+b)/a\rfloor,\qquad
 \sigma(a,b)=(c,b),\qquad G=\sigma T.
\]
The map \(T\) takes the unique reduced middle entry congruent to
\(-b\bmod a\). Indeed \(ka-b\) is in \((\sqrt L-a,\sqrt L)\)
and is at least \(a-b>a-\sqrt L\). The factorization
\(ac=(\sqrt L-b)(\sqrt L+b)\) proves that \(\sigma\) preserves
reduction too. Both are involutions. The substitution
\((X,Y)\mapsto(X-kY,-Y)\) implements \(T\), and \(\sigma\)
corresponds to \(-F(-Y,X)\). Thus primitivity is preserved and
\(TGT=G^{-1}\).

The one-step map \(G\) has even periods. Every form has an odd
diagonal entry. With \(a\) odd, the identity
\[
                  aF(X,Y)=(aX-bY)^2-LY^2
\]
shows that all odd represented values equal \(a\bmod4\).
Interchange coordinates to get the corresponding result when
\(-c\) is odd. This class flips at each \(G\) because it preserves
the represented values up to overall sign. Each period therefore
splits into two cycles of \(G^2\).

For clarity, the class lift gives at most four such two-step
cycles. At determinant \(-58\) the two reduced cycles start at
\((6,2),(3,5)\) with lengths seven and five, as verified by
enumerating the reduced states. The continued-fraction correspondence
uses the root \((b+\sqrt L)/a\). The positive complete quotient
advances by \(G\), and proper equivalence identifies even shifts
of the periodic tails. The parity follows because integer translation
preserves tail parity while inversion and negation reverse it.

To see the upper bound after lifting, put an odd coefficient first
by a proper basis change and shear until \(J\mid b\). Then \(J^2\mid c\).
Dividing the second basis vector by \(J\) yields an integral primitive
form of determinant \(-58\). Conversely put this base form in
coordinates \((a,b,c)\) with odd \(a\) and even \(b,c\).
An index-\(J\) restriction that stays primitive must have a vector
with odd first coordinate, so it has a basis \((1,u),(0,J)\)
with \(u\bmod J\). The base automorphism
\[
 xI+y\begin{pmatrix}b&c\\a&-b\end{pmatrix},\qquad
 x+y\sqrt{58}=19603+2574\sqrt{58}
\]
changes the slope by \(y(a-2bu-cu^2)/(x+yb+ycu)\) modulo \(J\).
The fraction multiplying \(y\) is odd. For the \(j\)-th power
of the unit the new coefficient \(y_j\) satisfies
\(\nu_2(y_j)=1+\nu_2(j)\), by the binomial expansion for odd
powers and \(y_{2j}=2x_j y_j\) with odd \(x_j\).
Consequently each base has at most two lifted classes, one per
slope parity. This bounds the number of \(G\)-periods by two.

## Exactly four reflection endpoints

A state is fixed by \(T\) exactly when \(a\mid2b\). Then
\(\gcd(a,c)=1\) and \(a\mid4L\). Write the odd part of \(a\)
as \(h=1\) or \(29\). For odd \(a\), \(b=0\bmod h\).
For even \(a\), \(b\) is even and \(c\) odd, so
\(s=\nu_2(a)\ge2\). If \(s\ge3\), then
\(\nu_2(b^2)\ge2s-2>s\), forcing \(s=\nu_2(L)\).
That would require \(a\ge2J^2>2\sqrt L\) for \(J\ge8\).
Hence \(a=4h\), and \(2b/a\) must be odd since \(8\mid L\).
This gives \(b=2h\bmod4h\).

For each of these four congruences only the largest representative
below \(\sqrt L\) can be reduced. They are exactly the displayed
endpoints. For \(J\ge16\) all four leads are below \(\sqrt L\),
so the chosen middles give reduction immediately. For \(J=8\)
the states are \((1,60),(4,58),(29,58),(116,58)\).
In each case the congruence gives \(a\mid L-b^2\). For \(a=4h\),
\(c\) is odd. For \(29\mid a\), \(29\mid b\) and \(29\nmid c\)
since \(29\) divides \(L\) only once. Hence all are primitive.

On a \(G\)-period containing a fixed state \(z_0\), the relation
\(TGT=G^{-1}\) gives \(Tz_i=z_{-i}\) for \(z_i=G^i z_0\).
There are exactly two fixed states on such an even period, at
opposite ends of a half-period. The four fixed states and the
two-period upper bound account for every period.

To match the ends, the form modulo 29 has rank one, so all its
nonzero values have a common Legendre sign. This sign is constant
on a period since \(-1\) is a square modulo 29. The leads 1 and
4 give positive sign. At 29 and 116 the values of \(c\) modulo 29
are \(2J^2\) and \(J^2/2\), giving negative sign since
\((2/29)=-1\). Thus each path ends at the stated match.

## Reading both orientations on one edge

An edge from \((a,b)\) to \((a',b')\) has \(aa'+b'^2=L\).
Keep it exactly when
\[
                |a-a'|=1,\qquad \gcd(a+a',b')=1 .
\]
It gives \((x,y)=(a+a',2b')\), since
\((a+a')^2+4b'^2=4L+(a-a')^2\).
Conversely a primitive circle point has
\(a'=(x-1)/2>0,\ b'=y/2>0\) and \(a=a'+1\).
The state \((a',b')\) is reduced because
\(a'<\sqrt L<a'+b'\); \(x=1\) would make \(L\) a square.

The reflected edge has endpoints \(z_{-i-1},z_{-i}\) in place
of \(z_i,z_{i+1}\). It exchanges the leads and has the same new
middle entry, since \(Tz_i=\sigma z_{i+1}\). Every edge in the
first half has one partner in the second half. A circle point
specifies a unique incoming edge with the larger lead first, so
the absolute-difference test on the first half reads it once.

The replay also avoids a full square and an exact division after
the digit calculation. With the previous lead \(c\) retained, use
\[
              b'=ka-b,\qquad a'=c+k(b-b'),\qquad c'=a.
\]

## Checks

All \(T\)-fixed states were enumerated independently at \(J=8,16,32,64\).
At all 13 powers of two from 8 through 32,768 the half-periods,
full viable cycles and direct circle enumeration found exactly
the same primitive points with no duplicates in the half-periods.

| \(J\) | Steps from 1 | Steps from 29 | Primitive points |
|---:|---:|---:|---:|
| 8 | 20 | 20 | 0 |
| 16 | 36 | 34 | 1 |
| 32 | 70 | 72 | 2 |
| 128 | 288 | 288 | 2 |
| 32,768 | 72,920 | 73,016 | 0 |

The \(J=32\) points were \((487,20),(295,388)\). In one low-priority
CPU run the half traversal took 291,982 Gauss steps and 0.036455
seconds. The full viable traversal took 583,964 steps and 0.106413
seconds. Direct circle enumeration took 0.029286 seconds. The timing
includes the change of update formula as well as the exact halving
of the step count.

## Length at the prize exponent

Let the full period have \(2\ell\) steps. The product of the matrices
\(\left(\begin{smallmatrix}k&1\\1&0\end{smallmatrix}\right)\) of
its successive digits fixes \(\alpha=(b+\sqrt L)/a\) projectively.
Its expanding eigenvalue is the product of the complete quotients,
each less than \(2\sqrt L<2^{r+4}\). For matrix entries
\(\left(\begin{smallmatrix}u&v\\w&z\end{smallmatrix}\right)\),
the fixed quadratic \(wX^2+(z-u)X-v\) is an integral multiple
\(y(aX^2-2bX-c)\) by primitivity. Thus the eigenvalue
\(w\alpha+z=x+y\sqrt L\) has \(x=(u+z)/2\) integral and norm one.
It is a positive power of the fundamental unit
\(19603+2574\sqrt{58}>2^{15}\). Its \(\sqrt{58}\) coefficient
is divisible by \(J\), so the valuation calculation above forces
the power to be at least \(2^{r-1}\). Consequently
\[
                    \ell>\frac{15\cdot2^{r-2}}{r+4}.
\]
Each of the two shortened paths still takes over
\(2^{166096376}\) steps at the prize exponent.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_half.py
~~~
