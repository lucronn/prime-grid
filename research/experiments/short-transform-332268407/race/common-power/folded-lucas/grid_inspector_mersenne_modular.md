# Removing the theta denominator at every Mersenne level

The third [divisor channel](grid_inspector_mersenne_bins.md) is
exactly
\[
 [q^{2^p-1}]\,(\Delta^{15}+\Delta^{23}),\qquad
 \Delta=\sum_{\substack{u>0\\u\ {\rm odd}}}q^{u^2}
 \quad\text{over }\mathbf F_2 .
\]
For every \(j\ge2\), a polynomial in this same series gives the
whole channel on the progression \(-1\bmod 2^{j+2}\). Its degree
is exactly \((4^j+5)/3\). A different expression uses only \(j+1\)
unary theta factors with congruence conditions.

These identities avoid formal division. Both still require a
coefficient at an index with p bits. The [combined count](grid_inspector_mersenne_total.md)
uses a different series to sum the levels directly.
[Polynomial construction and checks](grid_inspector_mersenne_modular.py)

## Halving two squares

Put \(T=2^j\). For odd r let
\[
 \Theta_{j,r}=\sum_{\substack{u>0\\u=\pm r\bmod 2T}} q^{u^2},
 \qquad R_{j,r}=\Delta^{T^2}/\Theta_{j,r}.
\]
At \(j=1\) every class is \(\Delta\), so \(R_{1,r}=\Delta^3\).
For \(j\ge2\), completing the square gives
\(q H_j(q^{4T})=\Theta_{j,1}\) where
\(H_j(q)=\sum_{k\in\mathbf Z}q^{Tk^2-k}\).
By Frobenius the original quotient satisfies
\[
 \left(\frac{\Delta^{T/4}}{H_j}\right)(q^{4T})=q R_{j,1}(q).
\]
In particular its coefficient at \(2^{p-j-2}\) equals that of
\(R_{j,1}\) at \(2^p-1\).

The two children of one class satisfy
\[
 \Theta_{j,r}+\Theta_{j,r+T}=\Theta_{j-1,r},\qquad
 \Theta_{j,r}\Theta_{j,r+T}
     =\Theta_{j-1,r+T/2}^2\Delta^{T^2/2}.
\]
For the product take signed x and y equal to r and \(r+T\bmod 2T\),
respectively. Each absolute value in its class has exactly one
such sign. Then \(u=(x+y)/2\) is \(r+T/2\bmod T\) and
\(x-y=Tw\) with w odd. Conversely the absolute values of u and w
determine the signs. Choose u in the stated residue and then the
sign of w giving \(x=u+Tw/2=r\bmod 2T\).
Now \(x^2+y^2=2u^2+(T^2/2)w^2\), proving the identity.

Consequently
\[
 R_{j,r}=\Theta_{j,r+T}R_{j-1,r+T/2}^2,\qquad
 R_{j,1}=\Theta_{j,T-1}\left(\prod_{k=2}^{j-1}
           \Theta_{k,1}^{\,2^{j-k}}\right)\Delta^{3\cdot2^{j-1}}.
\]
The last factor splits into two unary series by Frobenius.
For \(j=3\) the weights are \(1,2,4,8\) with the two restricted
variables respectively \(\pm7\bmod16\) and \(\pm1\bmod8\).

## Why the sum over all classes works

Define \(P_j\) by
\[
                 P_j(\Delta)=\sum_{1\le r<T,\ r\ {\rm odd}} R_{j,r}.
\]
The exponents in \(\Theta_{j,r}\) are all \(r^2\bmod 4T\), so the
ones in \(R_{j,r}\) are \(-r^2\bmod4T\) for \(j\ge2\).
Two such squares agree only for equal classes. Indeed one of
\(r-s,r+s\) has 2-adic valuation one, so their product can be
divisible by \(4T\) only if the other is divisible by \(2T\).
Thus every exponent \(-1\bmod4T\) comes exclusively from \(r=1\).
The sum retains all the requested bits.

To compute this sum, start with the monomial \(\Delta^{T^2}x^{-1}\)
where \(x=\Theta_{j,r}, y=\Theta_{j,r+T}\). At each step replace each
\(\Delta^d x^a y^b\) by the sum over the two choices of child.
Writing \(X=\Theta_{j-1,r},\ Y=\Theta_{j-1,r+T/2}\), this is
\[
             \Delta^d V^{\min(a,b)} L_{|a-b|}(X,V),
             \qquad V=Y^2\Delta^{T^2/2}.
\]
Here \(L_i=x^i+y^i\), hence \(L_0=0,\ L_1=X\) and
\(L_i=X L_{i-1}+V L_{i-2}\). Descend one level with X and Y as
the new pair, halving T. At level one set both equal to \(\Delta\).
The resulting Laurent polynomial has no negative powers. Each
summand started at q-order \(T^2-r^2\), and distinct powers of
\(\Delta\) have distinct orders. In fact the least order is \(2T-1\)
from \(r=T-1\).

For the other endpoint assign \(x,y\) weight
\(w_j=(4^j-1)/3\) and \(\Delta\) weight one.
In every step a is odd and b even, including the initial \((-1,0)\).
For odd \(l=|a-b|\), the monomials of \(L_l\) are of the form
\(X^{l-2i}V^i\), with \(i=(l-1)/2\) occurring once.
This follows by the recurrence, since every positive even power sum
is a square with zero constant term in X. The weights of X and V
at the next level are \(w_{j-1}\) and \(2w_j\), respectively.
The largest i is therefore the unique leading term. Its weight drops
by \(w_j-w_{j-1}=4^{j-1}\) from the input. The unique initial leader
remains unique at each step since every monomial obeys the same drop.
At level one this gives
\[
             \deg P_j=4^j-w_j-(w_j-w_1)=(4^j+5)/3 .
\]
In particular summing finitely many of these trace polynomials
preserves the degree of the deepest included level. This concerns
that construction alone.

| j | Least exponent | Degree | Terms |
|---:|---:|---:|---:|
| 2 | 7 | 7 | 1 |
| 3 | 15 | 23 | 2 |
| 4 | 31 | 87 | 5 |
| 5 | 63 | 343 | 14 |
| 6 | 127 | 1,367 | 49 |
| 7 | 255 | 5,463 | 182 |
| 8 | 511 | 21,847 | 717 |
| 9 | 1,023 | 87,383 | 2,822 |

For example \(P_4(X)=X^{31}+X^{39}+X^{55}+X^{79}+X^{87}\).

## The exact field degree before projection

The sum above is also a field trace. Work over
\(K_1=\mathbf F_2(\Delta)\), a rational function field since a
nonconstant series of positive order cannot be fixed by a positive
power of Frobenius. Put
\(K_{j,r}=K_1(\Theta_{k,r}:2\le k\le j)\). Then
\[
 Z_{j,r}=\frac{\Theta_{j,r}}{\Theta_{j-1,r}},\qquad
 Z_{j,r}^2+Z_{j,r}=b_{j,r}
 =\Delta^{T^2/2}
    \left(\frac{\Theta_{j-1,r+T/2}}{\Theta_{j-1,r}}\right)^2.
\]
The right side lies in the preceding field by the sum of the
two children. Every step has degree two. At \(j=2\) the right
side is \(\Delta^8\). In general, assuming the preceding steps
have degree two, the previous involution swaps the two theta
series in the ratio. Their sum and product give
\[
 {\rm Tr}_{K_{j-1,r}/K_{j-2,r}} b_{j,r}
    =b_{j,r}+b_{j,r+T/2}=b_{j-1,r+T/4}^2\qquad(j\ge3).
\]
The fields at level \(j-2\) for r and \(r+T/4\) coincide by
the child sum. Induction and commutation of trace with squaring
give full trace \(\Delta^{2^{j+1}}\) to \(K_1\).
This cannot be \(z^2+z\) in \(K_1\). Reducing successive squares
modulo this additive image would make \(\Delta\) itself such an
image, but its pole at infinity has odd order one. Taking traces
would give the same contradiction if \(b_{j,r}\) were an image
in the preceding field. This proves irreducibility.

Each embedding of the preceding field extends by choosing one of the
two children. Inductively the images of \(\Theta_{j,r}\) are all
the \(2^{j-1}\) distinct unary classes, since the other parent at
each step is determined by subtraction from their shared parent.
Thus both \(\Theta_{j,r}\) and \(R_{j,r}\) individually have exact
degree \(2^{j-1}\) over \(K_1\). A single progression avoids
representing that extension by taking the trace.

## Checks

The replay verifies the child identities and multiplies each
denominator back into its proposed product for 126 branches at
levels two through seven. It checks the trace against direct
polynomial evaluation over the entire prefix through 65,535.
On the 8,064 indices in the requested progressions, original
long division, the unary product, the trace and direct counting
of divisor pairs all agree, with 2,361 ones. Counts include the
same numerical index at separate levels.

~~~sh
rtk proxy nice -n 19 python3 -B -u grid_inspector_mersenne_modular.py
~~~
