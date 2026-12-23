# A binary inverse sum for the norm parity

For \(n=1+58S^2,\ S=2^u s,\ s=3073+6i,\ 0\le i<2^{26}\),
the [depth-zero parity](proth_cm58strict.md) is one bit of a
Kloosterman polynomial. Restricting the sum to units gives an
exact primality bit at the prize exponent. Both formulas require
the parity of carries in modular inversion.

A second test uses two evaluations in a binary field. The chance
that **any** composite survives in the current pool is below
\(4.934\cdot10^{-8}\), provided exact evaluations are available.
Even a single dense field element for a primitive cosine takes
at least **218,952,514,551,990 bytes** at this exponent. The
canonical carry sum avoids the field but direct summation still
visits \(n-1\) positions. [Replay](proth_cm58salie.py)

## Two canonical polynomials

Write \([v]_n\) for the least nonnegative residue and
\(A=\#\{x,y>0:x^2+2y^2=n\}\). For \(1\le x<n\) put
\[
   d(x)=\gcd(x,n),\qquad
   I(x)=d(x)\big[(x/d(x))^{-1}\big]_{n/d(x)} .
\]
The inverse is taken in the units of modulus \(n/d(x)\).
This involution preserves each gcd layer. In \(\mathbf F_2[T]\)
form
\[
   K(T)=\sum_{d(x)=1}T^{[x+I(x)]_n},\qquad
   W(T)=\sum_{d(x)\ {\rm square}}T^{[x+I(x)]_n}.
\]
Ordinary differentiation of these canonical representatives gives
\[
   K'(1)=2^{\omega(n)-1}\bmod2,\qquad
   W'(1)=\sum_{c^2\mid n}2^{\omega(n/c^2)-1}\bmod2=A\bmod2 .
\]
Here \(\omega\) counts distinct prime factors. The input is odd,
is \(1\bmod8\) and is nonsquare since \(n=2\bmod3\).

Indeed, distinct inverses cancel in pairs. The fixed points in
layer \(d\) are \(x=dr\) with \(r^2=1\bmod n/d\). There are
\(2^{\omega(n/d)}\), occurring in opposite pairs. The exponents
in one pair are \(j,n-j\), with \(j\ne0\), so its derivative
is one at \(T=1\). The square-layer total counts the unordered
factor pairs of \(n\): removing their common gcd \(c\) leaves a
coprime factor pair of \(n/c^2\).

To see the parity equality with \(A\), factor in the Euclidean
ring \(\mathbf Z[\sqrt{-2}]\). If an inert prime has odd exponent
then \(A=0\). Otherwise \(2A\) is the product of \(e+1\) over
the split prime powers \(p^e\parallel n\). If there are two or
more odd exponents, both \(A\) and \(\tau(n)/2\) are even. If
there is just one odd exponent, its prime is \(1\bmod8\) and
splits. The omitted inert factors \(e+1\) are odd.

For \(u=166096403\), a proper power \(p^k=n\) of a prime would
have odd \(k\ge3\). Then \(1+p+\cdots+p^{k-1}\) is odd, divides
\(29s^2<2^{63}\), and exceeds \(n^{2/3}\), impossible. Thus
the unit derivative equals the primality indicator.

For either index set the canonical derivative can be written
directly as
\[
            \sum_x\left\lfloor\frac{x+I(x)}n\right\rfloor\bmod2 ,
\]
since \(\sum_x(x+I(x))\) is even. The carry is essential:
differentiating the unreduced sum gives zero. Substitution of
\(1+\epsilon\) with \(\epsilon^2=0\) into the relation \(T^n=1\)
would erroneously discard it, since \((1+\epsilon)^n=1+\epsilon\).
In general an \(n\)-th root in characteristic two has only
the constant lift modulo \(\epsilon^2\), by the nonzero derivative
of \(T^n-1\) there.

## What a primitive frequency distinguishes

This is a characteristic-two alternative to the
[complex Salié test](../folded-salie/proof.md).
At a primitive \(n\)-th root \(\zeta\) in characteristic two
inverse pairing directly gives
\[
 K(\zeta^t)=\sum_{r^2=1\bmod n}\zeta^{2tr}.
\]
A Jacobi twist on the units also reduces to one. For a fresh
uniform \(1\le t<n\), reject on a nonunit gcd or on failure of
\[
             K(\zeta^t)=\zeta^{2t}+\zeta^{-2t}.
\]
Every prime power has exactly those two roots. A product of two
distinct prime powers always fails at unit \(t\), since the sole
extra pair has distinct phases.

More generally take any proper maximal prime-power divisor \(d\)
of \(n\), and \(m=n/d\). By CRT decompose
\(\zeta^{2t}=xy\) with \(x^d=y^m=1\). Conditional on \(t\bmod m\),
the root sum is \((x+x^{-1})P\), where \(P\) is the root sum on
the remaining components, depending on \(y\). A pass implies
\[
                        x^2(P-y)=y^{-1}-P .
\]
For units \(y\ne y^{-1}\), so at most one \(x\) works. There
are at most \(m-1\) possible nonzero classes modulo \(m\).
Thus the pass probability is at most \((m-1)/(n-1)<1/d\).
In particular a pass requires
\(\operatorname{ord}_d(2)\mid\operatorname{ord}_m(2)\), since
the \(2^{\operatorname{ord}_m(2)}\) power fixes \(y,P\) and
must fix the unique \(x\).

All prime factors on the [remaining list](proth_cm58support.md)
exceed \(2^{24}\). Two independent challenges per input and a
union bound over 13,886,957 inputs give the stated bound.
Challenges on different labels may be correlated provided each
pair has the prescribed law. Dyadic multiples of one frequency
are redundant since \(K(\zeta^{2t})=K(\zeta^t)^2\).

## Access cost even before summation

Let \(M=332192807,\ a=29s^2<2^{63}\), so \(n=1+a2^M\).
The degree of a primitive cosine \(\zeta+\zeta^{-1}\) over
\(\mathbf F_2\) is the least positive \(d\) with \(2^d=\pm1\bmod n\).
Indeed Frobenius must fix or exchange the two roots of
\(X^2-(\zeta+\zeta^{-1})X+1\). For \(d=qM+r,\ 0\le r<M\)
the relation would give
\[
              2^r=\pm a^q\bmod n .
\]
If \(63q\le M\), both terms are positive below \(2^M\).
Their sum is below \(n\), and equality would force \(r=q=0\)
by oddness. Consequently
\[
             d\ge M(1+\lfloor M/63\rfloor)
                =1\,751\,620\,116\,415\,914 .
\]
On a prime the required answer itself has at least this degree
for any unit frequency. In characteristic three, on a prime
\((3/n)=-1\) forces \(2^M\mid\operatorname{ord}_n(3)\), so even
the corresponding cosine has degree at least \(2^{M-1}\).
The byte bound concerns dense field arithmetic. A circuit returning
only an equality bit could have different costs.

## Recovering the derivative from a transform

For general symmetric binary polynomials \(P\) of degree below
\(n\) with constant coefficient zero, use the basis
\(T^j+T^{n-j}\) for \(1\le j\le(n-1)/2\). Both \(K,W\)
lie in this space. The evaluation matrix on the same range of
frequencies is
\[
                   C_{tj}=\zeta^{tj}+\zeta^{-tj}.
\]
Its row sums are one and \(C^2=I\). To check the second identity,
expand the four phases for entry \(i,j\). A pair with opposite
exponents and frequency \(i+j\) sums to one over the half range.
The \(i-j\) pair does too unless \(i=j\), when it sums to zero.
It follows that
\[
                    P'(1)=\sum_{t=1}^{(n-1)/2}P(\zeta^t).
\]
Extending coefficients to the full field, the linear rule is unique
and uses every frequency.

For binary inputs it suffices to obtain one full value from each
doubling orbit up to sign and take its trace. Even adaptive exact
black-box recovery on the entire symmetric space needs every such
orbit. If an orbit of length \(b\) is omitted on the zero transcript,
put there the successive squares of an element of \(\mathbf F_{2^b}\)
of trace one and put zeros elsewhere. These data satisfy
\(v_{2t}=v_t^2\) up to sign, so \(Cv\) is fixed by squaring
and gives binary coefficients. The derivative is one on the
same transcript. This argument permits specialized shortcuts
using more of the actual inverse sum's structure.

## Checks

The direct carry, canonical derivative and norm counts agreed
on all 480 nonsquares \(1<n<4096,\ n=1\bmod8\). The unit and
square-layer derivatives differed on 34. At \(n=425=5^2\cdot17\)
the bits are zero and one. At \(n=4913=17^3\) they are one
and zero. The family inputs \(233,929,3713,14849,45473\) gave
respective counts \(1,1,0,0,0\).

Using \(X^{12}+X^6+X^4+X+1\), the replay checked the full
period 4,095 of \(X\). It tested both derivative transforms at
all 23 divisors \(n>1\) of 4,095 and checked 8,063 entries of
\(C^2\) against the identity. Of 4,094 unit frequencies, 4,064
failed the prime comparison. All 30 passes were prime powers.
The nice-19 one-thread M4 replay used 1.642778 internal CPU
seconds, 2.55 elapsed and 26,705,920 peak resident bytes.
Pilots took additional time. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58salie.py
~~~
