# Large independent sections after multiplying the two theta series

Write \(f(n)\) for the coefficient modulo two of
\[
 F_H(q)=\left(\sum_{b\in\mathbb Z} q^{b(29b+1)/2}\right)
        \left(\sum_{t=0}^{H-1}\sum_{j>0,\ j\ {\rm odd}}q^{4^tj^2}\right)
\]
at degree \(n\). The [raw decoder](proth_diffusion_fareydepth.md)
needs \(H=60\) and \(n=4^{u-1}s^2\), where \(u=166\,096\,403\)
and \(s=3073+6i,\ 0\le i<2^{26}\). The following bounds hold
for **every fixed \(H\ge1\)**. All coefficient indices in their
proofs fit below \(2^{332\,192\,827}<4^{u-1}3073^2\).

* The first **41,524,089** series \(U_4^k F_H\), whose coefficients
  are \(f(4^k n)\), are linearly independent over the binary field.
* Even restricting \(n\) to \(1\bmod24\), the **20,762,045**
  even \(k\) in this range give independent rows. Such \(n\) are
  squares modulo every power of two and every power of three.
* For general binary sections of \(F_H\) the rank exceeds
  **\(2^{33\,219\,267}\)**. Even after 20 million initial
  \(U_4\) steps it exceeds **\(2^{17\,219\,267}\)**.
  All the witness heights after dividing out the initial \(4\)'s
  are again \(1\bmod24\).

Consequently a linear section recurrence representing the full
prefix, even one operating on the product as a single series,
would need at least the indicated dimension. These bounds leave
open a direct evaluation on the prize labels. The diagonal witnesses
for these three bounds have squarefree part 233, excluded in the
prize pool by the [Pell bound](proth_diffusion_fareypell.md).
A separate construction below gives rank at least **200,000**
on a series filtered to actual squares after 60 fourth sections.
[Checks and small square experiment](proth_diffusion_fareysection.py)

## Coefficients that stay odd at every depth

Write \(m=1+232n\). By completing the square, \(f(n)\) counts
positive points \(x^2+58y^2=m\) with \(1\le\nu_2(y)\le H\)
modulo two. Each \(x\) is uniquely \(|58b+1|\). Call an odd
prime \(p\) inert here if \(-58\) is a nonsquare modulo \(p\)
and \(p\nmid58\). If such a prime divides \(m\), it divides both
coordinates. Hence an odd valuation at any inert prime forces
\(f(n)=0\).

For odd \(a\) prime to 29 and 233, suppose
\[
 m=233a^2,\qquad a=Lc,\qquad
 L\text{ a product of inert primes},\qquad
 c=v^2+w^2,\quad \gcd(v,w)=1 .
\]
Then **every positive point has \(\nu_2(y)=1\)** and the point
count is odd. To prove this, use \(233=1+58\cdot2^2\), a prime.
Multiplying by \(1+2\sqrt{-58}\) gives the map
\[
 X^2+58Y^2=a^2,\quad X>0,\quad Y\in\mathbb Z
 \quad\longmapsto\quad
 (x,y)=(|X-116Y|,|2X+Y|).
\]
Both output coordinates are nonzero since \(m\) is odd and
nonsquare. In the reverse direction exactly one sign of \(y\)
makes \(y=2x\bmod233\), since \(4x^2=y^2\bmod233\) and 233
divides \(m\) precisely once. Then
\((x+116y,y-2x)/233\) gives the inverse, reversing both signs
if necessary to make the first coordinate positive. This proves
bijectivity. Pairing \(Y\) with \(-Y\) leaves just \((a,0)\)
unpaired.

Here \(X\) is odd and \(Y\) even. If \(Y\) were two modulo four,
divide out the odd common divisor of \(X,Y\) to get \(X',Y',a'\).
The common divisor contains \(L\) by repeated inert-prime descent.
Thus \(a'\mid c\) and \(a'=1\bmod4\), since every prime dividing
the primitive odd sum of squares is one modulo four. But
\[
       \frac{a'-X'}2\frac{a'+X'}2=58(Y'/2)^2 .
\]
The factors are coprime since any common prime divides \(a',X'\)
and then \(Y'\), using \(\gcd(a',58)=1\).
The odd factor is an odd square or 29 times one, hence one modulo
four. The even factor is two modulo four since \(Y'/2\) is odd.
Their sum contradicts \(a'=1\bmod4\). Thus \(4\mid Y\), proving
the claim about \(y\).

## Placing an odd coefficient in any dyadic residue

Let \(P\) be any power of two and \(0\le r<P\).
Choose \(L=16\bmod29\) as above and prime to 233.
There is an \(a=Lc\) of the required type with
\[
          n=(233a^2-1)/232=r\bmod P,\qquad c<2^{20}P^2 .
\]
First choose \(c_0=1\bmod4\) satisfying
\[
             c_0^2=(1+232r)/(233L^2)\bmod8P .
\]
The right side is one modulo eight. A root lifts one bit at a
time by adding half the previous modulus when required.
Take \(w=2\) if \(c_0=5\bmod8\), otherwise \(w=4\).
Again \(c_0-w^2=1\bmod8\). Choose an odd root
\(v^2=c_0-w^2\bmod8P\) and also \(v=8/w\bmod29\).
Then \(c=v^2+w^2=20\bmod29\), so \(a=1\bmod29\).
Among the first three nonnegative choices of \(v\) in this
progression at least one has \(233\nmid c\). It gives
\(v<3\cdot29\cdot8P\), which suffices for the size bound.
Also \(\gcd(v,w)=1\).

## A triangular test for the successive fourth sections

Put \(K=41\,524\,088\). Use a step \(d=1\) for all \(k\)
or \(d=2\) for even \(k\) and take \(0\le k\le K\).
The following chains start with \(B=d\). At each prime \(p\)
we have \(p\parallel4^B-1\), then replace \(B\) by \(pB\).

| Step | Inert primes in order | Final \(B\) | \(L\) |
|---:|---|---:|---:|
| 1 | 3, 7, 43, 337, 431, 863 | 113,189,389,383 | 339,568,168,149 |
| 2 | 5, 11, 23, 41, 89, 277 | 2,557,255,690 | 24,293,929,055 |

Each \(L\) is the corresponding prime product multiplied by 3
or 19 respectively. Both are 16 modulo 29. For a selected \(k\),
construct \(n=4^k z_k\) using \((P,r)=(4^k,0)\) for step one or
\((8\cdot4^k,4^k)\) for step two. In the latter case
\(z_k=1\bmod8\), and \(3\nmid Lc\) since \(3\nmid Lw\)
and \(c=v^2+w^2\). This gives \(z_k=1\bmod3\) as well.

The diagonal bit \(f(4^k z_k)\) is one. For any other row \(h\),
take the first prime of the corresponding chain with
\(B\mid(h-k)\) but \(pB\nmid(h-k)\). It exists since the final
\(B>K\). Raising \(4^B\) to the signed power \((h-k)/B\)
modulo \(p^2\) gives \(p\parallel4^{h-k}-1\), using the modular
inverse for a negative power. Since \(p\mid a\), this gives
\[
  1+232\cdot4^h z_k
       =1+4^{h-k}(233a^2-1)=1-4^{h-k}\bmod p^2 .
\]
Thus \(f(4^h z_k)=0\). The resulting matrices are identities.
The first \(L<2^{39}\), the second \(L<2^{35}\), and
\(n<2a^2\). In either case \(4^h z_k<2^{123+8K}\), within the
claimed input precision.

## Exponential rank at one common section width

Fix \(J\) initial fourth sections. A binary section of their
output with period \(Q=32\cdot4^h\) has coefficients
\(f(4^J(Qz+r))\). Take \(5^m<2^h\) and the \(5^m\) offsets
\[
              r=1+120\sum_{i=0}^{m-1} e_i25^i,\qquad
              0\le e_i\le4 .
\]
They are below \(Q\), and each difference of distinct offsets
has odd 5-adic valuation at most \(2m-1\), as seen at the first
different digit.

Choose \(L=5^\ell\), where \(m\le\ell\le m+13\) and
\(\ell=4\bmod14\), so \(L=16\bmod29\). At offset \(r\) use
the placement construction with period \(4^J Q\) and residue
\(4^J r\) to produce a diagonal coefficient at \(4^J(Qz_r+r)\).
Replacing \(r\) by any different offset \(r'\) changes the norm
from \(233a^2\) to
\[
                 233a^2+232\cdot4^J(r'-r).
\]
The first summand is divisible by \(5^{2m}\), the second has
strictly lower odd valuation. Since 5 is inert, the new bit is
zero. This gives another identity matrix, now of dimension
\(5^m\). Every \(Qz_r+r'\) is one modulo 24, since this holds
on the diagonal by reduction modulo eight and three, and all
offset differences are divisible by 24.

We have \(L<2^{h+31}\) and \(c<2^{30}4^{2(J+h)}\).
Thus each diagonal input index is below \(2^{123+8J+10h}\),
and moving to another offset keeps it below \(2^{124+8J+10h}\).
The two choices satisfy \(h-3<m\log_2 5<h\).

| Initial \(J\) | \(h\) | \(m\) | Strict lower bound on \(\log_2\) of rank |
|---:|---:|---:|---:|
| 0 | 33,219,270 | 14,306,760 | 33,219,267 |
| 20,000,000 | 17,219,270 | 7,415,935 | 17,219,267 |

## A separate construction with actual square heights

One can force a smaller rank bound even **after retaining only exact
squares of the required progression**. Define the binary sequence
\[
        g(n)=f(4^{60}n)\,[n=(1+6i)^2\ \text{for some }i\ge0],
        \qquad H=60 .
\]
Its sections \(g(2^{40}z+r)\) have rank at least **200,000**,
using only original indices below \(2^{332\,192\,827}\).
This is a bound at 60 fourth sections over an extended label range.
The desired \(u-1\) sections and the actual label interval have
a different support.

Use the [late-semiprime construction](proth_diffusion_fareydepth.py)
with \(h=59,c=23,u_0=61,i=55\). This independent seed check
takes only small integers.

~~~python
from flint import fmpz
C = 23 << 59
p = 1 + 58*C*C
s = 23*pow(4, -1, p) % p
s += p*((1-s)*pow(p, -1, 6) % 6 + 6*55)
S = s << 61
m = 1 + 58*S*S
q, rem = divmod(m, p)
assert rem == 0 and min(p, q) > 800000 and p != q
assert fmpz(p).is_prime() and fmpz(q).is_prime()
assert m.bit_length() == 411 and s % 6 == 1 and s > 2**140
~~~

Here \(s=3397764793610926717935958297622137658147155\).
Put \(w=\sqrt{-58}\). Two elements of norm \(m=pq\) are
\[
        \gamma_0=1+Sw,\qquad
        \gamma_1=(1+Sw)(1-Cw)^2/p .
\]
The latter is integral since \(S=C\bmod p\). Its second coordinate
\((S(1-58C^2)-2C)/p\) has valuation 60, while the first point's
second coordinate has valuation 61.

For **any** positive odd \(a\) coprime to \(pq\), all positive
points of norm \(pqa^2\) arise once from
\(\gamma_i(X+Yw)\), \(i=0,1,\ X>0,\ X^2+58Y^2=a^2\),
taking absolute coordinates. To see this, the slope \(y/x\)
of a norm point modulo each of \(p,q\) has two possible values,
since both primes occur exactly once. The two \(\gamma_i\) and
their conjugates give four different slope pairs. Otherwise the
determinant of two such vectors would be divisible by \(pq\)
and have absolute value at most \(pq/\sqrt{58}\), forcing equal
vectors up to sign, impossible by the valuations and nonzero
coordinates. Conjugate the point to match one \(\gamma_i\).
Multiplication by \(\overline{\gamma_i}\) then gives both coordinates
divisible by \(pq\), using the matching slopes and the norm equation.
After division, choose the simultaneous sign for \(X>0\).
This inverts the asserted map.

Within each orientation, \(Y\) and \(-Y\) agree on divisibility
of the output's second coordinate by \(2^{61}\), since the two
possibilities before absolute values sum to twice the second
coordinate of \(\gamma_i\) times \(X\). Thus their contributions
cancel modulo two. At \(Y=0,X=a\), only \(\gamma_1\) contributes.
This proves \(f((ma^2-1)/232)=1\) whenever the index is integral.

Finally put
\[
 (\sqrt m+\sqrt{m-1})^{2j+1}=a_j\sqrt m+b_j\sqrt{m-1}.
\]
Then \(ma_j^2=1+(m-1)b_j^2\), and both sequences satisfy
\(v_{j+2}=(4m-2)v_{j+1}-v_j\). They start with \(a_0=b_0=1\),
\(a_1=4m-3,\ b_1=4m-1\). Consequently
\(a_j=(-1)^j(2j+1)\bmod m\) and
\(b_j=2j+1\bmod2^{125}\), since \(2^{123}\mid m-1\).
Also \(b_j=1\bmod3\) at \(j=0,1\bmod4\) by \(m=2\bmod3\).
Choose those 200,000 indices in \(0\le j<400\,000\).
Then \(\gcd(a_j,pq)=1\), \(sb_j=1\bmod6\), and
\(g((sb_j)^2)=1\).

Their residues modulo \(2^{40}\) are distinct because
\((2j+1)^2<2^{40}\) and \(s\) is odd. Each corresponding block
of \(2^{40}\) consecutive indices contains only one square since
\(sb_j>2^{140}\). Taking these blocks and residues gives the
identity matrix. The original diagonal index
\(4^{60}(sb_j)^2\) is below \((4m)^{2j+1}<2^{413\cdot800000}\),
leaving room for the other offsets. The separate low-priority
FLINT seed search and prime check used 0.05 user CPU seconds,
0.21 seconds elapsed and 28,114,944 peak resident bytes.

## Checks and cost

The replay verifies the two chains, 1,984 off-diagonal entries
for shorter ranges and 32,550 offset pairs at small widths.
A direct scan of the theta coefficients on a separate \(5\times5\)
example at spacing 512 found diagonal counts \(1,1,1,3,1\), all
in the first layer, and zero off-diagonal counts. On actual square
heights \((1+6i)^2\), \(0\le i<24\), the rows \(k=1,\ldots,10\)
at \(H=1\) had rank ten. At \(H=3\) the eight rows from 3 to 10
had rank eight. These small square tests give no extrapolation
to the prize labels.

The low-priority single-thread M4 replay used 0.5949 internal
CPU seconds, 0.63 seconds elapsed and 16,187,392 peak resident
bytes. An earlier search for the small witnesses was additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_fareysection.py
~~~
