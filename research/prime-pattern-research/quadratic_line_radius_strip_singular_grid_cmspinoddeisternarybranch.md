# Surviving coefficients of the summed ternary section

## Protocol · 2026-12-19

Use the [two unary series](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
on the 681-grid wheel. Insert the full weighted square
progression before taking a section. Check both heights
at the same start and both signs. Count actual nonzero
field coefficients after summing all runs. Seek a dyadic
depth at least 109 million bits beyond the common
\(d-3\) while retaining the odd wheel and selector.
Require a failure upper below \(2^{-256}\) over the
whole batch, conditional on Dirichlet GRH. Test the
earliest shifted terms by a spacing estimate, an
average over residue classes and a divisor moment on
the actual two-part of the norm.

Replay all small starts at \(T'=64M,\ d=3,\ q=4,\ B=2\)
for \(M=5\), then \(7\). Pair consecutive starts, using
all real ranks including holes and weights of order 85
in the binary field of size 256. Compare the complete
truncated sections of step \(3J,6J\), \(J=T'/(4q)\),
from direct square parity and a triangular product with
the joint row shift. Check every isolated prime term
below the first active gap. Try omitting the second
row translation and dropping the quadratic term.
Verify the smoothed character Parseval identity at
modulus \(24M\) and cutoff 4,096 to relative error
below \(10^{-10}\). Check the local divisor bound
through 4,096 and the production exponent inequalities.
Reject an identity on one discrepancy. One low-priority
local replay, no training, large powers or accelerator.

## A long section after every tag has been added

Assume Dirichlet GRH. Write \(K=166490646,\ d=111490646\),
\(D=2^d,\ q=2^{14},\ B=2\) and use the
[wheel population](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
with \(2^{47692}<M<2^{47693},\ T'=M2^{K-47693}\)
and \(X={T'}^2\). Put
\[
 \lambda=2K-d-2000-47698=221440948,\qquad
 W=3M2^\lambda,\qquad L=8W<2^{2K-d-2000}.
\]
For \(m_s=(N_s-7)/8,\ N_s=2y_s^2-x_s^2,\ A=X/8-1\)
take the actual signed runs in 681 independent draws,
including all holes at three in the consecutive ranks.
Let \(a\) have order \(2^{24}+1\) in the binary field
of size \(2^{48}\). Write \(P=\Phi(t)\Phi(t^6)\) or
\(\Phi(t^4)\Phi(t^3)\) with \(\Phi(t)=\sum_{j\ge0}t^{j(j+1)/2}\).
Form the polynomial through degree \(A\)
\[
              F(t)=P(t)\sum_s a^{\operatorname{rank}(s)}
                                    t^{A-m_s}\pmod {t^{A+1}}.
\]
Outside a batch event of probability below \(2^{-260}\),
\[
 \boxed{\#\{h\ge0:[t^{A-hW}]F(t)\ne0\}>2^{111491951}.}
\]
This holds for the formal sum even if rank capacity
is exceeded. The [decoding plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md)
charges its own overflow loss. The bound concerns
materializing a section. It leaves open direct
extraction of the single value at \(h=0\).

### The two rows

With \(J=R'/4=T'/2^{16}=M2^\nu,\ \nu=166442937\),
the height step is \(C'=3T'/8=3\cdot2^{13}J\).
For either row \(r=0,1\) and signed \(-q\le i<q\),
\[
 m_{r,i}=m_{0,0}+J(rH-x_0 i-2Ji^2),\qquad
 H=\frac{2y_0C'+{C'}^2}{4J}
   =3\cdot2^{12}(y_0+3\cdot2^{12}J).
\]
Thus one section of \(P\) modulo \(J\) serves both
rows, with the real runs and rank offsets kept.
Within each row the residual differences have
valuation \(v_2(i-i')\) since \(x_0+2J(i+i')\) is
odd. After 15 more bits there is at most one
index per row per key. Even if two row indices
match, two distinct field tags multiplying binary
coefficients cannot cancel each other.

More precisely, for \(15\le k\le d\) a cross-row
match modulo \(J2^k\) forces
\[
       i_1-i_0\equiv H/x_0\bmod 2^k,\qquad
       i_1-i_0\in 2^{13}\{-3,\ldots,3\}.
\]
For \(z=y_0/2\), the oriented root satisfies
\(x_0^2=1+8z^2-D\bmod 2D,\ x_0=1\bmod4\).
Two such roots for different \(z\) agree at least
two bits deeper than \(z,z'\), up to precision \(d\),
since \(v_2(x_0+x'_0)=1\). Consequently
\(H/(2^{13}x_0)=3(z+3\cdot2^{11}J)/x_0\)
preserves the valuation of differences modulo
\(2^{k-13}\). It permutes the uniform height
bits, independent of the odd wheel by CRT.
At \(k=300\) the chance of any such match within
any of the 681 draws is at most
\(681\cdot7\cdot2^{-287}<2^{-274}\).
The support proof below also covers matches.

### Isolate a prefix before counting its primes

Call a position active when \(3\nmid x\). The
[ternary identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisternary.md)
gives \([t^{(p-7)/8}]P=1\) for every prime
\(p=7\bmod24\). For an inactive slot the entire
requested section vanishes since \(3\mid W\) and
the corresponding norm is two modulo three,
impossible for both square forms. There is an
active slot on every grid. If \(y_0\ge3T'/8\)
take \(0<x<T'/8\) on the first row. Otherwise
take \(3T'/8<x<T'/2\) on the second. In each case
the centered cuts hold throughout the interval
and the stride leaves consecutive indices in it.

Put \(Y=2^{-660}X\). With probability above
\(1-2^{-261}\), all physical norms differ by
more than \(Y\). Indeed, condition on the odd
wheel residues and the heights. The address
\(x_0\) is uniform over \(2^{54952293}\) lifts
spaced by \(DM\) in \([0,R')\). Across draws fix
one address and vary the other. The inverse
image under a square of an interval of width
\(2Y\) has at most two components of total
length at most \(2\sqrt{2Y}\). The probability
for a fixed pair is at most
\(2\sqrt{2Y}/R'+2\cdot2^{-54952293}<2^{-313}\).
Within a draw, distinct indices give an affine
difference of slope at least \(2R'\) in absolute
value, hence probability at most
\(Y/{R'}^2+2^{-54952293}\). Equal indices on
different rows have gap \(4y_0C'+2{C'}^2>Y\).
Union over fewer than \(2^{52}\) pairs before
imposing the real cuts.

Take the largest active \(N_*\). Every prime
\(p<Y,\ p=N_*\bmod L\) gives a different
\(h=(N_*-p)/L\). At \(A-hW\) its coefficient
equals the one tag of \(N_*\). All other active
terms would require a negative index of \(P\).
It remains to prove prime supply for the selected
class, whose modulus exceeds the square-root scale.

### Smoothed character estimate

For a reduced class \(b\bmod L\) put
\[
 S_b=\sum_{\substack{p<Y\\ p=b\bmod L}}
          (\log p)w(p/Y),\qquad w(u)=u^2(1-u)\quad(0\le u\le1).
\]
Extend \(w\) by zero. Uniformly in characters of
this modulus, Dirichlet GRH gives the loose finite bound
\[
 \left|\sum_b\chi(b)S_b-\mathbf1_{\chi=1}Y/12\right|
                       <2^{100}\sqrt Y.                         \tag{1}
\]
Here are details for the constants. For the primitive
inducing character of conductor \(f\) use Mellin
inversion for its von Mangoldt sum, with integrand
\[
          -\frac{L'}{L}(s,\chi^*)\frac{Y^s}{(s+2)(s+3)} .
\]
Move the line from 2 to \(-1/2\). The pole at one
contributes \(Y/12\) only for the principal character.
A trivial zero at zero costs at most one. By the
Hadamard product and functional equation of the
completed function, with the poles removed by
\(s(s-1)\) for zeta, its real logarithmic derivative
at \(2+it\) is
\[
     \sum_{\rho=1/2+i\gamma}
              \frac{3/2}{9/4+(t-\gamma)^2}
                     \le100\log(2L(3+|t|)).
\]
Indeed the real constant in the logarithmic
derivative cancels by reflection about the critical
line. On the right use the conductor term, the
gamma derivative and the absolutely convergent
Dirichlet series. At \(t=0\) this bounds the full
zero contribution by \(100\sqrt Y\log(6L)\).
For the contour limits the same formula bounds the
number of zeros within a unit of any height by
\(O(\log(2L(3+|t|)))\). Choose heights a reciprocal
multiple of this logarithm from every zero.
Subtract the completed logarithmic derivative at
\(2+it\) from the one on the horizontal segment.
The nearby zeros cost \(O(\log^2(2L(3+|t|)))\),
and the remaining terms have a summable squared
denominator. The horizontal integrals vanish.

On the left vertical line the functional equation
gives \(|L'/L|\le100\log(2L(3+|t|))\).
For both bounds one may use
\(\sum_{n\ge2}(\log n)n^{-3/2}<10\) and
\(|\Gamma'/\Gamma(z)|\le20+5\log(3+|t|)\)
at \(z=(s+\epsilon)/2\) for \(\epsilon=0,1\) and
\(\Re s=2,-1/2,3/2\), covering both sides of
the functional equation on the left line.
For the latter bound split the digamma series
\(-\gamma+\sum_{n\ge0}((n+1)^{-1}-(n+z)^{-1})\)
at \(\lceil2(|t|+3)\rceil\). The initial terms
are bounded by two harmonic sums and the tail
by \(|z-1|\sum 2/n^2\). The left integral costs
less than \(10^4Y^{-1/2}\log(6L)\) since the
kernel denominator is at least \(1+t^2\).
Removing prime powers costs at most \(\sqrt Y\log Y\)
by summing over their prime bases. Primes lost
on induction cost at most \(\log L\).
Since \(1+\log X<2^{28}\), these bounds imply (1).

By character orthogonality,
\[
       \sum_b |S_b-Y/(12\varphi(L))|^2<2^{200}Y .
\]
Fewer than \(2^{220}L^2/Y\) classes have
\(S_b<Y/(24\varphi(L))\). Every other class
contains at least \(Y/(24L\log Y)>2^{d+1305}\)
primes by \(X>2^{2K-2}\) and the bound on \(L\).

### Transfer to the actual draw

Each exceptional class contains at most \(2X/L\)
possible positive norms below \(X\). For a fixed
norm \(n\), centering and the signed orientation
give at most one occurrence per ideal in
\(\mathbb Z[\sqrt2]\), hence at most \(\tau(n)\)
occurrences. Every such norm is \(-1\bmod D\).
For this restricted set one has
\[
      \sum_{\substack{n\le X\\n=-1\bmod D}}\tau(n)^2
                     <2^{455}X/D .                              \tag{2}
\]
Strip the prime factors greater than \(X^{1/4}\)
with multiplicity. At most three occur. Greedily
multiply the rest into \(a\) until the next factor
would exceed the product bound \(X^{5/8}\).
If blocked, \(a>X^{3/8}\), so the unused product
is also at most \(X^{5/8}\). Therefore
\[
        \tau(n)^2\le64\sum_{\substack{j\mid n\\j\le X^{5/8}}}\tau(j)^4.
\]
Each odd \(j\) costs at most \(2X/(Dj)\) by CRT
since \(X^{5/8}<X/D\). Use \(\tau^4\le d_{16}\)
for the ordered sixteen-factor count. Locally
the successive ratio \((1+1/(e+1))^4\) is at
most \(1+15/(e+1)\). Summing the harmonic
product gives \(128(X/D)(1+\log X)^{16}\),
which proves (2).

Cauchy now bounds the number of exceptional
occurrences by
\[
       \sqrt{(2^{221}LX/Y)(2^{455}X/D)} .
\]
Divide by the exact population \(\delta X/(4DqB)\)
with \(\delta>2^{-8}\) and multiply by 681.
The resulting probability is below \(2^{-296}\).
Adding the spacing loss proves the stated bound.
No independence assumption on the primes in
the power-of-two classes enters this calculation.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisternarybranch.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisternarybranch.py)
matched all 61,632 then 129,312 coefficients of
384 then 576 sections. It checked 2,301 then
4,211 isolated prime terms. Omitting the row
translation changed 318 then 474 sections.
Removing the quadratic shift changed every
section. All 4,096 divisor inequalities passed.
Parseval relative errors were below \(2.1\cdot10^{-16}\)
on 32 characters and zero at working precision
on 48. These checks compare two finite coefficient
constructions. The production bound is analytic.

One local M4 run used **.21 CPU seconds**, .23
wall and peak RSS 24,805,376 bytes. The available
15,612,801–17,612,443 T4 seconds for acquisition
cannot cover an explicit list of the surviving
terms. No speedup is credited for the requested
single coefficient. The next test is to work
directly at the high target, where the isolated
prefix need never be formed.
