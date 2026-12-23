# A complete row on the wheel with a smaller pair debit

## Protocol · 2026-12-19

Compare [unmasked row parity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md) with
the [unweighted interval search](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryfill.md).
Use a **single** height, extending it to
\([175T'/1024,T')\). Keep the 36 pairs of
[wheel cutoffs](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md), and compare
\(q=2^s,\ s=12,\ldots,18\). Seek fewer than 700
individual scalar coefficient extractions including
all localization steps, at conditional success above
.50 after charging the .002 read loss and all false,
tiny and proof-exception debits. Compare the original
2,471 roots and 18 lifts at the pure dyadic stride.
Minimize the maximum number of individual coefficients.
Also price the local wheel digits and random bits.

Keep the whole positive cone in every actual read.
For the probability proof alone, select exactly one
representative per prime below \(X\) and a second
below \(2X/9\), down to \(X/2^{128}\). Compare an
ordered cross-pair bound with one restricted position
against a bound allowing every pair in the whole cone.
Use 4,096 height slices and directed arithmetic. Charge
the cost of both proof paths and unrestricted high
coefficient extraction. Check how much the cancellation
of the low degrees at the identity can remove.

Test all signed positions of three miniature wheels
with \(M=5,7\), one smaller and one larger width,
using independent ideal counts and explicit reflected
products. Verify the exact credited count per prime,
including the small translates, and decode one mark
on every odd row by lifting the address. Require failures
on dropping the third interval, counting every translate
as credited, or forgetting negative indices. Check
the translated coefficient formula on positive and
negative monomials. No target powers, fitted labels,
large transforms or accelerator use.

## 386 draws and 18 binary lifts

Use the original [3,352-prime wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel.md)
and \(q=65536\). The conditional success lower is
**.5007047600** after 386 independent draws, joint
reader loss and false-mark charges. Stop at the
first odd answer and use at most 18 further bits
on that row. Each of the 404 requests is one unweighted
coefficient on a single row with cyclic address.
The earlier [pure dyadic plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
used 2,489 such requests with a different modulus,
height interval and probability margin. The change
in request count gives no measured time ratio.

### Sampling and request

Use \(K=166490646,\ d=111490646,\ W=K-d,\ D=2^d\).
Keep the [wheel probabilities](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md)
\(\delta_s,\delta\), the split-only and total fractions
respectively. Let \(\ell\) be the bit length of the odd
wheel product \(M\), and set
\[
 T'=M2^{K-\ell},\quad X={T'}^2,\quad q=2^s,\quad R'=T'/q,
 \qquad r=175/1024.
\]
Choose uniformly an even \(y\) prime to three in
\([rT',T')\) and a compatible \(0<x_0<R'\) jointly,
with \(x_0=1\bmod4,\ x_0^2=1+2y^2-D\bmod2D\)
and \((2y^2-x_0^2,M)=1\). There are
\[
            H=\frac{(1-r)\delta X}{3Dq}
\]
such pairs. Unrank the local wheel pair, the class
two or four modulo six, \(283\cdot 2^{K-\ell-11}\)
height lifts by \(6M\), and \(2^{W-\ell-s}\)
address lifts by \(DM\). The height determines one
dyadic root with the desired orientation. A single
unbiased joint rank costs at most
\(2K-d-s-1+128\) random bits since \(283<512\).
Charge a rejection below \(2^{-128}\).

For \(x=x_0+iR'\) keep **every** \(N=2y^2-x^2>0\)
with \(3\nmid x\). Write \(P_y(V)=[U^{y/2-1}]
G(U,V)G(U^3,V^{-3})\) as in the
[reflected identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md). Put
\(b=(x_0-1)/4,\ J=R'/4\). Read
\[
                  [V^b]P_y(V)\pmod{2,\ V^J-1}.
\]
The holes at three vanish in the series. On an odd
answer double the modulus length and ask for residue
\(b\), keeping it on one and switching to \(b+J\)
on zero. Iterate with the new address and period.
After \(s+2\) lifts the spacing of the original
\(x\) coordinates is \(4T'>2\sqrt2 y\). At most
one signed slot remains and it must be marked.

### Selecting copies just for the probability proof

Take \(\lambda=\log(1+\sqrt2),\ t=N/X,\ z=y/T'\)
and \(h=|x|/T'\). For one prime \(P=N\) in the
required progression the [unit translates](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
have angles \(u=|2j+\theta|,\ j\in\mathbb Z\), with
one choice of sign for \(x=1\bmod4\). They satisfy
\[
 z=\sqrt{t/2}\cosh(\lambda u),\qquad
 h=\sqrt t\sinh(\lambda u).
\]
An angular interval \([a,a+2)\) contains exactly two
such occurrences, one from each direction. Endpoints
where the two lattices coincide would require a square
norm or \(x=0\), impossible for these primes. The
half-open convention also covers a translate exactly
at the lower height boundary.

Use the following copies down to \(t_0=2^{-128}\).
The copy selection is absent from the computation.

* For \(2/9\le t<1\), use \(0\le u<1\), giving
  the centered copy \(h<z\).
* For \(2r^2\le t<2/9\), take \(0\le u<2\).
  Here \(h<4z/3\), and \(z<1\) since
  \(\cosh(2\lambda)=3\).
* For \(t_0\le t<2r^2\), take \(A\le u<A+2\),
  where \(\cosh(\lambda A)=r\sqrt{2/t}\).
  This is inside the height range since
  \[
       z<3r+2\sqrt2\sqrt{r^2-t/2}<(3+2\sqrt2)r<1.
  \]
  When \(z>3r\), the upper inequality on \(z\)
  becomes \(2h>3z-r\) on squaring.
* For \(1\le t<2\), give no credit.

Equivalently, restrict the first position of a pair
to the following three intervals, intersected with
the retained norm range. Endpoints at \(h=z,4z/3\)
are impossible by parity.
\[
 \begin{array}{ll}
 \sqrt{(2z^2-1)_+}<h<z,\\
 \max(z,\sqrt{(2z^2-2/9)_+})<h<4z/3,\\
 \max(4z/3,(3z-r)/2)<h<\sqrt2 z .
 \end{array}
\]
For the last interval and \(z\le3r\), \(h>4z/3\)
already implies \(t<2r^2\). For \(z>3r\), the
same conclusion follows from \(2h>3z-r\) using
\((3z-r)^2/4-2(z^2-r^2)=(z-3r)^2/4\).
The last interval is empty once its lower end
reaches the outer cone. The first two intervals
for \(t<2r^2\) have \(z<3r\) automatically.

This selects exactly one copy on \([t_0,1)\) plus
another on \([t_0,2/9)\). The credited length is
\(L=11/9-2t_0\). The full number per conjugate pair
is at most four. Indeed the allowed interval of
absolute angles has length at most
\(\operatorname{arcosh}(1/r)/\lambda<3\), by
\(\cosh(a+b)\ge\cosh(a)\cosh(b)\), so at most two
from either direction occur.

### The two moments and excluded events

Let \(Z\) count prime occurrences in the whole
positive row with \(t\ge t_0\), and \(Z_c\) count
just the credited ones. Pointwise
\[
             [Z\text{ odd}]\ge Z_c-Z_c(Z-1).
\]
The right side is zero or one for a singleton and
nonpositive if two or more occurrences are present.
Repeated labels need no independence assumption.

The primes satisfy \(P=D-1\bmod2D,\ P=1\bmod3\).
The [Dirichlet GRH calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
applied to both credited intervals of this reduced
class modulo \(6D\) gives
\[
 A=(1-2^{-256})\frac{3q L}{2(1-r)\delta(2K+1)\log2}
                  \le E Z_c .
\]
For the endpoint error, the four terms each cost
at most \(2\sqrt X\log(2X)\) before dividing by
\(H\), and \(D/\sqrt X<2^{-54999999}\).
All credited primes exceed the wheel primes. The
original \([X/8,X)\) supply alone exceeds
\(2^{221490615}\) distinct primes. The lower digit
bound follows from \(t_0 X>2^{2K-130}\) and
\(\log_{10}2>.301029995\).

For the second term take 4,096 equal height slices.
Condition on the wheel pair, \(y\bmod3D\) and
\(x_0\bmod3\) as in the [ordered pair proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpair.md).
The number of height choices at step \(3DM\) per
slice is \(283\cdot2^{W-\ell-22}\), independent
of the residue. Each address class has at least
\(2^{W-\ell-s-2}\) lifts. This gives log area at
least \(110000000-2\ell-36\) even at \(s=18\).
Use the same [level reduction](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md)
for each wheel. Every distinct pair has index gap
below \(3q\). With only one height, a residual split
collision requires that the prime divide this gap.
At most one prime above 65,536 does so, and it can
cause both sign collisions.

On each slice multiply the lower interval endpoint
at the lower height by \(q\) and round down.
Multiply the upper endpoint at the upper height
by \(q\) and round up. For difference \(m\) the
two signs have at most \(2\lceil2\max(0,m)/3\rceil\)
active positions. Sum the three bounds to get \(C_i\).
For \(F_i\) use the same rule on \(0<h<\sqrt2 z\).
Every possible first position from the credited
list has at most \(F_i-1\) distinct partners.
With \(I=1.197660572,\ \gamma=.6232\cdot.6931/2\)
and level exponent \(J_0\) the resulting bound is
\[
 E[Z_c(Z-1)]\le B=
 2\left(\frac{I(65537/65536)}{\gamma(J_0-40)\delta_s}\right)^2
     \frac{\sum_i C_i(F_i-1)}{4096}+2^{-256}.
\]
For the control substitute \(F_i\) for \(C_i\).
The two sets of cells enter only the estimate.

Charge every composite mark, all tiny marks and
all proof and sampling exceptions by
\[
 f=\frac{3q\cdot8\cdot .00000354}
 {2(1-r)\delta(2K-450)\log2}+2^{-80}.
\]
For \(N=P n^2,\ n\le2^{160}\) the [reflected
cofactor calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
allows at most four times the number of ideals of
norm \(n\). The interval length is at most \(2X/n^2\),
giving the factor eight. At the low endpoint the
prime logarithm exceeds \((2K-450)\log2\).
The sum over \(n>1\) of the allowed ideal weights
divided by \(n^2\) is below .00000354. Even
\(2^{320}\) endpoint weights cost less than
\(2^{-256}\) after normalization.

For larger \(n<2T'\) charge
\(4\tau(n)(2X/(6Dn^2)+1)\) integer choices.
For \(N<t_0 X\) include \(n=1\), using \(t_0 X\)
in place of \(2X\) in the same count. With
\(\sum_{n>2^{160}}\tau(n)/n^2<2^{-152}\),
\(\sum_n\tau(n)/n^2<4\), and
\(\sum_{n<2T'}\tau(n)\le2T'(1+\log(2T'))\),
the combined probability is below \(2^{-95}\)
even at \(q=2^{18},\delta>1/8\). The distance
exception count is at most
\(4(2X/D^2+1)(8X/D^2+1)\), as in the full-shell
proof. Its fraction is below \(2^{-220}\).
The \(2^{-80}\) allowance covers these errors
and rank rejection.

For \(m\) independently sampled rows the lower is
\[
         1-(1-A+B)^m-.002-mf .
\]
This compares true prime parities first and charges
all possible deviations before the single final
proof. The script scales the existing directed first,
upper and pair moments by their exact ratios, adding
one unit of \(2^{-96}\) to the pair upper for its
residual error. It checks positive marginal gain up
to the reported crossing.

### Why the low-degree shell cancellation does not decide this bit

Write \(J=M2^a\) and consider all \(M\)-th roots in
a splitting field of characteristic two. The read is
\[
 \sum_{\omega^M=1} \omega^{-b}
 [t^{2^a-1}](1+t)^{-b-1}P_y(\omega(1+t)).
\]
On \(V^n\), odd orthogonality selects \(M\mid n-b\).
The top coefficient of \((1+t)^{n-b-1}\) is one
exactly when \(2^a\mid n-b\). This also holds at
negative powers by reducing the exponent modulo
\(2^a\) in the truncated ring.

Before the translation factor, the only contributing
Hasse degrees \(m<2^a\) contain every set bit of
\(b\bmod2^a\). This follows by applying the binary
binomial criterion to the complementary degree and
the exponent \(-b-1\). For \(j=v_2(y)\), since \(d\)
is even, \(v_2(2y^2-D)=\min(2j+1,d)\). The oriented
root and \(v_2(x_0+1)=1\) give
\[
             v_2(b)=\min(2j-2,d-3).
\]
In particular \(b\bmod2^a\ge 2^{\min(2j-2,d-3)}>j-1\).
The [known low-degree cancellation](quadratic_line_radius_strip_singular_grid_cmspinoddeisdouble.md)
at one concerns degrees through \(j-1\), below
every degree used here. For the leading wheel the
upper \(W-\ell-s=54952291\) address bits are uniform
given the height and CRT pair, because the high lift
uses odd multiplier \(M\). With probability at least
\(1-\exp(-54952291/18)\) at least a third of these
bits are zero by Hoeffding. Expanding the translation
then gives over \(2^{18317430}\) formal terms per root.

Even ignoring that expansion, an explicit list of
primitive roots modulo the actions of Frobenius,
inversion and cubing has at least \(2^{3349}\) orbits.
The 3,352 independent Legendre signs of a unit modulo
\(M\) are surjective by CRT, and the three generating
actions change them by at most eight sign vectors.
This excludes a direct sweep through those orbits.
The translated formula leaves open an implicit
evaluation at the requested address.

### Prices and checks

For the winning wheel \(\ell=47693,\ J_0=51900000\).
The summed cross count is 11,048,317,232,528 against
25,030,088,017,312 for all ordered pairs. The unrounded
quantities are approximately
\[
 A=.003437651224268397,\quad B=.001629357554522414,
 \quad f=7.965361201\cdot10^{-8}.
\]
At 385 starts the lower is below .499804011.
At 386 it reaches .5007047600. The full pair debit
at this width exceeds \(A\). Its best alternative
across the registered scan takes 876 starts at
\(s=15\) and 17 lifts for a .5001627294 floor.
The 404-query plan also minimizes total local wheel
digits at 1,293,872 and uses at most 85,495,432,202
random input bits.

Use the same [trace-four proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md)
and independent replay since \(N<2X\) fits the earlier
\(2K+3\) bit charge. With 75 reserve days, two setup
and decoding hours and 86.06894–109.21294 modeled
T4-days for both proof paths, the 404 calls have
15,612,801–17,612,443 T4 seconds in total. Equal
pricing allows approximately **38,646–43,595 seconds
per scalar coefficient** including random starts,
all CRT and long-root work, recovery, validation,
excess setup and retries. No such evaluator has been
measured at this scale.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.py) matched the exact
credited multiplicities for 2,848 distinct small primes
and 3,577 credited occurrences across 2,960 starts.
There were 16,777 selected positions. Removing the third
piece missed 242 credited primes counted with occurrence,
and indiscriminately crediting the other translates
added 2,562 occurrences. Forgetting negative signs
changed 1,435 row parities. All 1,404 odd descents
found a mark, including 684 with several marks. The
translated formula passed 1,536 positive and negative
exponent tests. Dropping the offset changed 504.
Cost .46 M4 CPU seconds, .48 wall and 31,408,128
bytes peak RSS.

### Independent replay

A separate full wheel sieve and 60-place real
interval calculation reproduced both pair sums,
the two probability bounds at 385 and 386, and
the input totals. Two of the height slices have
empty third interval even under the outward
cover. The independent run used .11 M4 CPU
seconds, .13 wall and 17,039,360 bytes peak RSS.
The following reproduces its principal comparisons.
Here decimal rounding replaces the directed integer
bounds for comparison purposes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B - <<'PY'
from decimal import Decimal as D, getcontext
from math import ceil, floor, prod
getcontext().prec = 60
K, q, n = 166490646, 65536, 4096
r = D(175)/1024
w = 1-r
flags = bytearray([1])*q
for p in range(2, 256):
    if flags[p]:
        flags[p*p::p] = bytes(1+(q-1-p*p)//p)
pr = [p for p in range(5, q) if flags[p] and (p <= 1024 or p%8 in (1, 7))]
M = prod(pr)
split = prod((1-1/D(p))**2 for p in pr if p%8 in (1, 7))
delta = split*prod(1-1/D(p*p) for p in pr if p%8 not in (1, 7))
cross = full = 0
def root(u):
    return max(D(0), u).sqrt()
def count(a, b):
    return 2*ceil(D(2)*max(0, ceil(b)-floor(a))/3)
for i in range(n):
    lo = q*(r+w*i/n)
    hi = lo+q*w/n
    edge = hi*D(2).sqrt()
    paid = count(root(2*lo*lo-q*q), hi)
    paid += count(max(lo, root(2*lo*lo-D(2)*q*q/9)), 4*hi/3)
    paid += count(max(4*lo/3, (3*lo-r*q)/2), edge)
    allx = count(0, edge)
    cross += paid*(allx-1)
    full += allx*(allx-1)
den = 3*q/(w*delta)
cost = D('1.197660572')*65537/65536/(D('.6232')*D('.6931')/2*51899960*split)
A = den*(D(11)/9-D(2)**-127)/(2*(2*K+1)*D('.693147181'))
F = 4*den*D('.00000354')/((2*K-450)*D('.693147180'))+D(2)**-80
B = 2*cost**2*cross/n
print(cross, full, A, B, F, 2*cost**2*full/n)
for m in (385, 386):
    print(m, D('.998')-(1-A+B)**m-m*F)
print(len(pr), M.bit_length(), 386*len(pr), 386*(2*K-111490646-16-1+128))
PY
~~~
