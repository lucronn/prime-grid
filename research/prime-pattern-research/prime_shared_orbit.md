# Frobenius preimages of the sampled turns

## Test · 2026-12-19

Use the [shared rectangle](prime_row_shared.md) and
its exact clipped inputs \(F,G\). First reduce on
the cycle \(z^{lR}=1\), available because both
public polynomials divide \(1+T^l\) at \(T=z^R\).
Test whether repeated \(2^{21}\)-power shifts
leave just a few genuine summands feeding the
sampled addresses. Require nonzero binary inputs
**after** the norm sum and cyclic reduction. Also
test sparse translated combinations of either
unary on the two shorter public quotients.

The [previous support bound](prime_row_shared.md)
counts all nonzero outputs over many anchors.
The [Euler stencil bound](prime_row_cancel.md)
counts shifted pentagonal terms before or after
the geometric sum. Here the first test counts
different source bits of **one** projected turn
on an accepted draw. The second allows all
dyadic projections including the largest, tests
true endpoints of the few sampled rows and
permits short multipliers chosen after the draw.

Keep \(k=166096420,\ H=2k,\ X=2^H,\ B=2^{21},\
l=B-1,\ K=2^{k+400},\ J=K/2^{32}\). Write
\[
 s=m\Delta-t_0,\qquad R=s/96,\qquad
 A=A_0+ma,\qquad r=(A-31)/96,
 \qquad b_*=(l-1)s+A_{\max}.
\]
Here \(t_0\) denotes the fixed CRT correction,
\(W=W_0P,\ m=2^{d+1}W,\ d=111070097\). The slope is
uniform on the stated \(J\) integers. At that
slope the accepted anchor law is uniform on a
subset of \([0,K)\) of density above .896.
Use the unlimited rejection law and debit the
existing cap separately.

## Many source bits of the single requested turn

Let \(C=B^{11}=2^{231}\) and
\[
       D(z)= F(z)G(z)\bmod(1+z^{lR}),\qquad
                 \deg D<lR .
\]
In characteristic two, the coefficient of
\(D^C\) at \(C(r+iR)\bmod lR\) is the XOR of
all source bits whose exponents map to that
position. Since \(C\mid R\), each position in
the image has \(C\) preimages. The \(l\) target
turns are distinct because \(C=1\bmod l\).

For each fixed turn \(0\le i<l\), take
\[
 1\le t<C/2,\qquad t=C(l-1-i)\bmod l,\qquad
 u_t=r+(l-1)R-tR/C,\quad
 M_t=96u_t+31=A+(l-1-t/C)s .
\]
Then \(0<u_t<lR\) and \(Cu_t=C(r+iR)\bmod lR\).
All these sources are distinct within the
preimage. We have \(X/2<M_t<b_*\), by
\(s>255X/(256l)-2m\). Also
\[
 M_t-ls<0,\qquad M_t+ls-2b_*
          =(1-t/C)s+A-2A_{\max}>0 .
\]
Thus this part of the alias set is on complete
diagonals with **no further wrap**. Each prime
\(M_t\) gives \(D_{u_t}=1\) by the ordinary
norm identity. These are actual coefficients,
including all cancellations from both input
lists and the entire cyclic folding.

Delete \(t=-C(g-l+1)\bmod p_g\) at every
inert guard. Indeed \(s=-1\bmod p_g\), so this
precisely deletes \(p_g\mid M_t\). The other
wheel classes are already units as \(C\mid
2^{d-4}\). Put \(N\) for the progression length
before deletion and \(n\) for its size afterwards.
The [wheel census](prime_row_shared.md) gives
\[
 N>2^{209},\qquad
 n\ge N(1-\textstyle\sum_g1/p_g)-(l-1)>.88N .
\]
All deletions are fixed before either draw.

### Prime count on this preimage

Assume Dirichlet GRH. Temporarily use raw
uniform anchors. Partition the slopes by
\(\Delta\bmod C\). Each class has
\(J'=J/C=2^{k+137}\) members. In any class
write \(\Delta=\Delta_0+Cv,\ 0\le v<J'\),
\(s/C=s_0+mv,\ d_t=C(l-1)-t\). Then
\[
            M_t=A_0+d_t s_0+m(a+d_t v).
\]
Write \(\rho=m/(\varphi(m)\log X)>2^{-24}\),
\(\rho_+=\rho H/(H-1)\) and \(E=2^{29}\sqrt X\).
The [explicit endpoint estimate](quadratic_line_radius_strip_grh.md)
gives single probabilities between
\(\rho-E/K\) and \(\rho_++E/K\) at each slope.

For a distinct pair \(t,t'\) put \(b=|t-t'|\).
At fixed \(x=a+d_t v\) with the first label
prime, the admissible \(v\) form an interval.
The second label is in a reduced progression
of step \(mb\). At any new prime dividing
\(b\) the second label equals the first modulo
that prime, which is strictly smaller than the
first label. All moduli \(mb<mC<X\).
The local density multiplier is
\[
             c_b=\prod_{p\mid b,\ p\nmid m}p/(p-1).
\]
Sum the interval lengths over first-prime hits
by returning to fixed \(v\). Their total is at
most \(J'(K\rho_++E)\). Since \(d_tJ'<lJ<K\),
there are fewer than \(2K\) possible \(x\).
The pair probability is therefore bounded by
\[
          c_b\rho_+(\rho_++E/K)+2E/J'.                   \tag{1}
\]
This works in every slope class. It does not
require the individual primality flags to be
independent.

For the average multiplier put
\(w_b=\sum_{p\mid b,\ p\nmid m}1/(p-1)\).
At most ten such primes divide \(b<2^{231}\),
so \(c_b-1\le e^{w_b}-1\le1.00001w_b\).
For one retained \(t\), at most \(N/p\) other
terms of the original progression agree modulo
\(p>B\), since \((p,l)=1\). Dropping all
deletions at the other end gives
\[
 \frac1{n^2}\sum_{t\ne t'}(c_{|t-t'|}-1)
   \le 1.00001\frac{N}{n}\sum_{p>B}\frac1{p(p-1)}
   <5.5\cdot10^{-8}.
\]
For the last step use partial summation and
the prime-count upper bound \(1.25506x/\log x\).
The reciprocal-square sum over \(p>B\) is at
most \(2(1.25506)/(B\log B)-155611/B^2\).
Multiply by \(1+1/B\) for the displayed sum.

Let \(Z\) count the prime \(M_t\) at this turn.
Expanding about \(n\rho\) gives
\[
 \begin{aligned}
 \mathbb E\left[(Z/(n\rho)-1)^2\right]
 &\le \frac{\rho_++E/K}{n\rho^2}
 +(1+5.5\cdot10^{-8})\frac{\rho_+(\rho_++E/K)}{\rho^2}\\
 &\quad+\frac{2E}{J'\rho^2}-1+\frac{2E}{K\rho}
 <10^{-7}.
 \end{aligned}
\]
In particular \(2E/(J'\rho^2)<2^{-59}\).
The chance \(Z<n\rho/2\) is below
\(4\cdot10^{-7}\) on raw draws. Passing to
the accepted law at each slope multiplies
this upper bound by at most \(1/.896\) after
averaging over slopes, by nonnegativity.

Thus at any one prescribed turn, on all four
potential accepted addresses simultaneously,
with probability above **.999998**, the mapped
coefficient receives more than **\(2^{183}\)**
distinct nonzero binary inputs per address.
No independence across turns or addresses is
used. Applying Markov to the fraction of
failing turns gives probability above .9998
that at least 99% of the turns have this
property on all four draws. The same results
apply to three draws. At a single turn,
streaming one bit per such input at 320 GB/s
costs over \(2^{116}\) years.

This is a preimage count for XOR after cyclic
reduction. Its value could itself be zero.
It leaves open combining these bits collectively,
or contracting the degree-21 or degree-42
polynomial before inspecting the preimage.
Applying further Frobenius powers retains these
source bits among the preimages of the further
image, by composition.

### Earlier iterations

At \(C=B^3\) the same argument has \(N>2^{41}\)
and \(n>.88N\) for each prescribed turn. The
relative mean-square bound is below \(9\cdot10^{-6}\),
including the larger diagonal term
\((1+10^{-7})/(.88\cdot2^{17})\). Thus more than
\(2^{15}\) extra bits occur for any fixed turn
on all four draws with probability above .9998.
Every source counted here differs from the
original \(r+iR\), since \(0<t<C/2\).

At \(C=B^2\) use a uniform turn independent of
the row. The additive guard error \(l-1\) can
exceed an individual progression length. Instead
sum deletions over all turns first. They partition
\(1\le t<C/2\), so at least
\[
 (C/2-1)(1-\textstyle\sum_g1/p_g)-(l-1)
                  >.89(C/2-1)
\]
survive in total. Each turn starts with at most
\(2^{20}+1\) sources. Hence \(\mu_i=n_i\rho\)
has mean above .117 and maximum below .132
from the original wheel rates.

At fixed slope each retained label is a unit
at all wheel primes. The same [five-term
inclusion and exclusion](prime_row_shared.md)
on the anchor as for the original marginal
therefore gives conditional prime probability
at least \(.99999\rho\). Every nonzero gap now
has at most one off-wheel prime. Formula (1)
gives a raw pair probability below
\(1.000001\rho^2\). Conditioning the upper bound
costs at most \(1/.896\) after averaging over
slopes. Thus the expected fraction of turns
having at least one extra nonzero source is
above
\[
      .117\left(.99999-\frac{1.000001\cdot.132}
                                      {2\cdot.896}\right)>.108
\]
by \(1_{Z>0}\ge Z-\binom Z2\). This second-step
bound is averaged over turns. It does not require
the guard strikes to be well distributed within
any individual turn.

## Sparse multipliers before the product

Write \(R=2^\nu O\) with \(O\) odd.
Since \(t_0=2^{d+1}W_0t_1\),
\[
 R=2^{d-4}(W_0/3)(P\Delta-t_1).
\]
Except on a slope set of probability exactly
\(2^{-256}\), \(\nu\le d-4+255=111070348\).
Indeed \(P\) is odd and \(2^{256}\mid J\).
All remaining claims use such slopes.

Let \(e(x)\) be either of the unary exponents
\((4x^2-4)/96\) or \((3x^2-27)/96\), with its
specified clip and congruences. For **every**
fixed difference \(\delta\bmod O\), the number
of ordered distinct pairs satisfying
\[
                   e(x)-e(y)=\delta\bmod O
\]
is below \(2^{132071000}\). Indeed the exact
difference \(v\) has \(|v|<lR\), leaving
fewer than \(2^{\nu+23}\) possible lifts.
For \(v=0\) there is no distinct pair. For
either sign of a fixed nonzero \(v\), the
factorization of \(x^2-y^2=96v/c\), \(c=4,3\),
permits at most \(\tau(96|v|/c)\) pairs. The
argument of \(\tau\) is below \(X\).
For every \(u<X\),
\[
 \tau(u)\le(H+1)^{8192}u^{1/16}<2^{21000000},
\]
using fewer than 8,192 primes below \(2^{16}\)
and \(j+1\le p^{j/16}\) for the other primes.

In either public quotient, or on the whole
cycle, normalize a multiplier as
\(\sum_{j=1}^L c_j(T)z^{r_j}\) with distinct
\(0\le r_j<R\) and nonzero coefficient-ring
elements \(c_j\). Let \(q\) be any positive
integer coprime to \(O\), including **every**
power of two. Multiply this mask by either
\(F(z^q)\) or \(G(z^q)\). For a collision
between translated terms one needs
\[
       e(x)-e(y)=(r_j-r_i)q^{-1}\bmod O .
\]
A repeated coordinate with distinct shifts
cannot collide modulo \(R\). Counting ordered
pairs, fewer than \(L^2\,2^{132071000}\)
individual terms can be in collisions. Every
isolated term survives as a nonzero coefficient
because \(T\) is a unit even on the full cycle.
Hence with \(M\) actual unary terms the support
in residues modulo \(R\) is at least
\[
                 LM-L^2\,2^{132071000}.                    \tag{2}
\]
Even the local wheel projections retaining all
possible first-slot endpoints have
\(M>2^{163843651}\) by the [original input bound](prime_row_shared.md).
For every \(1\le L\le2^{30000000}\) the result
exceeds \(L\,2^{163843650}\). This permits
adaptive choices of the mask and stride.
The bound uses the number of shifts **after**
combining equal residues and removing zeros.
Full cancellation of the mask itself supplies
no information about the input.

## The endpoints actually used by the sampled addresses

Fix at most \(2^{30000000}\) differences modulo
\(O\) before sampling anchors. They may depend
on the slope. Include zero for the pure
Frobenius projection. For each slot and each
fixed first coordinate, a possible partner
must solve the norm equation modulo \(m\) with
target \(A_0-it_0\). At the prime powers of
two there are at most 16 residues in either
direction, by the odd-square root count and
the factor four. At three allow three residues.
At the other 2,252,759 odd primes there are
at most two choices each. Each class modulo
\(m\) gives at most \(2^{458}\) lifts in the
coordinate range. Thus there are fewer than
\(2^{2253225}\) possible partners. Each fixes
at most one anchor. By the ordered-pair bound
and union over the two inputs, four draws
and all slots, the probability of any genuine
endpoint having a distinct unary neighbor at
one of those differences is at most
\[
 \frac{8l\,2^{30000000+132071000+2253225}}
      {.896 K}<2^{-1772500}.
\]
In particular every genuinely used term is
isolated on the odd part of the period, hence
on all intermediate dyadic projections. This
stronger statement concerns predeclared
differences. The aggregate bound (2) needs
no such restriction.

One can also translate by differences of the
**sampled** addresses. Use at most \(2^{74}\)
additional fixed offsets, each plus \(r_b-r_c\)
for draws \(b,c\). If \(b=c\) use the preceding
argument. Otherwise condition on the draw
containing the tested endpoint and all except
one of the other draws involved in the difference.
The free address advances by \(m/96\) per
anchor. Its period modulo \(O\) is
\[
 O/\gcd(O,m/96)=O/(W_0/3)>K .
\]
Indeed \((P\Delta-t_1,P)=1\) since
\(t_0=1\bmod P\), and \(R>X/2^{29}\).
Thus a specified difference fixes at most one
free anchor. For each true endpoint and offset
there are fewer than \(2^k\) possible neighbors,
giving probability at most \(2^k/(.896K)\).

For a crude mean over the tested draw, the
[conic class count](prime_cache_edges.md)
gives at most \(4m\prod_{p\mid W,\ p\ge5}
(1+1/p)<40m\) classes per slot, using
\(m/\varphi(m)<29\). Their coordinate ranges
give at most \(160X/m<2^{k+466}\) points per
slot over all anchors. Dividing by \(.896K\)
and summing over slots gives fewer than
\(2^{88}\) expected true points per accepted
draw. Summing over four draws, both inputs,
16 choices of the address pair and the fixed
offsets costs less than \(2^{-225}\). This
uses independence of accepted anchors only
at fixed slope. It allows several translates
aligned by the actual read positions before
applying a common dyadic power.

These isolation tests do not prove the product
contains few false matches on the shorter
circle. The prime-preimage calculation shows
why even a single projected turn is expensive
by explicit listing. The original 16,096,586
to 17,645,511 seconds for all setup, acquisition,
decoding and retries still require a different
reader. No change to the discovery rate or
proof budget is credited.

## Proposed small controls

Use \(l=3,\ m=17952,\ A_0=1279,\ a=0,\ldots,7\),
guards \(11\mapsto3,\ 17\mapsto4\), and
\(s=595968=96\cdot64\cdot97\).
Then \(A_{\max}=126943,\ b_*=1318879,\ R=6208\).
Build the [shared rectangle](prime_row_shared.py)
and reduce its binary product modulo \(1+z^{3R}\).
For \(C=64=4^3\) and \(i=0,1,2\) check each
\(t=1,\ldots,31\) satisfying
\(t=64(2-i)\bmod3\). Compare \(u_t=r+2R-97t\)
with the indicated preimage congruence and
the actual cyclic bit with the ordinary norm
parity at \(96u_t+31\). Every prime there
must give one. Test the two deleted classes
directly modulo 11 and 17. For each unary,
use \(q=1,4,16,64,256\) and short binary
translate masks. Verify that every repeated
endpoint is in the predicted difference sets
modulo 97, even on rejected draws. These
controls test identities and containment.
The stated high-probability bounds use the
physical dimensions. This note is analytic.
