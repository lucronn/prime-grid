# Four quadratic signs on generalized Fermat candidates

## Scope and result · December 21, 2026

For the [support predictor](gfn_discovery_support.md) give each
candidate every quadratic sign of \(B,B-1,B+1,B^2+1\) at every
progression prime beyond the wider screen. Consider a mechanism in
which these signs and the parity of the progression index redistribute
the local exclusion probability. Require one fixed normalized profile
per parity and candidate. Under Dirichlet GRH the resulting survival
multipliers differ by less than **1.001311×** between any two rows.
When the reference probability is constant within each selection block
and posterior probability is proportional to this multiplier, keeping
at least 15/16 of each block allows less than **1.000082×** expected
prime yield relative to uniform selection of the same size.

The conditional result bounds this specific mechanism. Finite prime
labels, more general dependence on the progression prime and changes in
the normalization remain outside it. A separate asymptotic calculation
below shows a real difference between the training and evaluation
exponents.

## Which signs occur on complete residue classes?

Use the [primitive grid](gfn_shift_four.md#inventory-and-the-shared-calculation),
\(B=16D,\ 0<D<2^{36},\ A=2^{24},\ L=A/2\). Put
\(q=1+Ak,\ \delta=(-1)^k\). For each sign keep only the odd
squarefree kernel of its argument, since two is a square modulo q.
These kernels are pairwise coprime. Indeed a common odd prime of the
last three arguments would have to divide two, and the first argument
is coprime to each. The first kernel exceeds one by primitivity, the
second by \(B-1\equiv7\bmod8\), and the fourth because \(B^2+1\)
lies between consecutive squares. If \(B+1\) is square, delete that
constant positive sign. Write m for the resulting dimension, 3 or 4.

By quadratic reciprocity each retained sign is \((q/d)\) for its odd
kernel d. Fix either q class modulo \(2A\). On the reduced residue
classes modulo the kernel product the sign vector s runs uniformly
over \(\{-1,1\}^m\) by the Chinese remainder theorem. The same result
holds if we also exclude prime divisors of the original arguments.
For example, with \(A=16\), base 6 yields all sixteen tuples 108
times per parity. Base 24 has \(B+1=25\) and yields eight tuples
3,168 times per parity when one coprime-to-five lift per reduced
class is used. These complete-period computations concern the signs
before testing the equation \(B^L+1\equiv0\bmod q\).

## Fixed profiles beyond the wider cutoff

Let \(K=13\cdot2^{56},\ X=AK,\ Y\ge2^{256}\) finite. Use prime q
in \([X,Y)\) with \(q=1\bmod A\). Allow any functions
\(g_\delta:\{-1,1\}^m\to[0,\infty)\) satisfying
\(2^{-m}\sum_s g_\delta(s)=1\) separately for each parity. They can
be chosen independently for each B, with the same pair of functions
throughout that row's interval. This includes the ordinary
[compatible-sign law](gfn_sign_prefix.md#conditional-law-and-variance)
\(g_\delta(s)=2{\bf1}_{s_1=\delta}\). In the product model the
baseline exclusion chance \(1/(2k)\) changes to \(g_\delta(s(q))/(2k)\).
Set
\[
 Z_B=\prod_q\frac{1-g_\delta(s(q))/(2k)}{1-1/(2k)} .
\]
The product is defined arithmetically once the profiles are specified.
Its interpretation as relative survival requires the product model.

Expand \(g_\delta-1\) in products of the coordinate signs. The
constant coefficient vanishes. Every nonempty subset S has coefficient
\(c_{\delta,S}=2^{-m}\sum_s g_\delta(s)\prod_{i\in S}s_i\) of magnitude
at most one. Write \(c_{\delta,S}=u_S+\delta v_S\). Then
\[
 |u_S|+|v_S|=\max(|c_{+,S}|,|c_{-,S}|)\le1 .
\]
The product character has odd conductor \(d_S>1\), the product of the
corresponding kernels. For either parity the function is at most 16.
Using \(0\le-\log(1-z)-z\le z^2/(2(1-z))\) and
\(0<1/(2k)-A/(2q)=1/(2kq)\), the error in replacing each log ratio
by \(-A(g_\delta-1)/(2q)\) is below \(34/k^2\). The total error is
below \(34/(K-1)\) by summing over all k.

### Dirichlet character bound

For each S we need the two sums
\[
 \frac A2\sum_q\frac{(q/d_S)}{q},\qquad
 \frac A2\sum_q\frac{\delta(q/d_S)}{q},
\]
where \(\delta\) in the second sum multiplies the Jacobi symbol.
For the first projector average all characters modulo A. For the
second average the characters modulo \(2A\) with value minus one at
\(1+A\). Multiply by the odd Jacobi character in each case. Assume
GRH for the inducing primitive Dirichlet characters. All are
nonprincipal because \(d_S>1\). The odd conductor is below
\(2^{36+40+40+80}=2^{196}\), hence the full conductor is below
\(2^{221}\). Only powers of two may differ after primitive induction
for the first projector. Subtract these terms before projecting.
Their total absolute cost after scaling is at most \(A/X\).

Use the [smooth explicit formula and zero integral](gfn_sign_tail.md#smooth-explicit-formula)
with \(h=10^{-6}, T=4\cdot10^7\). The conductor allowance there
changes from 22 to 80, since
\((221\log2-\log\pi+\log(3/2))/2+1.2<80\).
For the higher part of the integral the allowance is
\(80+\tfrac12\log(2u)\) at \(u\ge\sqrt2\), by the same digamma bound.
The resulting kernel factor is
\[
 C=\frac{240\arctan(2\sqrt2)+(80+\tfrac12\log2)\log T+
                 \tfrac14(\log T)^2}{\arctan(hT/2)}<1180.
\]
At each endpoint z charge
\(A(C/\sqrt z +1/(z(1-z^{-2})))/(2\log z)\) for the zeros.
The upper endpoint charge is largest at the minimum allowed Y.
The [two ramps, squares and higher powers](gfn_sign_tail.md#recovering-sharp-endpoints-and-rational-primes)
contribute at most
\(e^h-1+A/X,\ A/X+1/\sqrt X,\ 3A/(2X^{2/3})\), respectively.
The projected weights have magnitude at most one and are supported
on \(1\bmod A\) in both cases.

The ball calculation bounds either sum by .000043651 in absolute
value. Using the unrounded enclosure, at most 15 subsets and the
joint coefficient bound gives \(|\log Z_B|<.000654763\), uniformly
even for row-specific Y. Thus \(R=\max Z_B/\min Z_B<1.001311\)
on any nonempty finite list. With the stated proportional posterior
calibration, the selected mean divided by the overall mean in a
block retaining a fraction t is at most \(R/(tR+1-t)\), by bounding
the discarded mean from below by the selected mean divided by R.
At \(t\ge15/16\) the bound above follows using unrounded R. Summing
expected counts uses only linearity of expectation. This supplies
no independent calibration of the prime rate or probability of at
least one prime.

## The training exponent has a special identity

This calculation samples prime and root pairs \((q,z)\), where q is
prime, \(q\equiv1\bmod A\), \(A=2L\) a fixed power of two, and z
ranges over **all** roots of \(z^L=-1\bmod q\). The first sign is
always \((z/q)=\delta\). For \(L=4\) the product of the other three
signs is always positive, since
\((z-1)(z+1)(z^2+1)=-2\bmod q\) and \(q\equiv1\bmod8\).

For every \(L\ge8\) all sixteen patterns have limiting frequency
1/16 among these pairs ordered by q. To prove it put
\(E=\mathbb Q(\zeta)\), \(\zeta=\exp(2\pi i/A)\). The square classes
of \(\zeta,1-\zeta,1+\zeta,1+\zeta^2\) in E are independent.
At the unique prime above two, normalize the valuation of \(1-\zeta\)
to one. The other two nonunit valuations are one and two, since
\(1+\zeta\) is conjugate to \(1-\zeta\), and \(1+\zeta^2\) is
conjugate to \(1-\zeta^2=(1-\zeta)(1+\zeta)\). Thus any square
relation uses both \(1-\zeta\) and \(1+\zeta\) or neither.

Write \(\theta=2\pi/A\). The possible remaining factors are
\[
 1-\zeta^2=-i\zeta(2\sin\theta),\qquad
 1+\zeta^2=\zeta(2\cos\theta).
\]
Here \(-i\) is a square in E. The square class of \(\zeta\) also
has the totally positive real representative
\(2+\zeta+\zeta^{-1}=(1+\zeta)^2/\zeta\).
A nonzero real element of E which is a square in E has constant
sign over its real-subfield embeddings. Indeed a square root y
has \(\bar y=\pm y\), and all automorphisms commute with complex
conjugation, so every image of y is real or every image is purely
imaginary. The four automorphisms of exponents \(1+jA/4\),
\(0\le j<4\), fix i and carry the sine and cosine to their values
at \(\theta+j\pi/2\). All four sign pairs occur. Already at order
16 the exponents are 1, 5, 9, 13. Any nonempty product of the two
real factors with exponents zero or one therefore has mixed signs,
which a totally positive factor cannot change. The only potential
relation left is \(\zeta\) itself, whose square root would generate
the strictly larger field of \(2A\)-th roots. This proves independence.

Adjoining the four square roots gives an elementary abelian extension
of degree 16 by Kummer theory. Chebotarev over E assigns each of its
sixteen elements frequency 1/16 among prime ideals of E. Ideals of
residue degree greater than one have density zero, since their
rational primes are at most the square root of the norm bound and
the degree of E is fixed. Each unramified degree-one prime ideal
corresponds to one such pair \((q,z)\) by reduction of \(\zeta\).
Frobenius acts on the four square roots by the four quadratic signs,
using that minus one is a square modulo q. Thus the neighbor signs
are asymptotically uniform even after fixing parity. This is a
limiting distribution over changing roots and primes. It gives no
finite error estimate on a fixed B.

## Reproduction

From the project root run the Python block with the [single-thread
offline prefix](gfn_sign_tail.md#recovering-sharp-endpoints-and-rational-primes)
and a dash in place of the filename. The M4 run used .17 CPU and
.19 elapsed seconds, peak RSS 34,734,080 bytes. Both passes together
used .38 CPU seconds. The CRT check covered 54,144 reduced classes.
At orders 8, 16, 32 and 64 the check covered 532, 528, 528 and 512
root incidences through 4,095, observing 8, 16, 16 and 16 distinct
tuples. These counts test identities and occurrence only.

~~~python
from collections import Counter
from math import gcd, isqrt

from flint import arb, ctx
from gmpy2 import jacobi


def signs(b, modulus):
    return tuple(int(jacobi(a, modulus)) for a in (b, b-1, b+1, b*b+1))


for b, d, size, phi in ((6, 3885, 16, 1728), (24, 39813, 8, 25344)):
    for parity in (0, 1):
        counts = Counter()
        for k in range(d):
            n = 1+16*parity+32*k
            if gcd(n, d) != 1:
                continue
            if b == 24 and n % 5 == 0:
                n += 32*d
            s = signs(b, n)
            assert 0 not in s and (b != 24 or s[2] == 1)
            counts[s] += 1
        assert len(counts) == size and set(counts.values()) == {phi//size}
    print("Base, patterns, frequency per parity", b, size, phi//size)


for order in (8, 16, 32, 64):
    patterns = Counter()
    for q in range(1+order, 4096, order):
        if any(q % j == 0 for j in range(3, isqrt(q)+1, 2)):
            continue
        for z in range(2, q):
            if pow(z, order//2, q) == q-1:
                s = signs(z, q)
                assert s[0] == (-1)**((q-1)//order)
                if order == 8:
                    assert s[1]*s[2]*s[3] == 1
                patterns[s] += 1
    print("Order, root incidences, patterns", order, sum(patterns.values()), len(patterns))
    assert len(patterns) == (8 if order == 8 else 16)


ctx.prec = 160
a = 1 << 24
k = 13 << 56
x = arb(a*k)
y = arb(2)**256
h = arb(1)/10**6
t = arb(40_000_000)
log2 = arb(2).log()
assert (221*log2-arb.pi().log()+(arb(3)/2).log())/2+arb("1.2") < 80
low = 240*(2*arb(2).sqrt()).atan()
high = (80+log2/2)*t.log()+t.log()**2/4
c = (low+high)/(h*t/2).atan()
assert c < 1180
zeros = sum(a/(2*z.log())*(c/z.sqrt()+1/(z*(1-z**-2))) for z in (x, y))
strips = h.exp()-1+a/x
powers = a/x+1/x.sqrt()+3*a/(2*x.root(3)**2)
single = zeros+strips+powers+a/x
budget = 15*single+arb(34)/(k-1)
ratio = (2*budget).exp()
retained = 16*ratio/(15*ratio+1)
assert single < arb(".000043651") and budget < arb(".000654763")
assert ratio < arb("1.001311") and retained < arb("1.000082")
print("C, one character, log bound, ratio, retained", *(v.str(15) for v in
      (c, single, budget, ratio, retained)))
~~~
