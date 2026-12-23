# Centered prime and false-mark counts with a wheel in both strides

## Law and estimates · 2026-12-19

Let \(K=166490646,\ d=111490646,\ D=2^d,\ T=2^K\).
In \(\mathbb Z[\sqrt2]\) the odd split primes are
\(p=\pm1\bmod8\), and the inert ones are
\(p=\pm3\bmod8\). Put
\[
\begin{aligned}
 M&=\prod_{\substack{p\le65536\\p\ {\rm split}}}p
          \prod_{\substack{5\le p\le1024\\p\ {\rm inert}}}p,\\
 \delta&=\prod_{\substack{p\le65536\\p\ {\rm split}}}(1-1/p)^2
          \prod_{\substack{5\le p\le1024\\p\ {\rm inert}}}(1-1/p^2),\\
 T'&=M2^{K-\lceil\log_2 M\rceil},\qquad X={T'}^2,\qquad
 R'=T'/q,\qquad C'=3T'/(4B).
\end{aligned}
\]
Use \(q=2^s,\ B=2^b\) with nonnegative \(s,b\).
The bounds below hold for \(s+b\le48\), including
the [centered packet widths](quadratic_line_radius_strip_singular_grid_cmspinoddeispacket.md).
Use the [grid law](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
at \(T'\) conditioned on \((2y_0^2-x_0^2,M)=1\).
Apply the selector at three and the centered real
cuts with \(X\). Let \(Z\) count prime positions
and \(F\) count composite positions with an odd
reflected coefficient. Under Dirichlet GRH,
\[
\boxed{\begin{aligned}
\mathbb E Z &\ge
    (1-2^{-256})\frac{7qB}{4\delta(2K)\log2},\\
\mathbb E F &\le
    \frac{7qB\cdot .00000354}{4\delta(2K-325)\log2}
        +2^{-96}.
\end{aligned}}                                                    \tag{1}
\]
The probability that any prime position fails the
trace-four proof distance test is below \(2^{-220}\)
unconditionally. The credited progression has more
than \(2^{221490615}\) distinct primes under the same
GRH hypothesis. The factors \(1/\delta\) in (1)
come from exact population sizes.

## The population

The odd number \(M>1\) gives \(T/2<T'<T\).
Even \(M\le65536^{65536}\) leaves more than
\(d+50\) binary powers in \(T'\). Thus both
strides are multiples of \(DM\), and \(3D M\mid C'\).
Choose even \(3\nmid y_0\) in \([T'/4,T'/4+C')\),
and choose \(0\le x_0<R'\) with \(x_0=1\bmod4\)
and \(x_0^2=1+2y_0^2-D\bmod 2D\). As in the
[centered count](quadratic_line_radius_strip_singular_grid_cmspinoddeislocal.md),
there is one permitted class of \(x_0\bmod D\)
for each \(y_0\bmod 3D\). Each admissible residue
of \(y_0\bmod 3D\) has \(T'/(4BD)\) lifts, and
each root has \(T'/(qD)\) lifts. Both lengths are
multiples of \(M\). The two coordinates are
therefore jointly uniform modulo \(M\) before
the wheel condition. At a split prime the two
distinct linear factors must both be nonzero.
At an inert prime the only disallowed pair is
the origin. CRT gives the exact grid count
\[
                          H=\delta X/(4DqB).
\]
Every position on an accepted grid passes the
wheel because both strides are multiples of \(M\).

For error bounds it suffices that \(\delta>2^{-8}\).
The inert product is at least the telescoping
product over all integers from five, equal to
\(4/5\). Use \(-\log(1-1/p)\le1/(p-1)\).
For the split product the sum of \(1/(p-1)\)
is at most
\[
 \sum_{j=1}^{8192}\left(\frac1{8j}+\frac1{8j-2}\right)
 \le \frac{1+\log8192}{4}+\frac1{12},
\]
since the difference of the two fractions is
at most \(1/(24j^2)\). Twice the last bound plus
\(1/4\) is below \(8\log2\).

## Prime supply and the real endpoints

At \(y=y_0+C'j,\ x=x_0+R'i\), take \(0\le j<B\),
\(3\nmid x,\ |x|<y,\ X/8\le N=2y^2-x^2<X\).
These imply \(-q\le i<q\). Every retained \(N\)
is in the unique reduced class
\[
           c_0=D-1\bmod 2D,\qquad c_0=1\bmod3
                      \quad\text{modulo }6D .
\]
In particular \(N=7\bmod24\), and \((N+1)/D\)
is odd. All these labels exceed \(2^{2K-5}\),
which exceeds \(10^{99999999}\) by
\(\log_{10}2>.301029995\). Both endpoints
\(X/8,X\) are even integers.

Every prime \(P\) in this interval and class
occurs exactly once. It splits, and the two
prime ideals have generators of norm \(-P\)
positive in the first embedding. This uses the
norm-Euclidean ring and the unit of norm \(-1\).
Reduce by powers of \((1+\sqrt2)^2\) into
\[
  (1+\sqrt2)^{-1}<(x+y\sqrt2)/\sqrt P<1+\sqrt2 .
\]
The condition is \(|x|<y\). Equality would give
a square norm. Negative conjugation interchanges
the two representatives \((x,y),(-x,y)\).
Their norm congruences force even \(y\), odd
\(x\) and both coordinates nonzero modulo three.
One sign has \(x=1\bmod4\). Now
\(\sqrt{P/2}\le y<\sqrt P\) puts the height
in \([T'/4,T')\). The band and Euclidean division
by \(R'\) give its unique grid and indices,
including negative signed positions. Every such
prime exceeds all wheel primes. Thus the wheel
retains this entire progression in the new interval.

Apply the [explicit cyclotomic estimate](quadratic_line_radius_strip_grh.md)
to the reduced class modulo \(6D\) with
\(\varphi(6D)=2D\). Dirichlet GRH supplies its
zeta hypothesis. The endpoint error is below
\(\sqrt X\log X\) at either endpoint, also for
both endpoints divided by \(n^2,\ n\le2^{160}\)
below. Indeed there \(\log z>(2K-325)\log2\),
\(\log(6D)<\log z\), and the bracket in the
explicit bound is less than \(\log z\).
The main prime count is at least
\(7X/(16D\log X)\). The two errors relative to
this are at most
\[
     \frac{32D(\log X)^2}{7\sqrt X}<2^{-256}
\]
using \(D/\sqrt X<2^{-54999999}\).
Divide by \(H\) and use \(\log X<2K\log2\)
to get (1). For the absolute supply, use
\(X>2^{2K-2}\) and
\[
 (1-2^{-256})\,7\cdot2^{29}/16
                 >2K\cdot .694>2K\log2 .
\]
The resulting count exceeds
\(2^{2K-d-31}=2^{221490615}\).

## Square cofactors and tails

The [reflected product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
on these slots has parity \(\tau_F((x+y\sqrt2))/2\).
An odd mark has exactly one prime ideal to an
odd exponent. Since \(N\) is nonsquare, that
prime ideal must have rational prime norm \(P\).
Write
\[
      (x+y\sqrt2)=\mathfrak p\,\mathfrak a^2,\qquad
      N=P n^2,\qquad n=\mathrm N\mathfrak a .
\]
For composite \(N\) one has \(n>1\) and \((Pn,6M)=1\).
If \(a_n\) counts ideals of norm \(n\), the at
most \(2a_n\) products at fixed \(P,n\) pair by
conjugation. None is fixed because of the unique
odd ideal exponent above a split prime. Centering
and the sign select at most \(a_n\) positions.
This includes common factors of \(x,y\) and
the possibility \(P\mid n\).

For \(1<n\le L=2^{160}\) the prime lies in
\([X/(8n^2),X/n^2)\) in the reduced class
\(c_0 n^{-2}\bmod6D\). Any integral endpoint
is even since \(n\) is odd. Use the upper on
the logarithmic integral with denominator
\((2K-325)\log2\). The total endpoint error
after dividing by \(H\) is at most
\(2L^2\sqrt X\log X/H<2^{-256}\), since
\(\sum_{n\le L} a_n\le\sum_{n\le L}\tau(n)\le L^2\).
Extending the main cofactor sum through infinity
costs the product
\[
  1+C_F=\prod_{\substack{p>65536\\p\ {\rm split}}}
            (1-p^{-2})^{-2}
       \prod_{\substack{p>1024\\p\ {\rm inert}}}(1-p^{-4})^{-1}.
\]
In particular a remaining inert prime contributes
first at the square of that prime in \(n\).

For \(U=65536\), cover the split primes in
each block of 840 integers above \(U\) by the 96 classes
\(\pm1\bmod8\) prime to \(3,5,7\), counting
all integers in those classes. The count is
\(2\cdot2\cdot4\cdot6\) by CRT. For \(V=1024\)
take the two inert classes per block of eight.
Use \(-\log(1-p^{-j})\le1/(p^j-1)\le(p-1)^{-j}\)
and bound each decreasing series by its initial
term plus the integral. Then
\[
 \log(1+C_F)
 \le192\left(U^{-2}+\frac1{840U}\right)
      +2\left(V^{-4}+\frac1{24V^3}\right)
 <.000003533 .
\]
Bounding \(\exp(t)-1\le t/(1-t)\) gives
\(C_F<.00000354\).

For \(n>L\) charge \(X/(6Dn^2)+1\) integers
per reduced class, up to \(n<T'\). Partial
summation with \(\sum_{n\le t}\tau(n)\le t(1+\log t)\)
gives
\[
    \sum_{n>L}\tau(n)/n^2
      \le 2(2+\log L)/L<2^{-152}.
\]
Thus the full tail divided by the population,
including the preceding endpoint errors, costs
at most
\[
   \frac{4qB}{\delta}
     \left(\frac{2^{-152}}6+\frac D{T'}(1+\log T')\right)
         +2^{-256}<2^{-96}.
\]
Here \(qB/\delta<2^{56}\). This proves the
second line of (1).

## Certificate and exceptional positions

Write \(c=(N+1)/D\). Require
\(\|c\|_D>(c-1)/(D-1)\), where the left side
is distance from the nearest multiple of \(D\).
The [trace-four criterion](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
uses \(V_0=2,\ V_1=4,\ V_{j+1}=4V_j-V_{j-1}\)
and the test \(V_{(N+1)/4}=0\bmod N\).
For a prime, \(N=7\bmod24\) gives
\((3/N)=-1,\ (2/N)=1\). Frobenius interchanges
the two roots \(\alpha,\alpha^{-1}\) of
\(t^2-4t+1\). From \((\alpha+1)^2=6\alpha\)
one gets \(\alpha^{(N+1)/2}=-1\), hence the
claimed zero. Conversely zero forces the
root order modulo every prime divisor to have
exact two-part \(D\), since \(c\) is odd.
Those divisors are all \(\pm1\bmod D\), with
at least one minus sign. A composite would have
a factorization \((Df-1)(Dg+1)\) with \(f,g>0\)
and \(c=Dfg+f-g\), contradicting the distance
test by \(|f-g|<\max(f,g)\le(c-1)/(D-1)\).
The previous upper bit length \(2K+3\) and
the 86.06894–109.21294 modeled T4-days for a
proof and independent replay still cover these
smaller inputs.

There are no out-of-window labels in the centered
read. A failed distance test requires \(c\le X/D\)
and \(\|c\|_D\le 2X/D^2\). By prime uniqueness
the probability that any prime on a draw fails
is at most
\[
 \frac{(X/D^2+1)(4X/D^2+1)}H
     <\frac{40qB X}{\delta D^3}<2^{-220},
\]
since \(2K-3d=-1490646\). Composite marks are
already charged to \(F\). No independence of
slots or of the proof exceptions was used.
These are paper estimates. There was no timed
work or trial at production size.
