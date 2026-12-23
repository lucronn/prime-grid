# Generating an anchor together with a partial norm witness

Fix a legal slope, slot and complete block as in the
[point sampler](prime_norm_wheel_sampler.md). Put
\[
 w=111070072,\quad z=W/3<2^{55025891},\quad m=2^wW,\quad
 G=m/96=2^{w-5}z,\quad Q=2^r z .
\]
Take \(r=28020000\) or \(28020530\). Draw a positive point in
the sampler's full tiles, rejecting failed guards. With \(N\)
the first label in the block, set
\[
 P(x,y)=4x^2+3y^2,\qquad d=(P(x,y)-N)/m,\qquad c=d\bmod Q .
\]
Return the point and the anchor at block offset \(c+Qb\), with
\(b\) independently uniform on \([0,G/Q)\). Both guards depend
only on \(c\bmod z\). The anchor law is within \(2^{-194}\) in
total variation of uniform passing anchors in this block.
The point witnesses the congruence modulo \(mQ\). It equals
the returned label in norm with probability exactly
\(2^{-(w-5-r)}\), respectively \(2^{-83050067}\) and
\(2^{-83049537}\). The draw uses the original sampler and a
remainder, random high bits and reconstruction. The Fourier
sums below are only for the proof.

## Frequency bound on one tile

Let \(J(c)\) count points of a fixed full tile of side
\(C=m/2^{640}\) satisfying \(P=N+mc\bmod M\), where
\[
 M=mQ,\quad t=(w+r)/2,\quad F=2^t W,\quad L=M/F=2^t z .
\]
Thus \(F^2=3M,\ 2F\mid m,\ Q\mid L/2\). Write \(e_D(a)=
\exp(2\pi\mathrm i a/D)\) and use the normalized transform
\(\widehat J(s)=Q^{-1}\sum_c J(c)e_Q(-sc)\).
The tile intervals inject modulo \(M\). Expand their indicators
in \(e_M(ux),e_M(vy)\) with respective coefficients \(A_u,B_v\).
For centered frequencies,
\[
 |A_u|\le\min(C/M,1/(2|u|)),\qquad
 \sum_{u\equiv a\bmod Q}|A_u|<2^{30}/Q ,
\]
using \(C/M\) at zero. Indeed the two nearest terms cost at
most \(2/Q\) and the rest at most \((1+\log m)/Q\) by spacing.
The same bounds hold for \(B_v\).

Split \(x=x_0+FU,\ y=y_0+FV\) with the base pair modulo \(F\)
satisfying \(P(x_0,y_0)=N\bmod 2F\). The offsets modulo \(L\)
obey
\[
 4x_0 U+3y_0 V =
 \frac{N-P(x_0,y_0)}{2F}+\frac{m}{2F}c \pmod{L/2}.
\]
The coefficients are jointly primitive by the unit norm at
odd primes of \(z\) and odd \(y_0\). This map is onto, with
kernel size \(2L\). The sum of \(e_L(uU+vV)\) on the fiber
vanishes unless
\[
 (u,v)=\tau(8x_0,6y_0)\pmod L .
\]
Indeed these are the \(L/2\) different characters pulled back
from the quotient. The surviving term has magnitude \(2L\)
and its dependence on \(c\) is \(e_Q(\tau c)\). Thus
\(\tau\bmod L/2\) is unique for this base pair and must reduce
to \(s\bmod Q\).

Suppose \(2^r\nmid s\). Put \(g=(s,Q)\), \(j=v_2(s)<r\).
Two bounds control the sum.

* For fixed \(u,v,s\), at most \(1024g\) base pairs contribute.
  At primes of \(z\) outside \(s\) both coordinates are fixed.
  At primes \(p\mid (z,s)\) allow all \(p-\chi_{-3}(p)\)
  conic points. Including six choices at three, the odd
  count is at most \(6(29/3)g/2^j\), since
  \(z/\varphi(z)=m/(3\varphi(m))<29/3\).
  Dyadically \(v_2(u)=j+3,\ v_2(v)=j+1\). The relation
  \(4x_0v=3y_0u\bmod 2^t\) fixes \(x_0/y_0\bmod 2^{t-j-3}\).
  Each of its \(2^{j+3}\) extensions \(\rho\bmod 2^t\)
  admits at most two projected roots \(y_0\bmod 2^t\) of
  \((4\rho^2+3)y_0^2=N\bmod 2^{t+1}\). This gives the claim.
* At fixed \(s\), fewer than \(20Q/g\) pairs of frequency
  residues modulo \(Q\) can occur. After division by \(g\)
  they are images of the base conic under
  \((s/g)(8x_0,6y_0)\bmod Q/g\). At \(2^a\Vert Q/g\)
  there are at most \(2\cdot 2^a\) conic points by choosing
  odd \(x_0\) and allowing four square roots. The odd factors
  together cost at most \(29/3\) times their modulus.

Combining the two bounds with the interval sums gives
\[
 |\widehat J(s)|\le
 2L(1024g)(20Q/g)(2^{30}/Q)^2 < 2^{76}L/Q .
\]

## Conditioning and normalization

The modes with \(2^r\mid s\) give exactly the average \(J_0(c)\)
over dyadic suffixes at fixed \(c\bmod z\). Its value is the
[mixed tile count at zero extra bits](prime_norm_wheel_mixed.md)
divided by \(2^r\). Thus \(J_0(c)\) differs relatively by less
than \(2^{-198}\) from \(D=4\mathcal G C^2/M\), where
\(\mathcal G=\prod_{p\mid z}(1-\chi_{-3}(p)/p)>3/29\).
Parseval on the other modes gives
\[
 \frac{(\mathbb E_c |J(c)-J_0(c)|^2)^{1/2}}{D}
 <\frac{2^{76} L}{\sqrt Q\,D}
 <2^{1360}\frac{Q}{\sqrt m}<2^{r-28020731}.
\]
Here \(L=\sqrt{M/3}\). The last bound is below \(2^{-731}\)
or \(2^{-201}\), respectively. These are averages over
suffixes. An externally specified suffix can be exceptional.

By Cauchy–Schwarz the mean absolute deviation relative to
\(D\) is below \(2^{-197}\). Summing full tiles preserves
this relative bound by the triangle inequality. Restricting
to the [passing fraction](prime_scalar_bands.md) above .803
raises it to at most \(\delta=2^{-196}\). Normalizing the
counts costs at most \(\delta/(1-\delta)<2^{-195}\) in
variation from uniform passing suffixes. With ideal uniform
interior points the witness conditional on an occupied suffix
is uniform among its interior points.

The original sampler's \(2^{-237}\) mean relative class error
gives variation below \(2^{-235}\) from uniform **interior**
points before guards, including empty-class restarts. Conditioning
on guard acceptance above .779 costs less than a factor three.
Projecting to \(c\) and adjoining independent \(b\) cannot
increase variation, proving the stated \(2^{-194}\) bound.
The interior law suffices for this anchor marginal. For the
witness compared with points of the entire passing shell the
original \(2^{-160}\) bound includes the omitted boundary.
Recovering the parity at the returned address or constructing
a witness for a supplied fine suffix remains open.
