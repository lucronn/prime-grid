# Bounded rows across the positive shell

Fix a slope, an interior slot and a complete block as in the
[wheel sampler](prime_norm_wheel_sampler.md). Put
\[
 Q(x,y)=4x^2+3y^2,\quad m=2^wW,\quad W=3z,\quad G=m/96,\quad
 U=2^{\lceil\log_2\sqrt{N+mG}\rceil}.
\]
The positive shell is \(N\le Q<N+mG,\ x,y>0\).
Here \(w=111070072,\ k=166096420\). The wheel bounds give
\[
 2^{k-457}\le m<2^{k-456},\qquad 2^{k-14}<U\le 2^{k+1}.
\]
Indeed \(N>2^{2k-27}\), and the outer arc has both coordinate
intercepts below \(2^k\). In particular \(m<U\).

## Choosing the spacing

Use the [odd direction](prime_norm_direction.md) at \(s=256\),
with \(H=(a,b)\), \(V=\|H\|_\infty\). It has odd coordinates,
a complement of determinant \(z\) in the odd kernel, and
\[
               2^{-256}\sqrt z<V<2^{258}\sqrt z.
\]
The probability of missing these length bounds is below
\(2^{-237}\) per independent odd conic draw. Set \(F=2^qW\),
\(S=2^{q-2}z\) and choose the largest integer \(q\) with
\[
            64\le\frac{UV}{4FS}=\frac{UV}{2^{2q}Wz}<256.   \tag{1}
\]
The upper inequality follows by maximality. In particular
\(41000000<q<42000000\) using
\(2^{55025889}<z<2^{55025891}\). Choose the dyadic conic
slope for this \(q\) as in the [section construction](prime_norm_sections.md).
Both the choice of \(q\) and the aligned coarse pair can
precede the requested residue.

For a request \(c\bmod 2^r z\) with \(0\le r\le w-5\),
the raw linear equation after the forced low offset has
modulus \(S\). As the two derivatives are jointly primitive,
it has an affine solution for every right hand side. In
physical coordinates its points meet
\[
                  Q(x,y)=N+mc\bmod 8FS .
\]
Indeed the quadratic coefficient after dividing by \(8F\)
is \(F/2=6S\). If \(B\) is the odd-kernel complement, write
\(C=2^{q-2}B\), so \(\det(H,C)=S\). From one physical
solution all points in this linear stage have the form
\[
 (x,y)=(X_0,Y_0)+j(F C_1,4F C_2)+t(Fa,4Fb),
                      \qquad j,t\in\mathbb Z .             \tag{2}
\]
Changing \(C\) by an integer multiple of \(H\) merely
shifts the origin within each row.

The projection \(P(x,y)=4bx-ay\) is constant along a row
and changes by \(-4FS\) between successive rows. This
spacing holds for every request. Round up the side of
\([0,U)^2\) to a multiple of \(4F\). The range of \(P\) on
this padded square has length at most \(5V(U+4F)\), giving
\[
 \frac{5V(U+4F)}{4FS}<1280+5V/S<1281.
\]
Thus at most **1,282 rows** need examination, including
empty rows. Each line meets the positive shell in at most
two intervals, since the outer sublevel set is convex and
one inner interval is removed. There are fewer than
\(2^{12}\) clips in all.

## A long section for every affine translate

Let \(R=\sqrt{N+mG/2}>U/(2\sqrt2)\). Consider the middle arc
\[
 (x,y)=R(\cos\theta/2,\sin\theta/\sqrt3),\qquad
                    \pi/12\le\theta\le5\pi/12 .
\]
Its projection is a sinusoid of amplitude
\(R\sqrt{4b^2+a^2/3}\ge RV/\sqrt3\). On any interval of
length \(\pi/3\), a sinusoid of unit amplitude has range at
least \(1-\cos(\pi/6)\). If the interval contains an
extremum, one endpoint is at least \(\pi/6\) from it.
Otherwise the sinusoid is monotone and the endpoint
difference is at least \(1-\cos(\pi/3)\).
Consequently the projection range has length at least
\[
       (1-\sqrt3/2)\frac{RV}{\sqrt3}>\frac{UV}{64}\ge4FS .
\]
Every translate in (2) therefore has an integer row \(j\)
passing through a point of this arc at some **real** \(t_0\).

Put
\[
                        L=\frac{m^2}{2^{12}UFV}.
\]
For \(|t-t_0|\le L\), the displacement has \(Q\)-norm
square root at most \(\sqrt{52}\,FVL\). The change in \(Q\)
is at most
\[
 2\sqrt{52}\,UFVL+52(FVL)^2
 \le m^2\left(\frac{2\sqrt{52}}{2^{12}}+
                       \frac{52}{2^{24}}\right)
 <m^2/192=mG/2 .
\]
Both coordinates on the trimmed arc exceed \(U/25\),
and each moves at most \(4FVL\le U/1024\). Thus the entire
closed interval of length \(2L\) stays within the positive
shell. The argument uses a real intersection only to prove
existence. The integer computation below finds the clips
without trigonometric evaluation.

## Integer clips and exact address queries

For one integer row origin \((X,Y)\), put
\[
 A=a^2+12b^2,\quad P=4bX-aY,\quad
 A_0=4F^2A,\quad B_0=8F(aX+3bY).
\]
The physical norm is \(A_0t^2+B_0t+Q(X,Y)\). For any
integer level \(Z\), the discriminant is
\[
   \Delta(Z)=B_0^2-4A_0(Q(X,Y)-Z)=16F^2(AZ-3P^2).
\]
A negative discriminant gives an empty sublevel set.
Otherwise put \(e=\lfloor\sqrt{\Delta(Z)}\rfloor\). The
integer interval for norm at most \(Z\) is
\[
 \left[\left\lceil\frac{-B_0-e}{2A_0}\right\rceil,
       \left\lfloor\frac{-B_0+e}{2A_0}\right\rfloor\right].
\]
Use \(Z=N+mG-1\), subtract the interval for \(Z=N-1\),
and impose \(1\le x,y<U\) using the signed linear steps
in (2). This removes any padding and keeps the inner edge.

On that row the rest of the requested congruence is
\[
 6A t^2+\frac{aX+3bY}{S}t+
       \frac{Q(X,Y)-N-mc}{8FS}=0\bmod D_r,\qquad
 D_r=\frac{m2^rz}{8FS}=2^{w+r-2q-1}.                       \tag{3}
\]
The linear coefficient is odd by alignment and the leading
coefficient is even. Differences of values are differences
of parameters times odd integers. Hence there is one root
\(\tau\bmod D_r\), obtained from the root modulo two by
precision doubling. An inclusive integer clip \([l,u]\)
contributes exactly
\[
 \left\lfloor\frac{u-\tau}{D_r}\right\rfloor-
 \left\lfloor\frac{l-1-\tau}{D_r}\right\rfloor .             \tag{4}
\]
The sum gives the exact count in this coarse class.
Choosing a uniform rank in the sum and inverting (4)
selects a point uniformly in that class, including the
effects of the short clips. No rejection of whole rows
is required.

For a **full** address \(0\le c<G\), set \(r=w-5\).
Then \(2^r z=G\) and \(D_r=mG/(8FS)=2^{2w-2q-6}\).
The shell contains only one possible norm in this
congruence class, \(Z=N+mc\). In fact
\(FD_r=m\,2^{w-q-6}>U\). Since \(a\) is nonzero, at
most one point on each row survives. An independent
integer count tests whether \(\Delta(Z)\) is a nonnegative
perfect square and retains the distinct integral values
\((-B_0\pm\sqrt{\Delta(Z)})/(2A_0)\) in the clips.
The full query requires at most 1,282 root solves with
28 precision doublings each, or one equality discriminant
per row instead. The count can be zero. Other coarse
classes can contribute to the same address.

## Longitudinal margin and sieve cost

Each request has at least \(\lfloor2L/D_r\rfloor\) hits
from the long segment alone. Using \(q\) from (1) gives
\[
 \begin{aligned}
 \log_2(L/D_r)
  &=w-r+q-11+\log_2 W-\log_2(UV)\\
  &>w-r-15+\tfrac12\log_2 3-\tfrac12\log_2(UV)\\
  &>14265245-r .
 \end{aligned}                                             \tag{5}
\]
The last step uses \(\log_2 U\le k+1\) and
\(\log_2 V<258+55025891/2\). For \(r\le14265245\) this
ensures at least \(L/D_r\) hits. Even after charging all
clips, their number divided by the total point count is
below \(2^{-E}\) with \(E=14265233-r\).

| \(r\) | Lower exponent for \(L/D_r\) | \(E\) | Independent high address bits |
| ---: | ---: | ---: | ---: |
| 14,263,908 | 1,337 | 1,325 | 96,806,159 |
| 14,264,336 | 909 | 897 | 96,805,731 |
| 14,264,900 | 345 | 333 | 96,805,167 |

For these rows (3) needs 26 precision doublings from one
bit. These are counts of operations on large integers.
They exclude coarse construction and the clip arithmetic.

Use the [split-prime sieve](prime_norm_sections_sieve.md)
on each clipped progression. Its proof uses only the odd
projection, the primitive odd-kernel direction, and upper
bounds on the coordinates and the length of the direction.
Actual shell points have both coordinates below \(2^k\),
so the same one-root loss estimate applies. With the
\(2^{28}\) cutoff this loss is below \(1.40\), since
\[
 \frac{28}{21}
 \frac{1+1/(2(28\log2)^2)}{1-1/(2(21\log2)^2)}
 \exp\left(2^{-21}+\frac{2^{28}}{28(2^{28}-1)}\right)<1.40 .
\]
Here \(\log_2(A|P|)<2^{28}\), so at most \(2^{28}/28\)
of its distinct prime divisors exceed \(2^{28}\).
For a uniform point at a fixed passing request the prime
fraction is at most
\[
 \frac{29\cdot1.40}{1.1157479383\,(y\log 2-1/L_\chi)}
       +2^{2y-E}(1+y\log2)^2,\qquad
 L_\chi=\frac{\pi}{3\sqrt3}.
\]
Taking \(y=425\) gives less than .125 through
\(r=14264336\). Taking \(y=150\) at \(r=14264900\) gives
less than .357. The high-bit column counts completions
of a prescribed address residue in a complete block.
The geometric guarantee alone leaves the point distribution
over those completions unresolved.

At a fixed passing odd residue the dyadic requests have
identical clips, since incrementing \(c\) by \(z\) changes
the constant in (3) by \(-D_0\). Each clip's count changes
by at most one across requests. Thus choosing the dyadic
request uniformly and then a uniform point differs in
total variation by at most \(2^{-E}\) from choosing a
uniform point in their union. Indeed the latter weights
each request by its count, and the range of the counts
is at most the number of clips. The union has period
\(D_0\) and margin \(E+r\). This comparison requires
the same aligned class across dyadic requests.
