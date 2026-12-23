# Removing aliases by splitting one real coordinate

## Protocol · 2026-12-19

Extend the two-rectangle observation in the
[alias calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryalias.md) to
all the [affine levels](quadratic_line_radius_strip_singular_grid_cmspinoddeisaffinecover.md).
Split the first positive square coordinate into
\(r\) equal intervals in its scaled square and retain
a different interval of the second coordinate per
piece. Seek the best possible high period on the
continuous real band among all covers by \(r\)
axis-aligned rectangles. Allow periods divisible
by three by using an integer quotient for the
triangular correction. Use active-only ranks.

For \(r=1,2,4,8,16\), both forms and every affine
level, test the real enclosure and cyclic product
on all 1,344 grids from the three preceding shapes.
Independently enumerate half-divisor parity.
Check both zero and nonzero outputs. Reduce the
chosen period by one when positive, drop the
remainder at three and drop the triangular quotient
as negative controls. Require all controls to fail
somewhere. Include periods divisible by three and
the case of one high coefficient. Stop on any
disagreement. Use one small low-priority run.

## Period for any number of rectangles

Write \(q=2^s,\ 0\le h<s,\ D_c=2^h,\ Q_c=q/D_c\)
and \(R=Q_c^2\). With \(J=T'/(4q),\ L=2J^2,\ A=X/8=Lq^2\)
put \(B_0=2LD_c^2\), so \(B_0 R=2A=X/4\).
After removing \(3\mid u\) the two positive odd
summands \(cu^2,c'v^2\), with \((c,c')=(1,6)\)
or \((4,3)\), have residues \(c,c'\) modulo 24.
Use exponents \((cu^2-c)/24,(c'v^2-c')/24\).
Folding the low index at \(B_0\) and the high
index at \(P\) gives a separation of
\[
             d_*=\frac{24B_0P}{X}=\frac{6P}{R}
\]
in units of the full real interval.

For \(a=cu^2/X,\ b=c'v^2/X\) and each \(0\le i<r\),
take a separate product on the rectangle
\[
  \frac ir\le a<\frac{i+1}r,\qquad
  \max\left(0,\frac18-\frac{i+1}r\right)\le b<1-\frac ir .
\]
Each pair with \(1/8\le a+b<1\) remains exactly
once. Every retained pair satisfies
\(1/8-1/r\le a+b<1+1/r\), so its sum differs
from any requested norm scaled by \(X\) by strictly
less than \(7/8+1/r\). Thus an alias-free choice is
\[
               \boxed{P=\left\lceil
                        \frac{R(7r+8)}{48r}\right\rceil .}       \tag{1}
\]
This is an integer-count identity, including when
several pairs share an exponent. It permits the
[second-pair stopping rule](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied.md)
if the two witnesses are sought across the disjoint
rectangles together.

This bound is sharp for a cover of the continuous
nonnegative band by \(r\) axis-aligned rectangles
where every retained sum must avoid all nonzero
aliases of every target. First \(d_*\ge7/8\) since
otherwise two target values already differ by
\(d_*\). Intersect each rectangle with the line
\(a+b=1-\epsilon\) for small positive \(\epsilon\).
If it contains two points separated horizontally
by \(\Delta\), the cross corner and the segment
to it give all sums from \(1-\epsilon\) through
\(1-\epsilon+\Delta\). Reaching \(1/8+d_*\) gives
a forbidden alias. Hence each intersection has
horizontal length at most \(d_*-7/8+\epsilon\).
The total must cover length \(1-\epsilon\).
Letting \(\epsilon\) tend to zero gives
\(d_*\ge 7/8+1/r\). Arithmetic supports, restricted
address lists or cancellation might permit a
different bound.

## Dividing at three for every period

For \(j=t+D_c n,\ 0\le t<D_c\) let
\(g_t(j)=(2t+D_c)j-t(t+D_c)\). Use the origin
\(b_0=x_0-T'\) or \(x_0\) and write
\[
  m_{\rm lin}=\frac{2y^2-b_0^2-7}{8}-Jb_0j-Lg_t(j),
  \qquad
  \frac{N-7}{8}=m_{\rm lin}-B_0 T_n,\qquad T_n=\binom n2 .
\]
Write \(T_n=3u_n+e_n\), with \(e_n=0\) or \(1\).
At every active position \(N=7\bmod24\), so
\[
       f=\frac{m_{\rm lin}-B_0e_n}{3}\in\mathbb Z,\qquad
             \frac{N-7}{24}=f-B_0u_n .
\]
The remainder \(e_n\) is fixed on each residue of
\(n\bmod3\), making \(f\) affine there. Euclidean
division \(f=B_0 k+r_0,\ 0\le r_0<B_0\) therefore
works also for negative intercepts. Read the low
cell \(r_0\) and high cell \(k-u_n\bmod P\).
This uses integer division even when \(3\mid P\).
The correction \(u_n\) is shared by every draw,
height, sign and class. In the
[affine accumulation](quadratic_line_radius_strip_singular_grid_cmspinoddeisaffinecover.md)
use the full [active rank weight](quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice.md)
inside each sum and extract at \(u_n\bmod P\).
The carry out of the low summand indices is included.

## Replay and costs

| \(Q_c\) | \(r=1\) | 2 | 4 | 8 | 16 |
|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 1 | 1 | 1 | 1 |
| 4 | 5 | 4 | 3 | 3 | 3 |
| 8 | 20 | 15 | 12 | 11 | 10 |
| 16 | 80 | 59 | 48 | 43 | 40 |
| 64 | 1,280 | 939 | 768 | 683 | 640 |
| 256 | 20,480 | 15,019 | 12,288 | 10,923 | 10,240 |
| 1,024 | 327,680 | 240,299 | 196,608 | 174,763 | 163,840 |
| 16,384 | 83,886,080 | 61,516,459 | 50,331,648 | 44,739,243 | 41,943,040 |

These are high periods. Multiplication by \(6Q_c\)
gives bytes for the final dense rows over the
48-bit field. The two products for \(Q_c=2,r=2\)
require just one high cell per row. At \(Q_c=4,r=4\)
the three high cells use the integer correction.
At \(Q_c=8,r=16\) the period falls from 20 to 10.
Charge all \(r\) clipped products, the long
addresses, every required low coefficient, carries
and rank calculations. Locating the contributing
pairs and certifying empty or singleton lists
still lack a production cost.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisunarytiles.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisunarytiles.py) checked
integer counts across the target interval and
the weighted parity of every requested position.
All 15,360 words matched, including 260 zeros,
5,376 one-cell cases and 4,800 cases with three
dividing the period. Reducing the period by one
where possible changed 4,449 words. Dropping
the remainder at three changed 6,909 and dropping
the quotient changed 6,748. One low-priority M4
run took .34 CPU seconds, .35 wall and 24,657,920
bytes peak RSS.
