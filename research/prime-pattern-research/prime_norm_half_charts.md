# Integer charts of the primitive Fourier shell

## Protocol · 2026-12-19

Try to compress [the final directions](prime_norm_half_rays.md)
by an arbitrary two by two integer matrix on **frequencies**.
Include even determinant, rank one, large common content,
the zero matrix, both angular poles and a chart chosen after
seeing the targets. Keep the order of each projected vector,
since a collapsed frequency may have fewer available direction
bits. Compare with ordinary directions on the identical shell.

* Predict every complete image ray pulls back to one ordinary
  packet, with depth given by the valuation of the first column,
  determinant and output. Test all matrices with entries zero
  through three at the two conductors for \(k=4\). Add rank-one
  and large-content fixtures and check the depth on larger
  unseen conductors through \(k=6\).
* Allow a lookup of arbitrary complexity in the image, priced
  for free. Count the fewest additive characters needed on each
  fiber to reconstruct the original transform. Predict either
  the full coarse spectrum or exactly half of it, with a sharp
  criterion for the saving. Compare with the direct transform
  of the graph on the packet and restriction to an enumerated
  kernel. Include the coarse secant bit, the zero output and
  mixed labels. Require a counterexample to assuming all or
  none of the aliases fuse.
* Independently check the flat angular spectrum by summing
  the stationary frequency formula at all low depths and two
  odd multipliers. Try deleting the secant bit and allowing
  opposite half-period labels. Reject each exact identity on
  any mismatch. Price a partition using the strongest saving,
  including partitions chosen adaptively. These are algebraic
  checks with no learned parameters or prime labels.

## Result and scope

Let \(k\ge5,\ m=2k-2\) or \(2k-1,\ Q=2^m\).
Preserve the primitive transform on the full torus, so that
the same expansion works for any clipping rectangle. Group the
frequencies by the cyclic lines of the image of an integer
matrix \(M\). A line here contains all odd multiples of one
image vector, including the singleton zero if present.
On each line allow terms
\[
             e_Q(x\cdot f)\,B(Mf),\qquad
              e_Q(z)=\exp(2\pi i z/Q),
\]
with \(f\) the original frequency. The function \(B\) on
that line is completely arbitrary and its evaluation is
priced at zero. Count the number of terms across lines.
This permits a single lookup to encode arbitrary variation
in the projected radial coordinate. Even under that convention
the **exact minimum** with one matrix is
\[
               2^{k-2}\quad(m\text{ even}),\qquad
               2^{k-1}\quad(m\text{ odd}).
\]
One can lower the odd answer to \(2^{k-2}\) by choosing a
separate singular matrix on each terminal packet. There is
a real twofold fusion of phases. The even answer is already
optimal in this larger model. The bounds also hold for the
nonzero rationally tagged sums of distinct targets below.
They allow arbitrary choices based on those targets.

This prices a representation of the full transform by
separately tabulated image rays. A method that only computes
one box sum can avoid representing the transform. Sharing
an implicit evaluation across many rays is also outside
this count.

## Normal form of an integer chart

All frequencies under consideration are
\[
       f=b(\ell,1),\quad b\ \text{odd},\quad
       \ell=1\bmod4,\qquad f\bmod Q.
\]
Write \(v=v_2\), with \(v(0)=\infty\). The first column
of \(M\) has content \(\rho\), the minimum of its two
valuations. If \(\rho\ge m\) every direction maps to the
same ray. Otherwise a dyadic invertible row operation puts
the matrix in the form
\[
       \begin{pmatrix}2^\rho & u\\0 & w\end{pmatrix},
       \qquad
       \sigma=\min(m,v(w))=\min(m,v(\det M)-\rho).
\]
Row operations preserve all image-ray equivalences. This
includes a singular matrix with \(\sigma=m\).

For the chosen direction set
\(\tau=\min(\sigma,v(2^\rho\ell+u))\). The image vector
has additive order \(2^{m-\tau}\). Its **full** ray pulls
back to the single packet \(\ell'=\ell\bmod 2^j\) with
\[
 j=
 \begin{cases}
   \max(2,m-\rho), & \tau=\sigma,\\
   \max(2,\tau-\rho+\max(1,m-\sigma)), & \tau<\sigma.
 \end{cases}                                                   \tag{1}
\]
Indeed for \(\tau=\sigma<m\) the second coordinate fixes
the multiplier modulo \(2^{m-\tau}\), hence the original
first coordinates must agree modulo \(Q\). For zero image
the same condition suffices. When \(\tau<\sigma\), the first
coordinate fixes the multiplier. Keeping valuation \(\tau\)
requires \(v(\ell'-\ell)\ge\tau-\rho+1\). Equality of the
ratios after dividing by \(2^\tau\) additionally requires
\(v(\ell'-\ell)\ge m-\sigma+\tau-\rho\) if \(\sigma<m\).
This proves (1). In particular odd determinant gives only
depth \(m\). An apparent collapse to a single line can
include an entire coarse packet of old frequencies.

Truncating a ray of content \(\tau\) to \(h\le m-\tau\)
angular bits while retaining its content gives exactly a
complete ray for \(2^{m-\tau-h}M\bmod Q\). Thus varying the
precision by content is covered by choosing charts by packet.
Grouping across **different** orders without retaining the
order is a coarser lookup. Its contributions can always be
evaluated by adding the component orders. The lower bounds
here count complete projected rays or disjoint packets of that
form.

## An exact flat angular transform

Use the [signed graph](prime_norm_half_rays.md)
\(G(r)=2r^2+r,\ H(s)=24s^2+9s,\ H(F_A(r))=A-G(r)\).
Its Fourier transform is
\(S_A(a,b)=\sum_{x\bmod Q}e_Q(ax+bF_A(x))\).
In one packet write \(\ell=\lambda+2^j u\) and
\(R=2^{m-j}\). For every odd \(b\) and \(j\le k\),
\[
 \begin{aligned}
 \frac1R\sum_{u\bmod R}S_A(b(\lambda+2^j u),b)
                e_Q(-2^j bur)
 &=2^j e_Q(b(\lambda r+F_A(r)))\\
 &\quad{}\cdot[4r+1+2R=\lambda(48F_A(r)+9)\bmod2^j].
 \end{aligned}                                                  \tag{2}
\]
Summing \(u\) fixes \(x=r+Rt\). In the Taylor expansion
of the defining equation, \(2R^2t^2\) can be replaced
by \(2R^2t\) and \(24R^2\) vanishes modulo \(Q\), because
\(2(m-j)+2\ge m\). The remaining sum in \(t\) is geometric
and gives (2). The orientation map changes in valuation
exactly two more than the change in \(r\), since the odd
denominator changes with four extra bits. Thus the indicator
fixes one \(r\bmod 2^{j-2}\). For a fixed original multiplier
there are exactly
\[
                 N=2^{m-2j+2}
\]
angular characters, all of equal magnitude. Omitting a
fraction of the coefficients loses the same fraction of
the squared norm for this slot. For \(j>k\) the
[stationary phase](prime_norm_half_uniform.md) is affine
on angular lifts and there is just one angular character
at any fixed \(b\).

For varying \(b\), (2) inverts to the sum of the same \(N\)
characters of \(f\), indexed by \(x_r=(r,F_A(r))\), each
with coefficient \(2^j\). The packet is a coset of
\[
 L_j=\{(a,b): b=0\bmod 2,\quad a=\lambda b\bmod 2^j\}.
\]
The characters of \(x=(r,s)\) and \(x'=(r',s')\) restrict
to the same character on \(L_j\) precisely when
\[
 r=r'\bmod R,\qquad \lambda r+s=\lambda r'+s'\bmod Q/2.
\]
For distinct \(A\bmod Q/2\), choose the same representative
of each \(r\bmod R\). The second residues are then distinct
by the bijection \(H\). Thus every slot's full coarse support
survives in a mixed sum with nonzero coefficients. This
argument also allows complex weights at coarse depths.

At fine depths it suffices to know each packet is nonzero
for rational weights. At one frequency the stationary formula
has a common nonzero factor times \(e_Q(b f_A(\ell))\).
Here \(f_A\) is the stationary phase and
\[
 f_A(\ell)-f_{A'}(\ell)=2(A-A')/(C_A+C_{A'}),\qquad
 C_A^2=(93+96A)/(12\ell^2+1),\quad C_A=9\bmod16.
\]
So the difference has valuation \(v(A-A')\). The powers
of a primitive \(Q\)-th root with distinct exponents modulo
\(Q/2\) are rationally independent by \(X^{Q/2}+1\).
Identical targets are first combined, and a target shifted by
\(Q/2\) has the opposite sign. Physical targets are all in
the first eighth of the even modulus.

## Exact cost of restoring the lost characters

For a complete image ray let \(K=L_j\cap\ker M\) modulo
\(Q\). A term \(e_Q(x\cdot f)B(Mf)\) has Fourier support
on \(L_j\) in just one restriction class of characters on
\(K\). Conversely, characters with identical restriction
can all be added in one such term, since after division by
one representative the remainder is constant on each fiber.
The minimum term count is therefore the number of distinct
restrictions of occupied characters to \(K\). An exact
fusion uses the sum of their relative phases in \(B\).

For a single slot and \(j\le k\), the zero ray has price
\(N\). Otherwise choose a row of the original matrix with
output valuation \(\tau\). Write it \(2^s(\alpha,\beta)\)
with the pair primitive, and put
\(w_0=v(\alpha\lambda+\beta)=\tau-s\). Necessarily
\(w_0<j\). Indeed an even \(\alpha\) gives zero valuation,
and for odd \(\alpha\) adding \(2^j\) to the slope would
change the valuation if \(w_0\ge j\). On this ray equality
of that one output coordinate implies equality of the full
image, since the coordinate determines the odd multiplier
modulo \(2^{m-\tau}\).

The exact price is \(N\) except for
\[
       N>1,\qquad w_0=j-1,\qquad s\le j-2,                \tag{3}
\]
where it is **\(N/2\)**. To prove it assume \(N>1\), so
\(m\ge2j-1\) and the secant correction in (2) disappears.
The kernel contains \(2^{j-w_0}(\beta,-\alpha)\).
For two of the allowed \(r,r'\), put \(d=v(r'-r)\) and
\[
 T=\frac{1+2(r+r')}{9+24(F_A(r)+F_A(r'))}.
\]
The exact graph secant is \(-T\), and
\(T=\lambda\bmod 2^{\min(j,d+1)}\) by (2). If \(d\ge j-1\)
or \(w_0<j-1\), then \(v(\beta+\alpha T)=w_0\).
The exponent difference on this kernel element has valuation
\(d+j<m\), separating the two characters.

It remains to compare the two parity classes of
\((r-r_0)/2^{j-2}\) when \(w_0=j-1\). Here \(\alpha\)
is odd. The kernel is generated by
\(2(\beta,-\alpha)\) and \(2^{m-s}(1,0)\), by solving
the radial congruence first. On the first generator the
exponents \(2(\beta r-\alpha F_A(r))\) lie in one common
class modulo \(2^{2j-1}\). For opposite parities this
uses \(d=j-2\) and \(v(\beta+\alpha T)\ge j\), since
\(T-\lambda\) then has valuation exactly \(j-1\).
Within either parity the values are distinct, and each
parity has \(N/2=2^{m-2j+1}\) elements. Each therefore
fills that common class exactly once. The second generator
tests \(r\bmod 2^s\). It separates the two parities exactly
when \(s\ge j-1\), proving (3).

For \(j>k\) one slot has one full character on an even
conductor. On an odd conductor the two end phases differ
by \(3Qb/4\), giving one restriction if all kernel vectors
have second coordinate divisible by four, and two otherwise.
Any nonzero rational mixture retains at least one term
by the independence argument.

## Optimizing the partition

Each packet of depth \(j\) takes fraction \(2^{2-j}\)
of the primitive directions. Its price is at least
\(2^{k-j}\) on either conductor. For \(j<k\) use \(N/2\),
and for \(j\ge k\) use one. Summing proves the adaptive
bound. The scalar matrix \(2^{m-k}I\) gives all packets
at depth \(k\), at price one each for even \(m\) and two
each for odd \(m\). For odd \(m\) choose separately on
each depth-\(k\) packet the rank-one map
\[
       (a,b)\longmapsto(a-(\lambda+2^{k-1})b,0).
\]
Its image of valuation \(k-1\) pulls back to exactly
that packet, and (3) combines its two characters. This
attains the adaptive bound for one slot.

For a **single** matrix on the odd conductor, every packet
already pays at least \(2^{k+1-j}\) unless \(j=k\) and
(3) holds. In that case the chosen row has odd \(\alpha\),
so \(\rho\le s\). The variation of its valuation at the
adjacent slope requires \(\tau<\sigma\) in (1). Indeed
if \(\tau=\sigma\), (1) gives \(m=k+\rho\), contradicting
\(s\le k-2\) when \(m=2k-1\). Substitution of
\(\tau=s+k-1\) into (1) forces \(\rho=s\) and
\(\sigma\ge m-1\). Use that same row as pivot. Its pole
\(-\beta/\alpha\) is one modulo four. Directions differing
from the pole with valuation exactly two now form one
depth-three packet by (1). It alone costs at least
\(2^{2k-6}\ge2^{k-1}\). Thus the scalar matrix is optimal
among fixed matrices. The argument applies to every draw,
without a union bound on charts. For mixed outputs the
lower bounds apply componentwise to any nonzero rational
component. The single-slot upper bounds need not be attained
for a mixture with different supports.

## Replay and price

Run [prime_norm_half_charts.py](prime_norm_half_charts.py)
with the [single-thread runner](prime_norm_half_mix.md).
All 628 matrix panels gave the predicted 9,251 packets,
including 72 zero image rays. The 540 small kernel
partitions covered 7,752 packets with two target controls.
Of 243 coarse packets, 55 gave the predicted twofold saving
and 119 retained more than one character at full cost.
In 15 of the latter, increasing the common row content
prevented an otherwise possible fusion. The 7,509 finer
packets agreed with the end-phase prediction. All 19,008
angular coefficients agreed, omitting the secant correction
failed 224 times, and 16,128 opposite-label point comparisons
confirmed the half-period sign. The low-priority M4 run took
**.53 CPU seconds**, .56 wall seconds and 51,920,896 bytes
peak RSS. No GPU, cloud, training or candidate testing.

Even the adaptive list has \(2^{166096418}\) terms.
At 320 decimal GB/s, reading one bit per term takes over
\(2^{166096351}\) years. Chart selection, preprocessing,
lookups, clipping, retries and proof can only increase this
explicit cost. The [conditional .5024741660 design](prime_norm_half_quotient.md)
still needs acquisition within 16,196,707–17,719,841 seconds
after its other charges, including primary and independent
proof. The [direct estimate](prime_near_precision.md)
remains 139,017–159,354 years on one M4 thread and one T4
for 50%. A remaining question is whether a transform tailored
to **one fixed clip** can sum the spectrum without producing
its full expansion.
