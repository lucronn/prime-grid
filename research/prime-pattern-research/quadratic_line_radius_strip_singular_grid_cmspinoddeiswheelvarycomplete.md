# Complete unary cosets for every affine square-shift query

## Protocol · 2026-12-19

In the [one-center model](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryone.md)
use **independent affine rows** at a common center. Choose the
center interval and the two coefficient boxes so the height cutoff
selects exactly the prescribed number of consecutive signed positions.
Split by the low bits of the index. Require the untruncated unary
series of a single coset at each level to give the exact parity
including both endpoints, repeated absolute arguments and all
descendants. Charge all actual marks. A short expression for this
series still needs a way to extract its product coefficient.

Keep the notation, CRT sampler and Dirichlet GRH assumption of the
[square-shift construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryproofshift.md).
In particular
\[
 X=2^{332981292},\quad D=2^{111490646},\quad Q_0=6D,\quad
 Z=X/D,\quad R_0=\sqrt Z,\quad U=R_0/2^{250},\quad B=2^{23}.
\]
Let \(M\) be the product of primes from 5 through \(B\).

## Center and exact clipping

Take
\[
 H=3R_0/16,\quad A_0=Q_0H^2=27X/128,\qquad
 A_0\le A<A_0+X/2^{40}.
\]
As before, \(A=Q_0m+5D-1\), with \((Q_0A\mid p)=-1\)
at every \(p\mid M\). Use only whole length-\(M\) blocks of
\(m\)'s inside the displayed interval. There are
\(G>Z/(2^{44}M)>2^{209000000}\) such blocks. The uniform
population still exceeds \(Z2^{-565000}\), by
\(\omega(M)<564400\) and admissible fraction
\(2^{-\omega(M)}3/Q\), where \(Q<29\) is the inverse
wheel survival product. In particular
\[
       H\le\sqrt{A/Q_0}<H(1+2^{-37}).
\]

For each \(n=2^j\), \(18\le j\le22\), independently take two
uniform integers \(v_0,v_1\in[0,U)\). Put
\[
 B_n=H/n,\qquad b_0=B_n/2+v_0,\qquad b_1=B_n+v_1,
 \qquad t_i=2(b_0+b_1 i)+1,\quad i\in\mathbb Z .
\]
The even integer \(B_n\) gives
\[
 t_i=(2i+1)B_n+2v_0+1+2iv_1.
\]
At the two indices \(-n/2,n/2-1\) and their immediate
exterior neighbors the perturbation of the first term is at
most \((n+4)U<B_n/16\). The unperturbed absolute values are
\(H-B_n\) at the inner endpoints and \(H+B_n\) outside.
Since \(2^{-37}H<B_n/16\) and \(t_i\) increases strictly,
\[
             Q_0 t_i^2<A
           \quad\Longleftrightarrow\quad -n/2\le i<n/2 .    \tag{1}
\]
No exterior position is tangent to the cutoff.

Put \(B_*=H/2^{22}\). Every selected \(y=b_0+b_1i\) lies in
\[
       -H/2+B_*/4\ \le y < H/2-B_*/4 .                      \tag{2}
\]
On this whole real interval \(|2y+1|\le H-B_*/3\).
Consequently every selected candidate is in
\[
    X/2^{26}< Q_0H^2-Q_0(H-B_*/3)^2
           \le A-Q_0(2y+1)^2<X/4.
\]
This gives more than 100 million decimal digits even at the
edge. The wheel, the residue \(7\bmod24\), and the residue
\(D-1\bmod2D\) hold at every point of the integer grid.

## Prime probability and error charges

Use the proof of the [uniform moment bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryone.md)
with these modifications.

* The endpoints of (2) are multiples of \(V=U/2^{1300}\).
  Its bin count is below \(2^{1550}\). Use the same moduli
  up to \(2^{644}\) and the same circle parameters. For
  \(g(y)=(2y+1)^2\) we have \(0<m-g(y)<Z\) on (2) at
  every sampled center. The minor-arc differencing count
  only uses the bin length. On a major arc the variation
  of \(g\) on a bin is at most \(2H^2<Z\), including
  a bin straddling the minimum. Splitting there gives
  \(|I_0|\le8\sqrt Z/\sqrt{1+v}\). With
  \(|G_0|\le\sqrt{8\Delta^2/q}\) this still fits the
  \(2^{650}\) bound for \(W\) used there. The periodic
  approximation error remains at most \(2^8q(1+v)\).
  Thus the per-bin and residue exception count stays
  below \(Z2^{-619000}\). The union costs at most
  \(2^{1550+1288}\) choices, leaving probability below
  \(2^{-51000}\).
* The sixteenth moment estimate uses only the lower bound
  for \(G\) retained above. Use \(\log(X/2^{26})\) for
  the smaller endpoint in dividing out log weights.
  The resulting upper rate is still below
  \(1.2309\cdot10^{-7}\). The lower rate remains above
  \(1.2295\cdot10^{-7}\).
* For signed \(i\) in (1), the affine image of the two
  translated coefficient boxes has the same determinant
  \(|i-i'|\) for distinct positions and the same
  inverse bounds used in the earlier bin argument.
  The continuous images stay in (2). The grid applies
  simultaneously to all five groups. Thus outside a
  common center loss below .000003 the conditional first
  and second joint prime probabilities are bounded by
  the corresponding powers of
  \(a=1.229\cdot10^{-7}\) and \(b=1.231\cdot10^{-7}\).
* The original false-mark calculation uses \(G\) and
  \(X/2^{26}\) in place of the earlier \(X/16\) endpoint.
  For \(u\le2^{1000000}\), the bound
  \(Q/\log(X/(2^{26}u^2))<1.3\cdot10^{-7}\) still holds.
  The union costs less than \(2\cdot10^{-7}\). The
  distance bound only uses the upper size and population,
  so its charge remains below \(2^{-900000}\).

Conditional on a good center, the five groups have independent
coefficients. For \(f_n=na-2\binom n2 b^2\), the [price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryanchor.md)
therefore uses \(1-\prod_{j=18}^{22}(1-f_{2^j})\) before
debits. This argument counts visits, including repeats.

## Exact complete series and decoding

Write \(\mathcal X(q)=q\prod_{k\ge1}(1+q^{24k})\) over
\(\mathbb F_2\) and \(\Theta_{r,s}(q)=\sum_{k\in\mathbb Z}q^{(r+sk)^2}\).
For one group, the complete coset read at depth \(h\) and
residue \(c\bmod2^h\) is
\[
 [q^A]\mathcal X(q)^7
   \Theta_{\,2b_0+1+2b_1c,\,2^{h+1}b_1}(q^{6D}).             \tag{3}
\]
By (1) all terms except the selected signed indices
\(i=c\bmod2^h\) have exponent greater than \(A\). The
series counts each index once, so equal exponents cancel
in the same way as the original query. At \(h=0\) it
gives the whole row. The children of \(c\) are \(c\)
and \(c+2^h\bmod2^{h+1}\). Each has half the parent
length, and their XOR is the parent. At an odd parent
one child query identifies an odd child. After \(j\)
steps a residue modulo \(n\) specifies exactly one index
in (1). With decreasing group sizes there are at most
23 binary answers on any execution.

The [older short-center construction](quadratic_line_radius_strip_short_center.md)
used \(A=p^6(p+3v^2)\) and a primitive sum of
\(A-3u^2\) with an auxiliary prime and a second
quadratic root condition to hit the intended proof
progression. Its occupied set included positions outside
that progression. Here the center comes from full CRT
blocks, and the scale in (3) forces every contributing
candidate into the proof class. The independent low-bit
splits specify the actual children without subtracting
any clipped tails. The modulus \(2^{h+1}b_1\) still has
a generally large odd part, and the claimed saving is
only removal of the interval boundary from the series.
Obtaining (3) cheaply remains open. This paper reduction
used no production powers, fitted model or arithmetic runs.
