# Collisions after retaining half the first coordinate

## Statement · 2026-12-19

Freeze any accepted grid of the [dyadic cube](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Only the anchor \(a\) is random, uniformly in \([0,K)\).
For every slot \(e\) keep **all** positive integral
representations
\[
       N_e=A_0+m(a+h_e)=4x^2+3y^2,\qquad
       h_e=\sum_j e_j\Delta_j .
\]
Here \(h_e\) denotes the unscaled shift. Count ordered
pairs of distinct records \((e,x,y),(f,x',y')\) with
\(x'=\pm x\bmod 2^b\), including pairs inside one slot.
Call this count \(C_b\). Equivalently, store the smaller
of the two residues of \(x\) and \(-x\) as the key.
For \(2\le b\le d-2\),
\[
 \boxed{\displaystyle
    \Pr(C_b>0)\ \le\ \mathbb E C_b
       <2^{k-2b-397}+2^{1679-b}+2^{12327-k}.}               \tag{1}
\]
For \(b\ge d-2\) the last term alone suffices.
In particular the probability is below \(2^{-396}\)
at \(b=k/2=83048202\), and below \(2^{-76}\) even at
\(b=k/2-160\). The result holds before the primitive
filter, parity cancellation or any prime test. It
requires neither GRH nor angular equidistribution.

Use \(k=166096404,\ d=k-2047,\ X=2^{2k},\ S=2^{d+1}\),
\(m=SW,\ K=2^{k+449}\) with odd wheel \(W\).
Every label is \(2^d-1\bmod S\), seven modulo 24
and below \(X\). Thus \(x,y\) are odd,
\(0<x<2^{k-1}\), \(0<y<2^k\).
With \(P\) the product of the grid primes, denote
the small [scaled offsets](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow.md)
by \(D_e\). We use
\[
      P<2^{2472},\qquad 0\le D_e<2^{4068},\qquad
      PW h_e=-D_e\bmod 8X/S .                               \tag{2}
\]

## Displacements with a unit square root

Fix the ordered slots, possibly equal, and put
\(\Delta=h_f-h_e\). Keep the first point positive.
Choose the sign of \(x'\) so \(x'=x+2^b u\). Then
\(4(x'^2-x^2)\) is divisible by \(2^{b+3}\), as is
the label difference since \(b\le d-2\). Consequently
\(y'^2=y^2\bmod 2^{b+3}\). One of the two factors of
the difference of odd squares has valuation one, so
we can sign \(y'\) to give \(y'=y+2^{b+2}v\).
Each sign is unique for these precisions. We have
\[
 |u|,|v|<H=2^{k-b},\qquad
 ux+3vy=2^{d-b-2}W\Delta-2^{b-1}(u^2+12v^2).              \tag{3}
\]
The zero vector would repeat the same point at the
same label, impossible for distinct records since
all slots have distinct labels.

First suppose \(2^{d-b-2}\) does not divide both
\(u,v\). Divide (3) by \(g=\gcd(|u|,|v|)\), and write
\(U=u/g,\ V=v/g\). The right side after division is
an even integer. Indeed the first term is integral
by the equation, and \(\nu_2(g)<d-b-2\). The second
is even since \(b\ge2\). Hence \(U,V\) are both odd,
by coprimality and the oddness of \(x,y\).

If the line has an integer point, its points are
parametrized by an integer \(t\) with primitive step
\((3V/c,-U/c)\), \(c=\gcd(|U|,3)\). The permitted
interval of \(t\) has length at most \(3\cdot2^k/J\)
with \(J=\max(|U|,|V|)\). The norm along the line is
\(q t^2+2\ell t+n\) with \(q\) odd. At an odd pair,
half its derivative is
\[
            qt+\ell=4x(3V/c)-3y(U/c),
\]
also odd. Completing the square modulo \(S\) gives
a fixed odd square for \((qt+\ell)^2\), hence at
most four classes of \(t\bmod S\). Each point of the
line fixes at most one anchor via its first label.
Thus a displacement costs at most
\(4(1+3\cdot2^{2046}/J)\) records.

There are fewer than \(4H^2\) displacement vectors.
At most \(8J\) primitive directions have maximum
coordinate magnitude \(J\), with at most \(H/J\)
positive multiples per direction. This gives
\[
    \sum_{u,v}\frac1J\le 8H(1+\log H)<8H\,2^{27}.
\]
Here \(\log\) is natural and \(1+k\log 2<2^{27}\).
The first case therefore costs fewer than
\(16H^2+2^{2080}H\) ordered pairs across all
anchors at the fixed slots.

## Displacements divisible by the full common power

For the remaining vectors put
\((u,v)=2^{d-b-2}(r,s)\). There are fewer than
\(2^{4100}\) choices since \(|r|,|s|<2^{2049}\).
Put
\[
     F=r^2+12s^2>0,\quad L=rx+3sy=W\Delta-2^{d-3}F,
     \qquad Z=4sx-ry .
\]
The identity \(F N_e-4L^2=3 Z^2\) and (2) imply
\[
     3P^2 Z^2=-P^2F-4(D_f-D_e)^2\bmod 2^{d-3}.              \tag{4}
\]
In particular the right side is the negative of a
**positive** integer below \(2^{9047}\), since
\(F<2^{4102}\). Its valuation is at most 9046.
This prevents an arbitrarily singular square even
at a tangent direction. In any solution
\(\nu_2(Z)=w\le4523\). Divide out \(2^{2w}\) in
(4) and lift the odd square. There are at most
four classes of \(Z\bmod 2^{d-3-w}\), hence at most
four modulo \(2^{d-4526}\).

Since \(|Z|<2^{k+2052}\), this gives at most
\(4\cdot2^{k+2053-d+4526}=2^{8628}\) possible
values of \(Z\). Each value and the fixed \(L\)
determine \(x,y\) uniquely over the rationals by
a matrix of determinant \(-F\), hence at most one
integral pair and anchor. The second case costs
fewer than \(2^{12728}\) records per ordered
slot pair. At \(b=d-2\) this case covers all
displacements, and larger \(b\) can only remove
collisions.

Summing the two estimates over \(2^{48}\) ordered
slot pairs and dividing by \(K\) proves (1).
The bounds concern actual representations at the
requested anchor. They give no count of the
intermediate lifts of a supplied residue or method
to find an occupied residue. Even at \(b=k/2-160\)
there are \(2^{b-2}\) possible odd keys up to sign.
The acquisition budget and discovery estimate
therefore receive no speedup. This was a paper
calculation with no arithmetic runs.
