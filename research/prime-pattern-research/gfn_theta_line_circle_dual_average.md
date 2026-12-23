# Averaging the dual rows of a sparse prime screen

## Protocol before the finite checks · December 21, 2026

Keep the [sparse selector's](gfn_theta_line_circle_sparse.md)
access to the residue of w at the first 292,992 auxiliary primes,
65,536 additional bits, all ranks, and free yes/no replies to
queries for a primitive prime hit. Test \(2^{86000000}\) distinct
degrees per rank. Allow the width of each query to vary anywhere
from \(2^{54500000}\) up to \(\sqrt N\) excluded. Aim to bound
the total success probability by \(2^{-47000}\) under the actual
uniform starts, without any prime-density hypothesis.

Keep the primitive slope embedding, Fourier majorant and binary
bound of the [original scan](gfn_theta_line_circle_sparse.md).
Replace pointwise odd-prime bounds by two applications of Parseval
and average the dual rows in two groups of primes. Try a separate
modulus for each d and Hölder on the selected degrees to charge
all potential slopes. Include the row at zero, incomplete periods,
shared primes of d and the odd modulus, and the upper and lower
clipping of the modulus. Grant no time credit for a probability
bound. Reject on any failed inequality or if the calculation needs
an assumption about which targets the selector chooses.

On small independent odd moduli compare the full row means with
the proposed identities, including even d, zero rows and primes
dividing d. Deliberately replace the row average by its flat
mean and omit the zero row as failure controls. Compare every
weighted row count with explicit dual frequencies and check
incomplete row lengths. Reserve larger primes and widths for
transfer. Check the exponents and modulus rounding by integer
arithmetic. Aim for under one CPU second at low priority. No
training, production values, cloud or GPU.

## Result for a list chosen from the disclosed bits

The probability of encountering even one primitive prime point is
below **\(2^{-47623}\)** on the specified panel. This includes all
\(2^{23}\) ranks and grants the selector up to \(2^{86000000}\)
distinct d **per rank**. The prime labels need no probability model.
The estimate applies to this information restriction. In the full
research project the starting integer itself is available.

Use the [original progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts).
Write \(X=2^x,\ x=166096418,\ H=2^s,\ s=112000000\),
\(P=\prod_{5\le p\le2^{25}}p\) over primes, \(K=\omega(P)=2063687\).
Then \(48402916<\log_2 P<48402919\). Every rank has
\(N=1+HPkw<X^2\) for a fixed positive k. At fixed rank a point
and its degree determine w uniquely. Fix the disclosed auxiliary
residue of w. There are more than \(2^{164344589}\) possible starts
in that class by the [sparse scan's count](gfn_theta_line_circle_sparse.md#a-bound-for-sparse-selection).
Bound the numerator by counting points on all starts in the
original range, even those outside the class.

Let the allowable orders satisfy \(B_0\le B<\sqrt N\), and denote
the list cap by T. A selector may vary B between queries, including
repeated attempts at the same degree. For \(1\le d\le 2X^2\) use
\[
 B_d=\max(B_0,\sqrt{d/2}),\qquad
 A=2X\sqrt d,\qquad V=X/B_d .
\]
All points at d fit \(|u|\le A,\ |v|\le V\) since \(d\le 2B^2\)
and \(2u^2-v^2=dN\). This one box covers every eligible width
at that degree. At a prime point lattice primitivity implies
\(\gcd(u,v)=1\), hence \(\gcd(u,d)=1\). The
[primitive slopes](gfn_theta_line_circle_sparse.md#the-primitive-slopes)
give at most \(2^{\omega(d)}\) possibilities for
\(\rho^2=2\bmod d,\ v=\rho u+dm\). At each such slope
\[
 f(u,m)=\frac{2-\rho^2}{d}u^2-2\rho um-dm^2=N.
\]
Its determinant is \(-2\). The empty slope set contributes zero.

## Local averages on a line of frequencies

For a divisor \(L=HR,\ R\mid P\), let \(S_L(h,k)\) be the Fourier
sum of \(e_L(hu+km)=\exp(2\pi i(hu+km)/L)\) on \(f=1\bmod L\).
The required points satisfy this congruence because \(L\mid HP\).
CRT factors the sum into local sums with frequencies rescaled by
units. At odd \(p\mid R\) let \(C_p\) be the conic \(f=1\bmod p\).
It has at most \(p+1\) points. For \(p\nmid d\) count in the
coordinates \((u,v)\) using \(2u^2-v^2=d\) and the ordinary
quadratic character sum of a quadratic with distinct roots over
the algebraic closure. For \(p\mid d\), \(\rho\ne0\bmod p\) and
each nonzero u has precisely one m.

For each residue z define
\[
 M_p(z)=\frac1p\sum_{dh-\rho k=z\bmod p}|S_p(h,k)|^2 .
\]
The direction of this line is \((\rho,d)\), so orthogonality
keeps exactly the ordered pairs with equal \(v=\rho u+dm\).
If \(p\mid d\), v fixes u and then m, giving \(M_p(z)=|C_p|\).
Otherwise choose a base frequency \((z/d,0)\) on the line.
Equal v means the two u values are equal or opposite. With
\(n_p(u)\le2\) the number of points at u, this gives
\[
 M_p(z)=|C_p|+\sum_{u\ne0} n_p(u)e_p(2zu/d).
\]
The restriction to nonzero u counts diagonal pairs only once.
Parseval a second time gives
\[
 M_p(z)\le2(p+1),\qquad
 \frac1p\sum_z M_p(z)^2\le(p+1)^2+2(p+1)\le(p+3)^2.       \tag{1}
\]
Both inequalities also hold when \(p\mid d\).

Write \(M_R(z)=\prod_{p\mid R}M_p(t_p z)\) for any fixed local
units \(t_p\). Split \(R=R_1R_2\) by successively assigning each
prime to the smaller product. Their ratio stays at most \(2^{25}\),
so each is at most \(2^{13}\sqrt R\). On each group the periodic
mean of \(M_{R_i}^2\) is at most \(2^{132}R_i^2\) by (1) and
\(\prod_{p\mid P}(1+3/p)\le\prod(1+1/p)^3\le(K+1)^3<2^{66}\).
For any interval of n integer z, summing at most one extra period
and applying Cauchy–Schwarz twice yields
\[
 \sum_z \sqrt{M_R(z)}
 \le \sqrt n\left(\sum_z M_{R_1}(z)^2
                       \sum_z M_{R_2}(z)^2\right)^{1/4}
 \le 2^{66}\sqrt R\,(n+2^7 R^{1/4}\sqrt n).                \tag{2}
\]
For the isolated row at zero use
\(\sqrt{M_R(0)}\le2^{K/2+11}\sqrt R\).
These estimates include \(R=1\), with each empty product equal
to one. They use no pointwise Kloosterman estimate.

## Incomplete rows in the dual box

Use the [Fourier majorant](gfn_theta_line_circle_sparse.md#the-dual-box-and-its-edges)
with the two half widths A and V. Equivalently take
\((\pi/2)^4\operatorname{sinc}^2(\pi u/(2A))
                    \operatorname{sinc}^2(\pi v/(2V))\),
where \(\operatorname{sinc}(z)=\sin(z)/z\) by continuity at zero.
Its integral is less than \(25AV\). Poisson summation in
\((u,m)\) and the determinant d of \((u,m)\mapsto(u,v)\)
bound the count by
\[
 \frac{25AV}{dL^2}
 \sum_{\substack{|dh-\rho k|\le a\\ |k|\le dc}}|S_L(h,k)|,
 \qquad a=\frac{dL}{2A},\quad c=\frac{L}{2V},\quad a\le c .
\]
At \((0,0)\), \(|S_L|\le2^7 H\prod_{p\mid R}(p+1)<2^{29}L\),
using the [binary transform bound](gfn_theta_line_circle_sparse.md#the-binary-factor).
This contributes at most \(2^{35}XV/(L\sqrt d)\).

Group the nonzero pairs by \(g=\gcd(h,k,H)\), a power of two.
After bounding the binary factor by \(2^7\sqrt{Hg}\), enlarge
each group to all nonzero pairs \((h,k)=g(h_1,k_1)\) in the box.
Write \(z=dh_1-\rho k_1\), so \(|z|\le a/g\). The integers
on one nonempty row are successive values along the direction
\((\rho,d)/\gcd(\rho,d)\). Here \(\gcd(\rho,d)\le2\). If \(z=0\)
and the row contains a nonzero pair, \(|k_1|\ge d/2\). If
\(z\ne0\), then \(g\le a\). Thus \(g\le2c\) for every contributing
group. Each row, temporarily including the origin on a contributing
zero row, has length \(m_0\le 1+4c/g\le6c/g\).

Modulo each odd p in R the direction traverses a full frequency
line. CRT gives the mean squared magnitude on a full period R
as \(M_R(z)\), with \(t_p\) absorbing the unit g and CRT rescaling.
For a partial period Cauchy–Schwarz bounds the sum of magnitudes by
\[
 \sqrt{m_0(m_0+R)}\sqrt{M_R(z)}
 \le \frac{8Ec}{\sqrt g}\sqrt{M_R(z)},\qquad
 E=\max(1,\sqrt{X/(B_0H)}).
\]
Indeed \(Rg/(6c)=gV/(3H)\le gE^2/3\).
After the binary factor the row contributes at most
\(2^{10}Ec\sqrt H\sqrt{M_R(z)}\). Apply (2) separately to each
sign with \(n=\lfloor a/g\rfloor\), and charge the possible zero
row at its isolated bound. Summing over fewer than \(2^{27}\)
values of g using \(n\le a\) and multiplying by
\(25AV/(dL^2)=25/(4ac)\) gives an upper bound for the nonzero
frequencies of
\[
 2^{115}E\sqrt L
 \left(1+\frac{R^{1/4}}{\sqrt a}+\frac{2^{K/2}}a\right).    \tag{3}
\]
The last two terms explicitly pay for partial periods and for
the row at zero.

## A different modulus at each degree

Let \(Z=X^2/B_0,\ Y_d=XV/\sqrt d\). Take the shortest prime
prefix \(R\mid P\) with \(L=HR\ge Y_d^{2/3}\), using \(R=P\)
if none suffices. This is an analytic choice for counting points.
No list needs to compute the prefix. As each prime is at most
\(2^{25}\),
\[
 Y_d/L\le Y_d^{1/3}+Y_d/(HP),\quad
 \sqrt L\le\sqrt H+2^{13}Y_d^{1/3},\quad Y_d\le Z/\sqrt d .
\]
Moreover \(\sqrt L R^{1/4}/\sqrt a=2\sqrt X R^{1/4}d^{-1/4}\),
and \(\sqrt L/a=4X/(\sqrt L\sqrt d)\).

For every subset of at most T positive integers \(d\le 2X^2\)
and \(q=2,4,6\), Hölder gives
\[
 \sum_d 2^{\omega(d)}d^{-1/q}\le
 U_q=T^{1-1/q}2^{28\cdot2^q/q}.
\]
Indeed \(2^{q\omega(d)}\le\tau_{2^q}(d)\) by the prime-power
counts of ordered products. The reciprocal sum of the latter
through \(2X^2\) is at most \((1+\ln(2X^2))^{2^q}<2^{28\cdot2^q}\).
For the unweighted term use
\(\omega(d)\le2063689+(2x+1-48402916)/25<13416000\).
This follows by charging \((\log_2 p)/25\) per distinct prime
and adding every positive deficit through \(2^{25}\).

Combining the terms, a **per-rank bound on the number of starts**
for any T selected degrees and allowed widths is
\[
 2^{160}\left[
 \frac{Z}{HP}U_2+
 E\left(Z^{1/3}U_6+\sqrt H\,2^{13416000}T+
 \sqrt X P^{1/4}U_4+X2^{(K-s)/2}U_2\right)\right].          \tag{4}
\]
The uniform factor includes the constants in (3), both modulus
clips and both sides of the box. In particular, decreasing the
minimum width costs both the explicit Z factor and, below
\(B_0=X/H\), the incomplete-row factor E.

## Conditional price and checks · December 21, 2026

For each auxiliary class and any fixed independent random coins,
there are at most \(2^{65536}\) paths of additional binary answers.
For any one path, follow the all-negative sequence of prime-hit
queries through the first possible success. Prior to the first
success, those queries agree with the actual path. The union over
all orders at each d has already been charged. Consequently a
union bound over paths and ranks costs \(2^{65536+23}\). This
uses the original number of starts in the auxiliary class as the
denominator, without reweighting by how the answer bits were chosen.

For \(B_0=2^{54500000}, T=2^{86000000}\) the five exponents in
(4) before the common factor are bounded by
\[
 160289976,\quad164231244,\quad155416000,\quad
 159649050.75,\quad154128317.5 .
\]
Using three bits to add the terms gives a probability below
\(2^{-47623}\). The [start interval](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts)
also gives \(W\ge2^{332192808-26}/(6HP)-1>2^{171789859}\).
Even replacing every auxiliary prime by 39 million bounds
\(\log_2 Q_*<292992\cdot101/4\), so the conditional class has
more than \(2^{164391810}\) starts. With this denominator the
same calculation gives **less than \(2^{-159532/3}\) for
\(T=2^{86050000}\)**. Thus a half-chance within this selector
model requires a larger list cap or more information.

Run `python3 -B gfn_theta_line_circle_dual_average.py` on one thread.
The [checker](gfn_theta_line_circle_dual_average.py) covered
8,274 frequencies and 532 local rows, including 71 rows with a
prime shared by d and the modulus. Substituting the flat mean
failed on 461 rows. Five dual boxes covered 2,878 frequency pairs,
101 CRT comparisons with incomplete periods, 23 zero rows of
positive weight and five empty groups. The prefix checks included
256 lower clips, 166 interior choices and 184 upper clips.
The first run used 0.07 M4 CPU seconds, 0.09 s elapsed and
22,003,712 bytes peak RSS. There was no training, production
sampling, cloud or GPU work. The proof leaves selection using
the full w open and supplies no elapsed-time improvement.
