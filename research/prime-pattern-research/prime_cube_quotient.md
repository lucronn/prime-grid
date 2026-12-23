# Quotient periods, wheel projections and the total cost of a lift

Use the [dyadic circle](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
with \(k=166096404,\ X=2^{2k},\ S=2^{k-2046},\
D=S/2,\ m=SW,\ K=2^{k+449}\), odd wheel \(W\) through
1129, and \(A=A_0+ma\). Freeze the shifts. There are at
most 24 tag bits. Keep any fixed subset of the tags, with
the original exponents on retained tags. Write
\[
 F=4x^2+3y^2,\quad P=\prod r_j,\quad
 P N_e\equiv PA-S D_e\pmod{8X},\qquad 0\le D_e<2^{4068}.
\]
Each \(D_e\) is the ordinary subset sum of the singleton
offsets \(u_j/S\). At a verified point XOR its tag once.
For the primitive version also require \(\gcd(x,y)=1\).

## An exact quotient before any deferred checks

Keep positive odd \(x,y\) with \(4x^2,3y^2<7X/8\).
For each \(0\le r<m\) pair the unary sections
\[
 4x^2\equiv r\bmod m,\qquad 3y^2\equiv A-r\bmod m .
\]
In that section use the exponents
\[
 E_x=P(4x^2-r)/S,\qquad E_y=P(3y^2+r-A)/S.
\]
Their sum is \(PW(F-A)/m\). Keep exactly the original
short mask exponents \(D_e\), and read the constant
coefficient at period \(L=2^{k+457}\), summing over
sections. Indeed \(L\mid8X/S\), and \(P,W\) are odd,
so the cyclic condition is \(mL\mid F-N_e\).
By the clips and \(3X/4<N_e<7X/8\) the difference has
magnitude below \(X\le mL\). No lift ambiguity remains.
Both sections are necessary for the argument. Dropping
the wheel would lose the factor \(W\) in the period test.

### How many unary inputs remain?

For a prime \(p\ge5\) on the wheel put
\(\chi_p=(-3/p)\). The [local conic count](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md)
is \(p-\chi_p\). Write \(\nu_x(p),\nu_y(p)\) for the
numbers of coordinate residues admitting a partner. The
two points with \(y=0\) and the \(2[(3/p)=1]\) points
with \(x=0\) give
\[
 2\nu_x(p)=p-\chi_p+2,\qquad
 2\nu_y(p)=p-\chi_p+2[(3/p)=1].
\]
At three use \(\nu_x=2,\nu_y=3\). Put
\(\rho_i=\prod_{p\mid W}\nu_i(p)/p\).
Every odd \(x\) has a dyadic partner, since
\((A-4x^2)/3=1\bmod8\). For \(y\), the requirement
is \(3y^2=A-4\bmod32\), which selects one quarter
of the odd \(y\)'s. There are four odd square roots
modulo 32 and each selected class permits an odd \(x\).

Consequently the numbers of generated unary records are
\[
 \begin{aligned}
 U_x&=2^{k-1}\sqrt{7/32}\,\rho_x\ \pm W,\\
 U_y&=2^{k-3}\sqrt{7/24}\,\rho_y\ \pm4W .
 \end{aligned}
\]
Each error bounds the rounding in the corresponding CRT
progressions. Each admitted coordinate belongs to one
section, and any permitted partner class modulo \(m\)
actually has a representative inside the clip since
\(m<2^{k-456}\).

There are 187 primes from 5 through 1129, by sieving
through 31. For \(C=m/\varphi(m)<12.59690\), the
product over these primes for either projection lies
between \(2^{-187}(3/C)\) and \(2^{-187}(C/3)^3\),
using \(1+3/p\le(1-1/p)^{-3}\). Thus
\[
                    2^{k-192}<U_x+U_y<2^{k-182}.
\]
The power saving is relative to literal unary scans.
It leaves exponentially many records.

For generation one can even inspect all \(m\) section
indices and reject incompatible local residues by tables.
The dyadic test is \(r=4\bmod32\). Lift roots by bits
and combine with the allowed odd roots by CRT. There
are at most \(16\cdot2\cdot2^{187}\) starting classes
for \(x\) per section and \(4\cdot3\cdot2^{187}\) for
\(y\), each with fewer than \(2^{457}\) terms. Thus
one section takes fewer than \(2^{650}\) unary records
of scratch even if fully materialized. This construction
is consistent with the [separated rank bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcubesection.md).

## A shorter filter with exact verification

For any power of two \(L\mid8X/S\) exceeding \(2^{4068}\),
report pairs for which \(-E_x-E_y\bmod L\) lies in
\([0,2^{4068})\). Sorting and joining two circular
interval lists per section costs linear work in their
sizes and the reports after sorting. At a report, recover
the candidate tag from \(SD_e\bmod r_j\), which is
nonzero precisely at its set bits. Verify the full subset
sum, retention and original norm equality. This step is
essential at the shorter periods.

Here is an explicit uniform bound on reports, independent
of the anchor. For each possible offset the norms in
\((0,B_0)\), \(B_0=2X\), lie in one class modulo \(mL\),
since \(PW\) is invertible modulo \(L\). The class is
coprime to \(mL\). There are at most \(6\tau(n)\)
representations of \(n\), by the Eisenstein norm of
\(2x+y\sqrt{-3}\). In the unique factorization ring
of Eisenstein integers a split prime of exponent \(j\)
has \(j+1\) allocations, inert and ramified primes have
at most one, and there are six units.

For \(n<B_0\) remove the prime factors above \(B_0^{2/15}\)
with multiplicities. There are at most seven. Group the
remaining factors greedily into products at most
\(U=B_0^{7/15}\), starting a new group only when the
next factor would exceed that bound. Every completed
group except the last exceeds \(B_0^{1/3}\), so there
are at most three. By submultiplicativity
\[
 \tau(n)\le2^7\sum_{\substack{j\mid n\\j\le U}}\tau_8(j).
\]
Indeed take the group with largest divisor count and
use \(\tau(j)^3\le\tau_8(j)\), where the latter counts
ordered eightfold products. On prime powers this follows
by successive ratios from \((1+1/t)^3\le1+7/t\) for
\(t\ge1\). The empty product is included.

For each \(j\) that occurs, \((j,mL)=1\). The progression
therefore supplies at most \(B_0/(jmL)+1\) multiples.
Using the harmonic bound for eight ordered factors, the
total report count is at most
\[
  2^{4068}\,6\cdot2^7
       \left(\frac{B_0}{mL}+U\right)(1+\log B_0)^8 .       \tag{1}
\]
At \(L=2^{5000}\), \(B_0/(mL)\le2^{k-4542}\),
\(U<2^{k-4542}\), \(1+\log B_0<2^{28}\), giving
fewer than \(2^{k-239}\) reports. All are charged,
including incorrect tags and lift aliases.

One can skip the unary arrays entirely at \(L=2^{5300}\).
Use each compatible pair of coordinate residues
\((x_0,y_0)\bmod m\) once. There are exactly \(2Gm\)
such pairs, where \(GW\) is the odd conic count and
\(G<8.4\). The dyadic factor is \(S/2\) odd first
coordinates times four roots. Generate the dyadic
pairs and the local choices directly and combine by CRT.
Write \(x=x_0+mt,\ y=y_0+mu\). Since \(L\mid S\),
the test is affine in the lifts:
\[
  P(F(x_0,y_0)-A)/S+8PW x_0 t+6PW y_0 u +d=0\bmod L,
                   \quad 0\le d<2^{4068}.
\]
Intersect with the two clipped integer intervals. Use
one integer variable for the multiple of \(L\), and
fixed-dimensional integer linear feasibility followed
by bisection of the three intervals. An empty cell costs
one feasibility check. Otherwise the search tree costs
at most twice the summed bit depths per report plus its
root. By (1) the total reports are below \(2^{k-539}\).
This gives fewer than \(2^{k-451}\) root cells and
polynomial bit cost per cell and per report, using a
depth-first traversal and polynomial space. The next
calculation eliminates most of the initial cells.

## A shorter dyadic lift with bounded total list visits

For the remainder use
\[
 b=2k/3+5=110730941,\quad R=2^b,\quad
 T=2^{k-b-1},\quad B=R/2=2^{16}T^2,\quad E=S/(8R).
\]
Defer the odd-wheel test to final verification. A root
cell is an odd \(0<x_0<R\). Take the signed root
\(y'=1\bmod4,\ 0<y'<4R\), of \(3y'^2=A-4x_0^2\bmod8R\).
This is unique and independent of the anchor. Put
\[
 y_0=y'-2^k,\quad
 x=x_0+Ri,\quad y=y_0+4Rj,\quad 0\le i,j<T .
\]
This represents every positive pair once, using the
appropriate sign of \(y\). The [low congruence](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin.md)
is exactly \(F\equiv N_e\bmod4R^2\), or
\[
 j=\sigma i+c+qD_e\bmod B,\qquad
 \sigma=-x_0/(3y_0),\quad
 c=-P(F(x_0,y_0)-A)/(8R)\cdot(3Py_0)^{-1},\quad
 q=-E(3Py_0)^{-1}.
\]
All modular divisions after the exact \(8R\) division
are by odd units. Reduce the lattice generated by
\((1,\sigma),(0,B)\) by two-dimensional Gauss reduction
to oriented rows \(w,z\), shorter first. Their determinant
is \(B\), the sine of their angle is at least \(\sqrt3/2\)
and \(\|w\|_2\le(4/3)^{1/4}\sqrt B\).

### Centered projection and the exact line

Write \(v=((T-1)/2,(T-1)/2)\) and \(p_e=(0,c+qD_e)\).
For \(u=w,z\), the distance to zero modulo \(B\) of
\(\det(u,p_e-v)\) must be at most
\[
                      H_u=(T-1)\|u\|_1/2 .
\]
Since \(H_w<B/2\), at most one determinant lift for
\(w\) is possible. This specifies a single line.
Use the nearest determinant lift for \(z\) too, even
if its halfwidth exceeds half a period. Changing the
two determinants by multiples of \(B\) translates
\(p_e\) by an integer combination of \(w,z\). Thus the
two nearest lifts always give an integer point \(p\)
of the correct affine lattice, with ties settled either
way on \(z\). All possible exact hits lie on \(p+\mathbb Z w\)
when \(w\)'s projection passes. Substitute in the original
norm equation. Its positive quadratic term gives at most
two integral roots. Check the box, equality, sign, mask
and any required gcd. This avoids enumerating a long
line of approximate matches.

If \(\|w\|_2<T/16\), do this for every retained tag.
There are at most \(T^2/16\) such cells. To see this,
\(\sigma\) runs twice over the odd residues modulo \(B\),
by the [slope permutation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleaggregate.md).
For a vector with components of magnitude below \(s=T/16\)
both nonzero components must have the same valuation
\(h\), since \(\sigma\) is odd and \(s<B\). A zero
component forces both to be zero. There are at most
\((2s/2^h)^2\) vectors at that valuation, each fixing
at most \(2^h\) slopes. Accounting for the two cells
per slope and summing gives at most \(16s^2\) cells.

### Short phases on all other cells

Use ticks \(U_0=T^2/2^{16}\), giving \(B/U_0=2^{32}\).
For each row, floor its bias \(\det(u,(0,c)-v)/U_0\).
For the coefficient \(u_1 q/B\bmod1\) keep 32 plus
4068 fractional bits by rounding down, multiply by
each singleton offset, and floor to ticks. The total
error is below 26 ticks on any subset because the
sum of the offsets is below \(2^{4068}\).

Split the bits into halves of at most 12 bits. For
each left entry report the right entries giving tick
distance at most \(\lceil H_u/U_0\rceil+26\) on each
axis. A half-period or larger covers the whole axis.
Sort by the first axis and slide a common-width window
over cyclically repeated right points. Maintain active
points ordered by second coordinate and index, and
report its at most two ordinary intervals. A full
axis uses each index only once. This costs
\(O(2^{12}\log(2^{12})+\text{reports})\) short operations
and \(O(2^{12})\) short records per cell. Test retention
and the exact line at each report. A mask omitted before
the join can only decrease the following counts.

Every reported pair has nearest determinant distances
at most \(H_u+53U_0\). Since \(H_u\ge T^2/64\),
both are at most \((1+53/1024)H_u\). Therefore
\[
 \|p-v\|_2\le
  (1+53/1024)\frac{H_w\|z\|_2+H_z\|w\|_2}{B}
  \le(1+53/1024)\sqrt{8/3}\,T <2T .
\]
This is the reason for using both phase coordinates.
It gives a witness even for a false report, without
assuming uniform or independent phase values.

### Summing reports over the uniform anchor

Each witness lies in
\([-3T/2,5T/2)^2\). Across all cells its odd \(x\)
belongs to an interval of length \(2^{k+1}\), with
exactly \(2^k\) odd choices. Its signed \(y\) belongs
to \([-4\cdot2^k,4\cdot2^k)\). For each \(x\) the
necessary \(F\equiv A_0\bmod S,\ y=1\bmod4\)
fixes one class modulo \(D\), hence at most \(2^{2050}\)
choices. At a fixed tag such a pair can occur only
for one anchor class modulo \(4R^2/S=2^{2b-k+2048}\).
The step after division by \(S\) is odd and this
power divides \(K\). Also \(x\) recovers the root
cell, and each list pair recovers one tag. Thus
\[
 \mathbb E_a[\text{all fast reports}]
 \le 2^{24}2^{k+2050}2^{-(2b-k+2048)}
 =2^{2k-2b+26}=2^{2k/3+16}.
\]
This uses no conditioning on an occupied cell and
no discarded anchors. For a general \(b\) near the
displayed one, adjust the phase bit count to
\(\log_2(B/U_0)=3b-2k+17\). The short list population
is at most \(2^{b+12}\), and the bound on fast reports
is \(2^{2k-2b+26}\). Balancing gives \(3b=2k+14\).
The chosen integer minimizes the larger of these two
upper bounds. At either neighboring integer the larger
exponent goes up by one.

At the displayed \(b\) the exact search uses

* \(2^{2k/3+4}\) initial root, inversion, reduction
  and projection calculations on long integers,
* at most \(2^{2k/3+17}\) short list entries before
  sorting, with the guard computations for up to
  24 singleton offsets on each axis per cell,
* at most \(2^{2k/3+8}\) fallback tag checks and an
  expected \(2^{2k/3+16}\) or fewer fast reports.

The absolute cap on all tag checks is \(2^{2k/3+28}\).
The two 4096-entry lists use 81,920 bytes if packed
as two 32-bit phases and a 16-bit address. Sorting,
the active index, coefficient preparation and long
arithmetic need additional workspace. The search
streams one cell at a time. No timings are inferred
from these arithmetic counts.

## A second polynomial lifting stage

One can lower the exponent by giving up the common
two-dimensional lattice. For one **fixed actual label**
use the [centered polynomial construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.md)
without the offset variables. Take \(b'=\lfloor3k/5\rfloor+2
=99657844\), precision \(q'=4b'\), and per odd \(x_0\bmod
2^{b'}\) lift the actual signed root at \(N_e\).
For the four coefficients of
\(\alpha x+\beta x^2+\gamma y+\delta xy\) require its
three positive Taylor orders to vanish modulo
\(2^{3b'},2^{2b'},2^{b'}\), respectively. The third
pivot is twice a unit, the other two are units, giving
index \(2^{6b'-1}\). Higher orders are integral and
carry their full powers of \(2^{b'}\).

After the degree weights, the determinant is
\(2^{6b'-1+6k}\). Rank-four LLL and the absolute-sum
bound give log height at most
\((6b'-1+6k)/4+7/4<4b'-1\).
Thus the centered constant is forced. Solve the
resulting quartic and check each original point as
in the centered construction. This replaces all
fine cells in the coarser class. It uses at most
\(2^{b'+23}=2^{99657867}\) separate rank-four
reductions with at most four integral roots each.
A dense \(4\times4\) array at \(q'\) bits per entry
alone takes 797,262,752 bytes before scaling and
reduction workspace. Higher [per-slot degrees](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejets.md)
already approach \(k/2\) in the sufficient precision.
None of these explicit enumerations reaches the
one-year acquisition price.
