# Local norm tests leave primitive points in almost every low cell

## Scope · 2026-12-19

Can the high quadratic term of a [low lattice](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin.md)
reject whole cells cheaply? Test simultaneous agreement on an
initial block of bits, a trailing block of bits, an auxiliary odd
modulus, the physical box, the sign and the exact primitive gcd.
The control is the same slot with the same low lattice, before
these restrictions. An obstruction to discarding a cell by these
tests is an actual surviving point. The count below is deterministic
and applies to every slot at once. It makes no claim about equality
of the untested middle bits or the parity of the true count.

Use the [cube](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) with
\[
 k=166096404,\quad X=2^{2k},\quad d=k-2047,\quad S=2^{d+1},
 \quad m=SW,\quad M=8X.
\]
The odd primorial through 1129 satisfies \(2^{1589}\le W<2^{1590}\).
The \(2^{24}\) labels \(N_e=A+m\sum_j e_j\Delta_j\) are in
\((3X/4,7X/8)\), congruent to minus one modulo \(2^d\)
and one modulo \(W\). The fixed odd \(P\) and distinct
\(0\le D_e<2^{4068}\) satisfy \(P(N_e-A)=-S D_e\bmod M\).
For the norm \(Q(x,y)=4x^2+3y^2\) use odd \(0<x<2^{k-1}\)
and signed \(|y|<2^k,\ y=1\bmod4\), which selects one sign
of each positive odd partner.

Take integers
\[
 100\le r\le d-2,\qquad R=2^r,\quad B=R/2,\quad
 t=k-r-1,\quad T=2^t,\quad \Lambda=t-\lceil(r-1)/2\rceil .
\]
For **more than \(31/32\)** of the odd cells \(x=x_0\bmod R\),
the following holds simultaneously at every slot \(e\).
Take any odd multiple \(V\) of \(W\) coprime to \(N_e\) and
any integers \(g\ge3,\ h\ge0\) with
\[
            g+h+\lceil\log_2 V\rceil\le\Lambda-927.          \tag{1}
\]
These choices may use the full input and the cell. Put
\(n=2^{\Lambda-g-13}\). Write \(C(V)\) for the number of
pairs modulo \(V\) with \(Q=N_e\bmod V\). More than
\[
              \frac{C(V)n^2}{2^{h+14}V^2}                   \tag{2}
\]
distinct points in the signed box have gcd one, the requested
cell, the exact top \(g\) bits of \(N_e\), and
\(Q=N_e\bmod 2^{2r+2+h}V\). For \(V=W\) the lower bound
exceeds \(n^2/(2^{h+16}W)\).

## The Gram form gives a permutation

Fix \(0<x_0<R\) odd. Lift the unique \(0<y'<4R,\ y'=1\bmod4\)
with \(3y'^2=N_e-4x_0^2\bmod 8R\). This uses the same signed
root for every slot since \(8R\mid S\). Put \(y_0=y'-2^k\).
All signed points satisfying this first congruence in the cell
have the unique coordinates
\[
           x=x_0+Ri,\quad y=y_0+4Rj,\qquad 0\le i,j<T .
\]
The expansion
\[
 Q=Q(x_0,y_0)+8R(x_0i+3y_0j)+4R^2(i^2+12j^2)
\]
puts \(Q=N_e\bmod4R^2\) in an affine coset of
\[
       \mathcal L=\{u:x_0u_1+3y_0u_2=0\bmod B\}.
\]
The affine right side is \((N_e-Q(x_0,y_0))/(8R)\bmod B\).
This index-\(B\) lattice depends only on \(x_0\), since the
root modulo \(B\) is fixed by the norm modulo \(2B\).
The coordinates of each vector have equal parity and there
is a vector with both odd.

Gauss-reduce with shortest vector \(w\) and second vector \(z\).
The angle has sine at least \(\sqrt3/2\). If one vector has
even coordinates call it \(q\) and the other \(p\). If both
are odd put \(p=z,\ q=w-z\). In either case \(p\) has odd
coordinates, \(q\) has even coordinates and
\(\det(p,q)=\pm B\).

Translate a point \((i,j)\) of the coset by \(ap+bq\).
The integer polynomial \(F=(Q-N_e)/(4R^2)\) has quadratic
matrix \([p,q]^T\operatorname{diag}(1,12)[p,q]\) of
determinant \(12B^2\). Its linear coefficient in direction
\(u=p,q\) is \(d_u=(xu_1+3yu_2)/B\). In particular
\[
        p_1d_q-q_1d_p=3y\det(p,q)/B=\pm3y
\]
is odd, hence \(d_q\) is odd. At any fixed \(a\), the
quadratic in \(b\) has even leading coefficient and odd
linear coefficient. The difference at two arguments is their
difference times an odd number. It therefore permutes the
residues modulo every \(2^h\). Each complete vertical period
has exactly one match, obtainable by lifting a bit at a time.

## Controlling both basis vectors

Set \(H=2^{\lfloor(r-1)/2\rfloor-4}\), between
\(\sqrt B/32\) and \(\sqrt B/16\). A nonzero vector of
supremum norm below \(H\) can be written \(2^s(u,v)\)
with \(0\le s<\log_2 H\) and both \(u,v\) odd, by the
lattice condition after division. Modulo \(B/2^s\) it gives
\[
 u x_0+3v y_0=0,\qquad
           (u^2+12v^2)x_0^2=-3v^2 .
\]
The second identity uses \(Q(x_0,y_0)=-1\bmod B\).
There are at most four odd roots, and the first congruence
fixes \(x_0\bmod4\) since \(y_0=1\bmod4\), leaving at most
two. Thus at most \(2^{s+2}\) cells arise for each ordered
pair. There are \((H/2^s)^2\) possible signed odd pairs.
Summing over \(s\) gives fewer than \(8H^2\le B/32\) cells.

In every other cell \(\|w\|\ge\sqrt B/32\) and
\(\|z\|\le2B/(\sqrt3\|w\|)<37\sqrt B\). Hence
\(\|p\|<37\sqrt B,\ \|q\|<74\sqrt B\). Both coordinates
of \(q\) are nonzero and have the same 2-adic valuation
since \(\|q\|<B\) and the lattice coefficients are odd.
No odd prime divides both, by the determinant.

## A whole rectangle with the correct leading bits

Let \(N_{\rm mid}\) be the midpoint of the width-\(X/2^g\)
bin of \(N_e\). For \(g\ge3\) it lies in \([3X/4,7X/8]\).
Use the real center
\[
       x_c=2^{k-2},\qquad y_c=\sqrt{(N_{\rm mid}-X/4)/3}.
\]
Here \(0.40<y_c/2^k<0.46\). In lifted coordinates the
center has horizontal coordinate in \((T/2-1,T/2)\) and
vertical coordinate in \((0.70T-1,0.73T)\). Round the two
coefficients of the center relative to any affine origin in
the \(p,q\) basis to the nearest integers. This picks a point
of the coset within \(56\sqrt B\) of the center. Comparisons
against the one square root suffice for exact rounding.

Starting there take all \(0\le a,b<n\). The displacement
from the real center is bounded by
\[
             167n\sqrt B\le167\cdot2^{-g-13}T .
\]
The rectangle stays in the box with \(y>0\). By the difference
of squares and the \(R,4R\) coordinate scales,
\[
 |Q-N_{\rm mid}|
 \le 28\cdot2^kR\cdot167n\sqrt B
 \le (2338/8192)2^{-g}X < 2^{-g}X/2.
\]
Every point has the exact requested leading bits.

## Odd moduli and primitive points

The affine map from \((a,b)\) to \((x,y)\) has determinant
\(\pm4R^2B\), a unit modulo \(V\). For each prime
\(\ell>3\) dividing \(V\), the norm has
\(\ell-(\frac{-3}{\ell})\) solutions modulo \(\ell\)
at a unit right side, by the split or nonsplit norm count.
At three there are six since \(N_e=1\bmod3\).
Every solution is nonsingular and lifts with a factor
\(\ell\) per further power. Thus \(C(V)\ge\varphi(V)\).
At the wheel, using the [wheel ratio](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycleadvice.md),
\[
       C(W)\ge2\varphi(W)=4W/(m/\varphi(m))>W/4 .
\]

Each of the \(C(V)\) pairs fixes \(a,b\bmod V\).
At least \(n/(2V)\) rows have the required \(a\).
On each, the permutation fixes \(b\bmod2^h\) and CRT
combines it with \(b\bmod V\). The number \(H_1\)
of positions in this progression is at least
\(\lfloor n/(2^hV)\rfloor\ge2^{914}\) by (1), and
also at least \(n/(2^{h+1}V)\).

The physical step is \(R2^hV(q_1,4q_2)\). Write
\(q=2^s q'\) with odd coprime components. At the first
point \((x_b,y_b)\) of a progression put
\[
                 D_*=4q'_2x_b-q'_1y_b .
\]
This odd, nonzero integer is constant along the progression.
Its magnitude is below \(2^{2k+2}\), so it has fewer than
\(2^{29}\) distinct prime divisors. Any common prime divisor
of the coordinates divides \(D_*\). Primes of \(V\) cannot
divide both by the unit norm. Each remaining prime is above
1129 and forbids at most one residue of the progression index
since at least one step component is a unit there.

For those primes with a forbidden residue the sum of
reciprocals is bounded by
\[
       1/1131+\tfrac12\log((1131+2^{30})/1131)<7
\]
using all successive odd integers as a majorant. Consequently
\(\prod_\ell(1-1/\ell)>\exp(-7.007)>2^{-11}\).
Truncate inclusion-exclusion at odd order 31 for a lower
bound. The error for the density is at most the next
elementary symmetric sum \(7^{32}/32! < (0.6)^{32}<2^{-23}\).
For each intersection CRT changes the count from its
length-times-density by at most one. Total rounding costs
less than \(\sum_{i=0}^{31}(2^{29})^i<2^{900}\), a fraction
below \(2^{-14}\). More than \(2^{-12}\) of each progression
is therefore genuinely primitive. Multiplying by the row,
progression and pair counts proves (2). No factorization
of \(D_*\) is required for this bound.

## Physical scale and cost

At \(r=k/2=83048202\) one has \(t=83048201,\ \Lambda=41524100\).
Take \(g=h=20000000,\ V=W\). Then \(\log_2 n=21524087\)
and each good cell has more than \(2^{23046568}\) primitive
points per slot. Across cells this exceeds \(2^{106094768}\)
per slot. Each agrees on the bottom 186,096,406 and top
20,000,000 bits, leaving 126,096,402 middle bits. When
\(2r+2+h-\log_2 S\ge4068\), the low congruence identifies
the unique physical offset by reducing \(P(Q-A)=-SD_e\)
at that precision. With \(g=h=4000000\), (1) even permits
32 million extra odd-modulus bits above the wheel, subject
to the unit condition.

For comparison the original shortest direction \(w\)
gives \(\det(w,(i,j))\) in one residue class modulo \(B\)
with absolute value below \(\sqrt2 T\|w\|\). Using
\(\|w\|\le(4/3)^{1/4}\sqrt B\) gives at most
\(1+4T/\sqrt B\) lines per cell per slot. Solve the positive
quadratic on each line exactly and check integral coordinates,
sign, box, gcd and tag. The direct upper bound is
\[
        2^{24}2^{r-1}(1+4T/\sqrt B)\operatorname{poly}(k).
\]
Balancing at \(r\) near \(2k/3\) gives a worse exponent
than the [angular bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonjoint.md) of \(k/2\)
per slot. Neither enumeration fits the annual acquisition
allowance of 16,720,764–18,381,740 projected T4 seconds.
The local obstruction leaves open an exact method using the
middle bits jointly or evaluating the aggregate directly.
This is a counting argument with no ranking, training, timing,
independent reproduction, prime proof or measured speedup.
