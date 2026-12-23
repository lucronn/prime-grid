# Shorter clipped unary products and the exact large-prime filter

## Two rectangles at physical period \(X/64\)

Use the [rounded grid](prime_cube_compact.md), \(k=166096404\),
\(X=2^{2k}\), with target residue two at five and one at the
other odd wheel primes. Write \(x=2i+1,\ y=2j+1\) positive,
\(u=4x^2/X,\ v=3y^2/X\), so \(F=X(u+v)\). Every target
\(N\) lies strictly between \(3X/4\) and \(7X/8\). Keep two
disjoint rectangles of unary inputs,
\[
\begin{array}{c|cc}
 & u &v\\ \hline
1 &(0,7/16)&(5/16,7/8)\\
2 &[7/16,7/8)&(0,7/16).
\end{array}
\]
Every exact representation occurs once. Throughout both
rectangles \(|F-N|<9X/16\).

At a wheel prime \(p\) with prescribed nonzero residue \(n\),
let \(A_p\) be the possible first-coordinate values,
\[
 A_p=\{4s^2\bmod p:\ \exists t,\ 4s^2+3t^2=n\bmod p\}.
\]
Independently require \(4x^2\in A_p,\ n-3y^2\in A_p\).
Thus a false match \(F=N+hU\) requires
\(hU\in A_p-A_p\). The five small projections here are

| \(p\) | \(A_p\) |
|---:|---|
| 3 | 1 |
| 5 | 0, 4 |
| 7 | 1, 2 |
| 13 | 0, 1, 4, 10 |
| 23 | 0, 1, 6, 8, 12, 16, 18 |

Take \(U=X/64\). A nonzero alias has \(0<|h|<36\).
The first three rows require \(h=0\bmod3\) and
\(h=0,\pm1\) modulo both five and seven. They leave
\(|h|=6,15,21\). At 23, \(2^{11}=1\) and \(2k=2\bmod11\),
so \(U=1/16=13\bmod23\). The differences omit both
\(\pm9\) and \(\pm3\), excluding 6 and 21. At 13,
\(U=-1\) and the differences omit \(\pm2\), excluding 15.
Only integer equality remains. The same geometry works
for every descendant and every anchor.

At \(U=X/128\), the formal lag 33 survives all five tests.
Its residues \(33U\) at \(3,5,7,13,23\) are respectively
\(0,1,-1,3,-4\). Doubling the lag at each further halving
keeps that displacement. Hence \(X/64\) is the shortest
dyadic period certified by these five difference sets and
the displayed absolute displacement bound. A surviving
formal lag need not give an actual representation.

For the first arm or any suffix cube let \(N_*\) be its
fixed-prefix label, \(I\) its free bits, \(m\) the step and
\(\Delta_b\) the shifts. With \(T_i=i(i+1)/2\), form
\[
 [z^{(N_*-7)/8}]\,
 \left(\sum_{r=1}^2
     \left(\sum_{i\in L_r} z^{4T_i}\right)
     \left(\sum_{j\in R_r} z^{3T_j}\right)\right)
 \prod_{b\in I}(1+z^{-m\Delta_b/8})
 \quad\bmod (2,z^{X/512}-1).
\]
Here the input sets include the projections. The exponents
are unscaled since the original odd multiplier can be
undone. The mask is shared after adding the two products.
This returns the ordinary parity. The two normalized
circles have \(2^{332192800}\) positions in total, a factor
16 fewer than the one \(X/16\) circle in the [original
clipping test](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
Even one pass over these positions exceeds the optimistic
annual allowance of \(2^{74}\) visits. This comparison counts
dense positions only. It gives no timing improvement for
the priced search or cost for an implicit coefficient read.

For explicit unary generation the five local counts for
\(x\) are \(2,3,4,7,13\), and those for \(y\) are
\(3,4,3,7,13\). With \(C=31395\) their products give
2184 and 3276 classes modulo \(C\). Count a shared second
input once per rectangle that uses it. The total number
of unary visits is
\[
 \frac{2^k}{2C}\left(
    2184\sqrt{7/32}+
    3276\left(\sqrt{7/24}-\sqrt{5/48}+\sqrt{7/48}\right)
 \right)\ \pm(2184+2\cdot3276).
\]
Each allowed class with odd parity is a progression of
step \(2C\), with an endpoint error of at most one.
The two first-input intervals concatenate. This leaves
between \(2^{k-5}\) and \(2^{k-4}\) visits before the
products are evaluated.

## What independent unary projections can ever remove

For **every** \(p\ge113\) and every \(n\ne0\bmod p\) the
missing residues of \(A_p-A_p\) are exactly

* \(\{\pm n\}\) for \(p=5\bmod12\), and also for
  \(p=11\bmod12\) when \(n\) is a quadratic nonresidue,
* the empty set in all other cases.

The two exclusions in the first case hold at every such
prime from five up. Thus there is no finite cutoff for
useful primes. There is a finite cutoff for computing their
full difference sets. The rule tests one pair of opposite
lags after reducing \(hU\) at each contributing prime.

To prove this, let \(\chi\) be the quadratic character,
\(a=\chi(n)\), \(\lambda=\chi(-3)\), and \(z=4s^2/n\).
The admissible normalized coordinates have
\(\chi(z)=a,\ \chi(z-1)=a\lambda\), allowing a zero
argument in either test. For normalized difference
\(\delta\ne0,\pm1\), consider the nonnegative sum
\[
 \sum_{z\in\mathbb F_p}\prod_{w\in\{z,z-\delta\}}
            (1+a\chi(w))(1+a\lambda\chi(w-1)).
\]
It is positive precisely when the requested difference
occurs. The four roots are distinct. The single terms
vanish on summation and each unsigned quadratic character
sum is \(-1\), giving total pair contribution
\(-2-4\lambda\). The four cubics cost at most
\(2\sqrt p\) each by the Hasse bound. The monic quartic
has two rational points at infinity on its smooth
genus-one model, giving at least \(-1-2\sqrt p\).
Hence a lower bound is
\[
                 p-3-4\lambda-10\sqrt p .
\]
When \(\chi(3)=-1\), reflection \(z\mapsto1+\delta-z\)
interchanges the root pairs, multiplying each weighted
character by \(\chi(-1)\lambda=\chi(3)\). All the odd
terms then cancel, replacing 10 by 2. In particular
every \(p=5\bmod12\) has lower bound
\((\sqrt p-1)^2>0\). For \(p\ge127\) even
\(p-7-10\sqrt p>0\). The intervening prime 113 is
five modulo twelve.

For \(\delta=1\) and \(\lambda=-1\), the shared test at
\(z-1\) demands opposite signs and forces \(z=1\).
The endpoints then demand \(a=1\) and \(\chi(3)=1\).
This proves precisely the stated inert-prime exclusions.
For \(\lambda=1\) all three signs at \(z,z-1,z-2\)
are \(a\). The corresponding three-factor sum is at
least \(p-3-2\sqrt p>0\) for \(p>9\). Negating a
difference preserves its occurrence. Difference zero
occurs since the same two-factor sum for one coordinate
is \(p-\lambda>0\).

For example, when \(U\) is a unit at an inert prime and
\(p\nmid h\), prescribing \(n=\pm hU\bmod p\) excludes
that lag and its negative. At \(p=11\bmod12\) exactly
one sign is a nonresidue since \(\chi(-1)=-1\). This
uses only separate unary tests. Any revised progression
must also retain its common proof conditions and be priced
with its actual bit lengths.

## The section moments can be changed without changing an answer

The [original full-orbit order](prime_project_arms_reader.md)
depends on the chosen clipping. In the same two-product
construction one can prescribe **all** the first
\(2^{1511357}\) binary Taylor coefficients of the unmasked
section at one, with every physical query preserved.
Here is a construction including all five projections.

Put \(D=2^k,\ L=2^{d-2},\ d=164585019,\ M=2^{k-30}\),
\(r=M/L=2^{1511357}\), \(C=3\cdot5\cdot7\cdot13\cdot23
=31395\), \(H=2CM<2^{k-14}\). The [grid bounds](prime_cube_wheel.md)
actually give \(3/4<N/X<.85\), since \(2m/X<2^{-10}\),
\(mK/X<1/128\) and \(23mY/X\le23/256\).
Use alternative rectangular boundaries
\[
 \begin{array}{c|cc}
     &u&v\\ \hline
 1 &(0,.425)&[.3125,.86)\\
 2 &[.425,.86)&(0,.43).
 \end{array}
\]
Round each index cut up to the first multiple of \(H\)
meeting the indicated boundary, using the same cut on
both sides of the partition at .425. This changes each
normalized boundary by less than .001, since the change
per index in this range is below \(16/D\). Every true
pair is still present once. In rectangle two, allow
arbitrary extra first and second indices in the next
\(H\)-block above each of its two upper limits. Any
extra first coordinate has \(u\ge.86\), and an extra
second has \(v\ge.43\) with \(u\ge.425\). These pairs
all exceed the true labels. The new maxima are below
\(.862+.432\) in rectangle two and \(.426+.861\)
in rectangle one. The minimum is above or equal to
.3125, so the strict \(9/16\) displacement bound and
all five local alias exclusions continue to apply.

Reduce each original complete block modulo \(z^M-1\).
The triangular numbers permute the residues on
\([0,M)\), have period \(2M\) modulo \(M\), and permute
again on the next \(M\) indices by reflection. Every
residue therefore occurs twice per \(2M\) indices. By
CRT the same holds after prescribing any one index
residue modulo \(C\) in a block of length \(H\). The
five filters depend only on that residue. Consequently
each complete block vanishes over the binary field,
also after dilating exponents by four or three.

Write the sum of unmasked products as
\(\sum_{\rho<L} z^\rho B_\rho(z^L)\), with
\(\rho_*=L/2-1\) the target section. Choose one admitted
index residue for each variable modulo \(C\). In the
extra first block add the one index in its chosen class
that is zero modulo \(2M\). Thus \(4T_i=0\bmod M\).
For each desired monomial \(x^h,\ 0\le h<r\), add in
the extra second block the index in its chosen class
whose residue \(j\bmod 2M\) lies in \([0,M)\) and
satisfies
\[
             3T_j=\rho_*+Lh\bmod M .
\]
There is exactly one by the permutation and CRT. The
cross terms with the original blocks vanish after
reduction. Hence \(B_{\rho_*}(x)\bmod(x^r-1)\) is
the prescribed polynomial. As \(x^r-1=(1+x)^r\) over
the binary field this prescribes exactly the stated
moments. General prescriptions can cost exponentially
many extra indices. The zero and unit prescriptions use
no padding and just one pair of extra indices respectively.

For the unit prescription the section order at one is
zero. The odd step reindexing preserves that order.
The first-arm suffix mask then gives order exactly
\(\sum_{b\in I}2^{\nu_2(\Delta_b)}<2^{1511035}\)
by the [rounding bound](prime_project_arms_reader.md).
Without padding the corresponding order is at least
\(r\). Both choices give identical parities on every
physical anchor. This freedom in the cyclic extension
precludes inferring the finite-window order directly
from the order of a particular clipped extension.
The construction and the character estimates are paper
calculations, with no hardware run or timing claim.
