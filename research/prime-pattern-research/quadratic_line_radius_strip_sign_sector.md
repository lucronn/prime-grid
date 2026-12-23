# Counting CRT signs inside a thin annular sector

## Protocol · 2026-12-18

Use the [TF24 octant](quadratic_line_radius_strip_octant.md)
with its exact first label, stride, two radial bounds and
half-open rays. Test whether sorted partial CRT lists count
all signs of one tangent kernel together. Require an integer
count before parity. Compare with sign-by-sign enumeration
sharing both lists and the reduced basis. Include all setup,
empty sectors, residue filtering and arrangement costs.

The wheel has \(w=1077870\) odd prime factors. With \(S\)
low pairs, \(G=S/2^w\) kernels and \(n\) sectors, even a
free sign count per kernel and sector would leave
\(nG>2^{109653062}\) visits by the octant census. Retire
such an evaluator for production. Test the narrower prediction
that the exponential sign factor itself can be reduced with
an exact aggregate skew bound.

* Check the first and last singletons and a centered window
  of up to five labels at \(a=5,7\) with \(P=7,35\), also
  \(a=5,P=1\). Keep empty ranges. Compare every direction
  and sector to the shared control and every complete count
  to the independent sum-of-two-squares formula. Check ties
  in both rays and both radial endpoints on an integer grid.
* At a fresh height \(a=53\) take the ten odd primes through
  31. Plant a genuine point in a five-label query with a
  deterministic direction. Compare its sector and neighbors
  to all 1,024 signs. Reject on any discrepancy. Use one
  low-priority thread and miniature powers only.

## Signed lifts

Keep \(D=3^{69863443}, X=D^3/3, W=\sqrt{3D}\,P\) with
\(P=P_{24}\), and write \(Q=\sqrt X\). A fixed request is
\[
   N_0=C+8W^2t,\qquad N_1=N_0+8W^2(k-1),\quad 1\le k\le2^{16}.
\]
Here \(C\) can be the first label in the population. The
physical point is \(p=(x,y)\). At a low solution \(p_0\)
of \(\|p_0\|^2=C\bmod W\), lift radially to
\[
 o=(1+Wc)p_0,\qquad
 c=\frac{C-\|p_0\|^2}{W}(2C)^{-1}\pmod W.
\]
This works because \(C\) is a unit and sets the norm modulo
\(W^2\). All lifts are \(o+\Lambda\), where
\(\Lambda=\{Wz:p_0\cdot z=0\bmod W\}\) has determinant \(W^3\).
There is no condition at two yet.

Two low solutions give the same kernel exactly when they
are simultaneous sign changes at the prime powers of \(W\).
The [local argument](quadratic_line_radius_strip_tangents.md)
uses unimodularity of each row and its fixed unit norm.
Enumerate one representative per kernel by choosing one
member of each pair of opposite local rows and taking CRT
products. For each \(q=p^e\Vert W\), let
\(\delta_q=-2\bmod q^2,\ \delta_q=0\bmod(W/q)^2\).
Each subset of changes \(\delta_q o\) implements its own
sign choice, since the resulting scalar is plus or minus
one modulo each \(q^2\).

Fix a sector \(0\le i<n=\lceil(D+24(k-1))/W\rceil\).
Reduce a basis \(a,b\) of \(\Lambda\) in the scaled coordinates
\[
    u=nx+iy,\quad v=ny-ix,\qquad F(p)=(nu,v).
\]
Make two subset-sum lists of changes, adding \(o\) only to
the first. Reduce every entry into \([0,1)a+[0,1)b\).
Doubling builds the lists in \(O(M)\) vector operations for
\(M=2^{\lceil w/2\rceil}\). Every required point has a unique
description
\[
             p=l+r+h a+j b,\qquad h,j\in\mathbb Z.
\]
The line projection onto \(a\) and determinant with \(a\)
are additive in the summands. The radial discriminant
\(\|a\|^2N_s-\det(a,p)^2\) is affine in the start for each
fixed translate and pair, but generally **quadratic** in the
combined determinant. Sorting separate linear intercepts
alone does not perform this test.

## Translates for the actual cap

Write \(d=n^2+i^2\). Every admissible point lies in
\[
  \left\lceil\sqrt{\max(0,dN_0-N_1)}\right\rceil\le u
       \le\lfloor\sqrt{dN_1}\rfloor,\qquad
  0\le v\le\lfloor\sqrt{N_1}\rfloor .
\]
The scaled width is at most
\(Q+2n^2(N_1-N_0)/Q<2Q\) by difference of squares,
\(nW<2D\) and \(192(k-1)<D\). Height is at most \(Q\).
The scaled determinant \(J=ndW^3\ge3X\). Let \(e=F(a)\),
\(f=F(b)\), with \(\|e\|\le\|f\|\) and sine of their angle
at least \(\sqrt3/2\).

For the \(h\) range take extrema of \(\det(F(p),f)/J\)
at the four box corners, subtract the two lists' separate
coefficient extrema and round inward to integers. Use
\(\det(e,F(p))/J\) for \(j\). Equivalently use unscaled
\((u,v)\) and determinant \(dW^3\), as in the replay.
The two summed list coefficients lie in \([0,2)\).
The resulting widths are bounded by
\(2+\sqrt5 Q\|f\|/J\) and \(2+\sqrt5 Q\|e\|/J\).
There are \(O(1+K)\) translations with \(K=Q/\|e\|\),
including the possibly empty boxes. Here \(\|e\|^2\le
2J/\sqrt3\). This argument also permits several parallel
lines, so the scaled basis can differ from the one-line
choice of the original octant replay.

## Both rays, both radii, all residues

For one translate move \(h a+j b\) into the left list.
The exact sector tests are \(v(l)+v(r)\ge0\) and
\((x-v)(l)+(x-v)(r)\ge1\). For each inequality sort
the left side by decreasing score, then binary-search the
acceptable prefix for each right point. Partition a prefix
of length \(s\) by successively taking the block
\([s\mathbin{\&}(s-1),s)\) and shortening it to its left
endpoint. Group all right points using the same block.
These products partition the accepted pairs without listing
them. A point on either side occurs in at most
\(1+\lfloor\log_2 M\rfloor\) products per pass, since the
blocks of a given size are disjoint. Apply the second pass
inside each product of the first. Preserve right-point order
by physical first coordinate throughout.

Split each resulting product by both coordinates modulo four.
Only sums congruent to \((1,2),(3,2),(2,1),(2,3)\) have
norm five modulo eight. This is a constant number of groups
per point. On each accepted product count right points in
the disks centered at the negated left points through
\(N_1\), then subtract the count through \(N_0-1\).
The result enforces the annulus, stride and half-open rays
simultaneously, including points on either circle. No intervening
label or line parameter is scanned.

Use the [exact disk arrangement](quadratic_line_radius_strip_tangents.md)
with blocks of \(B=\lceil M^{1/3}\rceil\) centers. For a
product of sizes \(c,r\), all block arrangements together
cost \(O((cB^2+r(1+c/B))\log(2M))\), charging the last
partial block by its actual size. This includes sorting
the two arc orders in every occupied slab, tangencies,
both endpoints and all queries. As \(\sum(c+r)=
O(M\log^2(2M))\), each kernel and sector costs
\[
 O\big((1+K)M^{5/3}\log^3(2M)\big)
\]
integer operations plus polynomial work in \(\log X\) for
CRT setup and reduction. Use \(O(\log X)\)-bit operands.
The two lists require \(O(M)\) words. The sorted products
can use \(O(M\log^2(2M))\) words, the disk blocks \(O(B^2)\).
Translations can be streamed. The small replay materializes
their two index ranges as well.

## Bounding skew for every sector

The narrow side in the physical low coordinates can be
shorter than the radical of \(W\). To avoid assuming
uniform angles, reduce the CRT modulus as the box shrinks.
Write
\[
   L=Q/(nW),\qquad Y=L/n,\qquad P/4<Y\le P,\quad
   LY\le W/3.
\]
For \(K\ge T\ge1\) a nonzero vector \(a=W(p,q)\) satisfies
\[
 |p|,|q|\le L/T,\qquad |p+iq/n|\le Y/T.
\]
These follow directly from the two scaled coordinates.
Put \(g=\gcd(p,q,W)\). As in the
[tangent count](quadratic_line_radius_strip_tangents.md),
there are at most \(g\) compatible kernels for this vector.
For each prime \(\ell\mid W,\ \ell\nmid g\), the divided
pair modulo \(\ell\) is nonzero and its normal must belong
to one of \((\ell-\chi_{-1}(\ell))/2\) projective rows.
The permitted fraction among all residue pairs is at most
one half.

For \(g\le Y/T\) start with all primes of \(W\) above 255.
Remove largest primes until the remaining product \(R\)
is at most \(Y/(Tg)\). If \(r\ge1\) primes were removed,
the product before the last removal exceeded \(Y/(Tg)\).
Since the initial product is at most \(P\), this gives
\(256^{r-1}<4Tg\). There are at most 127 omitted odd
primes below 256. Accounting also for divisors of \(g\),
the permitted fraction modulo \(R\) is at most
\[
       2^{-w+129+\omega(g)}(Tg)^{1/8}.
\]
Per permitted class the divided box contains at most
\(9LY/(T^2g^2R^2)\) pairs. Count the possible \(q/g\)
first, then the shifted interval for \(p/g\) at each such
ordinate. The lift factor \(g\) leaves the divisor sum
\[
 \sum_{g\mid W}\frac{2^{\omega(g)}}{g^{7/8}}
 \le 3\prod_{\ell\mid P}(1+16/\ell)<3\cdot31^{16}.
\]
Here \(\ell^{1/8}\le8\), the powers of three contribute
less than three, and the [wheel bound](quadratic_line_radius_strip_dense.md)
controls the Euler product.

For \(Y/T<g\le L/T\) there are at most three choices of
\(p/g\) per \(q/g\), costing at most \(9L/T\) after lifts
for each divisor. Larger \(g\) are impossible. Thus for
each sector separately,
\[
 \#\{K\ge T\}\le
 \frac{9\cdot2^{129}LY\,3\cdot31^{16}}{2^w T^{15/8}}
       +\frac{9L\tau(W)}T.
\]
Integrate from 1 to \(L\), adding \(G\) for the first unit.
The second term contributes less than \(G\), since
\(L/W\le1/P,\ P>2^{23600394},\
\tau(W)=34931723\cdot2^{w-1}\), and \(G>W/(31\cdot2^w)\).
Even the loose average \(K<2^{220}\) follows with room.
No random lattice or random sign assumption enters.

## Replay and decision

The [replay](quadratic_line_radius_strip_sign_sector.py)
passed 32 grid tests, 15 small windows and every per-sector
comparison. The five populations all had labels. Independent
divisor and positive-point checks covered 29 distinct
population positions, with 34 contributions over the windows.
The computation used 5,526 kernel and sector combinations
versus 27,900 pairs of signs and sectors, 25,002 list entries,
9,242 translations, 6,941 ray groups, 2,690 residue groups
and 5,482 disk block queries. Common setup took 62.559 CPU ms.
Grouping cost 82.424 ms versus 36.550 ms enumerating signs
on the shared bases.

At height 53 the planted point's sector and its neighbors
gave counts \(0,1,0\) among 77 sectors. These three queries
used 192 partial entries, 16 translations and 854 block
queries against 3,072 individual signs. Common setup cost
.532 ms, grouping 4.617 ms and shared enumeration 7.860 ms.
This is one selected direction. The timing advantage is
unconfirmed on an independent sample. The full M4 replay
used .65 user and .07 system CPU seconds, .76 wall seconds
and 60,833,792 bytes peak RSS, including the controls and
construction of the planted example.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_sign_sector.py
~~~

For the stated wheel the aggregate bound has sign factor
\(2^{5w/6}\) per kernel and sector, up to the displayed
skew constant and logarithmic factors, versus \(2^w\)
in the control. There remains a Cartesian product of the
\(G\) kernels and \(n\) sectors. Building both reduced lists
for each pair already takes more than \(2^{110191998}\)
entries. Even a streamed bit per kernel and sector alone
costs more than \(2^{109652995}\) years at 320 GB/s.
The [fixed-window schedule](quadratic_line_radius_strip_square_budget.md)
allows 113,550–120,642 seconds per interval after preparation,
proof and independent replay. This method gives no affordable
discovery probability. A further improvement must bypass
individual kernel and sector visits.
