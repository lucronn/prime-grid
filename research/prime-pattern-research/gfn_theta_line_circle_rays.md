# Queries centered on a multiple of the candidate square root

## Protocol before the tests · December 21, 2026

Keep the [translated strip](gfn_theta_line_circle_sparse.md#translated-strips-at-every-order)
information model with 65,536 additional bits, the residue of w
at 292,992 auxiliary primes and the all-negative path convention.
Give the selector a new operation at no cost. With any fixed
degree d and coordinate u or v, it may ask for a primitive prime
point at any order within \(2^{85000000}\) of
\(\lambda\sqrt N+\beta\), with arbitrary real coefficients
fixed on the query path. Allow repeated degrees. Require total
panel probability below \(2^{-30000}\) at each of three caps
on queries per rank.

* \(2^{51900000}\) for arbitrary coefficients.
* \(2^{53800000}\) for homogeneous centers, \(\beta=0\).
* \(2^{77900000}\) for homogeneous centers querying v only.

For a moving u query near the vertex of the hyperbola, try
charging the shared low-v region only once for each d. For
offset centers approximate the conic boundaries by chords with
small length and turning. For homogeneous queries charge angular
intervals directly. Use tilted dual boxes, including their thin
edges, and cap any repeated degree by the price of its full box.
Reject on any violated geometric bound or unsupported use of
independence. Check mixed query types, repeated rays and an
offset passing through the vertex. Test chord strips, degenerate
and vertical pieces and tilted dual lattice counts. Keep larger
degrees, a new rotation and more extreme side ratios for transfer.
Require counterexamples to charging a constant transverse width
at the vertex and to retaining only the dual area term.

Use a single low-priority M4 thread for at most about one CPU
second. No GPU, cloud, production levels or fitted predictors.

## What a moving center can cover

All three caps passed. For arbitrary offsets the panel probability
of at least one prime hit is below \(2^{-76656}\). For homogeneous
centers it is below \(2^{-42305}\), and for homogeneous v queries
alone below \(2^{-129772/3}\), at the respective caps above.
These are bounds over the uniform starts. The coefficients and
the degree are chosen on a path with the specified side information.
The center evaluation receives the full \(\sqrt N\) for free.

Use the [sparse model](gfn_theta_line_circle_sparse.md#a-bound-for-sparse-selection)
with \(x=166096418,\ X=2^x,\ J=2^{85000000}\),
\(K=2356679,\ M=PQ_*,\ L=2^{112000000}M\).
The [auxiliary prefix](gfn_theta_line_circle_rectangle.md)
of 292,986 primes has log between 7,355,253 and 7,355,254 in
base two. Adding six more primes of 25 to 26 bits in log gives
\[
 167758314<\log_2L<167758329 .
\]
Fix a rank and an auxiliary class of w. This fixes \(N_0=N\bmod L\).
If it is a nonunit there is no prime hit because all primes in L
are smaller than N. Otherwise \(N_0\) is a unit and is one on the
binary part. A point and d at this rank determine at most one w.

At a prime hit in the [rectangle](gfn_theta_line_circle_rectangle.md),
the integer coordinates are primitive, \(2u^2-v^2=dN\), and
\(u,v>0\). Write \(z=\sqrt N\), so \(2^{-14}X<z<X\).
Since \(d\le2B^2,\ v\le z/B\), all orders at the same d satisfy
\[
 0\le u\le U=2X\sqrt d,\qquad
 0\le v\le V=2X/\sqrt d,\qquad
 v/z\le\sqrt{2/d},\qquad d\le 2X^2.
\]
We use at most \(2^{\omega(d)}\) [primitive slopes](gfn_theta_line_circle_sparse.md#the-primitive-slopes)
\(\rho^2=2\bmod d,\ v=\rho u+dm\), with
\(f(u,m)=(2u^2-v^2)/d=N_0\bmod L\).

### A box in any orientation

Fix a physical rectangle in the \((u,v)\) plane of half lengths
\(A\ge C>0,\ A\le16X\sqrt d\), with arbitrary center and rotation.
At a single slope the number of points is at most
\[
        2^{40}\left(\frac{AC}{dL}+2^K\sqrt L\right).         \tag{1}
\]
To see this, rotate the [product of squared sinc functions](gfn_theta_line_circle_sparse.md#the-dual-box-and-its-edges)
with the rectangle. Translation changes only the Fourier phase.
The rotated periodization converges absolutely. Each unit square
in the rotated axes meets a bounded number of points of a fixed
lattice and the product of the inverse-square tails is summable.
The prefactor is \(32AC/(dL^2)\), and the dual support consists
of \((y,k)=(dh-\rho k,k)\) inside a rotated box with half lengths
\(a=dL/(2A)\le c=dL/(2C)\). The zero frequency has absolute
sum at most \(2^{29}L\), by the binary bound and
\(\prod_{p\mid M}(1+1/p)\le K+1<2^{22}\).
The [complete sum bound for unit targets](gfn_theta_line_circle_sparse.md#translated-strips-at-every-order)
at other frequencies is \(2^{K+7}\sqrt{L\gcd(h,k,L)}\).

The dual lattice has separation at least \(\sqrt{d/2}\).
Indeed \(d\mid y^2-2k^2\), a nonzero integer for a nonzero
lattice vector. To count nonzero pairs with \(g\mid h,k\),
divide by g, obtaining the same lattice inside a box of half
lengths \(a/g,c/g\). In the rotated axes disjoint squares of
side \(\sqrt d/2\) around these points give an upper count
\((1+4a/(g\sqrt d))(1+4c/(g\sqrt d))\) by areas. If any
nonzero pair occurs, \(c/g\ge\sqrt d/2\). Thus the count is at most
\[
          16ac/(dg^2)+10c/(g\sqrt d).
\]
Bound the square root of the gcd by the sum of the square roots
of its divisors. The two sums over \(g\mid L\) are bounded by
\(\sum g^{-3/2}<3\) and \(\sum g^{-1/2}<2^{5000}\).
For the latter use a factor four at two and
\(\exp(2\sqrt K)\) at odd primes. After normalization the edge
term includes \(2^{5000}A/(\sqrt d L)<1\). This proves (1).

For reference set
\[
 a_0=164434522,\qquad e=86235844,\qquad
 X^2/L<2^{a_0},\qquad 2^K\sqrt L<2^e.
\]
The [degree weights](gfn_theta_line_circle_dual_average.md#a-different-modulus-at-each-degree)
satisfy
\[
 \omega(d)<13416000,\qquad
 2^{\omega(d)}\le 2^4 d^{1/3},\qquad
 \sum_{d\le 2X^2}\frac{2^{q\omega(d)}}d<2^{28\cdot 2^q}
 \quad (q=3,4).
\]
Only primes below eight can increase the ratio in the middle
bound. The last uses the reciprocal sum of the ordered \(2^q\)-fold
divisor function.

### Repeated queries near the vertex

Let \(r_d\) count all queries at d on one path, with
\(\sum r_d\le T\). Define \(W_d=\sqrt{r_d J X\sqrt d}\) for
each queried degree. Cover \(0\le v\le\min(W_d,V)\) once by a
rectangle of area at most \(U W_d\). If \(W_d\ge V\) this suffices.
Otherwise keep the remaining regions of the individual queries
only at \(v\ge W_d\).

At fixed z the u gate has length at most \(2J\). It spans at most
\(8UJ\) in \(v^2=2u^2-dz^2\), so at most
\(8JX\sqrt d/W_d\) in v above the cutoff. A v gate has length
at most \(2J\), which also fits that bound because \(W_d<V\).
The map \((z,v)\mapsto(u,v)\) has Jacobian at most \(\sqrt{d/2}\).
Integrate over \(0\le z\le X\) and sum the separate areas including
the common rectangle. This gives
\[
       \mathcal A_d\le10 X\sqrt d\, W_d .
\]
The vertex \(v=0\) is the reason to charge a shared low region.
For instance \(u=z\sqrt{d/2}\) is right at the vertex, and
increasing u by J there permits v of order \(\sqrt{Jz\sqrt d}\).

The main area cost after (1) uses the sum
\[
 \sum_{d:r_d>0}2^{\omega(d)}d^{-1/4}\sqrt{r_d}
 \le T^{1/2}\left(\sum_{r_d>0}\frac{4^{\omega(d)}}{\sqrt d}\right)^{1/2}
 \le 2^{112}T^{3/4}.                                      \tag{2}
\]
The second application of Cauchy–Schwarz uses at most T distinct
degrees and the \(q=4\) reciprocal sum. Thus the main exponent
before numerical constants is at most
\[
        (3x+85000000)/2-167758314+112+\tfrac34\log_2T
        =123886313+112+\tfrac34\log_2T .                    \tag{3}
\]

### Arbitrary offsets and curved edges

Normalize the physical box by dividing u and v by U and V. One
remaining query above the cutoff has a boundary contained in a
fixed number of lines and conics in the unit square. In addition
to the square edges, \(v=W_d,\ 2u^2-v^2=0,\ 2u^2-v^2=dX^2\),
the only required curves in physical coordinates are
\[
      d(y-\beta\pm J)^2=\lambda^2(2u^2-v^2),\qquad y=u
      \ \text{or}\ v.
\]
Squaring adds possible extra cutting arcs. The original unsquared
conditions decide which open regions to retain. After splitting
reducible conics and deleting duplicate components there are fewer
than 20 lines, irreducible conics and isolated points in total.

For any integer \(m\ge1\), each normalized query region of area S
can be covered by at most \(2^{30}m\) physical rectangles with
total area at most \(2^{32}UV(S+1/m^2)\), each satisfying the
length restriction in (1). Here is a construction.

1. Cut vertically at isolated points, vertical lines, vertical
   tangencies, pairwise intersections and the ends of the square.
   There are fewer than \(2^{11}\) cuts and slabs of each kind.
   A line and a conic meet at most twice, two distinct irreducible
   conics at most four times, and a nonlinear conic has at most
   two vertical tangencies. Include each vertical cut itself
   in a strip of normalized width \(1/m^2\).
2. Within a slab there are at most 40 ordered graphs including
   the horizontal edges. Every intervening open region is included
   or excluded throughout. A graph has length at most three and
   total tangent turning at most \(\pi\). Its slope is monotone
   since a smooth conic has no inflection, and a line has constant
   slope. In particular the total variation of height is at most
   two. Use one-sided closures at the ends of a slab.
3. Partition each graph into at most \(8m\) pieces of length
   and turning both at most \(1/m\), by cutting at successive
   increments \(1/m\) of length and of turning. For each pair
   of adjacent graphs use their common refinement in the horizontal
   coordinate, with at most \(16m\) pieces per graph. Each arc
   and its chord lie in a rectangle of sides \(2/m,2/m^2\)
   aligned to the initial tangent. The normal displacement is at
   most arc length times turning. By convexity this same rectangle
   covers the vertical segments between the arc and its chord.
4. Include all these thin rectangles even at boundaries of excluded
   cells. For each included cell take also the trapezoids between
   its two interpolated graphs. Their chords are ordered at both
   endpoints, hence throughout. The symmetric difference from
   the true cell is contained in the thin rectangles. Each
   trapezoid splits into at most two triangles. Under rescaling
   the thin rectangles become parallelograms, which likewise
   split into two triangles. In physical coordinates enclose
   each triangle by a rectangle along its longest side of twice
   the triangle's area. Degenerate edges are already in the
   boundary cover.

These counts are below the stated constants, including the
vertical strips. Each normalized piece has diameter at most four,
and \(V\le U\). This controls the physical side lengths irrespective
of the angle or eccentricity. Isolated contacts, asymptotically
vertical end tangents and coincident boundary pieces are covered.

Take \(m=\lceil 2^{26066226}d^{-1/3}\rceil\). The excess area
and number of boxes in (1) now cost per query, apart from absolute
constants,
\[
 2^{\omega(d)}\left(\frac{2^{a_0}}{dm^2}+m\,2^e\right)
 \le 2^{112302070+4+1}+2^{e+13416000}.
\]
Indeed \(a_0-2\cdot26066226=e+26066226=112302070\).
Add (3) for the true areas. The common low rectangle can be
charged one more error per distinct d.

### Homogeneous gates in either coordinate

Here use the ray variable \(q=v/z\in[0,\sqrt{2/d}]\) and
\(F(q)=u/z=\sqrt{(d+q^2)/2}\). A hit requires q or \(F(q)\)
within \(\varepsilon=2^{14}J/X\) of the prescribed coefficient.
Each nonempty condition gives one interval in q. A true hit is
strictly within the enlarged tolerance since \(z>2^{-14}X\),
so isolated endpoint contacts in the enlargement can be ignored.
At fixed d the union of
their images in \(q^2\) has length at most
\(16\sqrt d\,r_d\varepsilon\), by \(F\le2\sqrt d\) and the
derivatives of \(2F^2-d\) and \(q^2\). The q union therefore
has length at most \(4d^{1/4}\sqrt{r_d\varepsilon}\), since the
preimage of a set of given length under squaring is largest at zero.
The slope \(v/u=q/F(q)\) has derivative at most \(\sqrt{2/d}\).
Extending each component to a triangle with \(0\le u\le U\)
and enclosing along its longest side covers the entire query
union with at most \(r_d\) rectangles. Their total area is at most
\(2^{13}X\sqrt d\,W_d\). Thus (3) still applies up to absolute
constants, and the only further term is \(2^{e+13416000}T\).

### Homogeneous v gates and the full box cap

For v alone each q interval has length at most \(2\varepsilon\).
The same triangle bound and \(XJ/L<2^e\) now cost at most
\(2^{65}2^{\omega(d)}r_d2^e\) at d. To control repeated expensive
degrees, count all their points independently of the gates.

Choose \(L'=2^jM\) with the smallest \(0\le j\le112000000\)
such that \(L'\ge D_d=(X^2/(2^K d))^{2/3}\), taking \(L'=L\)
if the threshold is unattainable. The whole box has axes U and V.
Use the [axis-aligned boundary terms](gfn_theta_line_circle_sparse.md#the-dual-box-and-its-edges)
at \(L'\). Both \(V\) and \(U/d\) equal \(2X/\sqrt d\).
They are less than \(2^{-5000}L'\) because
\(X/\sqrt d=2^{K/2}D_d^{3/4}\) if \(D_d\le L'\), and
\(2^{5001}X<L\) in the upper clip case. The binary factor is
trivial if \(j=0\). Thus the per-slope count is bounded by
\(2^{45}(X^2/(dL')+2^K\sqrt{L'})\). Rounding the modulus up
costs at most a factor two away from the two clips. The full bound,
apart from \(2^{48}2^{\omega(d)}\), becomes
\[
        2^{a_0}/d + 2^{(2x+2K)/3}d^{-1/3}+2^{e-56000000}.
\]
Take the minimum with the ray bound, using the larger absolute
constant. For the first term use
\(\min(r_d2^e,2^{a_0}/d)\le(r_d2^e)^{3/4}(2^{a_0}/d)^{1/4}\).
Bound the other two terms by the full box. Summing by Hölder
with \(q=4\) and \(q=3\), then the uniform degree bound, gives
the three exponents before absolute constants, with \(t=\log_2T\),
\[
  \tfrac34(e+t)+a_0/4+112,\qquad
  (2x+2K+2t+224)/3,\qquad e-56000000+13416000+t .
\]

## Probability and checks · December 21, 2026

Use the largest applicable exponent, allowing 300 bits for all
absolute constants and sums. This covers the box factor \(2^{40}\),
the geometry factors through \(2^{32}\), the ray enlargement,
the full-box comparison and the at most five resulting terms.
Add 23 bits for ranks and 65,536 for binary transcripts and subtract
164,344,589 for the [conditional number of starts](gfn_theta_line_circle_sparse.md#a-bound-for-sparse-selection).
For a given transcript the queries up to the first prime hit
agree with the all-negative path, so one path per transcript
suffices. No independence of repeated queries is used. These
charges give the three probability bounds above. The bounds give
zero time credit in the matched campaign, even granting free
trajectory evaluation, query preparation and negative replies.

Run `python3 -B gfn_theta_line_circle_rays.py`. The
[checker](gfn_theta_line_circle_rays.py) tested 165 mixed slices
and 825 homogeneous ray inclusions. A fixed transverse radius
of four gate widths failed all 165 vertex controls. The 14,112
arc and chord inclusions covered circles, parabolas, hyperbolas
and vertical lines. Of 768 rotated and unrotated dual bounds,
55 required the boundary term, including 13 rotated cases.
The low-priority run used 0.04 M4 CPU seconds, 0.05 elapsed,
17,448,960 bytes peak RSS. No GPU, cloud, training or production
candidates. These checks exercise the inequalities at small
sizes. Independent review checked the geometry and the three
probability exponents. A second run covered 3,584 tilted bounds,
4,090 mixed slices and 5,400 chord inclusions. Omitting the
boundary term failed 32 tilted cases. It took .21 M4 CPU /
.24 wall seconds.
