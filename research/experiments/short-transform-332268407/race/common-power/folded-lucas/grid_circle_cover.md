# A limit on skipping circle directions

The [Farey method](grid_circle_farey.md) can be retired as a route
to prize-size verification by explicit angular search. Even if each
part of an angular cover gets its own direction, translation and
residue modulus, the two models below have exponential cost.
[Verification](grid_circle_cover.py) · [Alternative cyclic calculation](grid_circle_cyclic.md)

Write \(n=17\bmod120,\ R=\sqrt n\), and use the first octant
\(P(\theta)=R(\cos\theta,\sin\theta),\ 0<\theta<\pi/4\). The numerical
bounds use \(2^{166096404}\le R\le 2^{166096450}\), which includes
the ranges of the [earlier sweep](grid_circle_farey.md) and the new
cyclic search. The distinction between a cover and the actual
integer solutions matters. A cover certifies every direction in
the model, even directions which will produce zero points. Methods
that cancel many cells algebraically or use relations between the real
and modular coordinates can escape these bounds.

## Arbitrary directions with one fixed spacing

A test projects onto a primitive integer normal h and uses an interval
I. Count one unit for the interval and one per projected value inspected
from a progression of spacing at most s within it. Allow the projection
to be translated, and allow different progression origins. Rescale
rational slopes to primitive integer normals before measuring the
spacing. The length of I is at most s times its cost, including an
interval that contains no allowed integers. Assume the intervals
cover the real octant by inverse images.

For any measurable set of projected length W, its angular inverse
image on the entire circle has length at most
\[
 2\pi\sqrt{W/(R\|h\|)} .
\]
Indeed after rescaling by \(R\|h\|\) the density in angular measure is
\(2/\sqrt{1-x^2}\) on \((-1,1)\). At fixed length \(w\le2\), the
largest integral puts half the length at each end. It is
\(4\arccos(1-w/2)=8\arcsin(\sqrt w/2)\le2\pi\sqrt w\).

Group intervals by normal and let \(W_h\) denote the union length.
For total cost C, \(\sum W_h\le sC\) and the number m of normals
is at most C. The k-th shortest distinct nonzero integer normal has
length at least \(\sqrt k/3\), by counting the surrounding square.
Hence \(\sum 1/\|h\|\le6\sqrt m\). Cauchy–Schwarz gives
\[
 \frac{\pi}{4}\le\frac{2\pi}{\sqrt R}
 \sqrt{\sum_h W_h\sum_h1/\|h\|}
 \le 2\pi\sqrt{6s/R}\,C^{3/4}.
\]
Thus \(C\ge(R/(384s))^{2/3}\). Even with spacing 120 the cost
exceeds **\(2^{110730925}\)**. This includes disconnected angular
sets, projections chosen adaptively and intervals with no candidates.
It matches the cube-root exponent of the Farey traversal in n.

## Convex cells with varying lattice filters

Allow a separate compact convex region K and full-rank integer
sublattice coset \(a+\Lambda\) at every cell. Charge
\(c=1+\#(K\cap(a+\Lambda))\). This includes a unit for an empty
region. Take any common multiple M of the lattice indices, with
\(\gcd(M,n)=1\). Let Z be uniformly distributed over the solutions of
\(x^2+y^2=n\bmod M\), independently of a uniform octant angle. Membership
of Z in each coset is well-defined because \(M\mathbb Z^2\subset\Lambda\).
Assume that for every such pair of angle and modular solution, some
cell contains the real point in K and Z in its coset. This is the
coverage required when treating arbitrary admissible modular lifts
and the real angle independently.

### A narrow projection for any cell

There is a primitive integer h such that \(h\cdot\Lambda=s\mathbb Z\)
and the width along h is at most \(16cs\). To see this for a
positive-area K, take a triangle of maximal area in K. Send it by an
affine map to the triangle with vertices \((0,0),(1,0),(0,1)\).
Replacing a vertex bounds each barycentric coordinate in absolute
value by one. The image of K lies in \([-1,1]^2\) and contains
\([0,1/2]^2\).

In the transformed lattice take a shortest nonzero vector v of length
\(\lambda\) and complete it to a basis with w whose component along v
is at most \(\lambda/2\) in absolute value. Let H be the perpendicular
component length of w. Minimality gives \(H\ge\sqrt3\lambda/2\)
and \(\|w\|\le2H/\sqrt3\). Rounding in the basis puts a coset point
within \((\lambda+\|w\|)/2\le2H/\sqrt3\) of every location.
The inner square contains c disjoint open disks of radius \(1/(4c)\)
along its midline. Since at most \(c-1\) points are present, one disk
is empty. Therefore \(H\ge\sqrt3/(8c)\).
Projection perpendicular to v in units of H has width at most
\(2\sqrt2/H<16c\). Pulling the linear functional back gives a
dual-lattice vector mapping \(\Lambda\) onto the integers, of the
form \(h/s\) with h primitive and s dividing M. Lower-dimensional
regions have zero angular measure and can be omitted here.

### How much modular mass can one projection take?

For any primitive h, \(s\mid M\), and residue b,
\[
 \Pr(h\cdot Z=b\bmod s)\le
       8\,\frac{s}{\varphi(s)}\,s^{-1/2}.
\]
The Chinese remainder theorem reduces this to prime powers.
At odd \(p^e\), the conic has
\(p^{e-1}(p-\chi_4(p))\) points, where \(\chi_4(p)=(-1/p)\).
Over the prime field this follows by counting \(u^2=x^2-n\) via
\((x-u)(x+u)=n\), then multiplying the character sum by
\(\chi_4(p)\). Each point lifts p ways at every step since n is a
unit, so the reduction is uniform.

Write \(h=(d,v)\), \(D=d^2+v^2\). If p divides D, the projection
cannot be zero modulo p, since its kernel is an isotropic line.
At a nonzero projection the conic equation on that line is linear
modulo p with nonzero derivative, yielding at most one lift for a
specified projection modulo \(p^e\). Otherwise, given the projection,
the cross coordinate solves \(J^2=Dn-b^2\bmod p^e\).
There are at most \(p^{e/2}\) solutions for \(p\ge5\): zero on the
right gives \(p^{\lfloor e/2\rfloor}\), while valuation
\(2j<e\) gives at most \(2p^j\). For \(p=3\) the possible extra
factor \(2/\sqrt3\) is absorbed by the larger conic size \(4p^{e-1}\).
This proves the local bound \(p/((p-1)\sqrt{p^e})\).

For \(2^e,\ e\ge3\), the conic has one odd coordinate and the other
divisible by four. At ambient precision \(2^E,\ E\ge e\), its size is
\(2^{E+1}\), since each multiple of four admits four odd square roots
for the other coordinate. Each fixed pair modulo \(2^e\) has at most
\(4\cdot 2^{E-e}\) lifts. Rotation to the projection and cross
coordinate has kernel size at most two since one of d,v is odd and
\(4\nmid D\). There are at most \(2\sqrt{2^e}\) roots for the cross
square by separating the valuation and using at most four odd roots
(at most two at precision four, one at precision two). This gives
mass at most \(8/\sqrt{2^e}\). The first two precisions are trivial.
This argument allows a nonuniform reduction at two.

### Cost of the whole cover

Put \(F(x)=2(1+\log\log x)\exp(2/\log\log x)\). For \(s\le x\)
in the large-x range here, \(s/\varphi(s)\le F(x)\).
The primes up to \(y=\log x>10^8\) contribute at most
\(e^\gamma\log y\,(1+0.2/\log^2 y)<2(1+\log y)\) by the explicit
Mertens bound. There are at most \(\log x/\log\log x\) larger
prime divisors, each contributing at most \(2/\log x\) to the log.
For \(x=R\) the replay gives \(F(R)<64\) throughout the stated
range. Also \(F(x)/\sqrt x\) decreases for \(x\ge R\).

If \(s\le R\), multiply the angular probability
\(8\sqrt{16cs/R}\) by the modular probability bound. If \(s>R\),
use the trivial angular bound one and the decreasing majorant
at x=s. In both cases a cell covers probability at most
\(8\cdot4\cdot8\cdot64\,c/\sqrt R\).
By a union bound the total cost is at least
\(\sqrt R/16384\ge 2^{83048188}\).
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

## Verification

The replay enumerated 45,099 local and 46,194 composite-modulus slope
cases, including reductions from higher precisions. It detected 54
cases of restricted support at two. For \(n=17,h=(1,4),b=17\),
even exponents at split odd primes attain the local bound. The
combined odd bound is attained at \(s=25\cdot169\) as well.
Five independent Farey examples checked both angular endpoints per
cell and counted ordinary projection costs of 39, 155, 581, 2,328 and
9,300. The verification uses interval arithmetic for the large bounds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_cover.py
~~~
