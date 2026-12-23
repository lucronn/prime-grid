# Occupied prefixes in the Gaussian lift tree

## Protocol · 2026-12-18

Use the [fixed TF24 window](quadratic_line_radius_strip_square_budget.md)
and the [single octant](quadratic_line_radius_strip_octant.md).
Give each branch the entire actual start and both exact radial
endpoints. Refine a tangent by one prime factor of \(W\) at a
time. At a prefix \(U\mid W\), try pruning if its low pair and
lifted norm modulo \(8U^2\) have no lattice point in the requested
sector and annulus. Also allow a further congruence from an actual
slot. Seek a deterministic lower bound for occupied nodes,
including nonunit coordinates, repeated primes, either factor
order and sharing of CRT signs. A lower bound above \(2^{67}\)
occupied nodes retires explicit traversal for that model.

* Check an exact recursive row counter against direct positive
  square enumeration at \(a=5\) with \(P=7\), and \(a=7\) with
  \(P=7,35\). Use two-label windows at the midpoint and also at
  the beginning at height five. Compare the two opposite orders
  of the prime factors, including all tested rows and empty
  prefixes. Count leaf savings against the complete seed list.
* At \(a=13,15,\ P=385\), test every covered low pair and sector
  for prefixes through \(P/16\), including extra dyadic moduli
  \(1,2,4,16,64\) wherever the bound applies. Use widths 2, 16
  and 65,536 at first, middle and last starts where available.
  Check the actual radial gap, congruences and angular membership
  with integer arithmetic. On a selected sector check 512
  disjoint slices between consecutive labels. Use a single
  low-priority local thread, no production powers or prime labels.

## What the tree can observe

Write \(D=3^{69863443}, X=D^3/3,\ P=P_{24},\ W=\sqrt{3D}\,P\)
as in the [square-step budget](quadratic_line_radius_strip_square_budget.md).
Let \(m=8W^2\), and take the actual \(k\) consecutive labels
\[
                A,\ A+m,\ldots,B=A+(k-1)m,\qquad
             X/2<A\le B<X,\qquad 2\le k\le65536 .
\]
Both \(A\) and \(B\) are known exactly. Use
\(n=\lceil(D+24(k-1))/W\rceil\) and sector
\(0\le ny-ix<x,\ 0\le i<n\), in the octant \(x>y>0\).
The production sizes give \(nW<2D\). The proof below needs
only \(4nW\le9D\) and \(D\ge 300\).

A prefix at \(U\mid W\) specifies a low pair \(r=(r_1,r_2)\)
modulo \(U\) with \(\|r\|^2=A\bmod U\). Its emptiness test
uses **integer points** in the sector and the full annulus
\(A\le x^2+y^2\le B\), with \((x,y)=r\bmod U\) and
\(x^2+y^2=A\bmod8U^2\). At \(U=W\) this count is exact.
At an intermediate node also allow a positive integer \(M\)
and require the norm to equal **one of the actual labels**
modulo \(8MU^2\). This can use start digits beyond the wheel.
For \(M=1\) all labels give the same residue. For simultaneous
modular tests take the combined modulus. If every label fails
local representability the node is empty before the tree starts.
Otherwise fix any one locally representable label \(N_*\).

The lower bound concerns explicit trees that discard a node
only on emptiness of this relaxation. It also applies to an
exact test of the relaxation that takes one operation per
visited node. Tests of a single exact radius, cancellation
of occupied branches, other constraints on the unknown lifts,
and summing many nodes in one operation require separate analysis.

## A constructive exact tree

For a new prime \(p\nmid U\) combine the low pair with every
local pair by CRT. For \(p\mid U\) the next pair \(r+Uj\bmod pU\)
must satisfy
\[
   2r\cdot j=(A-\|r\|^2)/U\bmod p .
\]
One coefficient is a unit because \(p\) is odd and \(A\)
is a unit. There are exactly \(p\) lifts. This works even
when neither coordinate is invertible modulo the whole prefix.

The [replay](quadratic_line_radius_strip_lift_tree.py) tests
nodes at \(M=1\) by horizontal rows. Put
\[
 c=\frac{A-\|r\|^2}{U}\,2^{-1}\bmod U,\qquad
 g=(r_1,U),\quad h=U/g .
\]
With \(y=r_2+Uv\), first require \(v=c/r_2\bmod g\).
Then \(x=r_1+Uu\) needs
\[
 u=\frac{c-r_2v}{g}(r_1/g)^{-1}\bmod h .
\]
An equation modulo one is vacuous. This gives the exact norm
condition modulo \(U^2\). Bound the positive rows using the
two ray slopes and radii. On each row intersect the integer
square-root bounds on \(x\) with \(ny/(i+1)<x\) and, if
\(i>0\), \(x\le ny/i\). Since the \(x\) stride \(Uh\)
is odd, four consecutive representatives suffice to retain
the classes giving norm five modulo eight. At a proper prefix
stop at the first point. At a leaf count all points by quotient
differences. The children partition the exact completions,
so this needs no expansion of the descendants of an empty
prefix. The price includes failed rows and intermediate nodes.

## Why the upper levels stay occupied

**Claim.** Whenever
\[
                     U M^{3/5}\le P/16 ,
\]
every prescribed low pair in every sector has at least
\(512(k-1)\) different points in the relaxation. This holds
for every full start in range. In particular, every dyadic
\(M\) is locally feasible. For an odd residue five modulo
eight, subtracting \(2^2\) leaves one modulo eight, a square
at every higher power of two. At the odd primes of the
prefix, a unit norm always lifts.

### One lattice for the additional congruence

Choose \(o=r\bmod U\) with \(\|o\|^2=N_*\bmod8MU^2\).
At primes of \(U\) the unit derivative lifts the prescribed
pair to the requested exponent. At every remaining prime take
any local solution. CRT combines them. Set
\[
 \Lambda=\{Uj:j\in\mathbb Z^2,\ r\cdot j=0\bmod U\}.
\]
Its determinant is \(U^3\), since the row is surjective.
The coset \(o+4M\Lambda\) has determinant
\(J=16M^2U^3\). Expanding the norm shows every point in it
meets all the modular conditions, including when \(M,U\)
share primes.

### A line near the requested radius

Fix **any** squared radius \(R^2\in[A,B]\), allowing a
rational endpoint. Take \(w=(2n,2i+1)\), the sector's middle
slope. Use the primitive lattice vector parallel to its
perpendicular, of length \(\ell\). Then
\[
                    4MU\le\ell<12nMU^2 .
\]
The lower bound follows from the coordinate stride. For the
upper bound \(4MU^2\) times either integral perpendicular to
\(w\) belongs to the lattice and \(\|w\|<3n\).
Parallel lattice lines have spacing \(d=J/\ell\). In the
replay the gcd of the two basis dot products with \(w\)
gives one transverse step by Bézout and a primitive kernel
vector, even for a nonprimitive \(w\).

Use the second line inside the disk on the positive side
of \(w\), with signed distance \(s\in[R-2d,R-d]\).
For the constants, \(n\le(9/4)\sqrt{D/3}/P\) and
\(D^{3/2}/\sqrt6<R<D^{3/2}/\sqrt3\). Hence
\[
 \frac{\ell^3}{RJ}
 \le108\,\frac{n^3MU^3}{R}
 <600M(U/P)^3<1,\qquad
 1024n^2MU^2\le\frac{27}4D<R .
\]
In particular \(d\le4MU^2<R/(256n^2)\), so \(s>R/2\).
The half-chord length \(L=\sqrt{R^2-s^2}\) obeys
\[
              \ell<\sqrt{Rd}\le L\le2\sqrt{Rd}.
\]
The sine of the angle between a point on this chord and
\(w\) is at most \(L/s<4\sqrt{d/R}<1/(4n)\).
For each boundary ray \((n,i)\) or \((n,i+1)\), the
determinant with \(w\) has magnitude \(n\), giving angular
sine at least \(1/(4n)\). The whole chord lies strictly
inside the sector. This avoids folding or losing any seeds.

Take the last lattice point on the chord before or at
its positive endpoint. Its signed longitudinal coordinate
is in \((L-\ell,L]\). Thus its squared radial gap is
less than \(2L\ell\le4\sqrt{RJ\ell}\). In particular
\[
 (4\sqrt{RJ\ell})^2
 <3072RnM^3U^5
 \le2304D^2 M^3 U^5/P
 \le (8W^2/512)^2 ,
\]
using \(W^2=3DP^2\). Divide \((A,B]\) into consecutive
half-open slices of squared width \(8W^2/512\). Apply
the construction at each upper endpoint with the same
congruence. These disjoint slices give the claimed count.
The construction uses the actual upper endpoint in every
slice. It does not rely on the start being random.

## Counting directions even under adaptive refinement

At \(U\) the number of seeds is
\(S(U)=U\prod_{p\mid U}(1-\chi_{-1}(p)/p)>U/30\),
using the [local norm calculation](quadratic_line_radius_strip_square_line.md)
and the TF24 inverse product bound. The
[tangent-direction argument](quadratic_line_radius_strip_tangents.md)
gives \(G(U)=S(U)/2^{\omega(U)}\) distinct homogeneous
kernels. Two unimodular rows with the same kernel differ by
a unit scalar, and their equal unit norms force the scalar to
be a sign at each odd prime power. Give the algorithm all
these signs together at unit cost.

Fix a uniform full direction modulo \(W\) for counting only.
Projection to any \(U\mid W\) is uniform on the \(G(U)\)
directions. Each new prime has a constant number of sign
classes, and each further prime-power digit has \(p\) lifts.
This counting argument charges no statistical assumptions
about primes or angular distribution.

Allow the next prime to depend on the start, sector and
current branch. Bound the additional modulus by \(M_0\)
throughout and put \(T=P/(16M_0^{3/5})\ge1\).
For each full direction consider the last prefix \(U\le T\)
on its path. Every such prefix is occupied by the claim
whenever its extra test is locally feasible. Since the
next prime is at most \(2^{24}\), these prefixes satisfy
\(U>T/2^{24}\). Each covers full-direction mass at most
\(30\cdot2^{\omega(W)}/U\). A union bound, permitting
overlapping covers, forces more than
\[
       \frac{P}{16\cdot2^{24}\cdot30\cdot
                   2^{\omega(W)}M_0^{3/5}}
\]
occupied direction nodes **in a single sector**. A variable
choice of \(M\) is covered when at least one slot passes that
local test at every prefix. Powers of two always satisfy this.

There are 1,077,870 distinct primes in \(W\), and
\(\log_2 P>23600394\). With \(M_0=1\) this gives more
than \(2^{22522491}\) nodes per sector. If the evaluator
visits sector and prefix pairs separately, multiply by
\(n\ge D/W\) and use \(nP\ge\sqrt{D/3}>2^{55365467}\).
The resulting count exceeds **\(2^{54287564}\)**.
Even with an extra \(2^{30000000}\) dyadic modulus carrying
start information, the two exponents lose only 18,000,000
each. These counts already exceed \(2^{67}\) one-bit probes
at the nominal annual bandwidth. They apply to a nontrivial
fixed window before any individual-radius descent.

## Replay and decision

The four miniature windows contained five octant points in
total. Both [recursive counts](quadratic_line_radius_strip_lift_tree.py)
agreed exactly with independent positive square enumeration.
The complete lists would have visited 8,064 leaves.

| Prime order | All nodes | Rows tested | Empty internal nodes | Leaves |
| --- | ---: | ---: | ---: | ---: |
| Ascending | 2,748 | 60,990 | 829 | 1,320 |
| Descending | 2,174 | 57,920 | 1,382 | 120 |

The first run reached a wide toy window where \(nW>2D\).
The relaxed proof above covers \(nW\le9D/4\) and retained
the original test. The final row implementation also clips
the \(y\) range using the two sector angles. All 14,661
constructed points passed, including 7,452 with extra modulus
and 1,944 with both seed coordinates nonunits. All 14,661
failed the final full-step congruence, illustrating the cost
of rejecting by the partial condition. All 512 disjoint
slices passed at height 15, sector \(i=\lfloor n/2\rfloor\),
\(U=15,\ M=2\).

Pruning can save actual leaves on small inputs. Retire
explicit traversal of the occupied prefixes at production
scale. A decisive alternative would sum or cancel occupied
directions collectively, or test more of the remaining
congruence in one operation. The [fixed-window plan](quadratic_line_radius_strip_square_budget.md)
still allows 113,550–120,642 seconds per interval including
the stated preparation, proof and replay reserves. No
production speed or density gain follows from these controls.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_lift_tree.py
~~~

The two M4 runs used 1.09 and .67 CPU seconds, 1.23 and
.72 wall seconds, with 60,112,896 bytes maximum RSS per
process. Total 1.76 CPU and 1.95 summed wall seconds.
No production powers, new training data, GPU or cloud runs.
