# Include the candidate index in the square lift

One base list and one three-dimensional computation per base point
give every mark on the [ten lines](grid_sphere_square.md).
Raising the modulus while keeping the candidate index as a variable
saves more than 640 bits in the exponent of the following explicit
enumeration counts.

* Listing all positive odd pairs in the square of side \(\sqrt X\)
  with norm B modulo \(8M^2\), then filtering addresses, requires
  more than \(2^{110731632}\) pairs for **every** admissible B.
* The indexed calculation visits fewer than \(2^{110730988}\)
  base points and enumeration nodes in the worst case, and fewer
  than \(2^{110730970}\) in expectation over the stated draw.
  These bounds use elementary counting alone.
* It still has more than \(2^{110730951}\) different base points.
  The comparison concerns enumeration counts, with additional
  arithmetic per node. On a fixed reduced grid the best measured
  setting was 1.79 times faster than the basic indexed calculation.
  Direct prime tests won the timing comparison.

[Enumerator](grid_sphere_squarelift.py) · [Independent checks](grid_sphere_squarecheck.py) ·
[Full-size arithmetic bounds](grid_sphere_square.py)

## A common list of roots

Write \(U=3^rM,\ r=224,\ T=\max T_l=2450000\) and
\(H=\lfloor\sqrt{N_{\max}}/(2U)\rfloor+1\).
The replay uses \(0\le r\le a\), including r zero on small examples.
Here \(S=8M^2\), so every candidate reduces to B modulo \(4U\).
Take odd \(x_0,z_0\) in \([1,2U)\) with
\(x_0^2+2z_0^2=B\bmod U\). With \(x=x_0+2Uu,\ z=z_0+2Uw\),
the exact linear congruence for each line is
\[
 x_0u+2z_0w-\frac{SD}{4U}i
        =\frac{B-x_0^2-2z_0^2}{4U}+\frac{S}{4U}y_l \pmod U.       \tag{1}
\]
The divisions are integral. Expanding the squares gives equivalence
to equality of the norm and \(N_{l,i}\) modulo \(4U^2\). Both are
three modulo eight, giving agreement modulo \(8U^2\).
For \(r>0\) the index term can carry up to \(2r\) additional trits.
Check actual integer equality at every surviving position, retaining
all multiplicities.

The number of base points at either \(U=M\) or the enlarged U is
\[
        C_U=(2/3)UP,\qquad
        P=\prod_{p\mid W}\left(1-\frac{\chi_p}{p}\right),
        \qquad \chi_p=(-2/p).
\]
Indeed x is a multiple of three and there are two z roots per x
at the ternary component. At \(p\mid W\) the norm has \(p-\chi_p\)
solutions for each nonzero value, by the split product or the norm
from the quadratic field. Odd representatives are unique. The finite
wheel bound gives \(1/11<P<11\) since
\(\prod_{p\mid W}(1-1/p)^{-1}=F/3<11\).
The code combines these choices by the Chinese remainder theorem.

## One basis for all lines

The three variables \(u,w,i\) satisfy a linear congruence with
\(\gcd(x_0,2z_0,U)=1\). For \(g=\gcd(x_0,U)\) solve first for w
modulo g, then for u modulo \(U/g\). The two homogeneous steps at
\(i=0\) increase u by \(U/g\), or increase w by g with the required
u correction. A third step increases i by one with a solution for
the two other coordinates. These give a basis. Only the offset in
(1) changes between lines.

Use the rescaled coordinates
\[
       ((2u-H)T,\ (2w-H)T,\ (2i-T)H).
\]
The entire target box is inside the ball of radius
\(R=\sqrt3 HT\). Reduce the three basis vectors once with FLINT.
The replay checks the squared Gram–Schmidt lengths satisfy
\(d_{j+1}^2\ge d_j^2/4\) using integer determinants. Enumerate
the last coefficient by projecting onto the normal to the first
two basis vectors, then the second by projecting perpendicular to
the first vector, then the first by the ball constraint. Each step
solves one quadratic inequality by integer square root. Filter to
the requested box and line lengths.

For a fixed base point and line, at most \(55+3K\) visited nodes
suffice, where K counts points in the ball of radius
\(\sqrt5 HT\). To see this, a visited partial choice has projected
norm at most R. If all remaining orthogonal lengths are at most R,
round the remaining coordinates successively to the nearest plane.
At most two lengths remain, adding at most \(2R^2/4\) to the
squared norm. This completes the choice inside the enlarged ball.
Different choices at one depth give different completions.
If some remaining length exceeds R, the next lengths can shrink by
at most two per step. At depth one there are at most nine choices
for the last coefficient. At depth two there are at most nine
times five choices. Include one root. Every enlarged point has
\[
              |u|,|w|<2H,\qquad |i|<2T,\qquad |x|,|z|<3\sqrt X.
\]
Across all bases a fixed triple \((x,z,i)\) occurs only once on a
given line. The estimates below include the whole enlarged range,
even for negative and out-of-line i.

## Expected search size

For fixed v, line and i, the residue of \(e+A(y_l+Di)\) modulo
\(A3^{2r}\) specifies the norm target modulo \(8U^2\). Each residue
has probability at most \(2/(L3^{2r})<124Q/U^2\), since \(J/2>3^{2r}\).
The necessary congruence modulo \(8Q\) uses exactly \(2Q/3\) pairs
of odd residues modulo \(2Q\). This bounds the number of possible
signed pairs in the enlarged range by
\[
          (2Q/3)(3\sqrt X/Q+1)^2\le (32/3)X/Q.
\]
Thus for each line and i the mean count is below \(1323 X/U^2\).
Counting the base points, trees and all nodes gives an expectation below
\[
  56\cdot8\cdot10 U+3\cdot4\cdot10T\cdot1323 X/U^2
                 <2^{110730970}.
\]
All ten lines share the roots even though their offsets are random.

## A deterministic estimate for every eligible residue

For \(U=M\) or \(U=3^{224}M\) and any unit target B, consider a
square of side h in the two real lift coordinates u,w. Count
solutions in a half-open square for each of the \(C_U\) base points,
allowing different translations of the square and of the congruence
on every base. The total differs from \(C_U h^2/U\) by at most
\[
                        C_U+1530h\sqrt U.                       \tag{2}
\]
Here we prove (2) for the actual moduli.

The homogeneous lattice at one base point is
\(x_0u+2z_0w=0\bmod U\), of covolume U. Its shortest nonzero vector
in maximum norm has length \(\lambda\le\sqrt U\) by pigeonholing
the integer square of side \(\lfloor\sqrt U\rfloor\), endpoints
included. Take that vector as the primitive step on parallel lines.
If its Euclidean length is l, these lines are spaced \(U/l\).
The chord length of the square has total variation at most
\(2\sqrt2h\), so the error of replacing the integral by the line
sum, in point units, is at most \(2\sqrt2h/l\). Rounding on the
lines adds at most \(1+\sqrt2hl/U\). Since
\(\lambda\le l\le\sqrt2\lambda\), the total error per base is at
most \(1+5h/\lambda\).

Write \(Z=W2^{\omega(W)}\) and let \(N(K)\) count bases with
\(\lambda\le K\), for \(1\le K\le\sqrt U\). We claim
\[
                       N(K)\le297(K^2+KZ).
\]
Count all nonzero vectors in the K box. Split by the common power
\(3^t\) of their coordinates and put \(D_0=K/3^t\).
Since \(K<3^{v_3(U)}\), the shortened vector has a unit coordinate
at three. Its line intersects the unit norm conic in at most two
points modulo \(3^{v_3(U)-t}\). Indeed substitution gives a square
equation with unit right side, with no solution if its leading
coefficient is a nonunit. Lifting on the conic gives at most
\(2\cdot3^t\) choices at the full power.

* For \(D_0\ge W\), each vector residue pair modulo W occurs at
  most \(9D_0^2/W^2\) times. There are \(WP\) conic bases modulo W,
  each with exactly W vector residues on its homogeneous line.
  The sum over t here is at most \(27P K^2\).
* For \(D_0<W\), a shortened vector \((c,d)\ne(0,0)\) allows
  at most \(2^{\omega(W)}\gcd(W,c,d)\) bases modulo W. At a prime
  dividing both coordinates use \(p+1\le2p\), otherwise at most
  two intersections. Summing the gcd over nonzero vectors gives at
  most \(8D_0^2\sum_{b\mid W}\varphi(b)/b^2<88D_0^2\), by counting
  multiples in the square and using \(F/3<11\). Summing
  \(176 K^2\,2^{\omega(W)}3^{-t}\) over \(3^t>K/W\) gives at most
  \(264 KZ\).

Partial summation now gives
\[
 \sum_{\rm bases}1/\lambda\le C_U/\sqrt U+297\sqrt U+
                 297Z\log\sqrt U <306\sqrt U.
\]
The last inequality uses \(\omega(W)=2063687\), the 48,402,918-bit
wheel and \(\sqrt U>2^{55365300}\). This proves (2).

At \(U=M\) take \(h=\sqrt X/(2M)\). For each base include all
positive odd x,z below \(\sqrt X\) by translating the lift box.
Equation (2) gives a relative error below \(2^{-450}\) around
\(PX/(6M^2)\), hence more than \(X/(67M^2)>2^{110731632}\) pairs.
This count is for listing the common congruence first.

At \(U=3^{224}M\), for each enlarged i and line apply (2) with
\(h=4\sqrt X/U\), which covers the signed range. The count is at
most
\[
      8U+6120\sqrt{X/U}+128X/U^2<10U
\]
because \(U^3/X>2^{24}\). Substitution into the node bound gives
\[
        56\cdot8\cdot10 U+3\cdot4\cdot10T\cdot10U
                         <2^{110730988}.
\]
Conversely \(C_U>2U/33>2^{110730951}\) from the full logarithm
\(110730955.64<\log_2 U<110730955.65\). The larger modulus
makes the base list alone far too large for the prize budget.

## Test results

For \(s=6,M=189,B=201203,D=16\) take origins \(8,11,9\) and
widths \(16,8,4\). All four settings returned identical counts.
The timings include the root list and basis construction, with
medians over seven runs on one low-priority CPU thread.

| Extra trits | Base points | Enumeration nodes | Equality checks | CPU ms |
|---:|---:|---:|---:|---:|
| 0 | 144 | 58,746 | 13,048 | 16.082 |
| 1 | 432 | 10,476 | 1,809 | 8.977 |
| 2 | 1,296 | 4,086 | 328 | 17.214 |
| 3 | 3,888 | 2,775 | 88 | 47.454 |

FLINT primality tests on the same 28 inputs took 0.002643 ms per
batch, using seven batches of 1,000 repetitions. Across 21 small
grids and lift settings direct residue histograms reproduced the
exact number of equality checks. On five reduced examples, all
126 multiplicities matched positive integer square counts and
all 126 prefixes matched independent Euler tests based on
\(3N=u^2+8v^2,\ (uv,6)=1\). This identity follows by completing
the square in both pentagonal numbers.

There were 29 odd marks and 25 primes. The decoder proposed
30,778,379, 36,493,739, 21,062,267 and 14,679,082,763, all proved
prime. On the fifth example it proposed 10,195,872,731, which the
final decision rejected. The small wheels use only seven or five
and seven. The full-size probability estimate uses the much larger
wheel in the proof. The Lucas and discriminant decisions agreed with
FLINT on all 126 labels and another 240 controls including 69 primes.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_squarecheck.py
~~~
