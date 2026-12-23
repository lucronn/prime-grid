# Distant rational probes on the sixfold grid

On every [smooth multiplier](grid_order_new_theta36_chunks.md), more
than **441 billion** sites spread over rational fractions of the grid
period are guaranteed blank without the two extra rings. With both
rings and every offset up to four steps, **18,213,567,392** probes
per candidate are still blank. These are exact counts of the specified
sets of sites, derived from the screen through 150 million.
[Bounds and reduced checks](grid_order_new_theta36_sparseprobe.py)

A second construction below reproduces the [continuation screen through
158 million](grid_order_new_theta36_chunkextend.md) exactly. Its distant
sites give 30,342 strikes at the same 30,313 labels. These conclusions
concern marks in the specified regions. The complete sixfold count uses
many more sites.

## Moving a distant mark back to small coordinates

Use the [sixfold grid](grid_order_new_theta36_chunkalt.md) with
\(\xi=(1+\sqrt{-3})/2,\ h=2\xi-1,\ u=1+kh,\ n=1+3k^2\).
The map from Eisenstein integers to residues modulo n sends
\(\xi\) to \((1+3k)/2\). Its kernel is \((u)\).
Write \(N(a+c\xi)=a^2+ac+c^2\).

Consider two ways of placing a site z near a rational fraction
\(\alpha/d\), with \(\alpha=A+C\xi,\ \gcd(A,C,d)=1\).
Include every offset within L hexagonal steps and the marking rings
through weight w. Write s for the sum of a site offset and a ring shift.
It has absolute value at most \(t=L+w\).

* **Period.** Take all primitive \(\alpha\bmod d\), one per rotation
  orbit, and choose z nearest to \(u\alpha/d\) in the triangular lattice.
  The covering radius is \(1/\sqrt3\), from the circumscribed circles
  of the unit triangles. Put \(\beta=d(z+s)-u\alpha\). Then
  \(N(\beta)\le d^2(1/\sqrt3+t)^2\).
* **Width.** Take \(A,C>0,\ A+C<d\). Round both coordinates of
  \(k\alpha/d\) to nearest integers. Put
  \(\beta=hd(z+s)-u\alpha\). Writing the rounding error as r gives
  \(\beta/d=h(r+s)-\alpha/d\). The squared magnitude is convex in
  the inputs. Evaluate the vertices of the rounding square
  \([-1/2,1/2]^2\), the hexagon of radius t and the triangle with
  vertices \(0,1,\xi\). For \(t=0,2,6\) the upper bounds on
  \(4N(\beta)/d^2\) are respectively 19, 127 and 631.

Here \(d\le25200\), so d and h are units modulo u. In both constructions
the shifted residue is a nonunit precisely when the image of \(\beta\)
is a nonunit. Also \(\beta\ne0\), since otherwise \(d\mid u\alpha\),
forcing \(d\mid\alpha\) by invertibility of u modulo d. A mark therefore
implies some prime dividing n also divides the positive integer \(N(\beta)\).
If the bound on this norm is at most the completed screen cutoff, the
probe is blank. Adaptive selection within these sets gets the same
answer at every step.

## Counting the blank sites

The table uses the built-in cutoff of 150 million. Each row counts its
own set. Different rows can overlap.

| Anchor | Weight w | Radius L | Maximum d | Sites per candidate |
|---|---:|---:|---:|---:|
| Period | 0 | 0 | 21,213 | 441,206,787,944 |
| Period | 2 | 0 | 4,751 | 4,958,203,616 |
| Period | 2 | 4 | 1,862 | 18,213,567,392 |
| Width | 0 | 0 | 5,619 | 24,590,907,157 |
| Width | 2 | 0 | 2,173 | 1,421,676,511 |
| Width | 2 | 4 | 975 | 7,824,833,011 |

For the period use \(d\ge5\). A nonidentity rotation fixing
\(\alpha\bmod d\) would give \(d\mid(\xi^j-1)\alpha\).
Multiplying by the conjugate of \(\xi^j-1\) and using primitivity
forces d to divide \(N(\xi^j-1)\le4\), a contradiction. Divide
the primitive residue count by six. For width anchors use \(d\ge3\)
and keep the whole open triangle.

The raw counts for d are \(d^2\) and \((d-1)(d-2)/2\) respectively.
Subtract the primitive counts at all proper divisors to enforce the
gcd condition. Each center contributes \(1+3L(L+1)\) sites.
Distinct primitive fractions of the period, even allowing translation
by the period and rotation, are separated by at least
\(|u|/(dd')\) before rounding. This follows by clearing denominators
and using that a nonzero Eisenstein integer has length at least one.
Primitivity makes d the least positive common denominator. The width
fractions have separation at least \(k/(dd')\) and lie inside the
open sector, at distance far beyond L from each boundary. At full
size both separations exceed twice the rounding and offset radii.

## An exact copy of the continuation screen

Set \(d=25200\) in the period construction and use no shifts.
Keep centers with \(150000000<N(\beta)\le158000000\). Conversely
every such small vector \(\beta\) primitive relative to d determines
\(\alpha=-u^{-1}\beta\bmod d\), and \(z=(u\alpha+\beta)/d\).
This z is the unique nearest site since \(2|\beta|<d\). Translation
of the lift of \(\alpha\) changes z only by a period. Thus the shell
is in bijection with these vectors up to rotation.

A marked site must have \(N(\beta)=p\) for a prime divisor p of n in
the continuation interval, since two times its lower endpoint exceeds
the upper endpoint. Conversely the kernel of reduction to p is an
ideal of index p. Its generator in the Euclidean Eisenstein ring has
norm p, is primitive, and is unique up to the six units. This gives
exactly one marked site per such p.

Counting one sector \(a\ge1,c\ge0\) by rows and applying inclusion
and exclusion at \(2,3,5,7\) gives **3,032,424** shell sites per
label. A per-label scan would visit 33,095,942,249,328 sites. The
direct screen instead considered 212,179 split trial primes across
all labels, solving for the unique possible odd multiplier at each.

At the reduced wheel through 97, \(e=28\), the 215-bit labels at
\(b=11,13\) are respectively prime and composite. The replay verified
the residue reductions and distinctness of 4,676 period and 12,229
width probes per label with radius one and both rings. The prime had
zero marks. The composite had 554 and 1,533 respectively. The shell
with \(d=24,\ 97<N(\beta)\le139\) had 17 sites per label. Its only
mark had norm 109 on the composite, agreeing with direct divisibility.
The replay took 0.642 single-thread CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_sparseprobe.py
~~~
