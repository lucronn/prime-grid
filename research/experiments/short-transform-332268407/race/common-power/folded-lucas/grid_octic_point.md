# A shorter elliptic certificate for the octic grid

For every prime in the [octic family](grid_octic.md), one supplied
residue proves primality in **55,365,471 elliptic doublings**, using
221,461,884 modular products and one final gcd. A composite in the
family cannot pass with any residue. The known producer needs a large
additional scalar multiplication. The [Euler test](grid_octic.md)
is cheaper for discovery under the schedules below. [Replay](grid_octic_point.py)

## Inputs and verification

Write \(t=2^r v\) for positive odd \(v\), with \(r\) even, \(r\ge4\)
and \(t=4\bmod7\). Set
\[
 A=t(2-t),\quad B=1-2t^2,\quad X=A^2+B^2,\quad Y=A^2,\quad
 N=X^2+3Y^2,\quad G=2^h .
\]
Require
\[
 4\le h\le2r+2,\qquad 2h\le3r,\qquad
 12t^4<(G-1)^2(G-2),\qquad16t^2<G^2.                           \tag{1}
\]
The grid uses \(r=41524074,\ 134217731\le v\le536838145,\ v=11\bmod14\).
Choose \(h=4r/3+40=55365472\). Since \(v<2^{29}\),
\(12t^4<3G^3/4<(G-1)^2(G-2)\), the second inequality holding for
\(G\ge16\). Also \(16t^2<2^{2r+62}<G^2\).

With the supplied residue \(w\), start at \((U,V)=(w,1)\). Repeat
\(h-1\) times modulo \(N\), using the old values in the first line:
\[
 l=UV,\qquad m=(U-V)(U-3V),\qquad
 V'=4l(m+l),\qquad U'=m(m+4l)+V'.
\]
Accept if \(U=0\bmod N\) and \(\gcd(V,N)=1\). No ordinate is needed.

## What the terminal check forces at every prime divisor

The input is odd and \(N=1\bmod3\) directly from the polynomial.
The only possible common prime of \(A,B\) is seven, requiring
\(t=2\bmod7\), so \(\gcd(X,Y)=1\). At every prime \(q\mid N\),
the element \(\delta=-X/Y\bmod q\) squares to \(-3\). In particular
\(q=1\bmod3\).

Use \(E:y^2=x^3+1\) with shifted coordinate \(u=x+1\).
Doubling sends \(u=U/V\) to
\[
 \frac{(U^2-3V^2)^2}{4UV(U^2-3UV+3V^2)}.
\]
Expansion gives exactly the four products above. These two forms have
no simultaneous projective zero in characteristic \(q>3\), and infinity
maps to infinity. The input lifts to a point over \(\mathbf F_{q^2}\).
The terminal check puts its \([G/2]\)-multiple at \((-1,0)\), hence
the point has exact order \(G\). Its abscissa is rational over
\(\mathbf F_q\), so Frobenius acts on the point by a sign \(\epsilon\).

Write \(\mathcal O=\mathbf Z[\omega]\) with
\(\omega^2+\omega+1=0,\ \delta=1+2\omega\) in this ring. Let \(\omega\)
act on the curve by multiplying \(x\) by \(\zeta=(-X/Y-1)/2\bmod q\).
It cycles the three nonzero points of order two. The supplied point
\(P\) and its \(\omega\)-image therefore generate \(E[G]\). Indeed,
suppose \(aP+b\omega P=0\) with \(j=\min(v_2(a),v_2(b))<h\).
Multiplying this relation by \(2^{h-1-j}\) gives a nontrivial relation
on their two distinct \([G/2]\)-images in \(E[2]\), which is impossible.
Frobenius commutes with this automorphism, so acts by the same sign
on **all** \(E[G]\).

For detail on the complex multiplication step, the degree of \(a+b\omega\)
is \(a^2-ab+b^2\), by composition with its dual \(a+b\omega^2\).
The differential map \(a+b\omega\mapsto a+b\zeta\) has kernel an ideal
of norm \(q\), principal since the Eisenstein integers are Euclidean.
A generator has degree \(q\) and zero differential, so factors as
Frobenius followed by an automorphism. The six automorphisms fixing
the origin in this characteristic are the six Eisenstein units.
Thus Frobenius belongs to \(\mathcal O\). An element of \(\mathcal O\)
killing \(E[2]\) has both coefficients even, by the same order-two
independence. Induct with \([2]E[2^j]=E[2^{j-1}]\). This shows
Frobenius is \(\epsilon\bmod G\) in \(\mathcal O\), so \(q\) has a
generator of norm \(q\) congruent to 1 modulo \(G\).

## Excluding a composite by its norm

Put \(\pi=X+Y\delta\). The exact expansion is
\[
 \pi=1+4t^2\delta-4t^3(1+\delta)+t^4(5+\delta).
\]
If \(q\) is proper, orient its generator by conjugation to divide
\(\pi\), since \(q\mid\pi\bar\pi\). This preserves its congruence.
As \(\pi=1\bmod G\), we get
\[
                \pi=(1+G\mu)(1+G\nu),\qquad
                \mu,\nu\in\mathcal O\setminus\{0\}.
\]
The octic polynomial gives \(N<28t^8\) by grouping its successive
negative and positive lower terms. Since nonzero Eisenstein integers
have magnitude at least one, (1) yields
\[
 |\mu+\nu|\le|\mu\nu|+1
       \le|\pi|/(G-1)^2+1<G/2.
\]
Reducing modulo \(G^2\) fixes \(\mu+\nu\equiv4t^2\delta/G\bmod G\).
The right side has magnitude below \(G/2\). Distinct representatives
in this coset are separated by at least \(G\), so equality holds.
The discriminant must satisfy
\[
 G^2(\mu-\nu)^2
 = (4t^2\delta)^2-4(\pi-1-4t^2\delta)
 =4t^3\big[(4-17t)+(4-t)\delta\big].
\]
Two is inert in \(\mathcal O\), and \(1+\delta=2(1+\omega)\) is
twice a unit. The bracket has valuation three, since \(r\ge4\).
The right side has odd valuation \(3r+5\), impossible for a square.
This also covers a repeated prime divisor.

## Producing a witness at a prime

Suppose \(N\) is prime. With the stated action of \(\omega\), \(\pi\)
has degree \(N\) and zero differential. Frobenius is a unit times
\(\pi\). All points of order two are rational and \(\pi=1\bmod2\),
so the unit is a sign \(\sigma\). The rational point \((0,1)\) has
order three and is fixed by \(\omega\), giving \(\sigma=X\bmod3\)
with sign in \(\{1,-1\}\). Set \(a=2r+2\). The exact valuation of
\(\pi-1\) is \(a\), since \(Y=t^2(t-2)^2\) and \(X-1=t^3(5t-4)\).
Thus \(\ker(\pi-1)\) contains \(E[2^a]\) and its 2-primary part is
exactly \(E[2^a]\), by taking norms and using inertness. This group
consists of points sent to their \(\sigma\)-multiple by Frobenius.

Find \(x\) with \((x^3+1\mid N)=\sigma,\ (x+1\mid N)=-\sigma\)
using Legendre symbols. For \(\sigma=-1\), take \(x=3\), since
\(N=5\bmod7,\ N=1\bmod4\) gives \((28\mid N)=-1\).
For \(\sigma=1\), the count of eligible \(x\) is at least
\((N-4-2\sqrt N)/4\). Indeed for the quadratic character \(\chi\) sum
\((1-\chi(u))(1-\chi(u^2-3u+3))\) over \(u=x+1\). The quadratic
sum is \(-1\), and the cubic sum is at least \(-2\sqrt N\) by
Hasse. Removing the three possible zeros costs at most five in total.
For small trial coordinates the symbols use small residues by reciprocity.

The chosen point \(Q\) lies outside twice this group. The shifted
doubling formula would otherwise make \(x+1\) a square divided by
\(4y_R^2\) for a half \(R\) in the group, giving character \(\sigma\).
Compute on the twist \(y^2=x^3+d^3\) with \(d=x^3+1\) and rational
point \((dx,d^2)\). The abscissa on the original curve is recovered
by dividing by \(d\). The cofactor is
\[
 \theta=\frac{\pi-1}{2^a}
       =v^2\big[(3+\omega)t^2/2-2(1+\omega)t+\delta\big].
\]
It kills the odd part and is invertible on the 2-primary part.
Thus \(R=\theta Q\) has exact order \(2^a\). Save
\([2^{a-h}]R\) and continue to \([2^{a-1}]R\). Rotate the saved point
by the power of \(\omega\) carrying this endpoint to \((-1,0)\).
Its shifted abscissa is the required residue.

## Cost of the two stages

* With a supplied residue the check costs \(4(h-1)=221461884\)
  modular multiplications, plus small linear operations and a gcd.
  This count treats a general multiplication and a square equally.
* The inner cofactor has sparse coefficients at shifts \(0,r+1,2r-1\).
  First compute \(J=[v^2]Q\) with at most 57 doublings. Precompute
  \((3+\omega)J,\ -(1+\omega)J=\omega^2J,\ \delta J\) with one
  doubling and at most three additions plus automorphisms.
  Joint binary multiplication by \(v^2 2^{2r-1},v2^{r+1},1\)
  on these points spans at most \(2r+57\) bits. Including the outer
  \(v^2\), this takes at most \(2r+114=83048262\) full elliptic
  doublings and 147 additions. A standard Jacobian doubling with
  zero linear coefficient takes four squares and three products.
* The abscissa chain after the cofactor takes \(a-1=83048149\) doublings
  including verification, or 332,192,596 products. The doubling terms
  alone in the stated worst-case schedule total 913,530,430 products.
  Setup, additions, exceptional cases and coordinate conversion cost extra.
  The [direct Euler test](grid_octic.md) avoids this producer.

At a prime the exact number of accepting residues is \(2^{2h-3}\).
The preimages of \((-1,0)\) under \([G/2]\) form a coset of size
\((G/2)^2\), with rational abscissas by the sign action on \(E[G]\).
Each opposite pair gives one residue. A fixed nonconstant rational
function of a uniform field seed, of degree \(D\), hits the accepted
set with probability at most \(D2^{2h-3}/N\). Even a 50% chance requires
\(\log_2 D\ge\log_2 N-2h+2\). A straight-line field calculation with
free affine combinations and \(b\) products or divisions has degree at
most \(2^b\), by keeping a common denominator. This argument leaves
specific constant witnesses and other generation methods open.

## Checks

On 595 smaller labels satisfying (1), FLINT and the Euler check agreed.
All seven primes yielded certificates, four with sign plus and three
with sign minus. The replay uses affine point arithmetic, independently
checks the ordinary scalar corresponding to \(\bar\theta\theta\),
and verifies the projective residue. Tests one doubling shorter or
longer rejected all seven. All 4,116 supplied-residue checks on the
588 composite labels rejected.

The parameter check is essential. At \(t=11\cdot2^6\) the composite
\(N=193\cdot8725140179465954168641\) admits a residue \(w^2=3\bmod N\).
It passes the terminal check at \(h=2\), which violates (1).
The full-size calculation checked parameter inequalities and operation
counts only. The small replay took 5.68 CPU seconds on one thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_octic_point.py
~~~
