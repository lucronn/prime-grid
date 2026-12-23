# Excluding a long stay at every position in the ternary tree

At \(k=104795193\), **no path with 69,863,458 consecutive A steps**
reaches the target. This includes runs starting or ending anywhere.
A single calculation covers all 34,931,735 possible positions, across
the [whole prime search](grid_sphere_threeproof.md). The independent
check even works at target depth **69,863,477**, which contains
\(3^{34931700}\) finer folded classes at depth \(S=104795177\).

The result accounts for more than \(2^{55365512}\) paths beyond the
[earlier terminal exclusion](grid_sphere_threeproof.md#eliminating-a-complete-part-of-the-square-sum).
The fraction of all unrestricted paths covered by this new run condition
is below \(10^{-33333333}\). The remaining paths determine the screening
answer. The [three-part join](grid_sphere_threejoin.md) handles arbitrary
runs at reduced lengths.

[Full-size test](grid_sphere_threestay.py) ·
[Independent small-residue calculation](grid_sphere_threestaycheck.py)

## Moving the run

Use the original signed [rotations](grid_sphere_three.md#three-children-and-one-parent).
Put \(g=69863458,\ q=3^g,\ \epsilon=(-1)^g,\ R=k-g=34931735\).
If any run has length at least g, select its **last g steps**.
Let \(i\ge1\) be the level before the chosen block and \(h\ge0\)
the number of steps after it. Then \(i+h=R\). The incoming triple obeys
\[
 x^2+2t^2+2y^2=5\cdot9^i,\qquad t=2x\bmod9,\quad 3\mid y,\quad 3\nmid x.
\]

Pull the last coordinate test (the t entry) back through the suffix.
Starting at \((0,1,0)\), a reversed step sends \((\alpha,\beta,\gamma)\) to
\[
 (\alpha+2\beta,\ \beta-4\alpha,\ 3\gamma),\qquad
 (\alpha+2\beta,\ 3\gamma,\ \pm(\beta-4\alpha)).
\]
Thus \(2\alpha^2+\beta^2+\gamma^2=9^h\). For positive length,
\(\alpha\) is a unit at three and \(\beta=0\) or \(-\alpha\bmod3\),
by induction from the first step. In particular \(\beta-4\alpha\)
is a unit, also at the initial row. The first forward step after a run
must be a switch if one exists. Therefore \(\gamma\) is a unit when
\(h>0\), and zero when \(h=0\).

Put \(\rho=\sqrt{-2}\) and form
\[
 a+b\rho=(1+\rho)^g,\quad u+v\rho=(x+t\rho)(\beta+\alpha\rho),
 \quad P=y\gamma,\quad X=a u+2b v,\quad Y=a v-b u.
\]
Then \(a^2+2b^2=q\), with \(a=b\ne0\bmod3\).
Also \(v=2u\bmod9\), since
\(v-2u=\beta(t-2x)+\alpha(x+4t)\).
An A step multiplies the plane by \(1+2\rho=-(1-\rho)^2\)
and y by three. Consequently the final signed t is
\[
 z=\epsilon(-2bX+qv)+qP .
\]
Writing \(C=u^2+2v^2\) gives the **same ellipse for every split**,
\[
 X^2+2Y^2=q C=q(5\cdot9^i-2y^2)(9^h-\gamma^2)
 \ \le\ 5q\,9^R.
\]

## Two progressions

Require \(2z^2+1=0\bmod q3^L\), where \(1\le L\le g\).
Reduction modulo q gives \((2aX)^2=1\bmod q\).
A simultaneous sign change of the incoming triple changes the signs of
\(u,v,X,Y,P,z\). Choose \(2aX=1\bmod q\) and put \(B=(2aX-1)/q\).
Expansion, cancellation and division by q give
\[
      2X^2-B-4bX(v+\epsilon P)=0\bmod 3^L.                  \tag{1}
\]
Since \(v=-u\bmod3,\ a=b\bmod3\), the sign choice implies \(u=1\bmod3\).
Now \(P=0\bmod3\) gives \(B=1\bmod3\). From \(2bY=aX-qu\)
the two conditions are
\[
     2aX=1+q\bmod3q,\qquad 4bY=1-q\bmod3q.
\]
The replay computes the least nonnegative representatives \(X_0,Y_0\)
by doubling the precision of unit inverses. It checks both congruences,
the norm q and the exact divisions
\[
 u_0=(aX_0-2bY_0)/q,\qquad v_0=(bX_0+aY_0)/q.
\]
The solution \(P_0\) of (1) passes the original quadratic test directly
modulo \(q3^{54}\).

All possible pairs have \(X=X_0+qr,\ Y=Y_0+qs\), with \(3\mid r,s\).
The displacements in \(u,v\) are \(ar-2bs,br+as\). Equation (1)
then gives the displacement in P as \(\epsilon(br-as)\bmod3^L\).
Indeed B changes by \(2ar\), and \(-a/(2bX)=2b\bmod3^L\).
Thus all remaining operations use small integers. The ellipse becomes
\[
 (X_0/q+r)^2+2(Y_0/q+s)^2\ \le\ 5\cdot3^{2k-3g}=2657205 .
\]
The floors of \(2^{72}X_0/q,\ 2^{72}Y_0/q\) are respectively
3739789527154715512844 and 2436148513791321400581. The first
calculation enlarges each coordinate interval by one unit at that scale.

## How one test covers every position

The identity that removes the position is
\[
 D=2P^2-C=5\cdot9^i\gamma^2+2\cdot9^h y^2-5\cdot9^R.        \tag{2}
\]
Take \(L=54\). The program keeps a cell open if P or D vanishes at
this precision after the prefix test. Neither exception occurred.
Thus \(h>0\), and \(e=\nu_3(P)=\nu_3(y)\). If D is nonzero modulo
\(3^L\), exactly one of \(i,h+e\) is below \(L/2\) since \(R\ge2L\).
It follows that \(\nu_3(D)=2m\) with \(m=\min(i,h+e)\)
and \(D/9^m=2\bmod3\).

* At \(i=m\), equation (2) gives
  \((D/9^m)y^2=5P^2\bmod3^{L-2m}\).
  The square is at most \(5\cdot9^m/2\).
* At \(h=m-e\ge1\), it gives
  \((D/9^m)\gamma^2=2(P/3^e)^2\bmod3^{L-2m}\).
  The square is at most \(9^h\).

The largest observed e and order of D for nonzero pairs were 13 and
12. The square bounds are smaller than the respective moduli, so
one residue and one integer square test suffice in each possible case.

| Test that removed the cell | Count |
|---|---:|
| Incoming relation modulo nine | 437,252 |
| Odd order of D | 54,650 |
| Wrong leading unit | 82,010 |
| Neither short end possible | 81,961 |
| Total | 655,873 |
| Open | 0 |

## A second calculation at lower precision

The [checker](grid_sphere_threestaycheck.py) takes the two scaled floors
and low residues from the full run. It reuses that projection. It covers
the larger square \(|r|,|s|\le1632\) since both floors are below \(2^{72}\)
and \(2657205<1631^2\). It drops the incoming relation modulo nine.
To compute C directly it uses
\[
 C=C_0+r/a+s/b\bmod3^{54},
\]
by expanding \(X^2+2Y^2\) and dividing by q.
For all **1,185,921** pairs, P and D are nonzero modulo \(3^{18}\).
Only the first 19 trits of P are used.

Let \(w=y/3^e\), so \(w,\gamma\) are units. Since
\(0<|y|\le\sqrt{5/2}\,3^i\), we have \(e\le i\).
Division of (2) gives an integral 3-adic ratio
\[
 \frac{D}{P^2}
   =\frac{5\cdot9^{i-e}}{w^2}+\frac{2\cdot9^h}{\gamma^2}
          -\frac{5\cdot9^{R-e}}{w^2\gamma^2}.
\]
At precision 18 the last term vanishes, and at most one of the first
two contributes. Its height n is between zero and eight and the
unit denominator before squaring has magnitude at most
\(\sqrt{5/2}\,3^n\) or \(3^n\), respectively. Enumerating all such
unit denominators gives **883** possible residues including zero.

For the 273,677 integral ratios, reduce both the ratio and the set to
\(19-e\) trits. This precision suffices since \(P/3^e\) is known to
\(19-e\) trits and C to 54. No ratio lies in its required set.
This rules out even the shallower target \(2z^2+1=0\bmod3^{g+19}\).

## Coverage and cost

Since \(2g>k-1\), two disjoint such runs cannot occur. The last g
steps of the unique qualifying run determine the cut. At \(h=0\)
there are \(3^{R-1}\) unrestricted paths. Each of the \(R-1\) other
positions has \(2\cdot3^{R-2}\), because the next letter is a switch.
The total is \(69863471\cdot3^{34931733}\). Only the terminal part
overlaps the earlier terminal exclusion, since \(g+52397598>k-1\).
The search still requires a method for the vast majority of paths.
Decreasing g by one multiplies the ellipse area by 27.

The M4 replay checked 196,832 reduced rotation products including
12,327 hits modulo \(3q\), plus 455 controls where the short-end
test must keep an actual path. Full projection took 14.966951 CPU
seconds. Projection and elimination together took 16.418274 seconds,
with 611,827,712 peak resident bytes. The second calculation took
0.661431 CPU seconds on the saved small residues. Both used one
low-priority thread. Exploration and smaller replays were additional.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_threestay.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_threestaycheck.py
~~~
