# Three inequalities for the diagonal bands

I tested the [full ordinary grid](grid_sphere_plain.md) at
\(g=52397727\). For **all 8,388,608 indices at once**, every
positive representation \(x^2+2y^2=N_i\) avoids
\[
  3^g\mid ax+2by,\qquad
  a^2+2b^2=z^2,\quad 1\le z\le 2^{131},\quad 3\nmid z .         \tag{1}
\]
This includes horizontal and slanted directions, with either sign of b.
The test removes more than \(2^{27682655}\) paths per seed of the
[rotation count](grid_sphere_plainjoin.md#counting-directions-exactly).
Even allowing arbitrary z and every depth through s, the same
square-height projection can discard less than \(2^{-55365462}\)
of the raw paths. The [general bound](grid_sphere_plainlimit.md)
addresses directions of nonsquare norm.

[Full calculation with independent floor checks](grid_sphere_plainbands.py)

## Two fractions at the actual exponent

Use \(Q=3^s,\ t_i=1+2Q(c+Li),\ N_i=4Q^2T-t_i^2\) and the
reproducible c,T from the grid. Put \(D=3^{2g}=Q^{3/2}3^{264}\).
Take a root \(\rho\) of \(2\rho^2=-1\bmod D\). The
[doubling lift](grid_sphere_threeproof.md#one-root-defines-the-family)
computes the odd representative and the replay checks its square.
Set \(u=ax+2by,\ v=bx-ay\). Then
\[
 u^2+2v^2=z^2 N_i,\qquad
 3^g\mid u\ \Longrightarrow\
 v=\pm z\rho t_i\bmod D,\qquad |v|<zQ^{3/2}/2.
\]
Indeed \(D\mid Q^2\), the two roots are simple at three, and
\(T<Q/8\). Use \(P=2^{464}\) and define
\[
 A=\lfloor P\{\rho t_0/D\}\rfloor,\quad
 B=\lfloor P\{2\rho QL/D\}\rfloor,\quad
 E=R+2+\lfloor P/(2\cdot3^{264})\rfloor .
\]
Here braces denote fractional parts. The replay computes these with
the low digits of the root for terms containing Q and then checks
both bracketing inequalities with the original products. The
integer E is 26,114,205,428,503.

If (1) holds, write \(h=iz\). There is an integer n such that
\[
       |Az+Bh-Pn|\le Ez,\qquad |h|\le Rz .
\]
This uses an error of at most \(z+|h|\) for the two floors. For any
integer row \((p,q,w)\) put
\[
       W=|wA-pP|+R|wB-qP|+|w|E .
\]
We must have \(P|pz+qh-wn|\le zW\). The replay uses FLINT to
suggest three rows, then checks the determinant and the three
strict inequalities using integers alone. The determinant is
\(-1\) and the respective ratios \(2^{131}W/P\) are below
0.531, 0.598 and 0.425. Each row forces \(pz+qh-wn=0\).
Independence forces \(z=0\), a contradiction.

## How many directions this covers

Parametrize
\(a=m^2-2n^2,\ b=2mn,\ z=m^2+2n^2\) with
\(2^{64}\le m<2^{65},\ m=1\bmod3,\ n=3v,\ 1\le n\le2^{63}\).
Let U,V count m,v respectively. All z lie below \(2^{131}\).
The number of pairs sharing a divisor is at most
\[
     \sum_{k=2}^V (U/k+1)V/k \le 3UV/4+44V.
\]
Multiples of three contribute zero and the other moduli give at
most one m class each. Coprime choices give distinct rational slopes
by strict monotonicity of \(2(n/m)/(1-2(n/m)^2)\). Using both signs
of b gives over \(2^{122}\) slopes. Distinct slopes remain distinct
modulo \(3^g\) since their nonzero cross differences have magnitude
at most \(4\cdot2^{262}<3^g\) and a is a unit. Each direction (1)
corresponds to \(x/y=-2b/a\bmod3^g\). This proves the reported
count from \(2^{122}3^{s-g+1}\).

These counts also apply to the signed tree because both signs of
b are present. The counts concern branches before the address check.
They give no density estimate for actual prime candidates.

## A limit even with exact nearest distances

For any \(1\le g\le s\), this test can discard a direction only
if the distance from \(z\rho t_i\) to \(3^{2g}\mathbf Z\) exceeds
\(z\sqrt{N_i/2}\) at the tested indices. Since \(N_i>Q^3/2^{28}\)
and the distance is at most \(3^{2g}/2\), a necessary condition is
\(z<Z_g=2^{14}3^{2g}/Q^{3/2}\).

For a primitive direction take \(a>0\) and use the same parametrization
with coprime m,n, \(m>0\). This follows by reducing \(b/(z+a)=n/m\).
The common divisor of \(m^2-2n^2,2mn,m^2+2n^2\) is at most two,
so \(m^2+2n^2\le2Z_g\). The resulting box has fewer than \(8Z_g\)
integer pairs when \(Z_g\ge1\). Repeating a direction with a common
scale coprime to three does not change its slope. A primitive solution
with \(3\mid z\) would have a and b both units, which cannot give
\(3\mid ax+2by\). Hence the total possible fraction covered by
these square-height directions is at most
\[
    \sum_{g=1}^s 8Z_g\cdot3^{1-g}<2^{20}/\sqrt Q<2^{-55365462}.
\]

The full run including construction and independent floor checks
used 18.418165 CPU seconds. On six reduced grids 23 primitive
directions gave 5,750 comparisons with 1,175 actual hits. All
agreed with the projection. The interval bound excluded 328
direction, index and depth combinations.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_plainbands.py
~~~
