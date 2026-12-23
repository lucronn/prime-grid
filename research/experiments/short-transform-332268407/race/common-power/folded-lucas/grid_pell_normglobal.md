# An archimedean obstruction for the whole Pell norm search

Let \(m=110730871,\ R=2^m,\ c=16d\in\{48,176\}\).
For **every** remaining exponent j in the [Pell norm search](grid_pell_normlift.md),
equality to a grid label would require an odd a with
\[
 \left|1+2\cos(2\pi a/R)+2c\cos(2\pi ja/R)\right|
                       <\exp(-2^{73820576}).
\]
This is a necessary condition. An isolated value that small remains
unexcluded. The argument uses all conjugates, including those near
the real zero curves. [Replay](grid_pell_normglobal.py)

## Every prime divisor splits

Write \(T_j=\zeta^j+\zeta^{-j}\) at a primitive R-th root and
\(\alpha=1+T_1+cT_j\). Its signed real norm is \(-Z_d(j)\),
an odd integer. If an odd prime p divides it, reduce at a prime above
p where \(\alpha\) vanishes. The Frobenius subgroup in the cyclic
real Galois group is trivial or contains its unique involution.
This involution takes \(T_i\) to \((-1)^iT_i\), by the exponent
\(1+R/2\). In the latter case the conjugate also vanishes. For odd j
the sum is 2, and for even j the difference is \(2T_1\). Both are
nonzero since the reduction of \(\zeta\) has order \(R>4\). Hence
**every** prime divisor satisfies \(p\equiv\pm1\bmod R\).
This precludes forced small prime factors even at arbitrary j.

## A uniform positive contribution after truncation

Let \(\mu\) be uniform on the \(R/2\) points
\((x,y)=(a/R,\{ja/R\})\) for odd \(0<a<R\). Put
\[
 F(x,y)=1+2\cos(2\pi x)+2c\cos(2\pi y),\qquad H=2^{48}.
\]
The [short relation exclusion](grid_pell_normlift.md#why-short-relations-force-an-oversized-norm)
ensures \(u+jv\ne0\bmod R/2\) for nonzero \((u,v)\) with
\(|u|,|v|<H\). Thus every such Fourier moment is zero. Every square
of side \(1/H\) has mass at most \(16/H^2\). Indeed at distance
at most \(1/(2H)\) from zero the Fejér kernel
\[
 K_H(z)=H^{-1}(\sin(\pi Hz)/\sin(\pi z))^2
\]
is at least \(4H/\pi^2>H/4\). The product of two such kernels
centered on a square has integral one by its Fourier support.

For \(0<t\le1\), partition x into H columns. At each column center
replace the x term by its value there, with error at most \(2\pi/H\).
On the two y bands satisfying the enlarged inequality,
\(|\cos(2\pi y)|\le2/c\), whence \(|F_y|>10c\).
Each band meets at most \(2+H(t+2\pi/H)/(5c)\) bins.
The mass bound gives
\[
 \mu\{|F|\le t\}\le
 \frac{32}{5c}t+\frac{64+64\pi/(5c)}H \le \frac t6+\frac{65}H .
\]
With \(\delta=R^{-6}\) the mean negative log after clipping
\(|F|\) from below at \(\delta\) is at most
\(\int_0^{6\log R}(e^{-s}/6+65/H)\,ds<1/4\).
The mean square of \(2\cos(2\pi y)\) equals two by Fourier
orthogonality. Its maximum square is four, so at least one third
of points have absolute value at least one. There \(|F|\ge45\).
Thus the mean positive log exceeds one. The clipped log sum is
greater than \(3R/8\).

For a match, the actual sum is \(2\log|Z_d(j)|<8\log R<R/8\)
since each label is below \(R^4\). Points with \(|F|<\delta\)
must therefore supply a log loss greater than \(R/4\).

## Counting the exceptionally close points

The two zero curves are \(y=f(x)\) and \(y=1-f(x)\), with
\[
 w=\cos(2\pi x),\quad u=(w+1/2)/c,\quad
 f(x)=\arccos(-u)/(2\pi).
\]
Every point with \(|F|<\delta\) is within vertical distance
\(\delta\) of one of them, by the y derivative above. Direct
differentiation gives
\[
 f''(x)=-\frac{2\pi}{c}\frac{g(w)}{(1-u^2)^{3/2}},\qquad
 g(w)=w-\frac{(w+1/2)(1+w/2)}{c^2}.
\]
Here \(|f''|<1\), \(g'>1/2\), and g has a single zero in
\((-1/4,1/4)\). Discard x within \(1/R\) of the two inflection
points, losing at most six orbit points. On the rest
\(|f''|>1/(100R)\). Indeed for \(|w|\le1/2\) the cosine derivative
has magnitude above five between x and the inflection in that
half-period, and otherwise the w-distance from the zero exceeds
\(1/4\).

Partition each remaining curve at multiples of \(R^{-1/3}\),
also splitting at the two deleted strips. On one piece any three
distinct orbit points within \(\delta\) of the curve must be
noncollinear. The central point of the graph departs from its chord
by at least \((x_2-x_1)(x_3-x_2)/(200R)\ge1/(200R^3)>2\delta\),
by the lower curvature bound and the interpolation remainder.
But twice the area of the triangle is at most
\(R^{-1/3}(R^{-2/3}/2+2\delta)<1/R\) by the upper curvature bound.
It is an integer multiple of \(1/R\), since \(y=jx\bmod1\)
and every x is a multiple of \(1/R\). This contradiction leaves
at most two points per piece.

The total is at most \(4(\lceil R^{1/3}\rceil+2)+6<5R^{1/3}\).
One point therefore loses more than \(R^{2/3}/20>2^{73820576}\)
in log magnitude, proving the claim.

## Scope of the bound

The real zero curves have dimension one. The atoral equidistribution
theorem requires their Zariski closure to have codimension at least
two. The full-torus estimate allows isolated exceptional torsion
points and concerns a larger average. Neither statement supplies
the missing pointwise lower bound here.
[Dimitrov and Habegger](https://arxiv.org/abs/1909.06051) ·
[Dimitrov](https://arxiv.org/abs/1611.04664)

The replay checks numerical constants by interval or integer arithmetic,
27 prime divisor incidences by exact small resultants, and two reduced
orbits numerically at \(R=2^{18},j=509\). Both have 131,072 points.
The smallest absolute values were 0.001463 and 0.002901.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_pell_normglobal.py
~~~
