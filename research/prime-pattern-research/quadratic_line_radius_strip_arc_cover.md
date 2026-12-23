# Can a full-start choice of angular cuts skip most sectors?

## Protocol · 2026-12-18

Use the actual [one-octant method](quadratic_line_radius_strip_octant.md)
on fixed square-step windows. Permit arbitrary angular endpoints,
orientation and lattice directions depending on **all** bits of the
start and on the low solution. Require exact coverage of each
continuous arc by its candidate parallel lattice lines, including
the cost of empty strips, and allow arbitrary overlap. Seek both
an improved construction and a lower bound for any such cover.

* On the original slope grid choose one reduced basis at the first
  thin sector of a run. Hold its direction fixed and extend to the
  last grid boundary meeting at most one candidate line, using the
  continuous radial extrema including any interior stationary ray.
  Charge all extension attempts, setup and both endpoints. Compare
  with a fresh reduction per sector, exact integer counts and an
  independent direct positive-square census. Test dropping interior
  extrema, and treating any candidate line as an actual point.
* At \(a=5,7\) with wheel 7 and \(a=7\) with wheel 1,
  take the first and last singletons, the middle window of up to
  five labels and the first window of up to eight. At \(a=9\)
  with wheel 7 take the middle five. On a separate larger angular
  control use single normal and skew lattices at \(a=15,19,23\),
  wheel 7, first radius in the upper quarter of the population.
  Test the cost of the cover independently of the number of
  occupied arcs. Limit all experiments to tiny integer inputs
  and one local low-priority thread.
* For a worst-case bound work on a single radius inside the
  annulus. Separate unusually short primitive vectors and charge
  every possible direction reaching a long arc. Include a count
  of the low seeds lost to skew and the option of giving all
  sign choices with one kernel free shared work. Reject further
  optimization of this cover model if its best possible cost
  exceeds the available full-year one-bit bandwidth.

## Adaptive construction

Set \(J=W^3,\ n=\lceil(D+24(k-1))/W\rceil\) and let
\(N_0,N_1\) be the two squared radial endpoints on the
[squared progression](quadratic_line_radius_strip_square_budget.md).
Use the affine lattice \(o+\Lambda\) for one low solution.
Start at slope \(i/n\) and put \(d=n^2+i^2\). In coordinates
\((nx+iy,ny-ix)\) the initial sector has height at most
\(\sqrt{N_1}\) and width at most
\[
       \frac{d(N_1-N_0)+N_1}{n\sqrt{N_1}} .
\]
This follows by subtracting the square-root bounds as in the
[thin-sector calculation](quadratic_line_radius_strip_annulus.md).
The enclosing rectangle is continuous, including the circular
edge. Its area divided by \(dJ\) is at most \(1/3\).
Choose the reduced first vector \(e\) with the integer scale
ratio \(nN_1:(d(N_1-N_0)+N_1)\), keeping the physical vectors.
As before the scaled shortest-vector gap exceeds the diagonal.

Now fix \(e\) and extend the right edge to \(j/n\).
At a boundary slope \(t/n\) the determinant with a point
at squared radius \(N\) equals
\[
      \sqrt N(e_x t-e_y n)/\sqrt{n^2+t^2}.
\]
Take the extrema at \(N_0,N_1\) and both boundary slopes.
If \(ne_x+te_y\) changes sign in the interior also include
the signed extremum of magnitude \(\sqrt{N_1}\|e\|\).
Round only after taking the correct signed endpoints. Compare
the interval with \(\det(e,o)+J\mathbb Z\). Its number of
levels is monotone in \(j\). Double the number of sectors
until the interval contains a second level or reaches the
end of the octant, then bisect to get the last admissible
endpoint. For a run of length \(r\) this takes \(O(1+\log r)\)
range calculations. On the surviving line require norm five
modulo eight and clip by
\(0\le ny-ix<(j-i)x\) and the two radial endpoints.
Endpoint ties in the angular cover use the left-closed rule.
This is a greedy extension for the chosen local direction.

## A lower bound with all digits known

Consider any cover of the continuous octant of the annulus.
Each piece may use arbitrary angular endpoints and any
primitive direction \(e\) of its homogeneous lattice.
Charge one visit for the piece, plus one for each candidate
parallel lattice level in its continuous determinant range.
Changing to the maximum of one and the level count costs
at most a factor two in the bound. Allow arbitrary overlap,
a different cover for every low solution, and unrestricted
dependence on the start. Only the explicit pieces and levels
are charged. A rule discarding a region by another identity
is outside this model.

Put \(R=\sqrt{X/2},\ T=(R^2/J)^{1/3},\ Q=R/T\).
Use a circle of any radius in the window, hence at least
\(R\). Suppose first that the Euclidean shortest length
\(\lambda\) of the lattice satisfies
\(\lambda\ge JT/R\). We prove that one such cover costs
more than \(T/1024\).

For an arc of angular length \(\theta\le\pi/4\) using a
direction of length \(\ell\), its determinant on the circle
is a multiple of \(f(\phi)=\sin(\phi-\arg e)\) by at least
\(R\ell\). If its charge is \(b\), then
\[
 \frac{\theta^2}{16}\le\operatorname{osc} f
       \le \frac{bJ}{R\ell},\qquad
 |f'(\phi)|\le 17\,\frac{bJ}{R\ell\theta}
 \quad\text{throughout the arc}.
\]
The smallest possible oscillation is
\(1-\cos(\theta/2)\), attained around an extremum. The
upper bound counts levels at spacing \(J\) even if neither
endpoint is attained. For the derivative use a secant and
\(|f''|\le1\), giving \(\operatorname{osc} f/\theta+\theta\).

Call an arc long for its price if \(\theta>256b/T\).
It must have \(\ell\le U=16Q/256^2\) and all its angles
satisfy \(|\cos(\phi-\arg e)|\le17JT/(256R\ell)\).
Within the octant that set has length at most \(\pi\)
times the right side, by the measure over a period.

Count all primitive directions, one per sign pair. For
\(u\ge\lambda\), besides the shortest line there are at
most \(3u^2/J\) such vectors of length at most \(u\).
Indeed the positive transverse levels against a shortest
vector number at most \(u\lambda/J\), and each has at
most \(1+2u/\lambda\) vectors. Partial summation gives
\[
 \sum_{\ell\le U}\frac1\ell\le\frac1\lambda+\frac{6U}J .
\]
Consequently the union of **all possible** long arcs, even
after seeing every bit of the start, has length at most
\[
 \frac{17\pi JT}{256R}\left(\frac1\lambda+\frac{6U}J\right)
 \le \frac{17\pi}{256}(1+96/256^2)<\frac{\pi}{8}.
\]
At least \(\pi/8\) must be paid for by the other arcs, whose
total length is bounded by \(256\sum b/T\). This proves
the claimed lower bound.

### Counting exceptional low solutions

Write \(w=\omega(W)=1077870\). An exceptional vector is
\(W(p,q)\ne0\) with \(|p|,|q|<L=W/R^{1/3}\) and
\(x_0p+y_0q=0\bmod W\). Take \(g=\gcd(p,q,W)\).
Modulo \(W/g\) the divided pair is unimodular, so the
perpendicular row is a scalar multiple of its rotation.
Its required unit norm leaves at most two scalars per
prime power, by simple square-root lifting. Back at \(W\)
there are at most \(g\,2^w\) low solutions. This includes
prime powers wholly absorbed in \(g\), each of which has
at most twice its modulus in norm solutions. For given
\(g\le L\), at most \(9(L/g)^2\) pairs occur. The fraction
lost out of \(S>W/31\) is at most
\[
 \frac{9\cdot31\,2^w L^2}{W}\sum_{g\mid W}\frac1g
 <\frac{9\cdot31^2\,2^w}{T}<2^{-29600000},
\]
using the TF24 product bound and
\(T>2^{110730936}/W,\ W<2^{80043733}\).
Thus more than half the seeds require the full lower bound.
There are over \(2^{110730920}\) charged visits on a single
window, even with free direction selection. Giving all
\(2^w\) sign choices of each [common kernel](quadratic_line_radius_strip_tangents.md)
a shared cover for the price of one still leaves more than
**\(2^{109653050}\)** visits. This counts explicit angular
covers per kernel. It leaves open an aggregate that sums
across many different kernels without visiting each cover.

## Replay

The [integer test](quadratic_line_radius_strip_arc_cover.py)
matched all 13 full counts against both the previous grid
and independent positive points, with 35 contributions.
The 61,452 original cells became 15,848 arcs with 12,248
candidate lines. The number of Gauss reduction steps fell
from 179,454 to 41,824, at the expense of 61,985 exact
range tests. Omitting the stationary ray lost three points.
Treating every candidate line as a hit changed five parities.
The original fixed method used 317.792 CPU ms and adaptive
extension used 199.377 ms, after common low-seed construction.

For the wider angular checks the axis lattice has shortest
length \(W\). The other is the first sampled modular rotation
with shortest length at least \(W^{3/2}/3\), using seed
\(1701+a\). These selected single lattices produced zero
points. Both methods agreed on all six queries.

| Height | Grid cells | Normal arcs | Axis arcs | Normal fixed / adaptive ms | Axis fixed / adaptive ms |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | 313 | 69 | 4 | 3.775 / 1.738 | 1.059 / .110 |
| 19 | 2,812 | 634 | 36 | 26.113 / 15.356 | 9.802 / 1.199 |
| 23 | 25,307 | 5,777 | 330 | 318.521 / 176.545 | 105.032 / 13.975 |

The M4 run including low seeds and independent checks used
1.95 CPU seconds, 2.05 wall seconds and 60,309,504 bytes
peak RSS. The lower bound precludes a production search
by further optimizing this explicit cover.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_arc_cover.py
~~~
