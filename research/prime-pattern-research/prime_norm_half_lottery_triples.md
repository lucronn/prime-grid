# Three projections with a shared residue

## Protocol · 2026-12-20

Use the [whole-chart problem](prime_norm_half_lottery_turns.md)
and its fixed-turn moment functional. Replace exact
\(2X=A+B\), where \(A=X+3Y,\ B=X-3Y\), by requiring
a distribution of triples of integer projected offsets.
Each offset must come from an integer site in the true ring
and admit a line lift to an unrestricted hit. In each
triple the three **primitive chart offsets** must agree
modulo \(h=2^b\) with the projections of a single
unrestricted hit. All three lists of moments through
degree \(D\) must agree with the fixed-turn functional.
Do not require mixed moments of that auxiliary distribution.

* Count the distinct local triples modulo \(h\). Test
  whether **each** such class can supply the required
  moments separately, even on the wholly empty packet.
  Try independent univariate quadratures inside that
  class. Estimate the limiting mesh by angular variation,
  using a norm inequality for trigonometric polynomials.
  Compare with the minimal spacing required by positive
  quadrature for one residue and with the threshold where
  compatibility forces exact integer equality.
* Use the previous scaled legal empty five-turn row and
  degree-six moments without changing the anchor. Check
  all classes through 64. At \(2^{40},2^{100},2^{150}\)
  and the last power allowed by the proposed bound, use
  the first, last and three seed-168 classes. Snap the
  seven Gauss nodes separately in each projection. Require
  positive exact rational weights and check all projected
  sites by unrestricted line roots, true integer chords
  and independent discriminants. Check the product
  coupling and actual failure of exact compatibility.
  Compare with genuine endpoint plants and complete
  residue images on smaller charts of both branches.
* For the physical bounds take \(131060\le D\le2^{21}\)
  and \(1\le s\le\lfloor k/3\rfloor\). Charge all live
  prefixes for any procedure expanding all feasible classes
  using just this test. Include both packets and existing
  proof and replay costs. An implicit method needs its own
  price. Retire explicit traversal when even one bit per
  class exceeds the year. No physical labels or training.

## Result

For \(n=D+1\), \(r=\sqrt{L_i}\) and the simple basis
of the [preceding calculation](prime_norm_half_lottery_turns.md),
**every local residue class** passes at any surviving
fixed turn whenever
\[
                  h\le\frac{r}{144 S n^2}.                \tag{1}
\]
This includes the empty packet from that calculation.
At the opposite end, \(h>r_{\rm out}/(4S)\), with
\(r_{\rm out}=\sqrt{L_{N-1}}\), forces an actual hit.
For \(D=2^{21}\) the sufficient exponents differ by
49 bits. A prime-researcher independently derived the
quadrature bound and its single-class converse.

### Exact number of classes

In the simple basis the three primitive chart offsets
are
\[
       x,\qquad a=(1+2\lambda)x+8Sy,\qquad
       b=(1-2\lambda)x-8Sy.
\]
The geometric projections \(X,A=X+3Y,B=X-3Y\) are
these offsets times \(24S\) plus fixed constants.
Their radii about zero on the selected ellipse are
\(r,2r,2r\). In the chart write
\[
 Q=\alpha x^2+\beta x+32S\lambda xy+64S^2y^2
                 +2(16P_2+3)y+\gamma.
\]
At fixed integer \(x\), \(Q/2\) in \(y\) has even
leading coefficient and odd linear coefficient.
There is exactly one solution modulo \(M/2\) to
\(Q=0\bmod M\). At \(h\mid M\), changing \(x\)
by a multiple of \(h\) preserves \(Q\bmod h\) at
fixed \(y\), so the new solution agrees in \(y\)
modulo \(h/2\) for \(h\ge2\). Consequently each
\(x\bmod h\) corresponds to a single triple of
projected residues modulo \(h\). There are exactly
\(h\) such triples, including the trivial case \(h=1\).

Every single integer offset in any of the three
directions admits an unrestricted hit. Indeed the
spatial line kernels in basis units are, up to sign,
\((0,4S),(8S,-4S),(8S,4S)\), all of gcd \(4S\).
Apply the [primitive line calculation](prime_norm_half_lottery_lines.md).
The corresponding physical lattice steps in
\((X,\sqrt3Y)\) have lengths at most \(2^8 S^2\).

### Positive quadrature in any one class

Choose any of the \(h\) triples. For each projection,
work in its normalized coordinate \(t\), dividing
by its radius on the selected ellipse. Round each of
the nodes
\[
 t_j=\cos\theta_j,\qquad \theta_j=(j+1/2)\pi/n,\quad 0\le j<n,
\]
to the nearest offset of the prescribed residue. Then
\[
        |t'_j-t_j|\le\delta=12Sh/r\le1/(12n^2).
\]
The original distance to either end is at least
\(1/(2n^2)\). On the new line the half-chord through
the selected disk is at least \(r/(2n)\). Round from
an endpoint of this chord to the true integer line
lattice, away from its perpendicular foot unless the
selected turn is the last, when we round toward the
foot. The half-chord exceeds one step and the change
in squared radius is below
\(2r\,2^8S^2+2^{16}S^4<96F\) throughout the physical
range. This supplies an integer ring site. Its
unrestricted line lift may be a different point.

Write \(L_j^*(t)=T_n(t)/((t-t_j)T'_n(t_j))\) for the
cardinal polynomials at the original nodes and set
\(E_{ij}=L_i^*(t'_j)-\mathbf1_{i=j}\). Their discrete
cosine expansion
\[
 L_i^*(t)=\frac{1+2\sum_{l=1}^{n-1}\cos(l\theta_i)T_l(t)}n
\]
bounds their sup norm by two. Thus the diagonal
error is at most \(2n^2\delta\) by Markov's inequality.
For \(i\ne j\), the minimum node spacing is at least
\(4/n^2\). Hence the perturbed denominator keeps a
factor \(47/48\) of the original difference. Along
the rounded segment \(1-t^2\ge(5/6)\sin^2\theta_j\)
since \(\sin\theta_j\ge1/n\). The derivative bound
for \(T_n\) gives
\[
 |T_n(t'_j)|\le \frac{n\delta}{\sqrt{5/6}\sin\theta_j}.
\]
Use \(|T_n'(t_i)|=n/\sin\theta_i\) and
\[
 |t_j-t_i|\ge\sin\theta_i\,|j-i|/n,\qquad
 \sin\theta_j\ge m_j/n,\quad
 m_j=\min(2j+1,2n-2j-1).
\]
The first inequality follows from the difference of
cosines and concavity of sine. Cauchy–Schwarz gives
\(\sum_{j\ne i}1/(m_j|i-j|)\le\pi^2/(2\sqrt3)\).
Combining yields the row-sum estimate
\[
 \|E\|_\infty\le n^2\delta
   \left(2+\frac{\pi^2}{2\sqrt3(47/48)\sqrt{5/6}}\right)<.434.
\]
For the preceding positive angular density of relative
distortion \(\epsilon<2^{-11000000}\), each desired
cardinal moment \(v_i\) differs from \(1/n\) by at
most \(2\epsilon\). Solve \((I+E)w=v\). The weights obey
\[
 \|nw-\mathbf1\|_\infty
 \le(2n\epsilon+.434)/(1-.434)<1.
\]
They are positive and match every degree through
\(D\). Take the product of the three distributions.
All triples have the prescribed residues, so the
same unrestricted hit witnesses compatibility modulo
\(h\) for the whole product. There is no assumption of
independent prime labels in this construction.

### A spacing converse for one prescribed residue

This part concerns the specific near-uniform angular
witness. Let \(m=\lfloor D/2\rfloor+1\), and take the
\(m\) Gaussian nodes \(z_0>\cdots>z_{m-1}\) of its
normalized \(X\) marginal. Every positive matching
measure must place support in each closed gap
\([z_{j+1},z_j]\). The polynomial
\[
 (t-z_j)(t-z_{j+1})\prod_{l\ne j,j+1}(t-z_l)^2
\]
has degree \(2m-2\le D\) and integral zero by Gaussian
quadrature. Avoiding the gap forces support on the
other \(m-2\) roots, contradicting positive definiteness
of the moment matrix on degrees below \(m\). This
also works with proposed sites outside \([-1,1]\).
Two disjoint gaps at the top therefore require
\(24Sh/r\le z_0-z_3\) for a single residue class.

The Gaussian nodes are the eigenvalues of compressed
multiplication by \(t\) on degrees below \(m\), by
the orthogonal-polynomial recurrence. For \(1-t\)
both the numerator and denominator of the Rayleigh
quotient differ from the arcsine case by relative
error at most \(\epsilon\). Min–max gives
\[
 z_0-z_3\le 1-z_3\le
 \frac{1+\epsilon}{1-\epsilon}
 \left(1-\cos\frac{7\pi}{2m}\right)=O(D^{-2}).
\]
Thus (1) has the correct order in \(D\) when the
whole distribution uses one residue. Different
triples using different residues escape this argument.

### Varying residues and exactness

For each triple \(A+B-2X\) is a multiple of \(24Sh\)
and its absolute value is at most \(6r_{\rm out}\).
At \(h>r_{\rm out}/(4S)\) this forces equality.
The [three-direction identity](prime_norm_half_lottery_turns.md)
then has expectation zero, forcing \(X^2+3Y^2=L_i\)
at every site for \(Y=(A-X)/3\). Indeed \(X\)
fixes integral \(v\) in the chart and \(Y-P_Y\)
is divisible by \(8S\), with \(P_Y=16P_2+3\).
This gives integral \(t\) since \(S\ge2\).
The equation then forces the low class and the exact
lift through \(4S^2\). The converse follows by a point
mass at a hit, with its own mixed moment functional.

### Physical price and limits

Use \(2^{k-30}\sqrt{192\cdot401408}\) as the radius
lower bound and \(2^{k-30}\sqrt{192\cdot434175}\)
as the upper bound. With \(D=2^{21}\), directed
rounding gives the following exponents of \(h\).

| \(s\) | All classes feasible through | Exact by | One-bit years lower exponent per chart |
|---:|---:|---:|---:|
| 1 | 166,096,352 | 166,096,401 | 166,096,285 |
| 55,365,473 | 110,730,880 | 110,730,929 | 110,730,813 |

The first two exponents are \(k-s-67\) and \(k-s-18\).
At every earlier level each prefix has two feasible
children through the stated depth, for every surviving
turn. Expanding all these prefixes for a single empty
chart therefore needs more than \(2^{110730813}\)
years even at one bit per leaf and 320 decimal GB/s.
Across \(2S\) charts and 1,024 rows each of two empty
packets, traversing all leaves for one surviving slot
per row would require \(2^{k-55}\) leaf visits.
A false witness on a given class is an existence result.
This bound prices direct enumeration. It gives no
lower bound for a compressed calculation of parity.

There is a second distinction about conditioning. If
one also recomputes the mixed moment test on a class
\(x=x_0\bmod h\), the unrestricted hits there belong
to a deeper signed chart at \(S'=Sh\). The preceding
whole-chart theorem applies directly when
\(s+\log_2 h\le\lfloor k/3\rfloor\), with a newly
chosen moment functional on that chart. For larger
depths (1) concerns the original mixed moments and
the stated projected compatibility only.

The [uniform packet bound and costs](prime_norm_half_lottery_turns.md)
still apply. A row with an inert rough interior slot
passes every class test in (1). The probability of
such a row exceeds .9999372 at fixed slope. Thus
reporting all these yes/no prefix answers for the
whole ring gives the same .128545 one-proposal ceiling
under the same information restriction. Selection
using individual turns or stronger conditioned
constraints requires a separate analysis.

## Replay

Run the [replay](prime_norm_half_lottery_triples.py)
in the same offline environment.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_triples.py
~~~

Both branches and \(S=2,4,8\) gave 42 complete images,
762 classes and 393,216 grid comparisons. All 28
modular checks on four endpoint plants passed. On
the previous five-turn window the last power in (1)
was \(2^{179}\). All 147 classes passed the exact
rational weight test. The minimum weight exceeded
.14088. The 3,087 offsets all had unrestricted line
lifts and annular integer sites. Clipping and individual
discriminants agreed that none contained a hit in
the window. Among 50,421 positive product atoms,
48,989 had \(A+B\ne2X\). Every atom passed the
required modular relation. No physical labels or
prime-yield observations were used.

One low-priority Apple M4 invocation used 1.04 CPU
seconds, 1.17 wall seconds and 59,506,688 bytes peak
RSS. No accelerator or cloud use. The [direct
estimate](prime_near_precision.md) stays at
**139,017–159,354 years for 50%** under pilot prices
and independent final survivors.

**Next experiment.** Condition all mixed congruences
on the common residue, beyond the earlier \(k/3\)
range. Exploit a reduced chart basis and the harmonic
coefficient lattice to measure when a strongly elongated
ellipse first prevents a positive angular witness.
Compare the count of those exceptional classes with
the count of all classes and price any way to locate
them without explicit prefix expansion.
