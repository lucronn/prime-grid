# How much can all projected bands remove?

For the first question on the [ordinary grid](grid_sphere_plain.md),
even allowing **every primitive integer direction** and every depth
\(1\le g\le s\), the projected interval test below can discard less
than **0.001427%** of the unrestricted rotation paths. This holds
for every c,T in the specified family. If each leaf costs one unit
and identifying every such discarded leaf is free, the saving alone
is less than a factor of 1.000015.

The bound concerns rejecting an entire band with one coordinate
test for all even indices simultaneously. It allows overlaps and
an arbitrary choice of which bands to try. It leaves open joint
constraints on both coordinates, a decomposition into smaller
address sets, and parity cancellation. It measures the fraction
of [raw paths per seed](grid_sphere_plainjoin.md#counting-directions-exactly).
The path measure gives no probability of primality.

[Finite checks and reduced comparisons](grid_sphere_plainlimit.py) ·
[Computed square-height example](grid_sphere_plainbands.md)

## A test that includes nonsquare norms

Write \(V=\sqrt Q,\ Q=3^s,\ s=69863460,\ R=2^{22}\). Use
\(t_i=1+2Q(c+Li)\) and \(N_i=4Q^2T-t_i^2\). From the grid and
the stride check,
\[
  v_3(L)=2,\qquad 2V/9<RL\le V/4,\qquad T<Q/8.
\]
For all even \(-R/2\le i<R/2\), we have
\(|c+Li+1/(2Q)|\le (R/2+1)L\), so
\(\sqrt{N_i/2}>Q^{3/2}/4\). There are \(n=2^{21}\) such indices.

Take any primitive direction \((a,b)\), \(a>0\), with
\(3\nmid a,\ 3\mid b\). All other primitive directions miss the
allowed slopes since \(3\mid x,\ 3\nmid y\). Put
\(h^2=a^2+2b^2,\ D=3^{2g}\), and let \(r=1\bmod3\) solve
\(2r^2=-h^2\bmod D\). Such a root always exists by simple lifting.
For any representation \(x^2+2y^2=N_i\),
\[
  (ax+2by)^2+2(bx-ay)^2=h^2 N_i.
\]
The band \(ax+2by=0\bmod3^g\) forces \(bx-ay=\pm r t_i\bmod D\).
Writing \(\|u\|\) for distance to the nearest integer, **reject**
the band when
\[
       \|r t_i/D\|>h\sqrt{N_i/2}/D
                \quad\text{for every even }-R\le i<R.           \tag{1}
\]
One rejected band covers fraction \(3^{1-g}\) of paths.
The rejection is sufficient for absence of hits. Failing (1)
leaves the band unresolved.

Put \(d=s-g,\ H=D/Q^{3/2}=V/9^d\). Rejection requires \(h<2H\)
from the central indices. In the shell \(A/2\le h<A\) with
\(A=2H/2^j\), all n central phases must avoid distance
\(\delta=2^{-j-2}\) or less from zero.

## A uniform two-phase estimate

For \(0\le d\le6,\ 0\le j\le15\) take the entire box
\(0<a\le A,\ |b|\le A,\ 3\nmid a,\ 3\mid b\), dropping the
coprimality condition. Fix any allowed a. Average over b. For two
distinct indices i and l anywhere in the grid, put
\(\theta_i=rt_i/D,\ e(u)=\exp(2\pi\mathrm{i}u)\). Then
\[
    \left|\mathbb E_b e(m\theta_i+k\theta_l)\right|<2^{-512}
            \quad (|m|,|k|<2^{80},\ (m,k)\ne(0,0)).              \tag{2}
\]
The estimate includes either individual phase and also holds for
\(g=s,\ 0<b\le\lfloor V/(64R)\rfloor,\ 3\mid b\).
The average here is an exact finite mean over directions.

Remove the powers of three from \(m t_i+k t_l\) to leave a unit
coefficient over denominator \(3^M\). If \(m+k\ne0\), its valuation
is that of \(m+k\) since \(t_i,t_l=1\bmod Q\).
If \(m=-k\), the numerator is \(2mQL(i-l)\). Hence
\(s-100\le M\le2s\), using \(2^{81}<3^{52}\) and \(2R<3^{15}\).

Split b modulo \(p=3^{\lceil M/7\rceil}\), writing
\(b=b_0+p u\) on each piece. The integer u runs over a consecutive
interval of length \(J>3^{14000000}\), including the shortest box.
Indeed the interval for b has length above \(V/3^{28}\) with room
for rounding, and \(s/2-28-\lceil2s/7\rceil=14970713\).
With \(r_0=r(b_0)\), expand in the 3-adic integers
\[
 r(b_0+w)=r_0\left(1-\frac{2b_0w+w^2}{r_0^2}\right)^{1/2}.
\]
The coefficients are integral at three, either by successive
coefficient comparison or the binomial series. The branch is fixed
by reduction modulo three. Substituting \(w=p u\) kills all powers
above six modulo \(3^M\). The coefficient of \(w^6\) reduces to
\(-1/(16r_0^5)\bmod3\), since \(3\mid b_0\). Thus the exponential
has a polynomial phase of degree six with leading denominator
\[
       q=3^{M-6\lceil M/7\rceil},
       \qquad 3^{9900000}<q<3^{20000000}.
\]

For clarity, let S be the unnormalized sum on one u interval.
Five applications of elementary differencing give
\[
  |S/J|^{32}\le 2^{26}J^{-6}
     \sum_{|h_1|,\ldots,|h_5|<J}|S_{\mathbf h}|.
\]
The first squaring groups pairs by their difference. At each further
squaring apply Cauchy over the previous shift tuples, then group by
the next difference. The constants in the exponent of two are
0, 1, 4, 11, 26. Each inner interval is an intersection of translates
of the original interval. Its phase is linear, with frequency
\(720 h_1\cdots h_5\) times the original leading coefficient.

Tuples with **any** of the first four shifts divisible by
\(3^{16384}\), including zero, contribute less than
\(2^{35}/3^{16384}\) to the normalized bound. This follows by
counting at most \(3J/3^{16384}\) choices there and bounding the
sum by J. Otherwise the denominator \(q'\) after the first four
shifts and 720 satisfies
\(3^{9000000}<q'\le q\). As the last shift varies, the frequencies
go once through all residues per period. The linear sum is bounded
by the minimum of J and the reciprocal of twice the distance to an
integer, using J at zero. Summing the harmonic bound over each
period gives a total contribution at most
\[
    2^{30}(1+2J/q')\frac{J+q'(1+\log q')}{J^2}
                 < 2^{65}3^{-8000000}.
\]
Here \(q'/J^2<3^{-8000000}\) and \(1+\log q'<2^{26}\).
The two contributions sum to less than \(2^{-512\cdot32}\).
Taking the 32nd root and averaging the pieces proves (2).

## How many bands can miss every central index?

Use the Fejér kernel
\(K_m(u)=m^{-1}|\sum_{j=0}^{m-1}e(ju)|^2\) at \(m=2^{80}\).
It has integral one, degree \(m-1\) and satisfies
\(K_m(u)\le1/(4m\|u\|^2)\) off zero. Convolve it with the uniform
probability density on \([-0.9\delta,0.9\delta]\) to get F.
This gives a nonnegative polynomial of mean one, maximum at most
\(1/(1.8\delta)\), and Fourier coefficients bounded by one.
When \(\|u\|\ge\delta\), \(F(u)\le\lambda=25/(m\delta^2)\).

Write \(\epsilon=2^{-512},\ \eta=2m\epsilon\). From (2),
\(|\mathbb E F(\theta_i)-1|\le\eta\). The diagonal second moment
of \(F(\theta_i)-1\) is at most \((1+\eta)/(1.8\delta)+2\eta\)
using the maximum. Each off-diagonal centered product has mean of
magnitude at most \(4m^2\epsilon\), by expanding both finite series.
If all n phases miss the arc, the centered average has magnitude
at least \(1-\lambda\). Its second moment bounds the fraction of
such directions in the box by
\[
 \frac{\big((1+\eta)/(1.8\delta)+2\eta\big)/n+4m^2\epsilon}
      {(1-\lambda)^2}<\frac{0.6}{n\delta}.                      \tag{3}
\]
The replay verifies all sixteen inequalities with exact fractions.

The full box contains at most \(A^2/2\) pairs since each side has
at most \(2A/3+1\) allowed entries and \(A>100\). Multiplying by
\(3^{1-g}\) gives at most \(6\cdot4^{-j}27^{-d}\) before (3).
Sum (3) over j and d. For the remaining smaller heights at \(d\le6\)
use every pair in the \(j=16\) box. At \(d\ge7\) bound the box
with \(A=2H\) by \(2A^2\) pairs when \(A\ge1\), and zero otherwise.
The union fraction is less than
\[
    \frac{27}{26}\left(\frac{28.8}{n}+\frac6{2^{32}}+
                                   \frac{24}{27^7}\right)
       <0.000014265<2^{-16}.
\]
This uses a union bound on possibly overlapping bands.

## Exclusions also exist at full depth

For \(g=s\), take \(U=\lfloor V/(64R)\rfloor,\ 0<a,b\le U\),
\(a=1\bmod3,\ 3\mid b\). Every threshold in (1) is below
\(\delta=1/(64R)\), even on all \(2R\) positions, since
\(h\le\sqrt2 U\) and \(\sqrt{N_i/2}<Q^{3/2}/2\).
Convolving the indicator of the arc of radius \(2\delta\) with
the same kernel gives a function above 0.99 on the arc of radius
\(\delta\) by the tail bound \(1/(4m\delta^2)<0.01\).
Its mean over the directions is at most \(4\delta+2m\epsilon\)
by (2). Thus each position obstructs rejection on less than
\(5\delta\) of the box.

The box has over \(U^2/10\) pairs, with more than \(U/4\)
choices on the a side. The fraction with a common divisor is at most
\(3/4+4\log U/U<3/4+0.01\) by summing over divisors of \(b/3\)
as in the [coprime count](grid_sphere_plainbands.md#how-many-directions-this-covers).
More than \(1/16\) of the box is therefore coprime and rejected
even using every position. Their slopes are distinct modulo Q by
\(4U^2<Q\). Using \(U>V/(65R)\), their raw fraction exceeds
\[
                   3/(160\cdot65^2 R^2)>2^{-62}.
\]
This is an existence bound. Explicitly listing those directions
would itself take exponential work.

## Independent small checks

The replay checked the full stride and the finite margins of the
proof, then used one-trit lifts and finite differences in 900 reduced
polynomial tests. It checked the projected congruence against 31,312
signed pair comparisons on six small grids, including 6,234 in-band
pairs. All 364 whole-band rejections were valid. The complete
first parity at prize size remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_plainlimit.py
~~~
