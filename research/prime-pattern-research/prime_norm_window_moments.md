# Compressing the ring derivatives and testing a shared vertical grid

## Protocol · 2026-12-20

Continue the [ring calculation](prime_norm_window_split.md)
on the [scale-one draw](prime_norm_window_wide.md). Keep all
three rows, the singleton success criterion, proof and independent
replay. Compare the work required to determine a count with
that of evaluating a formal linear functional of the counts.

1. For \(p_j(x)=e^{-x}x^j/j!\), expand the planar ring as
   a mixture of \(p_j(qn)\). Compare keeping all orders in
   a central interval, decimation at fixed rate and changing
   the rate to match the curvature with one order. Measure
   the error in the spatial sum and the signed Fourier sum.
   Include the zero frequency, the sign on odd orders,
   normalization and tail bounds. Try to prove a lower
   bound for signed quadrature at the original rate.
2. Test the cost of evaluating one high derivative. For the
   balanced rate, permit arbitrary signed evaluation nodes
   and derivative corrections. For the much narrower rate
   afforded by the gap, try a vertical Laplace contour on
   which all the masks can use the same theta evaluations.
   Include the cost of the 67 masks and their normalizations.
   Compare a common-width Gaussian with the gamma profile.
3. Test real grid periods chosen after the input. Charge
   both the bias from replacing the integral by the full
   grid and the error in truncating that grid. Investigate
   a lower bound on positive copies at short periods using
   the actual lattice points of a successful draw. At long
   periods check whether modular reduction, including all
   three theta constants, allows sparse omission. Include
   cancellation across labels and distinguish complex
   errors from the result after conjugate pairing.
4. Replay with small independent histograms, interval
   arithmetic, shortened lists, wrong signs and full
   candidate addresses. Include smaller eligibility and
   proof controls. Use a low-priority, offline M4 thread.
   No production labels, predictive holdouts or accelerator
   computation. Count probes, failures and repetitions.

### Additional test before evaluating the finite filter

The one-order replay passed on 14 labels. The common grid
passed 96 address checks but direct truncation leaves
copies. Use the guaranteed gap to **change the filter**
before choosing frequencies. Test a finite Dolph–Chebyshev
window times a fourth power of a normalized sine quotient.
Compare the number of distinct theta evaluations at the
same period and radius with the full circular read.
For \(P=\lceil4Y/m\rceil m\) set \(\beta P=192\log2\),
\(d=\lceil16P/G\rceil,\ b=\lceil3P/(4G)\rceil\).
Require over 120,000 times fewer evaluations and less
than \(2^{-60}\) added numerical failure probability
jointly for every mask, using the split-prime residues
and a weighted divisor first moment. Price weight
generation, the theta calls, all masks and the old proof
charges separately. Test actual trigonometric weights
against an independent implementation. On the miniature
rows impose the gap by filtering the histogram explicitly,
include off-grid points and wrap effects, and compare
against a run with the gap removed. This control tests
the reader only. The physical congruences are those
already checked in the wide draw.

## Result

A finite filter uses **over 120,300 times fewer angular
theta samples** than reading the entire circle at the
same period, radius, precision target and input. This
is a ratio of sample counts of two analytical readers.
Even the shorter one still needs over \(2^{332192793}\)
nonnegative angular samples. No end-to-end time saving
against the direct search follows. The filter has a
two-state coefficient recurrence. Individual calls use
wide precision and modular reduction, and the weights
can be streamed.

On small inputs the unmodified theta function returned
10 out of 10 correct counts at naturally occurring gaps,
using 10,239 angles instead of 16,385. The full address
experiment used a separate artificially guarded input.
It recovered all 80 selections. The physical ratio and
error bound below are analytical.

## A finite filter for the entire draw

Use \(H=332192840,\ X=2^H,\ Y=8\cdot3^{209590327}\),
\(K=2^{166100000}\), and the scale-one wheel \(m\) with
\(mK<Y2^{-104471}\). The centers \(Y\le M<2Y\) have
\(r_2(M+h)=0\) for \(0<|h|<G=4210802\), by congruences
that depend only on \(M\bmod m\). Also \(M=1\bmod p\)
for **every** split prime \(p\mid m\). The extra
conditions in [the wheel](prime_norm_window_wide.md)
at odd primes are all on inert primes. A fixed position
conditional on its spacing samples \(K\) consecutive
terms of a reduced class modulo \(m\). No assumption
about independence of positions is needed here.

Write
\[
 P=m\lceil4Y/m\rceil,\quad \beta=192\log(2)/P,\quad
 \alpha=\pi G/P,\quad d=\lceil16P/G\rceil,\quad
 b=\lceil 3P/(4G)\rceil,\quad D=d+2(b-1).
\]
For \(\theta=\pi h/P\), use
\[
 W(h)=\frac{T_{2d}(\cos\theta/\cos\alpha)}
              {T_{2d}(\sec\alpha)}
       \left(\frac{\sin(b\theta)}{b\sin\theta}\right)^4
     =\sum_{k=-D}^{D}w_ke^{2\pi i kh/P}.                    \tag{1}
\]
The values at multiples of \(P\) are one. The weights
are nonnegative and symmetric with sum one, as proved
below. Define \(\Theta(s)=\sum_{n\ge0}r_2(n)e^{-sn}\).
For any of the 67 masks \(A\), evaluate
\[
  \sum_{k=-D}^D w_k\Theta(s_k)\sum_{M\in A}e^{s_k M},
            \qquad s_k=\beta+2\pi i k/P .                   \tag{2}
\]
Its spatial expression is
\(\sum_{M\in A,n\ge0}r_2(n)e^{-\beta(n-M)}W(n-M)\).
Normalizing and dividing by eight comes **after** rounding
the signed ordered count. The masks use the one-based
position bits and flags in the [theta reader](prime_norm_window_heat.md).
The binary product updates there compute all the sums at
a common angle. Equivalently, for each row of degree \(a\)
form \(u_j=\exp(2^j s_k S)\), \(0\le j<a\). The flag
multiplies \(e^{s_k(A_0-S)}\) by
\(\prod(1+u_j)-1\). Bit \(j\) replaces this last
expression by \(u_j\prod_{\ell\ne j}(1+u_\ell)\).
Forward and backward products avoid division by a vanishing
factor. This takes a linear number of wide operations in
the 64 address bits and three rows per angle.

### Charging all spatial errors at once

Write \(n-M=h+\ell P\), \(-P/2<h\le P/2\).
Then \(\ell\ge0\), since \(M<P/2\). All the nonzero
offsets with \(|h|<G\) vanish even on later wraps.
For \(h=0\) omit \(\ell=0\) from the error. The other
terms at \(h=0\) have multiplier \(2^{-192\ell}\).

For \(h\ne-1\) one has the unconditional estimate
\[
 \mathbb E\,r_2(M+h+\ell P)
 \le 2^{30}(\ell+1)\tau(|h+1|).                            \tag{3}
\]
Take \(r_2(n)=0\) at negative \(n\). At zero the ordinary
positive-divisor bound needs a separate unit. For positive
\(n\) the square-count formula bounds \(r_2(n)\) by four
times the divisor count of the part supported on split
primes. Pair its divisors to retain only \(d'\le\sqrt n\),
at cost eight. The event \(d'\mid n\) requires
\(g=(d',m)\mid h+1\) and has probability at most
\(g/d'+1/K\) by counting starts. For \(T=\sqrt{4(\ell+1)X}\)
sum first by \(g\), then by \(d'/g\). This gives
\(1+8[\tau(|h+1|)(1+\log T)+T/K]\), which fits (3).
Here \(1+\log(2\sqrt X)<2^{27}-1\) and
\(2\sqrt X/K=2^{-3579}\). The excluded offset \(-1\)
is already covered by the wheel. In particular no bound
on the divisor count of the whole wheel enters (3).

On \(G\le|h|\le P/2\), the Chebyshev numerator has
magnitude at most one. Since
\(\operatorname{arcosh}(\sec\alpha)=\int_0^\alpha\sec v\,dv\ge\alpha\),
the first factor has magnitude at most
\(\epsilon=2e^{-32\pi}<2^{-144}\).
In a block \(B=2^jG\le|h|<2B\),
\(\sum\tau(|h+1|)\le4B(1+\log(2B))\), including both
signs. For \(j<100\), \(\sin(\pi |h|/P)\ge3|h|/P\)
and \(e^{-\beta h}<1.01\). Thus the sum on these blocks
with the fourth power and the exponential included, before
the factor \(\epsilon\), is at most
\[
 1.01\cdot4(4/9)^4 G\,[17\cdot8/7+8/49]<3.5G .
\]
For \(j\ge100\) use \(2|h|/P\) for the sine and
\(2^{96}\) for the exponential. These blocks contribute
less than \(2^{-180}G\). Together the bound is below
\(2^{24}\).

Let \(E\) be the sum of the **absolute** unwanted terms
over **all** positions, with no repeated charge per mask.
Consequently
\[
 \mathbb E E \le 8388605\cdot2^{30}\cdot 2
             (\epsilon\,2^{24}+2\cdot2^{-192}).
\]
The geometric sum covers all wraps. Markov gives
\(\Pr(E\ge1/4)<2^{-64}\). With numerical error strictly
below \(1/4\), rounding all masks works simultaneously on
the complementary event. The bound requires separate
unit masks. Multiplying the estimate by the fields of a
6,030-bit packed word would exhaust the allowance.

### Two-state weight generator

Let \(\eta=\sin^2\alpha\), \(z=e^{i\theta}\).
The two roots associated to
\((1-zu)(1-z^{-1}u)-\eta u^2\) have sum \(2\cos\theta\)
and product \(1-\eta\) in the factorization
\((1-\lambda u)(1-\mu u)\).
Extract \(d[u^{2d}]\) from the negative log to get
\(T_{2d}(\cos\theta/\cos\alpha)\cos^{2d}\alpha\).
Expanding the additional log around \(\eta=0\) gives
the following coefficient on \(z^{2j}\), with
\(x=d-j,\ y=d+j\):
\[
 A_{\pm d}=\tfrac12,\qquad
 A_j=d\sum_{l\ge1}\frac{\eta^l}{l}
                   \binom{x-1}{l-1}\binom{y-1}{l-1}
       \quad(|j|<d).                                        \tag{4}
\]
The normalizer at \(z=1\) is
\(\sum_l\binom{2d}{2l}\eta^l\ge1\).
The other factor convolves four uniform lists of length
\(b\), shifted left by \(2(b-1)\). This proves positivity
and normalization.

Compute (4) in constant many wide operations per index.
Put \(p=\sum v_l,\ u=\sum l v_l\) for
\(v_l=\binom{x}{l}\binom{y}{l}\eta^l\).
Then \(A_j=du/(xy)\) in the interior. Start at
\((x,y)=(2d,0)\) with \((p,u)=(1,0)\). On moving to
\((x-1,y+1)\), let \(a=x-y-1\) and apply
\[
 \begin{pmatrix}
 1+\eta a/(y+1)&(1-\eta)a/[x(y+1)]\\
 \eta a&1-\eta a/x
 \end{pmatrix}.                                              \tag{5}
\]
For verification write \(v=\sum l^2 v_l\). Shifting the
index gives \((1-\eta)v=\eta[xyp-(x+y)u]\).
At \((x-1,y)\) the moments are \(p-u/x,u-v/x\).
Pascal gives \(u'=(1-\eta)(u-v/x)+\eta(x-1)(p-u/x)\)
and \(p'=p-u/x+u'/(y+1)\), yielding (5).

For the convolution, five streams read the unnormalized
dyadic inputs at \(j=k+2(b-1)-ib,\ i=0,\ldots,4\).
Each advances by one and maintains four cumulative sums
with zeros outside the input. The fourth sum is
\(\sum_{a\le j} A_a\binom{j-a+3}{3}\).
Combine with \((-1)^i\binom4i\) in exact integers. This
is multiplication by \((1-t^b)^4/(1-t)^4\).
Normalize by the sum of the resulting weights, including
both ends. The [implementation](prime_norm_window_dolph.py)
uses twice \(A_j\) to simplify the endpoints.

### Precision and operation count

On the physical range \(2d\sqrt\eta<110\). Before the
center, (5) is nonnegative with determinant one and
first diagonal at least one. From the binomial sums,
\(p\le e^{110}\) and \(u\le55^2 e^{110}<2^{172}\).
For a contiguous forward product with columns
\((p_0,u_0),(r,s)\) the first column is bounded by
the edge-started state by positivity. Appending one
step increases \(r/p_0\) by the upper-right entry of
that step divided by \(p_0p'_0\), at most \(1/(y+1)\).
Hence \(r/p_0\le1+\log d<2^{28}\), and
\(s=(1+u_0 r)/p_0\). Both product and inverse have
infinity norm below \(2^{203}\). After the midpoint
the transfers retrace the inverses by symmetry, so this
bound also holds for any intervening product.

For \(L=\lceil\log_2(2d+1)\rceil\) take
\(f=p_*+2L+220\) fractional bits, aiming for normalized
weight error below \(2^{-p_*}\) in total variation norm
(sum of absolute errors). Approximate \(d^2\eta\) within
\(2^{-f-190}\), form (5) by exact rational arithmetic
with the dyadic inputs and round each state once.
The local error is below \(2\cdot2^{-f}\) from the
state bounds, with the small-state-error hypothesis
closed by induction. Thus the state error stays below
\(2^{L+204-f}\). Since \(d/(xy)\le1\), rounding twice
the interior weights and clipping negative approximants
costs less than \(2^{-p_*-10}\) in total. Convolution
with normalized rectangles cannot increase this bound,
and final normalization costs at most another factor
two. The 20 prefix integers each use at most
\(f+4L+O(200)\) bits on this schedule. Storage grows
linearly with the bit length, with a substantial constant.

One choice is \(p_*=H+160\). The squared theta is
bounded by \((1+\sqrt{\pi/\beta})^2<X\), and the mask
by \(2^{23+96}\), so this weight error costs under
\(2^{-41}\) per mask. Evaluate each weighted integrand
before multiplication by its weight to absolute error
below \(1/64\) using enclosures, accumulating on a
common dyadic grid with another \(H+10\) fractional bits
or by exact addition of the integer products before
division. Modular reduction of the theta constants,
wide phase products, the binary mask updates and any
precision retries all count. These are precision
requirements, with no measured physical throughput.

The full circle needs \(P/2+1\) nonnegative angles by
conjugacy. Here \(D+1<17.5P/G+2\) gives ratio greater
than 120,300, tending to \(G/35=120308.63\ldots\).
The lower bound \(D+1\ge16P/G>2^{332192793}\) already
rules out this traversal. These counts refer to the
specified grid, independent of potential collective
evaluation schemes.

### Two tests of further compression

* For a nonnegative normalized frequency distribution
  supported on \([-D,D]\), require
  \(|W(h)|\le2^{-144}\) on every integer \(G\le h\le P-G\).
  If \(D\le18P/G\), the tenth derivative is bounded by
  \((2\pi D/P)^{10}<2^{-150}\). Interpolate on ten
  consecutive allowed integers bracketing each point.
  The sum of the absolute interpolation factors is at
  most \(2^9\) on the first unit interval (and on its
  reflection). For example, use \(|x|\le1\) and
  \(|x-j|\le j\) for \(0\le x\le1,\ j\ge1\) in each
  Lagrange product. Use the first or last unit interval
  of a translated stencil as needed. The interpolation
  remainder is at most the derivative bound. Thus the
  continuous magnitude is below \(2^{-133}\). Taking the
  real even part gives a degree-\(D\) polynomial in
  \(\cos(2\pi h/P)\) with value one at zero displacement.
  Chebyshev extremality on \([-1,\cos(2\alpha)]\) forces
  continuous magnitude at least
  \(1/T_{2D}(\sec\alpha)\). Hence \(D>14P/G\) since
  \(\operatorname{arcosh}(\sec\alpha)<1.00001\alpha\).
  This comparison concerns the **Chebyshev factor alone**
  or another window meeting that uniform specification.
* For a sparse alternative consider any complex exponential
  polynomial \(F(n)=\sum_j p_j(n)z_j^n,\ z_j\ne0\).
  Suppose \(|F(M)|\ge1\) and certification requires
  \(\sum_n |F(n)|<1\) on \(|n-M|\le Y/2\) after excluding
  all the known gaps including their centers. This is a
  relaxation of a unit-envelope bound like (3) with a
  small total budget. Consider offsets \(a\) on the grid
  of multiples of \(G\) from zero to \(Y/2\). For each
  \(a\), discard conflicts with \(b\ne a\) where either
  \(M+a-b\) or \(M+b-a\) is in an excluded interval.
  Each of fewer than \(2^{23}\) labels forbids at most
  four neighbors. Greedy selection keeps more than
  \(2^{332192760}\) offsets. The matrix \(F(M+a-b)\)
  on these indices is strictly diagonally dominant,
  whereas its rank is at most \(\sum_j(1+\deg p_j)\)
  by the binomial formula. This bound applies even to
  nonuniform complex modes, but the required error sum
  here charges all unguarded sites. Using the actual
  arithmetic cancellations could avoid this assumption.

## How many high derivatives are needed?

Let \(B=M^{1/3},\ L=\log M,\ B\le q\le M,\ z=qM\).
Here \(q=\pi/a\) in the [normalized ring](prime_norm_window_split.md).
Write \(t=qn,\ p_j(t)=e^{-t}t^j/j!\),
\(\delta=e^{-2z}I_0(2z)\). The identity
\[
 h(n)=\delta^{-1}\sum_{j\ge0}p_j(z)p_j(t)
\]
follows by expanding \(I_0\). The inner sum over the lattice
at order \(j\) equals \((-q)^j\Theta^{(j)}(q)/j!\).
Reflect by the planar Gaussian transform, or extract \(u^j\)
from the modular inversion of \(\Theta(q(1-u))\). The exact
identity, including the zero frequency, is
\[
 \sum_n r_2(n)p_j(qn)=\frac{\pi}{q}\sum_k r_2(k)e^{-x}L_j(x),
 \qquad x=\pi^2 k/q.                                       \tag{6}
\]
The generating function on the right is
\((1-u)^{-1}\exp[-x/(1-u)]\). There is no extra sign
on odd orders. For the tail use
\(|e^{-x/2}L_j(x)|\le1\). In the planar Gaussian inner
product with density \(e^{-|w|^2}/\pi\), the normalized
monomial \(w^j/\sqrt{j!}\) and
\(e^{\sqrt x w-x/2}(w-\sqrt x)^j/\sqrt{j!}\)
each have norm one by translation. Their inner product
is the indicated Laguerre expression by coefficient
extraction.

### Keeping the rate fixed

A direct central interval \(|j-z|\le5\sqrt{zL}\) has
order \(\sqrt{zL}\) terms. Instead retain any one residue
\(c\bmod s\), \(s=\lfloor\sqrt{z/(4L)}\rfloor\), multiplying
by \(s\). There are at most \(21L\) retained orders at
physical size. To see the error on **both** sides before
truncation, put \(v=e^{\pi i r/s}\). The nonzero rotations
\(1\le r<s\), with phase \(v^{-2c}\), give the aliases
\[
 e^{-z-t}I_0(2\sqrt{zt}\,v),\qquad
 e^{z(v^2-1)-x}J_0(2\sqrt{zx}\,v)
\]
before the common normalization and the dual factor
\(\pi/q\). The second identity follows by expanding
\(\sum_j w^j L_j(x)/j!=e^wJ_0(2\sqrt{wx})\).
Let \(u=\min(r,s-r)\). The first modulus is at most
\(\exp[-(\sqrt z-\sqrt t)^2-4\sqrt{zt}\,u^2/s^2]\).
For \(n\ge M/4\) summing gives at most \(4M^{-8}\)
times the radial exponential. Below \(M/4\) use
\(s e^{-z/4}\). On the dual side the exponent is bounded
by
\[
 -x-2z\sin^2(\pi r/s)+2\sqrt{zx}\sin(\pi r/s)
        \le -x/3-z\sin^2(\pi r/s)/2 .
\]
This gives at most \(4M^{-8} e^{-x/3}\) after summation.

For the order truncation use the Poisson Chernoff
bound \(2M^{-25/3}\), since \(5\sqrt{zL}<z\).
On the direct side through \(4M\) use \(p_j(t)\le1\)
and at most \(25M\) lattice points. Above \(4M\), bound
the omitted positive subseries by the complete residue
sum already estimated, with radial factor \(e^{-qn/4}\).
On the reflected side use (6) with the Laguerre bound
and \(\sum_k r_2(k)e^{-x/3}\le(1+\sqrt{3q/\pi})^2\).
Accounting for \(s\le M,\ 1/\delta\le16M\) gives total
absolute error below \(M^{-4}\) on each side at physical
size.

### A fixed-rate lower bound on nearby orders

For \(q=B\) suppose a signed sum of \(m'\) terms
\(p_j(qn)\) in the stated interval approximates \(h(n)\)
with \(\sum_n r_2(n)|\mathrm{error}(n)|\le M^{-1/5}\).
Then \(m'>L/64\), over 3.5 million terms. This is a
bound for this approximation target and interval only.

Set \(n=M e^{u/\sqrt z}\) and multiply both expressions by
\(\exp[z(e^{u/\sqrt z}-1-u/\sqrt z)]\).
Each term is now a pure exponential in \(u\) with real slope
of absolute value at most \(5\sqrt L\). On
\(|u|\le\sqrt L/2+1\) the target is
\(e^{u^2/4}(1+O(L^{3/2}/\sqrt z))\). Indeed its exponential
is \(\exp[z(2e^{u/(2\sqrt z)}-2-u/\sqrt z)]\), with
an additional scaled Bessel ratio \(1+O(\sqrt L/\sqrt z)\).

The error can be transported from represented integers
to the continuum despite signed cancellation. For any
\(t\) in this range of squared radii there is a represented
integer in \([t-6M^{1/4},t]\), by taking the two successive
integer square roots of \(t\) and the remainder. Use
such samples at \(t+16iM^{1/4}\), \(0\le i\le m'\).
Their \(u\)-coordinates differ by at least
\(8|i-j|M^{-1/12}\) and are within
\(20m'M^{-1/12}\) of the requested point. Include a
constant in the exponential interpolation space, padding
with unused bounded slopes as necessary.

For completeness the cardinal factors are bounded by the
ordinary polynomial ones times \(e^{5\sqrt L|\Delta u|}\).
For ordered slopes \(a_i\) divide
\(\det[e^{a_i u_j}]\) by \(\prod_{i<j}(u_j-u_i)\).
This positive symmetric quotient has the recursion
\[
 Q_m=\int_{a_1}^{a_2}\!\!\cdots\!\!\int_{a_{m-1}}^{a_m}
  e^{u_m(\sum a_i-\sum t_i)}Q_{m-1}(t;u_1,\ldots,u_{m-1})\,dt .
\]
Factor out the last column and subtract consecutive rows
to verify it, with \(Q_1=e^{a_1u_1}\). The new slope
lies between the extreme slopes. Changing one coordinate
therefore costs at most the claimed exponential factor.
Cramer's rule now gives total cardinal norm at most
\(2(5m')^{m'}/m'!\le2(5e)^{m'}\).
Interpolating the difference from the target's **constant
value at the requested point** bounds relative error by
\[
 O((5e)^{m'}[m'\sqrt L\,M^{-1/12}
                       +M^{-1/5+1/16}])
\]
on \(|u|\le\sqrt L/2\). The second exponent follows by
dividing the original error by the local ring height.
All Taylor and mesh constants here can be taken below
\(2^{20}\) at this scale, by \(|u|/\sqrt z<2^{-1000}\).

Take \(v_i\) spaced \(s_0=6\pi/\sqrt L\) on
\([-\sqrt L/4,\sqrt L/4]\), beginning at the left end.
Evaluate the gauged functions at \(u=v_i+v_j\) and scale
by \(e^{-(v_i^2+v_j^2)/2}\). The model matrix has rank
at most \(m'\). The target differs from
\(e^{-(v_i-v_j)^2/4}\) by \(O(L^{3/2}/\sqrt z)\) per entry.
By Poisson summation the latter Toeplitz form has minimum
eigenvalue at least
\(2\sqrt\pi\,e^{-\pi^2/s_0^2}/s_0
=(2\sqrt\pi/s_0)M^{-1/36}\).
If \(m'\le L/64\), the preceding errors times the matrix
dimension are smaller, since
\(\log(5e)/64+1/36<1/12\).
There are at least \(L/(12\pi)>L/64\) nodes, contradicting
the rank bound.

### Changing the rate gives one order

Set \(J=\lfloor(z+1)/2\rfloor,\ q'=J/M\). Use
\[
 P_J(n)=p_J(q'n)/p_J(J)=e^{-Jg(u)},\qquad
 u=n/M-1,\quad g(u)=u-\log(1+u),\quad P_J(0)=0 .
\]
The angular ring has exponent \(-zf(u)\) with
\(f(u)=(\sqrt{1+u}-1)^2\).
The identity \((f-g/2)'=(1-1/\sqrt{1+u})^2/2\)
gives \(|f-g/2|\le |u|^3/6\) on \(|u|\le1/2\).
For \(b(v)=e^{-v}I_0(v)\), \(|v b'(v)|\le8b(v)\)
by its angle integral, using \(xe^{-x}\le(2/e)e^{-x/2}\),
\(b(v/2)\le\sqrt\pi/(2\sqrt v)\) and
\(b(v)\ge e^{-1/2}/(\pi\sqrt v)\) for \(v\ge1\).
Thus on \(|u|\le16\sqrt{L/z}\) the log ratio costs at
most \(2^{10}L^{3/2}/\sqrt z\), and the pointwise
difference at most \(2^{11}L^{3/2}/\sqrt z\).
There are at most \(33B\sqrt L\) such indices.
With \(r_2(n)\le2^{1026}n^{1/8}\) this gives total
direct error below \(2^{1046}L^2 M^{-5/24}\), even
including the tails. Through \(4M\) outside the central
band use \(g(u)\ge u^2/8,\ J\ge z/3,\ f(u)\ge u^2/9\).
Above \(4M\) use \(g\ge n/(4M)\) and \(f\ge n/(4M)\).
Together the tails cost below \(M^{-8}\) by the enclosing
square and Gaussian integral.

There is also an absolute bound after reflection. The
central integral of \(|P_J-h|\) in the real variable
\(n\) is at most \(2^{17}L^2/q\). At \(k\ge1\) the
Bessel transform gains another factor
\(2(kM)^{-1/4}\) there. Through \(T=256qL\), dyadic
summation gives \(\sum_{1\le k\le T}r_2(k)k^{-1/4}
\le64T^{3/4}\). The spatial tails integrated against
the Bessel function are negligible even multiplied by
\(9T\). Beyond \(T\) use (6) with \(q'\le q\),
\(1/p_J(J)\le4\sqrt J\), and the exponential in the
ring transform. Including \(k=0\), the aggregate
absolute difference is below
\(2^{40}L^3[(Mq)^{-1/4}+1/q]\) at physical size.
This justifies using a single order for rounding even
over all the old packed weights. It also transfers the
previous absolute-list obstruction to such replacements
when the error summed with the weights is negligible.

### The price of a moment at the balanced width

There is a rank obstruction even before reflection.
Take \(q'\in[B/3,4B]\), \(J=q'M\) integral, and
suppose an exponential polynomial \(Q(n)\) achieves
\(\sum_n r_2(n)|P_J(n)-Q(n)|\le1/4\).
Even allowing the center and \(2^{67}\) other norms to
be omitted, total rank \(\sum_j(1+\deg p_j)\) must
be at least \(B\). This includes arbitrary exponential
nodes and low-order derivatives.

The [disk estimate](prime_norm_window_split.md) gives
over \(240B\) lattice points with squared radius in
\([M-128B,M)\). In \(x\ge y\ge0\) discard \(y\le128B\).
There are \(O(B^{1/2})\) possible \(x\) in this cap.
The largest costs \(O(\sqrt B)\) possible \(y\);
for the others \(y\gg M^{1/4}\), costing
\(O(1+B/M^{1/4})\) each. Thus fewer than \(10B\) pairs
are discarded at this size. The remaining \(x_i\) and
\(y_i\) are each distinct by their square spacings.
On the matrix of norms \(x_i^2+y_j^2\), diagonal values
of \(P_J\) exceed \(2^{-100000}\), whereas off-diagonal
norms differ from \(M\) by at least \(\sqrt M/2\).
Their values are below \(e^{-B/100}\). No entry is the
center. The extra deleted norms affect at most
\(2^{67+1026}(2M)^{1/8}\) rows. Discarding every row
with absolute error above \(2^{-100002}\) loses at
most \(2^{100000}\) more. The remaining principal
submatrix is strictly diagonally dominant. Each term
\(p_j(n)z_j^n\) contributes rank at most \(1+\deg p_j\).
This argument uses the actual multiplicities, but still
requires an absolute certificate across the norms.

## A narrow derivative and the vertical grid

The gap permits a different scale. Put \(q=\lceil Y/4096\rceil\)
and take \(j=qM\). For \(0<n\le2M,\ |n-M|\ge G\),
\[
 F_M(n)=p_j(qn)/p_j(j)\le e^{-qG^2/(4M)}
                  \le e^{-G^2/32768}.
\]
Here \(g(u)\ge u^2/4\) on \((-1,1]\).
For \(n>2M\) use \(g\ge n/(8M)\).
The first exponent exceeds \(2\log X+100\log 2\) in
magnitude. Summing by the enclosing square isolates the
count even with all the masks. The simpler common-width
choice \(F_M(x)=e^{-(x-M)^2/(2\sigma^2)}\) with
\(\sigma=64\) works as well, using
\(G^2/(2\sigma^2)>8\log X\).

For real period \(P>0\), put \(s_k=\beta+2\pi i k/P\)
and \(B_M(s)=\int_{\mathbb R}F_M(x)e^{sx}dx\).
Extend the gamma profile by zero at negative arguments.
The transforms for the two choices are respectively
\[
 \frac{(1-s/q)^{-j-1}}{q p_j(j)},\qquad
 \sqrt{2\pi}\sigma \exp(Ms+\sigma^2 s^2/2).
\]
Fourier inversion followed by Poisson summation gives
\[
 \frac1P\sum_{k\in\mathbb Z}\Theta(s_k) B_M(s_k)
   =\sum_{n\ge0,\ell\in\mathbb Z}
       r_2(n)e^{\beta\ell P} F_M(n+\ell P).                  \tag{7}
\]
The gamma choice needs \(0<\beta<q\). The analytic
transforms give absolute convergence. For the Gaussian
all labels share the envelope, and for integral \(P\)
folding the grid modulo \(P\) replaces that envelope by
\(\sum_{h\in\mathbb Z} e^{-h^2/(2\sigma^2)}e^{s_kh}\).
This follows from the one-dimensional Gaussian transform.
The Gaussian therefore uses exactly the geometric mask
sums of (2). For the gamma version the factorial
normalization varies with \(M\). A single derivative
symbol hides a very large index.

### Short real periods create actual copies

Suppose a selected \(M\) is represented, as for a
successful prime. For **any** real \(P\le2^{2000}\)
there are over \(2^{22000}\) distinct \(n<M\) with
\(r_2(n)>0\) and \(|n+\ell P-M|\le1\) for some
positive integer \(\ell\). Both narrow profiles exceed
one half there. The positive copies cannot be removed
by changing the damping.

To prove this take \(M=u^2+v^2,\ u\ge\sqrt{M/2}\)
and \(n=(u-t)^2+v^2,\ 1\le t\le N=2^{50000}\).
Approximate \(1/P\) by a reduced \(a/d\) with
\(d\le Q=2^{87500}\) and error at most \(1/(dQ)\).
For \(d\le2^{10000}\), take \(t=dk,\ k\le2^{25000}\).
The quadratic term divided by \(P\) is within
\(2^{-17500}\) of an integer. Group the fractional
parts of \(2udk/P\), including \(k=0\), in
\(2^{2003}\) equal boxes. Differences within the
largest box supply at least \(2^{22996}\) distinct
positive \(k\) with the linear term within \(2^{-2003}\).

For larger \(d\), let \(\xi_t=(t^2-2ut)/P\).
For \(1\le h\le 2^{4010}\), differencing the exponential
sum once gives
\[
 \left|\sum_{t\le N}e^{2\pi i h\xi_t}\right|^2
 \le N+2\sum_{r=1}^{2hN}\min(N,1/(2\|r/P\|)).
\]
In blocks of length \(\lfloor d/2\rfloor\) the residues
are separated by at least \(1/(2d)\), using the rational
approximation on differences. Each costs at most
\(2N+8d(1+\log d)\). Thus the normalized exponential
sum is below \(2^{-2900}\). Average the periodized
tent \((1-\|x\|/\epsilon)_+\) with \(\epsilon=2^{-2002}\).
Its nonnegative Fourier coefficients sum to one, the
constant term is \(\epsilon\), and their tail above
\(2^{4010}\) is below \(\epsilon/4\) by the squared sinc
bound. This gives more than \(N\epsilon/2\) hits.
In both cases the displacement is much larger than \(P\),
so the nearest translate has positive index. The argument
only uses the existence of a point of norm \(M\).

### Long grids and the complex tail

At \(P>2^{2000}\), take \(0<\beta\le q/2\) and any
nonempty nonnegative mask from the three rows. Even after
deleting \(2^{67}\) arbitrary grid nodes, the sum of
**complex magnitudes** of the remaining terms in (7)
after combining labels is large.

The relevant modular lower bound is
\[
 \max(|\Theta(\beta+it)|,|\Theta(\beta+2it)|)
                       >1/(4\sqrt\beta).                   \tag{8}
\]
Put \(\tau=x+iy=(-t+i\beta)/\pi\) and reduce to a
fundamental-domain point with primitive bottom row
\((c,d)\) and height \(V=y/|c\tau+d|^2\ge\sqrt3/2\).
The transformations of the theta constants give
\(y^{1/4}|\theta_3(\tau)|=V^{1/4}|\theta_a(\tau')|\).
From inversion and translation, \(a=2\) precisely when
\(c,d\) are both odd. For \(a=3,4\) and \(V\ge1/2\)
the right side exceeds .39 by the geometric tail
\(1-2/(e^{\pi/2}-1)\) times \(2^{-1/4}\).
For \(a=2,\ V\le2\) use the first pair of terms
\(2e^{-\pi V/4}\) with relative error at most
\(1/(e^{\pi\sqrt3}-1)\). If \(a=2,\ V>2\), at
\(2x+iy\) the row \((c,2d)\) is primitive with height
at least \(V/4>1/2\) and gives index 3 or 4. Squaring
and using \(.39^2\sqrt\pi>1/4\) proves (8).

For \(|t|\le2^{-32}\) both transforms have magnitude
at least \(e^{\beta M}/2\), by the formulas and
\(M/q\le8192\). Their phases, up to a common term, are
\(tM\) for the Gaussian and
\(qM\arctan(t/(q-\beta))\) for the gamma. For the latter
replace the arctangent by its linear term at cost below
\(2^{-80}\) on the full phase. For each of the three
starts and steps take its phase in turns at one grid
step, using this linearization. Among integers
\(0\le k\le\lfloor P2^{-36}\rfloor\), sort the six
fractional multiples into boxes of side \(2^{-36}\).
Differences from the first point in the fullest box give
at least \(P2^{-253}\) distinct positive returns.
At both \(k\) and \(2k\) all selected phases are within
.01 radians of a common phase even after multiplication
by the row lengths. The combined magnitude is therefore
at least \(e^{\beta Y}/4\). Each grid index occurs in at
most two pairs. By (8), summing after any allowed deletion
and dividing by \(P\) gives more than
\(2^{-261}e^{\beta Y}/\sqrt\beta>2^{1000}\).
This is a bound on truncating the unrotated infinite
grid by absolute values. The short-period bias and this
tail are separate charges. The finite window (1)
changes the weight function.

Taking real parts before measuring changes the question.
For example as \(\beta\) tends to zero and \(t=\beta^{2/3}\),
Gaussian inversion gives
\(\Theta(\beta+irt)\sim\pi/(\beta+irt)\) with exponentially
small relative error for \(r=1,2\).
Both real parts are \(O(\beta^{-1/3})\). The pointwise
analogue of (8) fails for this pairing.

## Experiments and decision

Replays used offline Python 3.12 with python-flint 0.9.0
and NumPy 2.5.5 on one low-priority M4 thread.

* [Moments](prime_norm_window_moments.py). All 14 counts
  were isolated as unique integers including four zeros.
  For \(q'=J/M\) the omitted dual error after \(K'\)
  is bounded by
  \(\pi e^{-\pi^2K'/(4q')}(1+\sqrt{4q'/\pi})^2/(q'p_J(J))\).
  Above \(N'\ge4M\) the spatial error is bounded by
  \(e^{-q'N'/8}(1+\sqrt{8\pi/q'})^2\).
  Each was below \(2^{-38}\). The replay used 1,516
  neighboring counts and 181 nonzero-frequency evaluations,
  92 negative. Dropping zero frequency broke all 14.
  Reversing the sign broke all seven odd-order cases.
  The two complex residue identities agreed with 54
  pairs of independently truncated series. With
  \(M=2^b+13,\ b=12,18,24,30\), the direct absolute
  difference on the sampled annulus fell from .32812
  to .07866, .02021 and .00510. This checks the curvature
  change on a finite band.
* [Vertical grid](prime_norm_window_moments_grid.py).
  Twelve numerical checks of (7) including irrational
  periods had finite residual below \(1.91\,10^{-34}\).
  The modular doubling test passed 585 cases including
  238 where the first value alone missed the threshold.
  The paired-real counterexample also passed. One folded
  Gaussian grid of period 19,656 with \(\sigma=1/16\)
  and \(\beta P=90\log2\) used 13 phase classes for the
  row labels \(541+1512i\). Nonzero folded offsets are
  bounded by \(6e^{-128}2^{90}(1+\sqrt{\pi/\beta})^2\)
  per site. The upper copies at offset zero cost at most
  \(32\sqrt P\,2^{-90}\). Together even after the small
  packet weights the error is below \(2^{-16}\).
  All 96 packed integers and independent unpacked choices
  agreed. There were 68 prime selections and 28 empty
  outputs, including all three row choices.
* [Finite filter](prime_norm_window_dolph.py). Compared
  the two-state transfer with 271 direct binomial
  coefficients and 160 trigonometric evaluations.
  The toy grid used \(P=39312,\ G=384,\ D=1790\),
  \(\beta P=96\log2\). A separately formed lattice
  histogram through \(3P\) had the gap explicitly imposed
  at every wrap. The discrete Fourier transform is a
  validation cost, and this control alone gives no speed
  measurement. All 13 centers agreed within \(2^{-65}\).
  Removing the artificial guard broke all 13 at tolerance
  \(1/4\). The 80 three-row checks gave 60 prime and
  20 empty choices. The last two experiments used six-bit
  fields, widths 7, 3, 1, repeated labels, the
  [two proof ladders](prime_norm_window_turns.py) and
  trial primality. Their selection rates have no predictive
  interpretation.
* A separate control used the infinite modular theta
  directly at \(P=32768,\ \beta P=24\log2,\ G=8\),
  \(d=6144,\ b=2048\). Select every \(13\bmod24\)
  label from 4093 through 16383 whose seven neighbors
  on either side have zero count. There were 10 such
  labels, six nonzero. All rounded correctly against both
  a full lattice histogram and independent positive counts.
  The largest error was below .000398. This control used
  the smaller degrees appropriate to a diagnostic and
  had no supplied zero coefficients in its evaluator.
* Independent analytical checks covered the changed
  rate, rank bounds, modular identity, split-prime first
  moment, filter bandwidth and the two-state transfer.
  Fifteen timed invocations including probes, failures
  and repeats used 8.13 CPU seconds, 9.11 summed wall
  seconds and 105,660,416 bytes maximum RSS. The three
  final replays used 1.40, .69 and 1.16 CPU seconds.
  The initial residue test used a real exponential in
  place of the phase and the grid used an unsupported
  interval-to-integer conversion. Both were corrected.
  The weight checks required additional precision for
  the sine parameter and a longer fractional word in
  the coefficient control. Zero GPU or Colab expenditure.

### Physical decision

With zero prior exclusions and Dirichlet GRH, keep the
[wide draw](prime_norm_window_wide.md) with more than
\(2^{166099973}\) prime starts per spacing and slot.
The added numerical failure bound below \(2^{-64}\)
fits beyond the margin needed for a conditional success
floor above .5137469. The original arithmetic still
has to arrive on time. Count 124,574,976 input bytes,
120 input seconds, three setup hours, .001 seconds per
position, 75 reserve days and 652,514,127 plus 664,385,680
T4 square equivalents at .0066899224 seconds for proof
and independent replay. That leaves 16,226,733 whole
seconds for all other operations. At 320 decimal GB/s,
even one bit of traffic per retained angle exceeds
\(2^{332192727}\) years using the more precise exponent
\(332192793.994\) from the script. Retirement applies
to this traversal. The [independent direct estimate](prime_near_stream_order.md)
remains 138,830–159,129 T4-years for 50 percent and
the [clustered estimate](prime_near_affine_trials.md)
150,971–173,427. No qualifying prime was found.

### Next test

Use (4) before summing the angles. Truncating the positive
binomial series after 256 terms loses at most
\(\sum_{l>256}110^{2l}/(2l)!\) in unnormalized coefficient
mass, below \(2^{-380}\). Recheck normalization with the
fourth-power factor retained to bound spatial error.
The interior coefficients then become one polynomial
of degree at most 510, and the convolution uses five
shifted fourth partial sums. Try evaluating the resulting
short list of polynomially weighted **interval sums** of
the theta function by an identity for the whole interval.
Keep both endpoint coefficients and all address masks.
Charge any new summation over auxiliary lattice sites
or other frequencies. A bound for isolated sample counts
does not settle this collective evaluation question.
