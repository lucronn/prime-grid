# Highest score and clusters of nearly equal scores

## Protocol · 2026-12-20

Use the [deeper path and positive sieve](prime_norm_half_lottery_priority.md)
with the [same two packets](prime_norm_half_lottery_runs.md),
zero prior exclusions, original [screen and caps](prime_norm_half_lottery_sharing.md),
[residual-unit records](prime_norm_half_lottery_eligibility.md)
and one proposal. Allow arbitrary real additive scores and
an exact tie order based on the initial observations. The
primary metric is an upper bound on the probability that a
prime can win across both packets. Require a proved bound
below .50 before retiring the selector. Use actual feasible
simultaneous sieve and phase prices.

* First quantify the missed losses of the shifted comparisons.
  Bound how many leading positions can all have low recorded
  losses using the total missing mass and the incident
  missing mass on those positions. Check whether a second
  resolution can help. Test near ties, exact ties with a
  fixed priority, a strict chain, separated clusters,
  a random common cluster, disjoint ambiguous pairs,
  repeated margins and a tournament with a cycle. A true
  inequality must handle shared errors without multiplying
  marginal probabilities. Challenge conditional independence
  of an edge from the leading group selected using that edge.
* Test opposing central gates \(p=(1+H)/2\) with sum one.
  Use convex majorization on the vector of normalized soft
  losses. A winning position can have positive soft loss.
  Try a polynomial \(P\) covering \((1-Lx)_+\) on the unit
  interval plus an additive correction on each incident
  edge. Keep the correction separate so its whole bandwidth
  fits on one edge. Test the squared endpoint Legendre kernels,
  then optimize squared polynomials at fixed initial slope
  and degree, and compare with an integral lower bound
  using orthogonality. A nonconvex polynomial needs an
  explicitly charged convex upper function for majorization.
* For correction first use the half sinc square, then a
  high-frequency gate that only needs to cover the false
  side of the complementary comparison. Test \(p(x)g(-k x)\)
  and its opposing sum, including bandwidth, wrap at large
  angles, exact inversion and finite Fourier norms. Retain
  the [cap and bin](prime_norm_half_lottery_priority.md)
  safeguard for arbitrary jumps. Try integer frequency
  multipliers one through six and ordinary polynomial
  degrees 2 through 12. Price the actual discarded product
  terms, not the product of separate tail masses. Compare
  correction area in the regular, large-angle and fully
  correlated cases. Test idealized costs for any obstruction
  before expanding computational effort.
* Tiny deterministic controls, rational or interval prices,
  separate numerical exploration from certificates. Require
  positive row majorants on the physical law and common
  comparison gates for all proposed winners. Compare the
  three observation models at their jointly attainable
  budgets. If general maximum selection remains open, seek
  a meaningful necessary condition on the size or structure
  of the near-tie event or a rigorously excluded subfamily.
  Charge both proof paths and identify the next decisive
  experiment without fitting any labels.

### Joint frequency refinement before runs

For a product of \(d\) comparison bins let \(M=B/R\).
Charge the **joint** phase variance by one on any independent
symbol difference on which at least one comparison angle
reaches its cap \(c\). The union of these events costs at
most the sum of their masses. For the other differences
use the sum of the scaled angles. Try a low bin through
\(1/(c^2 M)\), which can be much smaller than \(1/c\).
Test under shared and disjoint saturation sets, also with
exact inversions and repeated appearances of one comparison.
Apply this first to the earlier ordered calculation, then
to the central tournament. Compare against the false rule
that every frequency costs its argument times \(R\).

For the polynomial price, try degrees through twelve in
both ordinary and half-shifted powers. Test the optimal
squared endpoint kernels with a derivative penalty and
a target correction charge. Derive a lower bound for any
nonnegative polynomial using the diagonal reproducing
kernel evaluated at a nonzero point. For an upper bound
on normalized losses test a polynomial with nonnegative
second derivative given by a weighted square, integrated
twice. Include powers one and two as controls. Test a
convex majorant of the optimized squares by piecewise
linear interpolation if the optimistic prices warrant it.
Use 200 bins and compare scales around the joint optimum.
Check every positive proposal with interval arithmetic.
A price exceeding .50 only rejects the certificate unless
a separate upper bound on actual success is proved.

### Optimistic polynomial control

Use a tiny linear program at 101 equally spaced nodes.
Bound the integral of a piecewise linear convex upper
envelope, plus \(L\) times the mean correction and twice
the absolute centered power tail. Require positivity and
the ramp only on these nodes for exploration. Test several
degrees up to twelve. This grid optimizes a provisional
shape only. For an actual bound use algebra on whole
intervals. Check if it can pass the physical charge
with optimistic correction areas first. Consider the
product \(p(x)p(-kx)+K(x)K(kx)/4\) at the same bandwidth.
Compare high-frequency alias prices to the simple
half-kernel correction. Consider random signs of the
frequencies in expanded terms, retaining all low-bin
frequencies together. A signed variance gain requires
an inequality uniform in the unknown correlations.

### After the exploratory polynomial fit

The first program used the reciprocal of the required
power of two to price the centered coefficients. Correcting
it increased the provisional price. The first attempt to
change to 401 nodes left some arrays at 101 and stopped.
The corrected 401-node design suggests a seventh-degree
polynomial at slope 9.539. Round the coefficients in
\(z=2x-1\) to nine decimals. Check the ramp and positivity
by exact Bernstein subdivision, adding the measured upper
bound on any shortfall. Try a convex upper function equal
to the polynomial through \(89/400\), then linear pieces
with knots at 90, 223, 349 and 400 over 400. Check the
entire intervals and price every added constant. Use the
direct integral plus the downward variation price first.
The fit uses no prime labels.

Test \(M=15/4,\ k=11/4,\ c=1\), a minimum bin index
of 54 out of 200 and the symmetric correction from the
product of the two sinc squares. Test the average over
both directions before applying the tail bound. Prove
that the Fourier transform is nonnegative and periodize
it. Verify an area upper bound of .2476 before the
Gaussian factor by adaptive interval subdivision, using
the exact sampling identity below spacing \(4/15\).
Use the central interval through .06 and compare scales
120 and 128, which give joint budgets 450 and 480.
Include the terminal groups and arithmetic price of all
seven powers. Check if 1,024-position chunks already pass
in the two initial models. Test the broadest transcript
separately. Use exact certified results as the stopping
condition for this comparison.

### Before the finite adversarial controls

The first exact certificate passed both original and
explicit price tests. Check the physical result over all
binary tournaments through five, all three-level score
panels through five with multiple scales, tie priority
and a deliberately wrong winner test. Rotate the leading
subset through every size-four subset of eight slots. Use
one shared near-tie width, the same width at double
resolution, and a disjoint boundary control. Verify joint
phase budgets with exact and saturated blocks, repeated
coordinates, shared jumps and a control breaking linear
frequency cost. Test symmetric corrections on pure lattice
differences below, at and above the cap, including period
returns. Recover a necessary information condition by
solving the same arithmetic inequalities for the initial
lcm plus the largest product of the charged number of
residual blocks. Include the 33-million-bit case. Compare
the new joint budget with an ordered split-frequency
calculation before using it for maxima.

## Result

Choosing the largest additive score on the deeper proof
path has probability at most **.482762** of selecting a
prime for the original observations. The bound is
**.496923** for explicit tables. These upper bounds are
unconditional, include both packets and grant all scoring
and acquisition for free.

| Observations | Joint phase 450 | Joint phase 480 |
|---|---:|---:|
| Original \(2^{40}\) coprime blocks | .482762 | .485238 |
| Explicit periods \(q\le2^{64},\ \sum q\le2^{66}\) | .498000 | .496923 |
| Initial 33-million-bit lcm, then \(2^{42}\) blocks | .579109 | .585696 |

The last row remains inconclusive. Even there, a necessary
condition for .50 is that the initial lcm exceed
\(2^{13086302}\) somewhere in the strategy. A stronger
joint condition on that lcm and the largest residual
products is given below. There is no associated lower
bound on success above this information threshold.

Use the [same physical packet law](prime_norm_half_lottery_runs.md)
at \(d=166096019\), with independent anchors of 166,096,762
bits, independent slopes, \(N=1024\cdot32767\) distinct
positions per packet, possible inter-packet overlap,
no prior exclusions and the conditions at two and three.
Keep the [screen](prime_norm_half_lottery_sharing.md)
through \(2^{22}+1\) with product \(W_0\) and density
\(.11<\delta=\varphi(W_0)/W_0<.110454\). Abort above
3.8 million positions in either packet. Allow one proposal.

Use the [previous score model](prime_norm_half_lottery_weights.md).
The allowed initial data can depend on both slopes, both
screen residues, independent coins and, where specified,
adaptive residue observations. A terminal transcript fixes
\(a=a_0+Lh\) in each packet. Each position has its own
arbitrary real additive table on the residual blocks
\(h\bmod q_\ell\), with coprime \(q_\ell\le2^{64}\).
Overlaps in explicit periods use the [prime-power reduction](prime_norm_half_lottery_priority.md).
Ordering of exact ties is fixed by the initial data. All
positions can be dependent within a block. A global winner
must still win against its own packet's competitors.
Choosing from a new eligible subset after reading the
residues is a different decision rule.

## Why counting nearly equal scores twice fails

Take the [unit records](prime_norm_half_lottery_eligibility.md)
on chunks of 1,024 positions. After deleting the positions
forced composite, use the \(s\) remaining positions in
each record as one group. A global prime winner remains
a group winner. Ignore empty groups. The reference on a
record is a product of independent block residues, including
the fixed symbols.

For the old shifted gates \(h_{ij}\) counting a loss of
\(i\) to \(j\), let \(D_{ij}=(1-h_{ij}-h_{ji})_+\).
If \(k\) positions forming \(C\) have total shifted losses
at most \(\epsilon s\) each, then
\[
 \binom{k}{2}\le k\epsilon s+\sum_{\{i,j\}\subset C}D_{ij},
 \qquad
 k-1\le2\epsilon s+\max_{i\in C}\sum_{j\ne i}D_{ij}
\]
for \(k>0\). Sum the internal comparisons for the first
inequality and bound by half the incident sums for the
second. A leading cluster of scores within an arbitrarily
short interval can have nearly all its internal edges
missing in both directions.

In a control the four leading positions ran through the
70 subsets of eight. The ambiguous edges were exactly
the six internal pairs at both resolutions. A fixed pair
was ambiguous on 15 inputs, and on those same 15 after
doubling resolution. A pair selected inside the cluster
was ambiguous on all 70 inputs. This also explains the
problem with applying a fresh unconditional estimate to
an edge selected at the first resolution.

## Complementary losses with a one-sided correction

For each pair represent the true ordering by opposite
integer comparisons after the [finite tie construction](prime_norm_half_lottery_weights.md).
Let \(x_{ij}=TZ_{ij}/(2\pi)\) be positive when \(i\)
loses to \(j\), with \(x_{ji}=-x_{ij}\). The same
comparison is used for every potential prime in the
group. Write \(K(x)=\operatorname{sinc}^2(x)\) and
\(p(x)=(1+H(x))/2\) for the [central gate](prime_norm_half_lottery_votes.md).
For a pair with a frequency crossing put
\[
 \begin{aligned}
 p_{ij}&=p(x_{ij}),\quad
 t_i=\frac1s\sum_{j\ne i}p_{ij},\\
 \ell(x)&=p(x)p(-kx)+\tfrac14K(x)K(kx),
                    \qquad k=11/4 .
 \end{aligned}
\]
An exactly inverted pair uses the actual indicator for
\(p_{ij}\) and zero correction. For \(x<0\),
\(p(x)\le K(x)/2\) and \(p(kx)\le K(kx)/2\), so
\(\ell(x)\ge p(x)\) there. Also \(\ell\ge0\) everywhere.
Opposite central gates sum to one.

Let \(b=9.539\) and let \(P\) dominate
\(\max(0,1-bt)\) on \([0,1]\). The row charge
\[
              F_i=P(t_i)+\frac b s\sum_{j\ne i}\ell(x_{ij})
                                                               \tag{1}
\]
is nonnegative and at least one for the actual winner.
Indeed, on a win the correction covers \(bt_i\). Its
bandwidth is priced on **one edge at a time**, separately
from the polynomial.

For any subset of \(a\) positions the sum of their
\(t_i\)'s is at least \(\binom a2/s\) by internal edges.
At \(a=s\) equality holds. Thus the vector is majorized
by \((0,1/s,\ldots,(s-1)/s)\). If \(C\ge P\) is convex,
Karamata's inequality and the left-sum estimate give
\[
 \sum_i P(t_i)\le\sum_{j=0}^{s-1} C(j/s)
       \le s I+V_-,\quad
 I=\int_0^1 C,\qquad V_-=\int_0^1(-C')_+ .                   \tag{2}
\]
The proof allows nontransitive soft comparisons.

### Polynomial certificate

Write \(z=2t-1\). In ascending powers of \(z\) the
coefficients of \(10^9 P_0\) are

~~~text
673735  -11952453  45987842  109193310
-415297988  -93292640  938966282  -574278088
~~~

The design fit a degree-seven polynomial on a 401-point
grid, with an upper convex sequence and separate prices
for the slope and absolute centered coefficients. The
certificate uses exact rationals and the coefficients
above. It does not require solving that design problem.

On each of 256 equal subintervals take the Bernstein
coefficients of \(P_0\) and \(P_0-1+bt\). If the ordinary
coefficients after reparameterizing the interval to
\([0,1]\) are \(c_i\) through degree \(n\), the Bernstein
coefficients are
\(\sum_{i\le j}c_i\binom ji/\binom ni\), \(0\le j\le n\).
The polynomial is a convex combination of these values.
Add the largest negative shortfall, or zero if none, to
\(P_0\) to obtain \(P\). This repair is less than
.000119361. It matters because the earlier grid alone
misses violations between nodes.

Take \(C_0=P_0\) through \(89/400\), then join to
\[
      (90/400,.004744),\ (223/400,.002364),
      (349/400,.000685),\ (1,.005565)
\]
by line segments. The second derivative of \(P_0\) is
positive on the initial interval by four equal Bernstein
subdivisions. The left derivative at the join is negative
and all following slopes are increasing from that derivative.
Check the difference of each line and \(P_0\) with 64
subdivisions per line. Add the previous repair and the
largest negative line shortfall to all of \(C_0\).
The latter adjustment is below \(5.481\cdot10^{-8}\).
Integrating the polynomial and trapezoids exactly gives
\[
              I<.068164544,\qquad V_-=1.139974742.
\]

For comparison, at an illustrative correction price
.0052, powers \((1-t)^d\) through degree 12 cost at least
.139323 before spectral errors. For a square \(Q^2\) with
\(Q(0)=1,\ Q'(0)=-b/2\), expand in the orthogonal shifted
Legendre basis of degrees \(0,\ldots,n\). The values at
zero are one and the derivatives \(-j(j+1)\). The weights
\((2j+1)/(n+1)^2\) give \(j(j+1)\) mean \(n(n+2)/2\)
and variance one third of its squared mean. Least squares
under the two constraints gives minimum integral
\[
     \frac{1+3(1-b/(n(n+2)))^2}{(n+1)^2}.
\]
This alone allows spurious low prices, including zero
slope with an integral below one. It omits the ramp,
convex upper function and omitted frequencies. More
generally any degree-\(d\) nonnegative polynomial covering
the ramp satisfies
\[
 \int P\ \ge
 \frac{(1-bu)_+}{\sum_{j=0}^d(2j+1)|R_j(u)|}
\]
at each \(u\) by the reproducing kernel and
\(|R_j|\le1\) for shifted Legendre polynomials. A convex
control integrates a square twice, taking
\(P(t)=\int_t^1(x-t)Q(x)^2dx/\int_0^1 xQ(x)^2dx\).
The integral plus .0052 times its initial slope magnitude
is the quotient with numerator
\(\int(x^2/2+.0052)Q^2\) and denominator \(\int xQ^2\).
A numerical generalized eigenvalue check through degree
12 gave .129204 before spectral costs. None of these
design comparisons enters (2).

## The joint cap for several comparisons

For each comparison take independent-copy differences of
its block contributions on the current record. For the
same block and symbol pair, use **that same pair** for all
comparisons. Let \(\int d\mu\) denote twice the independent
difference probability summed over blocks. For comparison
\(i\) use the signed angle \(\theta_i=T_iD_i/2\).
At scale \(R=120\) or 128 choose
\[
                  \int\min(\theta_i^2,1)\,d\mu=R^2 .
\]
If this is unattainable by \(T_i=2\), every nonzero
integer difference is already saturated and its total
mass is at most \(R^2\). Use exact Fourier inversion
on that comparison and mark its entire nonzero support
saturated. In the crossing case take \(z_i^2\) to be
the integral of \(\theta_i^2\) on its unsaturated points
divided by \(R^2\). In the exact case take \(z_i=0\).
The saturated mass is at most \(R^2(1-z_i^2)\) in either
case.

For a product of gates normalized frequencies \(u_i\)
give the joint squared phase metric
\(\int\sin^2(\sum_i u_i\theta_i)d\mu\), using the actual
phases on exact gates. On the union of saturated sets
bound this sine square by one. On the complement use the
triangle inequality in \(L^2\). With \(M=15/4\), choose
charges \(a_i\ge1/M\), also at least \(|u_i|\) for crossing
gates. An exact gate needs only the minimum charge. Then
\[
 \frac{d_{\rm joint}^2}{R^2}
 \le\sum_i(1-z_i^2)+\left(\sum_i a_i z_i\right)^2
 \le M\sum_i a_i(1-z_i^2)+M\sum_i a_i z_i^2
 \le M^2
\]
whenever \(\sum_i a_i\le M\). The second inequality uses
Cauchy. The union price counts shared saturation only as
an upper bound, without independence. Separate phase
charges of one on every factor would discard even seven
bins of width .5. Here all seven fit. With cap \(c\)
instead of one the same calculation requires only
\(a_i\ge1/(c^2M)\) by charging saturation at \(c^2\).
On the previous ordered calculation this lowers the first
bin from 80 to five at \(R=68,B=450,c=2.5\). Its
one-law omitted bound drops from .000373445 to less than
\(8.81\cdot10^{-8}\).

### Centered spectral tail

Use the [sine integral](prime_norm_half_lottery_priority.md)
for the centered comparison
\[
        F(x)=p(x)-1/2
          =\int_0^1 f(u)\sin(2\pi u x)\,du,\qquad
        f(u)=(1-u)\cot(\pi u)+1/\pi .
\]
The normalized loss satisfies
\(2t_i-1=(2/s)(-1/2+\sum_{j\ne i}F(x_{ij}))\).
Use the constant \(-1/2\) as the diagonal entry. With
200 equal bins, merge through \(54/200\ge1/M\).
The merged function is bounded in absolute value by
\(\operatorname{Si}(\pi)/\pi<.59\), using decreasing
\(0\le f(u)\le1/(\pi u)\) and the first sine lobe.
Integrating the alternating series through the positive
term at index six gives the interval check. Exact gates
and the diagonal also fit .59 after centering.

Let \(w_{54}=.59\), \(w_j=f((j-1)/200)/200\) above it,
and \(V(z)=\sum_{j=54}^{200}w_j z^j\). Retain products
with index sum at most 750. Writing \(a_j\) for the
coefficients of \(P_0\) in \(2t-1\), the error per law
is bounded by
\[
       \tau=\sum_{j=1}^7 |a_j|2^j
                      \sum_{l>750}[z^l] V(z)^j
                         <.000399836.                       \tag{3}
\]
The factor \(2^j\) is necessary. Each expansion averages
over \(s^j\) tuples, with repetitions allowed. The replay
rounds each mass up to a multiple of \(2^{-60}\), then
convolves with integers. The constant repair has no
omitted frequencies. The analytic bounds charge both
frequency signs, including aligned ones.

## Pricing only the false side of a comparison

Put \(W(x)=(\ell(x)+\ell(-x))/2\). Summing (1) over
the group uses \(2W\) once per unordered pair, so a
common expectation upper \(q\) costs at most
\(b(s-1)q/s\) per position. We use
\[
    W(x)=\tfrac14-F(x)F(kx)+\tfrac14 K(x)K(kx)\ge0 .
\]
The Fourier support is \([-1-k,1+k]\). In the standalone
correction both factors use the same comparison, so
their normalized frequencies combine to a single frequency
of absolute value at most \(1+k=M\). The joint cap therefore
applies. The elementary half-kernel \(K/2\) would have
integral .5. A first alternative \(p(x)g(-kx)\), with
the earlier upper gate, has even part
\(\tfrac14-F(x)F(kx)+K(kx)/4\). Multiplying the last
term by \(K(x)\) reduces that price while preserving the
one-sided inequality.

### Positivity in frequency

For \(0<v<1\) let
\(h(v)=\pi v f(v)=v+\pi v(1-v)\cot(\pi v)\), with
\(h(0)=1\) and zero for \(v\ge1\). It is nonnegative
and decreasing. Indeed for \(v\le1/2\), the cotangent
partial fractions give
\[
     1-h(v)=2v^2(1-v)\sum_{j\ge1}(j^2-v^2)^{-1},
\]
increasing term by term. Use \(h(1-v)=1-h(v)\)
for the other half. With Fourier convention
\(e^{-2\pi i u x}\), the transform of \(F'\) is
\(h(|u|)\), and that of \(F\) is the odd principal value
\(h(|u|)/(2\pi i u)\). The dilated function \(F(kx)\)
has the corresponding multiplier \(h(|u|/k)\) for its
derivative. These identities also follow by differentiating
the bounded-frequency sine integral.

Differentiate \(1/4-F(x)F(kx)\) and transform. For
\(\xi>0\), pairing \(s\) and \(-s\) gives its transform
as the sum of the following integral and the same expression
with the two multipliers exchanged, writing \(h_k(s)=h(s/k)\):
\[
 \frac1{4\pi^2\xi}\int_0^\infty
    [h(|\xi-s|)-h(\xi+s)]\,h_k(s)\,\frac{ds}{s}.
\]
It is nonnegative by monotonicity. The difference cancels
the apparent singularity at zero since \(h\) is Lipschitz.
Equivalently truncate the odd multiplier symmetrically
and pass to the limit after pairing. The original function
is integrable by the sign tail bound, so its transform is
continuous at zero. The remaining kernel product transforms
to a convolution of nonnegative triangles. Hence
\(\widehat W\ge0\) everywhere.

### Wrapped mass and all lattice angles

For spacing \(a>0\) put \(G(a)=\sum_{j\in\mathbb Z}W(ja)\).
Periodize \(\widehat W\) with period \(1/a\). Its Fourier
coefficients are \(a W(ja)\), nonnegative and summable by
the \(O(|x|^{-3})\) tail. Thus the maximum is at zero and
equals \(aG(a)\). For \(a\le4/15\) the support and continuity
give \(aG(a)=\widehat W(0)\), including the endpoint.

The following uniform bound uses only real-variable
intervals after the Fourier identity:
\[
                   \min(a,1/\pi)G(a)<.2476.                \tag{4}
\]
For \(y>0\) write \(r(y)=p(-y)\). Then
\[
  2 W(y)=r(y)+r(ky)-2r(y)r(ky)+\tfrac12 K(y)K(ky).
\]
The first three terms increase in each of \(r(y),r(ky)\)
on their range \([0,.5]\). The ratio \(r(y)/K(y)\),
extended at zeros, is decreasing. From the earlier
[sign integral](prime_norm_half_lottery_votes.md) it equals
\[
   y^2\int_0^\infty e^{-yt}
                ((t/2)\coth(t/2)-1)\,dt
    =\int_0^\infty u e^{-u}
         \left(\tfrac12\coth\frac{u}{2y}-\frac{y}{u}\right)du .
\]
Use \(\sinh v\ge v\) to see that \(\coth v-1/v\)
is increasing. At a lower endpoint \(v>0\) the ratio is
\(v^2\sum_{i\ge0}(v+i)^{-2}-v-1/2\).
Sum through index four and bound the remaining sum at
\(w=v+5\) by \(1/w+1/(2w^2)+1/(6w^3)\).
For \(v\le y\le u\), bound the absolute sine by the
lesser of one and \(|\sin(\pi v)|+\pi(u-v)\), using
the lower endpoint in the denominator of \(K\).

The replay bisects \([4/15,1]\) adaptively and verifies
(4) on 95 terminal intervals. Use 18 positive multiples,
\(W(0)=1/2\), and at lower spacing \(a_0\) the remaining
upper bound
\[
 \frac{1+k^{-3}}{12\pi^2 a_0^3\,18^2}
               +\frac1{6\pi^4 k^2 a_0^4\,18^3}.
\]
It follows by \(r(y)\le1/(6\pi^2 y^3)\) and the
integral test. At \(a\ge1\) bound the full positive
sums by \(\sum j^{-3}\le3/2,\ \sum j^{-4}\le4/3\),
giving \(G(a)/\pi<.168\). Below \(4/15\) use the
constant value already certified at that endpoint.

To apply (4), bound the absolute characteristic function
by the exponential of minus half the summed phase variance.
At the crossing apply Jensen with weights
\(\min(\theta^2,1)d\mu/R^2\). For each nonzero angle,
now taking its absolute value, this requires integrating
\(\widehat W(u)\) against
\[
       \exp\left(-\frac{R^2\sin^2(\theta u)}
                               {2\min(\theta^2,1)}\right).
\]
Set \(a=\theta/\pi\), and fold into one period of
length \(1/a\). Substitute \(v=\theta u\) there and use
the periodized peak \(aG(a)\). On \(|v|\le.06\)
use \(|\sin v|\ge.9994|v|\), then use \(\sin(.06)\)
through \(\pm\pi/2\). With \(m_0=\min(1,\theta)\)
and \(A=(R\sin(.06))^2/2\), one period in \(v\) costs
at most
\[
       \frac{\sqrt{2\pi}m_0}{.9994 R}+\pi e^{-A/m_0^2}.
\]
Since \(A>1\), \(e^{-A/m_0^2}\le m_0e^{-A}\).
Now \(aG(a)m_0/\theta=\min(a,1/\pi)G(a)\), proving
\[
      E W\le q_R=.2476\left(
          \frac{\sqrt{2\pi}}{.9994 R}+\pi e^{-A}\right)
               <.248\sqrt{2\pi}/R .
\]
The numbers are below .005175115 and .004851671 for
\(R=120,128\). This estimate includes rare jumps and
frequency returns arbitrarily close to lattice periods.

## From the common comparison to physical starts

Use the [positive-sieve norm transfer](prime_norm_half_lottery_priority.md)
with the indicated budgets. Fix the screen and initial
observations before forming the standardized scores. On
each first-failure record use the same cutoffs for all
proposed prime positions. Insert the mask by inclusion
and exclusion before the prefix comparison. The aggregate
phase variance on the conditional product is at most
\(B^2\) by the new joint inequality. In partial assignments
releasing all remaining clean constraints adds at most
\(4\mu_0\) once to the joint variance, where \(\mu_0\)
bounds their total violation probability. The
[previous error proof](prime_norm_half_lottery_eligibility.md)
then applies with the improved frequency spacing from
the ordered calculation.

Specifically \(m=1024,\ B=15R/4\), and the required
accuracy is \(116\cdot7+180=992\) bits on each phase.
Truncate the low singularity of \(F\) as in the
[ordered split](prime_norm_half_lottery_priority.md).
The same truncation works with argument scaled by \(11/4\)
since this changes the input range by fewer than two
bits. For the correction use two factors with total
normalized frequency at most \(15/4\), with exact
lattice gates handled separately. Each individual
Fourier norm is below \(2^{116}\), with the centered
polynomial coefficient and mixing cost below 256.
The uniform omitted-frequency error (3) is charged on
both laws. The remaining transfer and rounding errors
fit \(2^{-60}\) per position. All terminal groups
use their actual size, including one and zero survivors.

| Model | \(R\) | \(\mu_0,\nu\) | Truncation | Degree | \(\log_2 z\) | Per-packet mean upper | Worst capped cell |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original | 120 | 779, 780 | 3,320 | 253,718 | 62,427,104 | .280808 | .611901 |
| Original | 128 | 779, 780 | 3,320 | 284,448 | 60,460,384 | .282531 | .615485 |
| Explicit | 120 | 522, 523 | 2,380 | 246,298 | 59,877,910 | .291480 | .496378 |
| Explicit | 128 | 522, 523 | 2,380 | 276,698 | 58,493,120 | .290721 | .495004 |
| General | 120 | 853, 854 | 3,580 | 255,749 | 49,983,117 | .351239 | .821775 |
| General | 128 | 853, 854 | 3,580 | 286,566 | 48,010,829 | .356336 | .833434 |

Here \(\nu\) bounds the negative log of the conditional
clean mass. At retained degree \(d_0\), truncation \(j\)
and \(l=\log_2 z\), the order is \(a=2d_0+m+j\).
The arithmetic margin
\[
  166096762-\lceil\log_2 L\rceil-2l-\log_2 Q_a
\]
is at least 100,000 bits, where \(Q_a\) bounds the
product of up to \(a\) residual moduli. Use \(64a\)
bits in the original and general cases, and
\(a(66-\log_2 a)\) in the explicit one. The initial
prices are respectively 8,388,634, 33,000,000 and
22,889,252 bits. The replay imports the earlier exact
census and interval checks for these budgets, the
factorial tail, the phase saving and the unit prices.

Let \(\mathcal A=I+bq_R+2\tau+2^{-60}\). The two
values are below .118330 and .115245. A surviving
group of size \(s\) costs \(s\mathcal A+V_-\).
The [tilted-count identities](prime_norm_half_lottery_eligibility.md)
cancel the unit density costs on the linear term.
With \(D_*=2.138976,1.664295,2.3\) in original,
explicit, general order, the mean and final bound are
\[
 u=\frac3{l\log2}\left[
     N\mathcal A+D_* V_-(N/1024+1/.11)\right],\qquad
     \Pr(\text{prime winner})\le1-(1-u)^2+2^{-100}.
\]
Use the local event on each packet, conditioning on
the joint initial leaf before combining. The cell upper
bounds are below one even at the original caps. The
product identity for the tilted initial counts then
permits the displayed expression. No independence of
candidate labels within a packet is required.

### Necessary information for a remaining general strategy

Keep \(D_*\le2.3\), the general block limit and its
\((\mu_0,\nu,j)\). Increasing the sieve level while
keeping the same phase calculation gives the following
sufficient conditions for success below .50. Each
condition must hold uniformly on the initial leaves.

| \(R\) | Order \(a\) | Sufficient \(l\) | Maximum \(\lceil\log_2 L\rceil+\log_2 Q_a\) |
|---:|---:|---:|---:|
| 120 | 516,102 | 59,939,966 | 46,116,830 |
| 128 | 577,736 | 58,410,197 | 49,176,368 |

The thresholds use the full unrounded mean and include
the finite-word error in the strict test. Thus a strategy
attaining .50 must violate both uniform conditions, possibly
on different leaves. Even granting 64 bits per block,
the first condition excludes every strategy with initial
lcm at most \(2^{13086302}\). At the full 33-million-bit
initial allowance the second still excludes a product
price averaging at most 27.9995 bits over 577,736 places.
These are information conditions for this particular
class, without a claim of attainable enrichment.

## Replay, resource use and implications

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_maxima.py
~~~

* The [replay](prime_norm_half_lottery_maxima.py) checks
  the rounded polynomial directly. The exploratory fit used
  SciPy 1.18.1 and NumPy 2.5.1 on Python 3.14. The first
  price divided by \(2^j\) instead of multiplying and the
  first larger grid retained three arrays of the old size.
  Both were corrected before choosing coefficients. The
  independently replayable certificate uses only rational
  and interval inequalities for the physical bound.
* All 1,098 binary tournaments passed, including 738 without
  an unbeaten vertex. All 1,080 additive panels passed the
  majorization, row and missing-loss bounds. The uncorrected
  polynomial missed 720 winner inequalities and all shifted
  losses were small in 392 panels. The 70 rotating clusters
  retained the identical ambiguous pairs on refinement.
  Checks included exact priorities, repeated gaps, disjoint
  neighboring pairs, a strict chain and 1,008 signed phase
  vectors with coincident and disjoint large jumps.
* Numerical integration through absolute margin 32 reduced
  the average correction area at each integer multiplier
  one through six. At two it went from .297182 to .276547,
  at three from .245974 to .236803. Eighteen large-binomial
  lattice checks at scale 120, including returns through
  \(9\pi\), gave maximum .005152 rounded up. The infinite
  distributions use (4) and the angular estimate, independent
  of the finite checks. Two prime-researchers developed or
  checked the false-side inequality, Fourier positivity,
  wrapped sums, joint cap and physical accounting. An
  independent Bernstein subdivision recovered the same
  repairs, area and line gaps. A separate bin convolution
  agreed to the displayed precision.
* Ten low-priority M4 runs, including the exploratory fits,
  one failed grid setup and the component checks, used
  **4.79 CPU seconds**, 5.66 summed wall seconds and
  108,511,232 bytes peak RSS. The final replay alone used
  .64 CPU seconds and .78 wall seconds. Other tiny checks
  were untimed. No GPU or cloud use and no prime labels
  used for fitting.

Retain the [GRH supply calculation](prime_norm_half_lottery_runs.md).
At each slot and slope before the caps, the number of
proof-eligible starts exceeds \(2^{166096735}\) at the
deeper depth and \(2^{221461753}\) at the shallower depth.
The success upper bounds above are independent of that
supply assumption. The [pilot prices](prime_norm_half_lottery_strands.md)
for the deeper path charge 83,048,388 input bytes at
16–80 seconds per started 41,524,201 bytes, 10,800 seconds
setup, four .001-second actions per slot, selection and
output, 75 reserve days, one deterministic proof and an
independent replay. Each proof path costs 498,289,591
squares at .0066899224 seconds and 830,483,167 linear
steps at 0–.001 seconds. The remaining
16,448,608–18,109,703 seconds must buy the screen, all
residues, scoring, data movement, retries and handoff.
The shallower allowance is 15,375,589–17,368,916 seconds.

No measured enrichment or qualifying discovery.
The [direct search model](prime_near_precision.md)
projects 139,017–159,354 years for 50% on one M4 thread
and one T4 at pilot prices with independent final survivors,
proof and replay. The December 20
[EFF listing](https://www.eff.org/awards/coop) and
[rules](https://www.eff.org/awards/coop/rules) checks apply.
The $150,000 tier requires a distinct prime of at least
100 million digits, earliest verifiable UTC deterministic
proof, public reproducible methods and code, hardware and
timing records, unrestricted redistribution, independent
checking and an EFF-approved refereed publication and
citation.

## Next experiment

The explicit-table first-pass and maximum rules now both
fail on each proof path. Test a nonlinear alternative that
uses the parity of many folded answers, or several such
parities, to identify a marked position. Each folded
answer is itself the parity of the desired coefficient
and its aliases. An odd number of answers preserves the
target bit, while known alias cancellations might remove
noise. Start with the [signed product](prime_norm_half_lottery_tails.md)
and optimize actual turn multiplicities, including repeated
and nested periods. Compare with the ordinary additive
count on the same periods. Charge the full joint phase
variance of each parity, including any simultaneous tests
needed at other positions. Test whether cancellations can
occur on the entire physical alias interval with compact
input, and how much target information they necessarily
erase. Use complete small signed supports, exact primes,
screened composites, periods with common factors and a
deliberate test in which even multiplicity removes the
target. A positive pilot requires an independent check
before any resource increase.
