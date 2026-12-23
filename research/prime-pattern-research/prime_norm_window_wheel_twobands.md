# A short two-band mask on an ordinary progression

## Protocol · 2026-12-20

Try the 8+8 [panel decoder](prime_norm_window_wheel_panels.md)
on **unwrapped integer** labels. Use \(P\) through \(2^{25}\),
\(r=166096404,\ D=2^{110730965},\ A=D/4,\ H=AP\)
and \(B=(2^{2r}+1+3D-17)/72+Ac\) with a fixed passing
lower residue \(c\). Set \(R=2^{r+128}, V=2^{r+240}\).
Use one uniform \(v<V\), offsets \(a_j<R\) and odd
slope \(w=1+2d,\ d<R\). The signed levels are
\[
       B+H(v+a_j+iw),\quad 0\le i<2^{19}
\]
in each of 16 panels. Ask the parity of the first eight,
then a 22-bit XOR of the ordinary addresses in the first
eight if odd or last eight if even. Retain address zero.
Charge a primary and independent replay even on a false
proposal. No upper strikes or prior exclusions.

Use six independent uniform primes in \([2^{60},2^{61})\).
Each of \(a_j,d\) is a sum modulo \(R\) of independent
residues \(b/q\) with those same six denominators and
fresh uniform numerators \(0\le b<q\). Include repeated
primes. First bound the mean squared nonconstant Fourier
coefficient by counting possible large prime divisors
of \(k+hR\). Interpolate to arbitrary real frequencies,
so the same distribution may replace a **noncyclic**
interval average at any spacing. Check the pair bound by
translating the uniform \(v\) interval and enlarging it
before averaging the slope. Condition correctly on the
denominators. Require a net floor above .51 using the
fixed-class GRH endpoint bounds, the actual draw, seed
rejection, guards, false marks, digits and execution.
Recheck the supply, input, primary and independent replay
prices and compare matched charged costs.

Test two representations after all signed cancellations.

* Use an odd dilation so each dyadic panel and each address
  bit requires just a centered coefficient or its neighbor.
  Include the weighted panel selection, zero address, equal
  sites, both signs and the last rank.
* Multiply levels by the six-prime product and remove the
  odd wheel by an invertible cyclic substitution. Require
  every mask exponent to use just two bands of at most
  390 bits, independently of the common long intercept.
  Price the exact two-coordinate lookup including low
  carries. Try a reduction to one ordinary truncated
  binary sum with at most two free digit ranges. Reject
  any simplification changing even one miniature scalar.

Check the character interpolation at all padded frequencies
on a small dyadic period, independent numerator expansions
including repeats, integer streams versus modular-wrap
mistakes, full signed angular counts versus both dilations,
centered coefficients, address XORs and deliberately
omitted carries or high digits. Challenge the probability
bounds on complete small examples. Use only tiny one-thread
M4 experiments without GPU, cloud, production inputs,
predictive labels or holdouts.

### Test details before the first replay

Use 2,048 odd draws per prime with the first twelve
prime bases for 61-bit primality. Give each of the
102 numerators a 147-bit rejection word. Bound every
nonzero grid Fourier coefficient in RMS by \(2^{-90}\),
then allow a factor \(2^{30}\) for interpolation.
Compare both an elementary Lipschitz loss and moving
excess nonempty probability to zero. Use the fixed
digit windows with excess 178,000. For portability
measure mask arithmetic by counts, separately from
the cost of the unavailable signed coefficients.

After splitting off the dyadic residue, write the
two remaining differences modulo \(R\) and the top
modulus. Test a determinant against the common two
short slope components, one congruence, and one
interval of length \(2^{19}\) in rank units. Require
both branches of the middle borrow and both branches
of the final wrap. Extract bit weights via prefixes
or a binary address tree. Check a toy group using
repeated denominators and the actual integer norm
at distinct offsets and slopes. Independently compare
a small polynomial expansion of all monomial shifts.
Bound the cost of evaluating the selector on supplied
coordinates, including the number of remaining bits
on which candidate pairs must agree.

### A tapered offset before measurements

Try shrinking all six primes to **one shared prime**
in \([2^{80},2^{81})\). Instead of a uniform numerator
take \(h=1+x+y\) from uniforms of lengths \((q-1)/2\)
and \((q+1)/2\). Use \(a=\lceil hR/q\rceil\) and
the same law independently for \(d\). Compare to the
sum of two independent half-length uniform intervals
plus one. The triangular weights vanish at the endpoints.
Predict that the exact sum of absolute interpolation
weights is two at **every** real frequency, by Parseval
on one half interval. Bound RMS bias for panel means
but use first absolute bias for pairs. Include the small
error from rounding the triangular profile and the prime
count, prove .51 after debits and require both bands
to fit 103 bits. Use 4,096 odd draws and the first
thirteen prime bases, and 34 independent 166-bit words.
Retain the original six-prime case as an analytic control.
Test both interpolation identities, including the
uniform alternative, at off-grid points and both endpoints
of the tent. Compare a wrong uniform interpolation
constant and the effect of dropping the middle borrow.

### Shorter denominator after the first replay

The 80-bit lower endpoint gives .51529495093
but pays a first-order panel-mean deviation. Use
the prime-researcher's tangent quadratic at the mean
with a separate linear debit on the second factorial
moment. Test a direct interval argument on the second
derivative and maximize the required coefficient by a
one-variable discriminant. Allow \(\alpha=176,\ldots,1024\)
in unit steps. Use the integer bound \(1+\pi^2/4<3.468\)
on the squared Fourier weights, and allow a tighter
Parseval loss by cutting the support at \(V+2^{20}R\).
Test exponents 54 through 80 for the .50 and .51
crossings. Check the tangent polynomial directly on all
small panel laws, including very high means and a
deliberate removal of the quadratic loss. Validate
the small-prime test and the independent triangular
sampler, and compare explicit indexed range sums with
the original per-rank check on the signed miniatures.

### A squared multiplier after the tangent comparison

The ceiling sampler crossed .50 at exponent 61 and .51
at 63. The prime-researcher suggested randomized rounding.
For each offset draw an additional independent uniform
\(b<q\), set \(t=\lfloor(hR+b)/q\rfloor\), and use
\(a=1+t\) or \(w=3+2t\). These translations keep both
low slopes and offsets positive. For uniform \(h,b\)
require the squared modulus of the original Fourier
multiplier. Replace 3.468 by 1.00001 by summing the
near squared sinc weights and bounding both tails.
Check all pairs on small dyadic periods and the actual
rounding directions against the two-band reader.
Price 51 numerator draws. Compare the two crossings
and choose a single machine-word denominator with
at least .51 and room for a rounding margin.

## Result

A single random prime between \(2^{61}\) and \(2^{62}\)
suffices for all the offsets and the common odd slope.
At every rank the panel is an ordinary integer progression.
After one substitution the rank shifts use just **84 and
82 bits** in two separated ranges. The other representation
uses one common polynomial in a binary ring and the
same centered coefficient for every panel.

The net floor is **.51069252** conditional on Dirichlet
GRH, timely correct answers and the stated execution and
verification assumptions. The seed cap is 20,793,859
bytes. Charging a shorter proof exponent saves a projected
17,265.725 seconds over the [wrapped panel proof](prime_norm_window_wheel_panels.md).
The exact reader below still walks both coordinate lists.

### Fixed-class progression

Set \(X=2^{2r},\ L=2^{19},\ n=16L\), with \(P,D,A,H,B,R,V\)
as in the protocol. Fix the passing class by solving
\(X+D(3+18c)=0\bmod P\) for \(0\le c<P\). Any other
passing class works. Use no additional strikes.
Define the ordinary lift
\[
 N(y)=72(B+Hy)+17=X+1+D(3+18(c+Py)).
\]
The entire range \(0\le y<V+2^{21}R\) lies between \(X\)
and \(1.57X\) in label value, since \(P<2^{48402918}\)
by the [wheel measurement](quadratic_heath.md).
As before, each label is 17 modulo 72, both signed
energies fit the \([0,X/32)\) clips, a prime has
one site and a composite odd parity requires a prime
times a nontrivial square with root above \(2^{25}\).

Write
\[
 p_-=(1-10^{-6})13404079617/10^{17},\qquad
 p_+=(1+10^{-6})13404080092/10^{17}.
\]
For any interval of at least \(R/2\) consecutive lifts
in the stated range, the [GRH endpoint estimate](quadratic_line_radius_strip_grh.md)
puts the prime fraction in this interval of rates.
It also works at step \(2g\) for \(1\le g<L\), if
the sampled lifts stay in range and their count reaches
\(R/2\). Indeed all prime factors of \(2g\) already
divide the modulus \(18DP\), so its totient ratio and
the reduced-class condition persist. Even the larger
modulus has fewer than 160 million bits. The two endpoint
errors divided by the sample length total at most
\(2^{r+32}/(R/2)=2^{-95}\), and the log denominators
lie between \(2r\log2\) and \((2r+1)\log2\).
For each slot at fixed offsets and slope, the uniform
\(v\) gives more than \(2^{166096620}\) distinct prime
lifts. These are supplies under GRH, without an
independent-prime assumption.

### From one random denominator to ordinary shifts

Draw \(v\) uniformly in \([0,V)\). Independently draw
one prime \(q\) uniformly in \([2^b,2^{b+1})\), taking
\(b=61\) in the final design. For each of the 17
parameters use fresh independent uniforms
\[
 x<(q-1)/2,\quad y<(q+1)/2,\quad b'<q,\quad
 h=1+x+y,\quad t=\lfloor(hR+b')/q\rfloor.
\]
All uniforms start at zero. Use \(a_j=1+t_j\) and
\(w=3+2t_*\). The gap \(R/q\) ensures \(0<a_j<R\)
and \(0<w<2R\). The raw lifts are \(v+a_j+iw\),
\(0\le i<L\). Only the offset generation uses rounding.

For the proof first let \(h\) be uniform modulo \(q\).
The map from \((h,b')\) to \((b',(hR+b')\bmod q)\)
is bijective. Thus \(t\bmod R\) is the difference of
two independent uniform residues divided by \(q\)
in the cyclic group of size \(R\). Its frequency
multiplier is \(|\phi_q(k)|^2\), where
\[
 \phi_q(k)=q^{-1}\sum_{j<q}e(j z/R),\quad
 qz=k+lR,\qquad e(u)=\exp(2\pi\mathrm i u)
\]
and \(k,z\) are centered representatives modulo \(R\).
The simpler ceiling rule \(t=\lceil hR/q\rceil\)
instead has multiplier \(\phi_q(k)\), by the bijection
\(h\mapsto qt-hR\).

For \(k\ne0\), a fixed \(l\) permits at most
\(d_b=\lfloor(\log_2 R+b+1)/b\rfloor\) choices
of prime, by the size of the nonzero integer \(k+lR\).
The number of available primes exceeds
\[
 C_b=2^{b+1}/\log(2^{b+1})-1.25506\cdot2^b/\log(2^b)
\]
by [Rosser and Schoenfeld](https://doi.org/10.1215/ijm/1255631807).
The bound \(|\phi_q(k)|\le(2|l|-1)^{-1}\) for \(l\ne0\)
follows from the geometric sum. One at zero and these
weights sum to at most \(3+\log(2^{b+1})\) on the
possible range, with sum of squares below 3.468.

A sharper squared sum uses \(u=k/R\). For \(|l|\le2^{20}\),
\[
 |\phi_q(k)|^2=
 \left(\frac{\sin(\pi u)}{\pi(u+l)}\right)^2
 \left(\frac{\pi(u+l)/q}{\sin(\pi(u+l)/q)}\right)^2 .
\]
The first factors sum to one over all integers by
Parseval applied to \(e(ux)\) on the unit interval.
For \(b\ge54\) the second factors are bounded by
\((1-(4(2^{20}+1)2^{-54})^2/6)^{-2}\).
The far tails contribute less than \(2/2^{20}\).
Thus \(E_q|\phi_q(k)|^2\le W=1.00001d_b/C_b\).
This also bounds the fourth moment since the magnitude
is at most one.

### Removing the cost of a sharp endpoint

The actual mass of \(h\) is \(4\min(h,q-h)/(q^2-1)\).
Write \(\tau(s)=4\min(s,1-s)\) for \(0\le s\le1\).
Weighting the uniform-\(h\) distribution by \(\tau(t/R)\)
instead changes its total absolute mass by at most
\(q^{-2}+4/R<5/2^b\), including normalization, since
\(|t-hR/q|<1\). Use as reference the integer variable
\(t_0=1+U_1+U_2\) for two independent uniforms below
\(R/2\). It has mass \(\tau(j/R)/R\) at \(j\).

At every real frequency \(\theta\), expand
\(\tau(j/R)e(\theta j)\) on the \(R\)-point grid.
The coefficient at \(k\) has modulus
\[
 \left|\frac{2}{R}\sum_{i<R/2}e((\theta-k/R)i)\right|^2 .
\]
Their absolute sum is **exactly two** by orthogonality.
The constant coefficient equals the reference transform.
The triangle inequality in mean and RMS therefore bounds
the transform difference between the actual and reference
laws of \(t\), at any real frequency, by
\[
       \delta_1=2W+5/2^b,\qquad \delta_2=2\sqrt W+5/2^b
\]
respectively. At \(b=61\) these are below
\(1.402\cdot10^{-10}\) and .000016741. Either affine
translation of the law keeps the same bounds. These
are estimates over the common random denominator.
There is no Fourier preprocessing in generating the draw.

For the ceiling control use \(3.468d_b/C_b\) under
the square root and \((3+\log(2^{b+1}))d_b/C_b\)
for the first absolute moment. Its original direction
uses \(a=t,\ w=1+2t\). In the six-prime control use
the product of the six multipliers from independent
uniform numerators. Since \(C_{60}>2^{54}\) and the
divisor count is below \(2^{22}\), the RMS on every
nonconstant grid mode is below \(2^{-90}\), including
possible repeated denominators. Interpolation of a
plain length-\(R\) interval costs at most
\(3+2\log R<2^{30}\) by summing inverse distances from
the nearest grid point. Thus \(2^{-60}\) works for
both errors there, with a uniform interval as reference.

### Conditional means and within-panel pairs

Let \(f\) be the prime indicator on \([0,V+2^{21}R)\),
extended by zero on the integers. Write \(p^*=p_+(1+2^{-91})\),
so \(\|f\|_2^2\le Vp^*\). Condition on \(q,v,w\).
The 16 panel counts are independent with the same
conditional mean \(M\) and second factorial moment \(U\).
Set \(x_0=Lp_-\).

Replace the offset law by its reference for each
conditional slot. This gives a prime mean in
\([p_-,p_+]\) by fixing one half-interval summand
and using the other. On the entire integer line the
squared norm of the error is the integral of
\(|\widehat f|^2\) times the squared multiplier error.
Translations by \(iw\) preserve the norm even when \(w\)
depends on \(q\). Restrict to the actual \(v\)'s and
average over \(q,w\). By the triangle inequality,
\[
 E M\ge x_0,\qquad
 \|M-x_0\|_2\le L(p_+-p_-+\delta_2\sqrt{p^*})=:s_0 .
\]
The first inequality uses the uniform \(v\) directly.

For a pair with gap \(g\), translate the first lift
to \(y=v+a+iw\). Before averaging over the slope,
enlarge its range to \([0,V+2^{20}R)\) by positivity.
This removes the dependence of the endpoints on the
offset and slope. The second flag is \(f(y+gw)\).
The reference slope average costs at most \(p_+\)
using step \(2g\). The error against the first flag
is at most \(Vp^*\delta_1\) by Fourier inversion
and Cauchy on the two indicator transforms. All
translations stay inside the padded interval. Hence
\[
                   E U\le L(L-1)p^*(p_++\delta_1)=:u_0 .
\]
This controls only the required moments, allowing
duplicates and dependence among slots in a panel.

### One parity and a 22-bit address

Take the parity of the first eight panels. If odd,
read the XOR of all marked addresses in these panels.
Otherwise read the XOR in the other eight. Addresses
are \(i+Lj\) with local panel index \(j=0,\ldots,7\).
A single prime in the chosen arm is recovered under
prime-only marks. Charge every false mark separately.
The address zero is valid even if the chosen parity
is unknown. Try the guarded proof on one nomination.

At \(M\le1/2\) an individual panel has probability
at least \(1-M\) of being empty, at most \(M\) of
being odd and at least \((M-U)_+\) of a singleton.
Multiplying conditional probabilities gives gross
success at least \(H(M)(M-U)_+\), with
\[
 H(t)=4(1-t)^7(3+(1-2t)^8),\qquad F(t)=t H(t).
\]
This section uses \(H(t)\) as a function, separate
from the integer step \(H=AP\). The two disjoint events
are a singleton on A and a singleton on B with A even.

Use \(z=M-x_0\), \(y_0=F(x_0)\) and \(l=F'(x_0)>0\).
For \(\alpha=250,\ \beta=8.361452\) the global lower is
\[
              y_0+l z-\alpha z^2-\beta U .
\]
Indeed \(H'\ge-176,\ H''\ge0\) on \([0,.5]\), so
\(F''/2\ge-176\). Taylor's bound works at \(U=0\).
At \(U=M\) the quadratic is everywhere negative since
\[
 (l+2\alpha x_0-\beta)^2<
       4\alpha(\alpha x_0^2-y_0+l x_0).
\]
Interpolate for intermediate \(U\) and use monotonicity
beyond \(M\). At \(M>.5\) even the \(U=0\) polynomial
is negative and decreasing. With \(s_0<.003213442\)
and \(u_0<.004943877\), the unrounded inputs give
\[
 y_0-\alpha s_0^2-\beta u_0-.002002
 - n(13404080092/10^{17})2^{-23}-2^{-59}-2^{-259}
 >\mathbf{.51069252}.
\]
This uses the derivative term only through its mean sign.

For comparison, the [panel mass transfer](prime_norm_window_wheel_panels.md)
also works with each reference conditional mean in
\([Lp_-,Lp_+]\). Cap nonempty mass at the reference
mean by moving excess mass to zero. The combined
singleton and transfer loss costs at most the sum
of absolute mean errors. A direct product estimate
with no transfer charges at most nine times this,
using one singleton term and up to seven other
empty-panel terms plus one parity change. The
replay uses \(n\delta_2\sqrt{2p_+}\) for the former
and a looser pair bound \(p_+^2(1+2^{-92})+2p_+\delta_1\).
At exponent 80 the two net bounds are .51529495 and
.51369677. The six-prime control gives .51549473.

For each exponent the quadratic comparison used
integer \(\alpha\) from 176 to 1,024, taking the lower
discriminant root for \(\beta\) plus \(10^{-40}\).
The final chosen coefficient above is rounded up
again. These comparisons optimize a proved bound
with no fitted labels.

| Lower exponent of \(q\) | Ceiling | Random rounding |
|---:|---:|---:|
| 58 | .44596233 | .49719988 |
| 59 | .47894793 | .50466976 |
| 60 | .49548895 | .50842962 |
| 61 | .50378377 | .51069252 |
| 62 | .50803506 | .51219346 |
| 63 | .51058461 | .51320686 |

### One centered order shared by all panels

Let \(T=X/16,\ F_1=2x^2+x,\ F_2=9z^2-2z\), keeping
each energy in \([0,T/2)\) and both signs. Put
\(t_j=B+H(v+a_j)\) and \(W=(Pw)^{-1}\bmod T\).
In the binary ring \(Z^T=1\), set \(Z=1+u\).
Form the common product
\[
 Y=Z^{-1}\left(\sum_x Z^{-W F_1}\right)
           \left(\sum_z Z^{-W F_2}\right),\quad
 Y_j=Z^{W t_j}Y,\qquad m=T-1-A(L-1).
\]
At a site set \(d=W(F_1+F_2-t_j)\bmod T\).
Its monomial has exponent \(T-1-d\). By Lucas,
\([u^m]\) selects exactly \(d=Ai,\ 0\le i<L\).
Both the true sum and every panel level are in
\([0,T)\), so this selects ordinary equalities.
For bit \(k<19\), adding \([u^{m+A2^k}]\) to that
coefficient selects the ones of bit \(k\).
Use \(\sum_j Y_j\) on a chosen arm for these 19
bits, and \([u^m]\sum_{j:\,j_k=1}Y_j\) for each of
the three panel bits. All terms of equal level cancel
with their full multiplicity. The first reply on A
can be reused when A is chosen. Constructing this
product explicitly takes a prohibitive number of bits.

### An alternative using only two short ranges of bits

Instead use the odd multiplier \(C=qP^{-1}\bmod T\).
Write \(t=\lfloor(hR+b')/q\rfloor\), \(e=qt-hR\)
for each draw, so \(-q<e<q\). Then
\[
 qa_j=c_j+Rd_j,\quad qw=g+Rh_*,
 \qquad(c_j,d_j)=(q+e_j,h_j),\quad
 (g,h_*)=(3q+2e_*,2h_{\rm slope}).
\]
Here \(h_j,h_{\rm slope}\) are the triangular integers.
For every rank,
\(0<c_j+ig<2^{84}\) and \(0<d_j+ih_*<2^{82}\).
Thus after subtracting the common base, the whole
mask in this dilation uses just the bits of
\[
            A[(c_j+ig)+R(d_j+ih_*)].
\]
There are 110,730,963 zero bits below, 166,096,448
between the bands, and 55,365,227 above. No rank
wrap or middle carry occurs in forming the target.

For each supplied horizontal and vertical coordinate
split \(C(F_1-B-Hv)\bmod T\) and \(-CF_2\bmod T\)
as \(x_0+A(x_1+Rx_2)\) and \(y_0+A(y_1+Ry_2)\)
with standard remainders and \(U_*=T/(AR)\).
For each middle borrow \(\lambda\) and top wrap
\(\mu\) in \(\{0,1\}\), put
\[
 u=x_1+\lambda R-c_j,\qquad
 v'=x_2-\lambda+\mu U_*-d_j .
\]
An exact index requires the vertical key
\[
 (y_0,y_1\bmod g,h_*y_1-gy_2)=
 (x_0,u\bmod g,h_*u-gv')
\]
and \(u-(L-1)g\le y_1\le u\). These conditions give
\(i=(u-y_1)/g\) and \(v'-y_2=ih_*\).
Conversely the target fixes both borrow and wrap
uniquely, so these filters neither miss nor duplicate
a pair. The miniature checks include the top wrap
even when the middle borrow is zero.

A sorted vertical index yields at most four ordinary
range queries per panel and horizontal visit. Both
arms together cost at most 64 such queries per visit
plus the returned sites, before address decoding.
It charges every vertical key, every horizontal
coordinate and the rotations and sorting. Even
\(0\le x<2^{166096400}\) already gives that many
horizontal visits. The gap of zeros in the target
gives no credit for generating the matching entries.

### Proof, input and price

For \(q\), use at most 4,096 independent odd draws
in the interval and the [deterministic 13-base test](prime_norm_window_guarded_rows.py).
The [Sorenson–Webster cutoff](https://arxiv.org/abs/1509.00864)
exceeds \(2^{81}\). Use 166 bits for each of the
51 smaller uniforms, aborting on an incomplete multiple.
The prime and numerator failures together cost below
\(2^{-78}\) from \((1-2C_b/2^b)^{4096}+51\cdot2^{-85}\).
For the six-prime comparison the corresponding bound
uses \(6(1-1/32)^{2048}+102\cdot2^{-86}\).
The fixed \(c\) and powers of two require no rejection.
The main tape needs
\(\lceil(166096644+4096\cdot60+51\cdot166)/8\rceil\)
bytes, down **26.27%** from 28,202,904 on the wrapped
16-panel law. Each rounded short quotient needs a
long shift and a division by one machine word. The
wheel construction and all such divisions must be paid.

Over \(v\) the [fixed-residue false-mark estimate](prime_norm_window_wheel_conditional.md)
applies with denominator \(V\) and no upper screen.
The short-square endpoint loss is at most
\(43\cdot2^{r+32}/V\), and the long-square estimate
adds at most \(2^{-60}+2^{r+1}/V\). The total fits
\(2^{-23}(13404080092/10^{17})\) per slot.
The proof guard sees complete periods of the odd
residues, costing \(2^{-86}\) per slot. Guard and
sampler rejection together fit the \(2^{-59}\) debit.
No occupancy contour is required here.

For proof digits use \(s=\log_2 V\), \(d=\operatorname{bits}P\).
At fixed offsets the low \(s\) bits of
\(1+9(c+P(v+a_j+iw))\) are uniform. The next window
of \(s\) bits beginning at bit \(d\) has mass per word
at most \(24/2^s\). Indeed the entire word is below
\(18\cdot2^{s+d}\), and at most 19 intervals contribute,
each with at most \(2^d/(9P)+1\) preimages.
The [overlap bound](prime_norm_window_wheel_conditional.md)
then gives a union cost below \(2^{-259}\) at excess
178,000. Allow five more high bits and the isolated
bit. Charge 107,427,787 small products and 332,192,807
squares per power. The [base-3 primary and independent
base-6 verification](prime_norm_window_translates.md)
cost a projected 4,981,829.14 T4 seconds plus one CPU
second, **.3454% saved or 1.00347×** on the two powers.
Both schedules clear .50 conditional odds.

With 75 reserve days, .0010003 seconds per position
and an assumed 9,400-second setup, **20,077,978.73
seconds** remain for all acquisition, input, overhead,
records and decoding. Pricing setup per panel instead
leaves 19,936,978.73 seconds. These allowances do not
establish the missing fast evaluator. The
[direct .50 estimate](prime_norm_window_reciprocal.md)
remains about 138,222 years for a T4 and concurrent
M4 thread.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_twobands.py
~~~

The [checks](prime_norm_window_wheel_twobands.py) covered
224 interpolations, 672 rounded distributions, 504
product frequencies, 360 squared frequencies, 272
rounding endpoints, 4,096 panel laws and 12,340
tangent laws. Removing the quadratic loss failed
3,128 times. The flat kernel norm exceeded two
152 times. The tests also checked 149 small prime
classifications, 320 tent draws and 12 residues on
short physical denominators. The 16,128 expanded
coefficients and 324,352 indexed ranges agreed with
direct selection. On 224 signed panels and 96 arm
words there were 788 sites, 249 pair cancellations,
77 middle borrows, 213 final wraps and three zero
singleton addresses. Wrapping the ordinary labels
changed 301 slot parities. Ignoring the middle
borrow admitted 84 erroneous matches, and dropping
the high comparison admitted 216,404.

A first import brought in an unavailable optional
FLINT dependency. The coefficient controls use
direct integer binomials instead. Five low-priority
M4 runs including this attempt used 4.40 CPU and
4.79 summed wall seconds, peak RSS 33,341,440 bytes.
The prime-researcher independently checked the
progression and proposed the tangent, squared
multiplier and sinc refinements. No target draws,
training, predictive holdouts, GPU or cloud.
The next test is to eliminate the horizontal traversal
using the two simultaneous short differences, while
retaining both borrows and the integer rank interval.
