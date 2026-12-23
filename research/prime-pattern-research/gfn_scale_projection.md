# One projection for the lift and predecessor

## Protocol before the denominator search · December 21, 2026

The [Gaussian carry](gfn_gaussian_scale_radix.md#checks-and-carry-costs)
would benefit from a third word in the fractional
sum. Try paying for it by deleting the low slope
row. A prime-researcher proposed relaxing the
ambiguity analysis to count one-sided changes.
Their two independently chosen denominators in
the Gaussian pilot had weighted coefficient errors
of 1.90 billion and .79 billion. A one-word slope
could apply directly to the earlier
[scalar carry](gfn_pair_envelope.md#signed-implementation)
without the Gaussian rotation. Test that route first.

* For the eleven signed primes choose
  \(B=2^{60}+u2^{32},\ |u|\le4096\). Minimize
  \(\sum T_j|\operatorname{round}(B/q_j)-B/q_j|/B\)
  by exhaustive integer comparison, break ties by
  smaller u. Use \(h=\lfloor(T+2^{59})/2^{60}\rfloor\)
  with \(T=\sum t_j\operatorname{round}(B/q_j)\).
  Transfer \(V=T-hB\) in one signed 64-bit word.
  Recover the slope in units of \(2^{-30}\) with
  \(\lfloor V\operatorname{round}(2^{76}aQ/(BC^2))/2^{46}\rfloor\).
  Compare with u=0. Use exact bounds for the entire
  old scalar strip, both multipliers, both wrap signs,
  signed paired operands, arbitrary lazy inputs and
  in-guard lifts. Reject any unsafe intermediate.
* Require the entire scalar projection error including
  fraction and geometric tail below \(2/65536\)
  at \(Q/C^2\le11200\) and below \(4/65536\)
  above it. Recompute the directional Bernstein
  estimate at each lower endpoint, require risk
  below \(2\cdot10^{-11}\) per attempt. Check finite
  draws on eighths with 8 and 16 points, both
  signs and all allowed changes for one and two
  ambiguous points per direction. Increasing error
  can change a floor. Require correct residues and
  the perturbed-floor bounds throughout.
* Exercise the two endpoints and two physical
  controls from the old scalar tests. Use the guard
  edges, zero, both signs and 128 seeded random
  lifts per multiplier and radix with three sign
  masks. Use Random(20261221634). Test rings of
  length 2, 4, 8, 16, negative unit, half digits
  and random starts, multipliers (1,3,3,1) twice.
  Require detection of sign, scale and lift damage.
  Price at the [paired convention](gfn_packing_floor.md#counting-the-fields-and-products)
  against the measured cooperative break-even
  threshold. Advance if the scalar operation proxy
  saves at least .85% and the arithmetic tests pass.
  Charge instructions and transfer separately before
  extrapolating a new device time.
* Also test a Gaussian fractional row rounded to
  96 bits. The independent pilot suggested choosing
  the better of the unshifted coefficients and a
  common shift \(2^{29}/q_j\) with the matching
  lift correction. Require total coordinate error
  below .0005, and a certified span bound at that
  error. Challenge tighter tolerances with balanced
  signs at the corners, then charge the rotations
  in addition to all scalar products.

## Choosing the common denominator

Use the [signed lift](gfn_pair_envelope.md#signed-implementation)
on an unmultiplied coefficient c, with
\(Q=\prod q_j,\ M_j=Q/q_j\) and
\(|t_j|\le T_j=\lfloor(q_j2^{32}+q_j^2)/2^{33}\rfloor\).
The radix is C and \(a\in\{1,3\}\). Write
\[
 s_j=\operatorname{round}(B/q_j),\quad T=\sum t_js_j,\qquad
 E(B)=\sum T_j|s_j-B/q_j|/B .
\]
The [exact search](gfn_scale_projection.py) gave
**u=−411**, \(B=1152919739375288320\), with
\(E=6.98068581944\cdot10^{-10}\). The agent's
independent integer search agreed on the winner and
found −2,202 second. The plain power of two has
\(E=1.64520279867\cdot10^{-9}\).

Set \(h=\lfloor(T+2^{59})/2^{60}\rfloor\).
Because \(|T|\le8051016424618241536\),
\[
 \left|T/2^{60}-\sum t_j/q_j\right|
 \le E+|T||B-2^{60}|/(B2^{60})<.000010693 .
\]
For \(|c|<.495Q\) this gives the unique lift
\(c=\sum t_jM_j-hQ\). Even off guard, \(|h|\le7\).
Write \(V=T-hB\). Then \(|V|\le2^{59}+7|B-2^{60}|
<.501 B\). Thus sending V to the next position
suffices for the predecessor projection. Apply the
negative wrap to V before the following multiply.

With \(K=\operatorname{round}(2^{76}aQ/(BC^2))\)
use \(\widehat s=2^{-30}\lfloor VK/2^{46}\rfloor\).
Its error relative to \(ac/C^2\) is at most
\[
 (aQ/C^2) E+.501 B/2^{77}+2^{-30}.
\]
The fractional row of the present coefficient retains
the old error at most \(8093105671/2^{55}\). For
the inverse carry \((CI-S)^{-1}x\), S the signed
shift and \(x=ac\) componentwise, the tail after
two terms is bounded by \(3Q/(C^2(C-1))<10^{-10}\).
Include that allowance inside the rounding width.

| Upper \(Q/C^2\) | Total bound, u=0 | Total bound, u=−411 | Allowed |
| ---: | ---: | ---: | ---: |
| 11,200 | .000059327 | .000027504 | .000030518 |
| 21,216 | .000108762 | .000048479 | .000061036 |

The unshifted denominator misses both sufficient
error gates. Its estimates alone cannot rule out
all other bounds or weight selections.

## A one-sided rounding bound

Condition on a frozen mathematical input and use
independent uniform draws at spacing \(1/L\),
\(L=65536\), reused within an attempt. For the exact
inverse coordinate y, the ideal residual is
\(Y=y-\lfloor y+U\rfloor\). As in the
[fixed-input argument](gfn_dither.md#correctness-under-a-fixed-incoming-state),
the fractional part is fixed by the residue. This
also follows by changing the integer vector x by
\((CI-S)z\). Each ideal residual has absolute mean
at most \(1/L\) and second moment at most
\(s=1/4+L^{-2}\). Set \(p=k/L\), \(b=1+p\).
An allowed error strictly below p can increase Y
by one only in the lower interval of length p at
a floor boundary, or decrease it by one only in
the corresponding upper interval. Each direction
has at most k possible draws. The union has at
most 2k. Every allowed residual has magnitude
at most b.

For each sign maximize the projected product over
all locally permitted residuals on an off-diagonal
pair. In the two linear change terms, holding the
other ideal coordinate fixed permits just **one**
favorable direction. Its expected positive part
is bounded by \(p\sqrt{s}\). A simultaneous change
has probability at most \(4p^2\). The maximum is at
least the ideal product, so both sides of the mean
are controlled. For the second moment use the
independent maxima of the absolute squares. Thus
\[
 \mu=L^{-2}+2p\sqrt{s}+4p^2,\qquad
 v=(s+2pb^2)^2
\]
bound absolute mean and second moment. The actual
errors can depend on every draw. Only the local
maxima on disjoint pairs require independence.

For \(n=2^{21}\) use the [earlier pair sum](gfn_pair_envelope.md#bound-each-pair-before-adding)
with \(V_*=2nv,\ A=2(b^2+\mu)\) and
\[
 T_*=.495Q/C^2-2b^2-n\mu-nb^2(2/C+1/C^2).
\]
The last terms allow both diagonal products and
the incoming component from writing the digit as
\((CI-S)(y-z)\). Union over both tails, n positions
and \(2^{20}+683\) states before a first clean
failure. Evaluate the exponential denominator by
a positive Taylor sum to degree 120 after rounding
the exponent down to four decimals. The rational
upper bound .500000001 replaces \(\sqrt{s}\).

| Lower \(Q/C^2\) | k | \(T_*\) | Bernstein exponent | Risk upper per attempt |
| ---: | ---: | ---: | ---: | ---: |
| 10,953 | 2 | 5,355.727 | 53.948806 | \(1.637\cdot10^{-11}\) |
| 11,200 | 4 | 5,413.968 | 55.093873 | \(5.208\cdot10^{-12}\) |

Both pass the existing \(2\cdot10^{-11}\) allocation.
The independent derivation gave \(1.623\cdot10^{-11}\)
at the tighter ratio 10,953.88844 for k=2. For k=4
at that ratio the basic bound exceeds the allocation,
so the split matters. Keep the [same recovery and
fault assumptions](gfn_pair_envelope.md#recovery-at-the-existing-quotas).
These bounds concern clean transitions and require
fresh independent tables at frozen boundaries.

## Integer safety and the real carry

The largest paired operand is at most 1,925,198,107.
The singleton coefficient 1,138,209,051 exceeds
the earlier generic row generator's limit. It has
no paired addition. The five precomputed products
and the analogous input sum fit signed 64 bits.
Continue accumulating paired differences modulo
\(2^{64}\), then interpret the final bounded sum
as signed. On the agent's 2,048 sign corners, 192
unadjusted pair sums exceeded signed range and 1,024
accumulations wrapped unsigned range. All final
answers matched dense integer arithmetic.

At multiplier three K spans 2,153,625,396 to
4,171,229,491. Use an **unsigned** low product for
the low word of V. For \(V=2^{32}v_h+v_l\) with
signed high word and unsigned low word, compute
\[
 \left\lfloor VK/2^{46}\right\rfloor
 =
 \left\lfloor\left(v_hK+
          \lfloor v_lK/2^{32}\rfloor\right)/2^{14}\right\rfloor .
\]
The inner sum has magnitude below \(5.6\cdot10^{17}\).
Reinterpreting K as signed corrupted 1,320 of 1,590
independent multiplication controls. The correction
bound 4,046,584,677 fits signed 64 bits. Substitution
in the signed Montgomery row bounds retains a maximum
raw quotient magnitude of 1,766,268,217 and strict
output magnitude below each q. The [generated
implementation](gfn_scale_projection_kernel.md)
checks these choices against GMP.

The replay passed 81,920 finite draw cases and
3,240 signed lifts. All 384 connected steps matched
the integer recurrence and the eleven signed output
residues. No floor differed on those trajectories.
As an additional boundary control use zero current
coefficient, zero draw and predecessor \(\pm C^2\).
Eight of sixteen floors then differ from exact
rounding, all within tolerance. There were 3,168
detected scale and 3,168 detected sign mutations,
plus 3,240 altered lift identities.

The [paired count](gfn_packing_floor.md#counting-the-fields-and-products)
drops a six-product row, the exceptional high slope
product and the high reciprocal, saving 16 halves.
Add one half for h times the high word of B and
three for the split multiply. Carry work goes from
317 to 305 halves, the complete arithmetic from
1,048.5 to 1,036.5 per scalar, a **1.144492%**
reduction (1.011577×). The [cooperative campaign](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
would need a .840478% uniform phase reduction at
both densities, about 73.44% of this count change.
The two-term count and the cooperative octet
implementation have different costs. No device
price credit follows from the count.

## A three-word fraction on the Gaussian grid

Use \(R_g=-2^{18}D^4\gamma^4,\ H=-\bar\gamma^4\),
\(P=R_g H=2^{18}D^4G^4,\ C=|R_g|\). The fraction
of \(ac/P\) is magnified by H. For each real
coordinate form integral coefficients
\[
 b_j=\operatorname{round}(2^{96}aM_j/P+\lambda/q_j),\quad
 b_*=\operatorname{round}(2^{96}aQ/P)+\lambda .
\]
Split each into an integral part in units \(2^{96}\)
and a centered 96-bit remainder. The corresponding
dots with \((t,-h)\) give \(u,f\), with f scaled
back by \(2^{-96}\). Choose the better certified
error at \(\lambda=0,2^{29}\). The offset contributes
only \(\lambda c/Q\) before rescaling. For any real
x and \(z=2^{29}/q_j\), the distances of x and x+z
to the nearest integers sum to at most
\(1/2+|z-1/2|\). Averaging the two error budgets
therefore bounds the smaller. Multiply by
\(\sqrt2 G_{\max}^2/2^{96}\) to cover the rotation
of both components. This gives .000325238.

Apply the one-word projection to each component of
the predecessor with \(C=|R_g|\). Rotate by
\(\bar R_g^2/C^2\) rounded to 40 fractional bits.
The scalar errors contribute at most .000068233
after rotation and the rotation itself at most
\(66000/2^{41}\). The combined error including the
tail is below .000393500. The quotient is
\(Hu+\lfloor Hf+Sx/R_g^2+U\rfloor\), with the
predecessor term implemented by the rounded rotation.
On 1,024 coordinates at the four corners and both
multipliers, all perturbed-floor checks passed. The
shifted choice won one of the eight panels, using
Random(20261221635) for the supplementary vectors.

The precision requirement is real. Let five weights
equal \(v=\min_j\lfloor q_j/2\rfloor\), five equal
−v and one vanish. Every such signed combination
has lift zero since the maximum sum of the five
largest ratios less the five smallest is below
.222. For any choice of integral dyadic coefficients,
the worst absolute projection error before scaling
by v is the sum of distances to the median of the
eleven errors. This is at least the minimum, over
those eleven centers, of the sum of circular distances
modulo one. Use independent signs on the two input
coordinates so their errors add after projection by
H, with multiplier at least \(|H|=G^2\). At all
eight corner panels the resulting 96-bit error
floors lie between .0000783678 and .000126266,
beyond \(4/(2L)\). This challenges a uniform
projection obligation on guarded integer vectors.
It does not show these vectors occur in a search.

### Directional bound for a rotated pair

For \(e=.0005,\ b=1+e,\ s=1/4+2/L^2\), write
\(\delta=e+1/L,\ \rho=2e+1/L\). These bound one
direction and either direction of a coordinate
change on a translated draw grid. In the [rotated
pair](gfn_gaussian_scale_radix.md#a-dither-bound-for-both-rotated-coordinates)
write the ideal projection as \(Y^T OY'\) with O
orthogonal. Each of four linear changes contributes
at most \(\delta\sqrt s\) in expectation and the
cross terms at most \(3\rho^2\) since the sum of
absolute entries of O is below three.

For a single changed coordinate write the ideal
projection as \(yp+wq\), where p and q are the
components of \(OY'\). If y changes by \(u=\pm1\),
the increase of the square is at most
\((1+2e)p^2+2|wpq|\). Indeed the old and new y
have magnitude at most b. Bound the expectation by
dropping every restriction except ambiguity of y,
independent of the other three coordinates. Then
\(E p^2,E q^2\le s\) and \(E|w|\le\sqrt s\).
At least two ambiguous coordinates cost at most
\(6\rho^2\) times \(4b^4\). Thus take
\[
 \mu=2/L^2+4\delta\sqrt s+3\rho^2,\qquad
 v=2s^2+4\rho s(1+2e+2\sqrt s)+24b^4\rho^2 .
\]
The original rotated Bernstein calculation now
gives exponent 54.067525 and rational union bound
below \(1.454\cdot10^{-11}\) per attempt. The
prime-researcher derived the same directional
bounds and separately checked the numerical gate.

This restores the old number of scalar projection
rows, including the third fraction word. But even
granting free long correction arithmetic, doing
\(Hu\) and \(R_g z\) by two literal three-product
rotations versus the two old real products costs
44 extra halves per scalar over eleven fields.
That gives 1,092.5 versus 1,048.5, **4.196471%**
more under like pricing. The 96-bit row also needs
its own word-range treatment. Retire this literal
Gaussian implementation at the current margins.
The real one-word improvement is independent of it.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_scale_projection.py
~~~

The denominator pilot, initial arithmetic replay,
and expanded Gaussian and tie tests took 1.99 M4
CPU / 2.38 wall seconds, peak 71,434,240 bytes.
The independent denominator, product and wrap
controls took .17 CPU / .20 wall seconds, peak
19,922,944 bytes. Directional moment and alternate
scale pilots reported .18 CPU / .31 wall seconds,
peak 16,826,368 bytes. No GPU or cloud work,
full candidate evaluation or discovery. The scalar
result proceeds to a [compiler test](gfn_scale_projection_kernel.md).
