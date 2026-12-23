# Quadratic field projections in the odd transform

## Protocol before the new field measurements · December 21, 2026

The [integer evaluation circuit](gfn_discovery_smooth_joint.md)
costs too many additions. Exploit the characteristic directly.
Use the existing 465,465 layout, four binary positions, fourteen
fields, k = 19, and the same signed Rader pairs. The possible
orders divide 60. Each P is one modulo 4 and minus one modulo
15. The new hypothesis is that projections to fields of degree
one or two over the base field can pay for their conversion
through fewer additions and fixed multipliers.

* Derive the scalar and conjugate channel counts by two
  independent calculations. Reuse the same optimistic control
  and signed-map tariff, paired carry operands, shifted exits,
  80.773-bit cutoff and continuous depth comparison. Use 1 and
  2 per wide product, .25, .5 and 1 per addition and 3 per
  fixed field multiplication. Test all 203 partitions and
  both fused and unfused control dots at the central price.
  Price free projections first, direct independent rows with
  free coefficients second, then actual shared maps including
  both directions. Calculate the projection work allowed by
  break-even. A separate desk calculation predicts 2,025
  scalar components and 231,720 quadratics for the full block.
* Split each signed sector length into 2, 3 and 5 by index
  permutation and signs. Test the small maps on both signs.
  Use a scaled five-point projection with two field constants,
  scaled three-point projection, binary sums and an imaginary
  unit for the negative length two. Test two ways to combine
  multiple quadratic axes. One splits the tensor into
  conjugate pairs. The other retains an unsplit product and
  expands three rank-one forms per quadratic axis. Include
  mixtures if either leaves room for improvement. Count exact
  operations for declared circuits, controlling all scale
  changes and both returns. Keep real DC costs explicit.
* Verify the maps against independent signed Hankel matrices
  for every sector of (5,7,13), (11,31) and (5,7), with every
  physical field. Include repeated 3 and 5 factors, their
  joint signs, order-three mixed with order-five, and the
  full order-35 frequency replay. Corrupt a projection,
  quadratic join or return. Check word sizes under explicit
  recentering at each instruction. Require independent price
  and count checks on any favorable layout. A positive
  operation margin needs a separate full charge and a
  measured hardware comparison before timing credit.
* If all declared implementations lose, quantify which
  overhead dominates and test a credible alternative before
  recommending more work on this family. Keep all candidate
  labels, including the 42-bit holdout, out of these tests.
  Use one low-priority offline thread and no device.

### Details before implementing the shared schedule

Use a signed permutation on each half-length a. At even a
put the sign on the length-two factor and at odd a use a
sign twist. Price a length-two butterfly at two sums and
one extra field constant for its negative sign. For lengths
three and five, keep the two coordinates of a conjugate
pair in their own scales. Use five sums at three, and
fifteen sums plus two constants at five. Also test a
projective-line decomposition on repeated threes and
repeated fives. Use all slopes once, retaining DC once.
For three copies of three, share the first projection
through the four planes containing one common line.

For arbitrary numbers of quadratic axes compare splitting
them into any partition of groups. Fully split each group
by one Walsh transform on each parity of the sine subset
after scaling. Normalize rows by the most favorable common
scale per parity among the existing values. Charge a
nontrivial residual coefficient one constant unless it
is ±1 or an integer with a cheaper declared addition
chain. Across the remaining quadratic factors compare
the three-term tensor products, including their input and
output sums. Also price a relaxation giving every scale
and every quadratic join for free. Keep the rank-three
core in that relaxation. Show what it would take for a
cheaper circuit to qualify. No timing credit.

### Follow-up before pricing separated axes

For a second challenge, keep the 2, 3 and 5 projections
separate. Leave the choice of basis in each quadratic pair
open, allow arbitrary output scales, arbitrary reuse of
additions within one elementary axis and paid scalar gates.
Require unscaled inputs per elementary projection. At a
half unit per sum and three units per scalar, test proposed
minimum sum-equivalents of 2 or 8 for positive or negative
two, 4 for three, and 19 for five. For the latter, eliminate
one paid constant using the two outputs of a quadratic
component. Use a small-coefficient obstruction on the
resulting integral row. Treat all later tensor joins as
free in this bound. Separately try sharing the imaginary
unit across negative two-axes and retaining one unsplit
negative binary factor inside the central form.

## Follow-up before the alternate five-point circuit

The cheapest tested mixture still loses at the central price
even before DC charges. Test a different calculation for the
order-five subspace. Write q_j = x_j − x_4 for j < 4.
Interpolate the degree-six product from its leading coefficient,
values at ±1, value and derivative at zero, and residue modulo
X²+1. Compare all moments and the resulting operators with
the original signed cyclic multiplication. For adjacent
trit pairs work in the basis 1,ω with ω²=−1−ω. Verify the
five-addition merge explicitly on every basis quartet, the
projection onto the six lines of a 5×5 sector, negative
binary reuse, both signs at five, and tensor products with
one trit at seed 20261221987 over the fourteen fields.
Require detection of an omitted derivative and a flipped
root. Reprice all partitions on this family. Give each
trit-frequency type the choice of the old two-multiplier
map or this new map and a choice of keeping one binary
factor unsplit. Use a separate DC sum as a sensitivity
and grant that sum for free for a rejection test. Also
price at the most favorable quarter-sum, one-unit-wide
setting. Test all candidate outcomes only in previously
authorized work, with no use here.

## Follow-up before the carry price gate

The explicit five-point alternatives are too expensive at
the central price with the dense carry. The rectangular
[scaled conversion](gfn_skip_scale_split.md#scaled-invariant)
used a uniform radix. Check if the varying weights also
permit the required division. Use eight fields for the
first projection and six for the second. Check invertibility
for every candidate by the field progression, a connected
linear solve on reduced nonuniform radices, and the separate
spectral identity at the physical length. Test a wrong
predecessor weight. Debit the two rectangular maps under
the old product tariff, including operand additions.
First give away all division and twist costs, then charge
an explicit pointwise quadratic division. Test the current
best five-point plan with free and explicit outer DC.
Check both wide prices and both the half and quarter sum
price. If the realistic arm loses, defer the full carry
implementation until a cheaper map exists. Avoid any
inference from these counts to elapsed device time.

## Follow-up before checking the transpose and the fifth-root basis

An independent check of the derivative price found a problem
in its return map. With L lines and a shared DC there are
7L+1 outputs from 4L+1 inputs. Straight transposition requires
3L more sums than forward. The draft charged 2L. Charge the
additional L in the price across all derivative uses. Use the
same charge if the local DC sum is granted for free as a
sensitivity. Recompute the optimum.

The reviewer suggested an alternate representation in the
basis 1, λ, ζ, λζ for a primitive fifth root ζ with
λ = ζ + ζ⁻¹. Test four differences followed by two nested
symmetric two-coordinate forms on all prior length-five
fixtures, both signs, and the trit tensor. Check the result
against signed convolution. Mutate a difference. Compare
alone and mixed using the same DC charges and fee choices.
Reprice the carry on the lowest-cost mix. Test the exact
division against direct signed square coefficients, and the
scaled output for both multipliers on the small rings. Use
seed 20261221988 for the carry probes.

## Follow-up before computing break-even

The price ranking reversed between quarter and half cost for
an addition. Compute the break-even addition fee in units
of one ordinary product with all local and outer DC sums,
explicit division and one or both explicit weights. Reselect
the cheapest map among the three five-point options at the
crossing. Require opposite signs on either side for both
wide-product prices. Check the original delivery model at the
published 41-bit moments and quota, including a 5% density
decrease. Exclude new screening outcomes.

## Outcome

The scaled carry works on the reduced examples. At the central
prices with both DC costs, division and one explicit weight,
the new schedule costs **9,909.546 additional modeled T4-years**
over the optimized reference. With a wide product priced at
two ordinary products, an addition must cost **less than
0.344642** of an ordinary product for the comparison to favor
this schedule. Unpriced memory, range and recovery work would
tighten that requirement. The nominal campaign estimate stays
at [98,766.185452 T4-years](gfn_discovery_parity_depth.md#matched-cost-results).

## Field decomposition and replay

Use the [signed sectors and Hankel form](gfn_discovery_smooth_joint.md#from-signed-pairs-to-one-matrix-and-its-transpose)
with \(r=3·5·7·11·13·31=465465,\ h=4,\ m=rh=1861860\).
Each axis contributes a DC entry and two signed rings of
length \(a=(\ell-1)/2\) with \(X^a=\pm1\). The character
orders divide 60. Each of the fourteen primes is 89 modulo
120, so its square is one modulo 60. In a group of length g
the number of scalar characters is
\(D=\prod_\ell(1+\gcd(P-1,\ell-1))\).
The remaining characters form \((g-D)/2\) conjugate pairs.
Enumerating cyclotomic orders independently gave 2,025 and
231,720 for the full transform in every field. Allow the
previous 96 free scalar channels. A symmetric two-coordinate
block with entries A, B, C uses the input forms x, y, x+y
with weights A−B, C−B, B and their transposed return.
Together the middle blocks cost 697,089 fixed multiplications
and 695,160 additions per direction.

At odd a, move the negative sign into input j by \((-1)^j\).
Split a = 15 into 3 and 5 by taking the index modulo each.
For a = 6 use \(X^2=\epsilon\) and \(Y^3=1\), with phase
\(\epsilon^{\lfloor j/2\rfloor}\). A binary butterfly on
the negative ring multiplies the second input by a square
root of −1. A three-point input x,a,b gives x+a+b, 2x−a−b,
a−b. In the basis \(1,\theta\) with \(\theta^2=-3\), choose
the root \((-1+\theta)/2\). The initially generated root had
the conjugate orientation in six fields. Explicitly choosing
the root fixed the first failed comparison.

For a fifth root η set \(δ=1+4\Re η,\ c=2\Re η\).
Then \(δ^2=5\) and \(c^2+c=1\). Pair positions 1,4 and 2,3
into sums s,t and differences u,v. Use
\(x_0+s+t,\ 4x_0-s-t\pm δ(s-t),\ u+cv,\ u-v-cv\).
The last two coordinates have sine scales
\(μ_j=4\Im η^j\). This takes fifteen sums and two fixed
multiplications. Center after every elementary operation.
The signed sum stays below P in magnitude and the product
fits 64 bits. The prices give centering away.

To split k conjugate pairs, index the inputs by subsets I
of sine coordinates. Multiply by
\((-3)^{\lfloor |I|/2\rfloor}\prod_{i\in I}μ_i\)
and take separate Walsh transforms on even and odd subsets.
A common scale in either parity can enter the central weights.
Alternatively retain k two-coordinate factors. The tensor of
the three input forms costs \(3^k\) fixed multiplications and
\(3(3^k-2^k)\) sums including its transpose. The mixed price
enumerates groupings, normalization by existing scales, short
integer chains and retention of one negative binary factor.

The [matrix replay](gfn_discovery_smooth_quadratic.py) derives
the moments from the signed kernel by solving \(F^T w=h\)
and normalizing by the image of one. It compares the resulting
form with direct signed convolution. The fully split and fully
retained variants each passed 630 matrices and 499,170 entries
across (5,7,13), (11,31) and (5,7). All 1,176 corrupted returns
failed. No diagonal weight vanished. The two length-35 replays
passed 980 frequencies. Mixed sine mutations changed 672 and
dropped DC terms changed 952. The elementary checks passed 504
cases. The optimized combinations below are operation counts
assembled from tested parts. A full mixed transform has yet
to run at physical length.

## Projection costs and bounds

The [price calculation](gfn_discovery_smooth_quadratic_cost.py)
uses all 203 partitions and the [matched arithmetic tariff](gfn_discovery_smooth_twist.md#price-audit).
The two-unit wide product, half-unit addition and three-unit
fixed field multiplication define the central comparison.
Each row gives a change in T4-years. Fixed uses 80.773 bits.
The optimized columns compare reciprocal-depth prices to
98,763.375910. Unfused charges the control for extra dot sums.
The table grants the outer DC work for free. Computing the
DC input and distributing it to cosine outputs separately
adds \(\sum_\ell(r-r/\ell)=2384912\) sums per direction.

| Projection model with dense carry | Fixed | Optimized | Unfused |
| --- | ---: | ---: | ---: |
| Free projections | −22,242.106 | −25,402.283 | −26,413.715 |
| Independent rows, lower bound | +36,340.930 | +34,546.262 | +32,665.350 |
| Retained tensor | +29,629.944 | +27,708.703 | +25,926.954 |
| Full conjugate split | +21,344.509 | +19,257.818 | +17,598.632 |
| Mixed projection | +18,947.683 | +16,811.140 | +15,187.438 |
| Separate elementary stages, lower bound | +5,134.842 | +2,692.217 | +1,273.287 |
| Same with two negative axes sharing i | +4,130.935 | +1,664.743 | +260.716 |

Free projections pass 197 partitions at fixed depth and 203
after optimization. The equal one-way projection allowance
is 12.270762 or 13.652619 addition equivalents per field word,
respectively. The mixed projection uses 1,755,954 constants
and 15,496,443 additions per direction.

For the independent-row bound, weight each character by its
sector dimension. The mass with projective order dividing d
is \(\prod_\ell(1+a\gcd((P-1)d,\ell-1))\). Subtract proper
divisor masses in order 1, 3, 5, 15. This corrects an early
divisibility assumption that failed for pure order five.
A scalar row has full support. The monomials for an exact
order d visit d equally frequent projective directions, and
a nonzero row on the pair kills at most one. This yields the
support charge \(1-1/d\) on each nonscalar mass. Independent
sums and their transpose pay for that support.

The staged bound assumes separate elementary projections on
unscaled inputs, arbitrary output scales, signed additions,
six addition equivalents per fixed scalar, transposed return
and the stated central forms. Give later pair joins away.

* A positive binary projection costs at least two sums.
  The negative one costs at least eight equivalents. Without
  a paid scalar, a nonzero output has integral coefficients
  satisfying \(s^2+t^2=0\bmod P\), which needs at least
  fifteen sums since \(2·4^{14}<P\).
* A trit costs at least four. With only three sums each
  would have to produce a distinct output. The DC row needs
  all three inputs, so the first gate is a difference.
  Another sum involving that difference and a single input
  cannot give a scaled all-ones vector or a second zero-sum
  row. Two differences alone cannot give DC.
* For five the minimum used is nineteen. Each of the four
  nonconstant rows touches at least four variables. With
  two or more multipliers at least seven sums are needed
  to produce five distinct directions, the first costing
  at least three. For a row v in one quadratic component,
  let \(s_i=v_{i-1}+v_{i+1}\) after the sign permutation.
  Then \(s_i=λv_i\bmod P,\ λ^2+λ-1=0\).
  For integer coefficients of magnitude at most \(2^A\),
  some nonzero \(s_i^2+s_iv_i-v_i^2\) is divisible by P
  and bounded by \(7·4^A\). Thus \(A\ge14\).
  With no multipliers a row using t inputs and L sums has
  each coefficient bounded by \(2^{L-t+1}\). For one
  selected input only gates reached through both operands
  can double its coefficient bound. The other t−1 inputs
  require at least t−1 remaining gates, counting the edges
  of the dependency graph. The first nonconstant row thus
  costs at least seventeen sums, with three more to follow.
  With one multiplier, treat its output as an extra input.
  If both rows of a quadratic component use it, eliminate
  that input. Each coefficient is a two-row minor bounded
  by \(2^L\), since adding a wire at most doubles the largest
  minor. The resulting row is nonzero modulo P by independence.
  If one row already avoids the multiplier, use it directly.
  Either way fourteen sums plus the multiplier cost twenty.

The independent staged count gave 10, 8, 38, 46, 154
equivalents on axes 5,7,11,13,31, for 7,030,200 one way.
Two negative binary axes can use
\((x_{00}-x_{11})\pm i(x_{10}+x_{01})\) and
\((x_{00}+x_{11})\pm i(x_{10}-x_{01})\).
Sharing i saves 257,796 equivalents. Free i throughout
would allow 2,104.294 years of modeled savings. The bound
is specific to the stated stages and dense carry.

## Cheaper five-point forms

The [alternate replay](gfn_discovery_smooth_hermite.py)
uses the trit basis \(1,\omega\) with \(\omega^2=-1-\omega\).
Four sums give DC, \(x_0-x_2,x_1-x_2\). On input
\(a+b\omega+\eta(c+d\omega)\), the two choices
\(\eta=\omega,\omega^2\) give
\((a-d,b+c-d)\) and \((a-c+d,b-c)\) in five sums by sharing
c−d. Projecting a five-by-five array along each of six lines
gives all nonzero frequencies once. The trit cube uses four
planes containing a common line. All 812 line frequencies
agreed with direct evaluation.

The first five-point alternative forms \(q_j=x_j-x_4\)
for j below four and interpolates a degree-six product by
its leading term, values at ±1, value and derivative at zero
and residue modulo \(X^2+1\). Three scalar terms and blocks
\(\left(\begin{smallmatrix}A&B\\B&0\end{smallmatrix}\right)\)
and \(\left(\begin{smallmatrix}C&D\\D&-C\end{smallmatrix}\right)\)
use nine multiplications and four additions. With a shared DC
the straight transpose adds three sums per line to the ten
forward sums. Correcting the draft return charge adds 5,724
sums to the original mixture, raising its optimized deficit
from 15,122.154 to 15,133.537 years.

A cheaper form writes \(λ=\zeta+\zeta^{-1}\) for a primitive
fifth root, \(λ^2=1-λ,\ \zeta^2=λ\zeta-1\). Then
\[
 F(\zeta)=(x_0-x_2)+(x_4-x_3)λ+
          ((x_1-x_4)+(x_2-x_3)λ)\zeta .
\]
The functional on \(1,λ,\zeta,λ\zeta\) has three symmetric
two-coordinate blocks. For weights a,b,c,d the first rows
of these blocks are (a,b), (c,d), (d−a,c−d−b).
In each block the second diagonal entry equals the first
minus the off-diagonal. Two nested three-term evaluations
suffice. With k additional pairs, the line cost is
\(8·2^k\) additions plus the retained core at k+2. The
combined projection and shared DC have equal input and
output counts. Both alternatives matched 196 signed
five-point matrices and 56 trit-by-five matrices each.
Omitting the derivative changed 112 fixtures, reversing
the sign changed 168 and corrupting a difference changed
all 196. An independent integer calculation confirmed
250 entries across unit kernels and both signs.

With local DC included, the best mixture uses 1,797,546
constants and 14,146,587 sums at .5, or 1,750,818 constants
and 14,660,595 sums at .25. Full fusion ties with separating
the length-three axis. Two independent counts agree after
correcting one checker's charge on sectors with no fifth
axis. The optimized dense carry deficit at the central
price is 14,623.397 years with free outer DC and 19,364.398
with that DC included.

## Varying radices and the split carry

Use the [integer weights](gfn_discovery_smooth_twist.md#integer-square-and-field-checks)
\(W_{i+1}=R_iW_i,\ W_0=1,\ W_m=N-1\).
Let J shift the previous coordinate into the current one
with negative wrap. Put \(H=\operatorname{diag}(R_i)-J\).
In a field let \(t^r=C^{2^{19-2}},\ w_i=W_i/t^i\).
Since \(w_m=w_0=1\) and \(w_iR_i=tw_{i+1}\),
\[
 \operatorname{diag}(w_i)H=(tI-J)\operatorname{diag}(w_{i+1}).
\]
The two-adic valuations of P−1 range from 3 to 7. A root of
\(C^{2^{19}}=-1\bmod P\) would require order \(2^{20}\).
All fourteen fields are therefore coprime to N and every
\(t-\zeta\) at \(\zeta^m=-1\) is invertible.

Let S be the product of the first eight fields and T the
remaining six. Store digits evaluating to Sz modulo N.
Given the signed square c, divide the first eight spectra
by \(t-\zeta\), invert and remove the **successor** weight
to solve \(Hk=c\bmod S\). The second group uses the current
weight. Then \(d=(c-Hk)/S\) is integral and \(e=ad-Hu\)
evaluates to \(aSz^2\bmod N\) for integer u and a = 1 or 3.

For \(k/S=x=\sum u_j/P_j\) in the first group and
\(d/T=y+\lambda,\ y=\sum v_j/P_j\) in the second,
\(\lambda_i=-y_i-R_i x_i/T+c_i/(ST)+(Jx)_i/T\) at position i.
Use the parity of \(c_i+R_i k_i+k_{i-1}+\sum v_j\)
to choose the integer lift near \(-y_i-R_i x_i/T\).
The \(R_i k_i\) term matters for odd radices. The uniform
guard gives \(|c_i|<.99ST\) and centered first residues
give \(|x_i|\le4\), so the exact lift is unique.

The [carry replay](gfn_discovery_smooth_split_price.py)
solves independently by evaluating Hk over the integers to
obtain the last coordinate, then recursing backwards. For
three bases, r = 15, 105 and h = 1, 2, the spectral divisions
matched 4,392 stored frequencies. All 96 wrong shifts changed
the comparison. The second projection passed 1,080 exact
lifts and the two multipliers passed 24 scaled updates.
At physical length 1,344 single-coordinate probes passed and
all 1,344 wrong weights failed. These probes test selected
indices and frequencies. All rounding here uses exact integers.

## Split price and decision

The [rectangular carry](gfn_skip_scale_split.md#product-accounting)
analogue has 7 shared pairs, 7 reciprocal products, 24+32
rectangular products, 2 scalar projections, 12 direct and
radix products, and 15 correction products. This gives 99
wide products, 52 ordinary products for 6+6+14 reductions
and 138 operand sums per digit. The dense count was 171,
57 and 238. For a fixed inverse \(u+v\theta\) on a pair
x,y use \(P'=u(x+y)\) and return
\(P'-(u+3v)y,\ P'+(v-u)x\). Division adds 22,342,304 fixed
multiplications and 22,342,272 sums across the eight fields.

Remove the old wide twist once. One explicit weight costs
three ordinary products per field word and assumes the output
weight can enter the final dot constants. Two weights cost
six. The table includes both DC charges and gives optimized
changes, with a wide product at two units.

| Carry replacement | Addition .5 | Addition .25 |
| --- | ---: | ---: |
| Free division and weights | +4,348.838 | −12,663.137 |
| Division alone | +7,129.846 | −9,803.356 |
| Division and prior twist price | +8,983.123 | −7,751.203 |
| Division and one explicit weight | +9,909.546 | −6,725.440 |
| Division and both weights | +12,687.970 | −3,649.375 |

Even giving away the outer DC, the central comparison moves
from −404.007 with free division and weights to +2,379.327
with division alone. With one explicit weight and both DC
charges the central fixed and unfused gaps are +12,191.677
and +8,385.940 years. Independent enumeration confirmed the
rectangles and central prices.

| Wide cost | One weight break-even | Two weights break-even |
| ---: | ---: | ---: |
| 2 | .344642 | .301036 |
| 1 | .324653 | .281047 |

Each crossing was checked at ±.00001 with the map reselected.
These are sensitivities of the operation model. For example,
the one-weight result swings from a 10.03% penalty to a 6.81%
saving. Neither price has a matched device calibration.
The 32-bit mixed grid has 4,712,748 survivors and an uncertain
[projected supply](gfn_discovery_smooth_twist.md#candidate-geometry-and-proof) of about
1.68 million at 80.773 bits. Equal prime density, survival
and recovery costs on this family remain assumptions.

The old uniform-radix fixed-point constants require a new
analysis. Here \(\log_2 T=179.083244\) and the loose radix
bounds span 161.043246 to 196.333595 bits. The price grants
the needed precision, table access, movement, recentering
and start/end conversions. Stop the physical implementation
under the central prices. A future check could test whether
a smaller base support admits thirteen fields. The present
thirteen miss the sufficient guard by 23.011804 bits.
Any changed family needs its own supply and proof analysis.

## Reproduction and scope

Run the four linked Python scripts with assertions enabled
under Python 3.12, python-flint 0.9.0, gmpy2 2.3.2 and NumPy
2.5.5 in the existing offline environment. The final M4 runs
used one low-priority thread. CPU times were 2.12, .96, 1.85
and 1.57 seconds for the field, pricing, alternate and carry
scripts. Peak RSS was 122,109,952 bytes. No GPU or Colab use.

Reusing the published 41-bit moments and 1,740,000 conditional
mean in the [delivery calculation](gfn_discovery_parity_depth.py)
at 1,619,814 primaries reproduced 3,226,561 retries and
.500088714359 nominal delivery. At 95% density this becomes
.482405654022. The 12.227099% modeled saving uses the older
112,524.691365 generalized Fermat reference. The most recent
depth change saves .453060% under the stressed screen rate.
At the raw older device rate, that last change would cost
148.880 additional years. The 42-bit holdout stays sealed.
The target prime and its independent proof remain outstanding.
