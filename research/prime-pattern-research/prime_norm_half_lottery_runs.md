# Testing a block before visiting its dyadic classes

## Protocol · 2026-12-20

Start from the [transported lattice](prime_norm_half_lottery_lifts.md)
and its actual bounded changes and offsets. Test consecutive
runs in rotation order, then reorder by the lower dyadic
coordinates. Aim to skip the entire interior of a block with
one proof of emptiness. Include the cost of constructing that
proof, all ambiguous blocks, the final substitutions and tags.

* For two blocks with the same ordered product of basis changes,
  compare the dyadic basis ratios at both ends. Use the split
  spatial rotation at seven to bound how long a repeat can last.
  Allow either sign of the product. Count repeats of individual
  changes, complete changes with both centered corrections and
  ordered products on the small grids. Show whether endpoint
  tests can miss an actual interior hit. Bound the cost of a
  concatenation grammar of the changes, even allowing arbitrary
  starting classes. Compare well-conditioned and worst cases.
* Test a different order. Hold the row fixed at each node. At
  \(S=2^{p-j},\ p=110730937\) a single low first coordinate
  accounts for \(2^j\) original classes. Use the affine congruence
  through \(4S^2\). Center a Gauss basis of its two-dimensional
  spatial lattice. If one index is fixed, solve the other by
  one full quadratic congruence, paying for all possible turns.
  Otherwise treat the linear, binomial-square and mixed terms
  in the residual as five independent bounded integers. Try
  rejecting a whole box using one nearest-plane calculation
  on this relaxation. Require a proof before using a rejection.
  Compare against exact reachability in the enlarged box on
  reduced grids. Test the risk of accepting the relaxation as
  sufficient and the effect of using a radius without a proven
  nearest-plane allowance.
* Price the original guarded anchors and an alternative with
  **no odd guards**, since the signed turn will be recovered
  explicitly. Use the same \(F,R,n\), the same interval and
  the same packet stopping rule as in the [joint sampler](prime_norm_half_lottery_euler.md).
  Use \(G=1,\ K=2^{m-b-4},\ J=K/2^{36}\) for the new packet.
  Check \(d=b+4=110731001\), then \(d=k-401\) subject to the
  marginal, distance, mixed-slope and digit bounds. Charge
  every rejected turn and any loss from a work cap. Verify the
  number of independent high bits after fixing all data used by
  the relaxed lattice. Predict fewer than \(2^{99657860}\)
  expected class calls per complete unguarded packet including
  both branches and all 1,024 rows, with polynomial arithmetic
  per call. Compare with the existing [per-label construction](prime_cube_quotient.md)
  and the older higher-degree estimates. No speedup credit
  solely from comparing different operation types.
* Use seed 163 for the rotation and block replays. Compare
  the full signed hits to direct enumeration for positive
  and negative coordinates, both branches, powers of two
  \(S=4,\ldots,128\), varying clip widths, strides with
  different valuations, planted and random origins and
  deliberate off-core hits. Keep genuine misses as negatives
  and check the tag and parity after turn selection. Compare
  a small packet with independent positive norm counts.
  For the relaxation alone exhaust small moduli and short
  signed intervals. Check exact nearest-plane distances,
  singular coefficient lists, common factors, empty nodes,
  multiple levels of subdivision and the one-variable case.
  Include a separate deterministic grid of larger bit sizes
  chosen to exercise a real five-dimensional rejection.
  Reject any identity on one disagreement. Record timings
  and memory of low-priority runs, using no accelerator or
  production-size label. No prime-rate fitting from toy cases.

### Additional selection control before the first replay

Exact turns also allow a packed parity bitmap. On the first
nonempty packet choose a uniform marked position and pay for
one deterministic proof and independent replay. Test the
prime-researcher's two-packet prediction at both values of
\(d\), using the same 32,767 columns and 1,024 rows. Require
at least .52 after charging the certificate, execution and
rank-selection losses. Compare with the four-packet parity
and tag plan and a one-packet upper bound at this size.
Include the whole bitmap and all passes over it. Use
\(J_0=11073090\) as the largest coarse grouping exponent
in the unguarded reader, and \(J_0=6728062\) in the
guarded control. Test charging overruns separately by a
fixed cap on the total number of deeper visits.

## Result

There is an exact empty-block test which can skip
\(2^{11073090}\) low classes together. It changes the order
of the calculation. It works on classes with the same low
coordinate bits, separated by a fixed power of two in the
rotation order. A consecutive rotation block has a different
obstruction described below.

The new reader uses one two-dimensional reduction per visited
node and at most one five-dimensional reduction or one line
solve there. The largest unguarded packet has \(2^{99657858}\)
initial nodes including both branches and all rows. The
expected number of additional visits is less than \(2^{-14}\)
of that, including the certification of empty descendants.
All inequalities charge the full traversal before the packet
stopping rule. The new test is deterministic. Only the cost
bound averages over the random anchor. No unproved indicator
of primality is used to discard a point.

A change in how the answer is read gives a **two-packet**
conditional probability above .52464 for one of the proof
plans, including a separate debit for excess work. The root
count alone makes the implementation unaffordable. Do not
read the probability as a forecast for a year of running it.

### Consecutive products do not repeat at long lengths

First keep the exact [rotating kernel](prime_norm_half_lottery_lifts.md)
at \(p=110730937,\ T=2^p,\ Z=2^{55365463},\ R=1024\).
Use basis columns \(B_i\) in lift coordinates, of determinant
\(\pm M,\ M=4T\). The spatial scaling from physical to lift
coordinates commutes with
\[
 D=\begin{pmatrix}-47&-16&0\\12&-47&0\\0&0&49\end{pmatrix},
 \qquad B_{i+1}V_i=D B_i.
\]
Suppose two length-\(L\) ordered products agree up to overall
sign. With starts \(i,j\), put \(H_*=M B_j B_i^{-1}\).
Both \(H_*\) and \(D^L H_*D^{-L}\) are integral, the latter
up to sign being the same ratio at the end. We need no
assumption on how ties were broken in the reductions.

Let \(\omega^2=-3\). Modulo seven the two roots \(2,-2\)
lift uniquely to every precision. The eigenvalues
\(-47\pm8\omega\) have product \(7^4\) and unit sum
at seven. Choose the lift where the plus sign has valuation
four. The spatial right eigenvector \(e=(2,-\omega)^{\mathsf t}\)
has the plus eigenvalue and the left eigenvector
\(l=(\omega,2)\) has the minus eigenvalue. Write \(H_{ij}\)
for entries of \(H_*\). Integrality at the end forces
\[
 \begin{aligned}
 2H_{31}-\omega H_{32}&=0\bmod 7^{2L},\\
 l(H_*)_{\rm spatial}e
   =3H_{12}+4H_{21}+2\omega(H_{11}-H_{22})&=0\bmod7^{4L}.
 \end{aligned}
\]
Multiply by the conjugates to obtain nonnegative integer
norms with at least these same divisibilities.

For the heights take \(S_0=\operatorname{diag}(3/Z,\sqrt{12}/Z,
\sqrt5/R)\). Let \(K_0\) be the largest ratio of corresponding
orthogonal lengths at the two starting bases, numerator at
\(j\). The Frobenius norm of \(S_0H_*S_0^{-1}\) is at most
\(4K_0M\). Indeed in the two triangular Gram expansions the
off-diagonals of the product of one unit triangular factor and
the inverse of the other are bounded by \(1,1,3/2\). After
using the LLL length inequalities the squared sum is at most
\(3+2+2+9=16\) times \(K_0^2M^2\). Cauchy bounds the two
integer norms above by \((11K_0MR/Z)^2,(20K_0M)^2\),
respectively.

For completeness, any such reduced basis has
\(3/Z\le r_1<9,\ 1/R<r_2<10\sqrt Z,\ 4<r_3<28RZ\).
Use \(r_i\le\sqrt2r_{i+1}\) and the product \(8\sqrt{540}\).
The first two columns either have a nonzero mixed minor of
scaled area at least \(3\sqrt5/(ZR)\), or span the spatial
plane, where their area is at least \(4T\sqrt{108}/Z^2\).
This gives the last upper bound. For the second lower bound
either one column has row component of length at least
\(\sqrt5/R\), or use the spatial area again. Thus
\(K_0\le8RZ\). Both norms vanish when
\(7^L>88MR^2\), in particular at **39,443,166** steps.

The two zeros force a block upper triangular ratio \(H_*/M\)
with spatial part
\(\left(\begin{smallmatrix}a&-4c\\3c&a\end{smallmatrix}\right)\).
The bottom right entry is \(\pm1\), since both lattices
project onto every integer row. Thus \(a^2+3(2c)^2=1\);
both arguments are dyadic. At a nontrivial least common
denominator the two numerators are odd by reduction modulo
four. Modulo eight the denominator must then be two.
The resulting half-integral \(a\) and integral \(4c\) would
send the spatial kernel vector \((1,\text{odd},0)\) to a
nonintegral first coordinate. This leaves just the spatial
matrices \(\pm I\), and the row-zero spatial kernels coincide.
Their orientation is injective in the low class by the
[valuation calculation](prime_norm_half_lottery_lifts.md).
The starts must coincide within the \(T\)-cycle.

One may shorten the required length to **19,721,641**
when both starting \(r_1\)'s exceed \(2^{-48}\). In this
case every length exceeds \(2^{-49}\) and is below \(2^{106}\).
A shorter first vector must have zero row and both coordinates
of magnitude below \(Z/2^{49}\). At common valuation \(d\)
the odd pair up to signs has at most \((Z/2^{50+d})^2\)
positive choices, with one relative sign and at most \(2^d\)
low classes. The resulting exceptional fraction is below
\(2^{-109}\).

A binary concatenation grammar of the changes needs at least
\((T-L+1)/(L-1)\) joins at the all-start cutoff. Every
length-\(L\) factor crosses the split at its lowest spanning
parse node. A fixed join has only \(L-1\) splits of this
length. The proof also excludes reuse of an identical net
matrix for two different starts at this length. It leaves
other ways to sum the contributions of distinct products open.

## Empty blocks in the low-coordinate order

For either sampler let
\[
 \begin{gathered}
 H=332192840,\quad k=H/2,\quad m=H-59,\quad F=2^m,\quad
 n=32767,\quad E_r=E_0+2^bG(a+\lambda r),\\
 a_e(v)=6v^2+(6e-1)v+e,\qquad g(t)=8t^2+3t,\quad e=0,1.
 \end{gathered}
\]
We want the full signed pairs with \(a_e(v)+g(t)=E_r+iF\)
for \(0\le i<n\). The lists are cut individually through
\(434174.25F-1\), so the actual signed points have Euclidean
norm below \(A/2,\ A=2^{k-20}\), by the previous bounds
\(.373A,.323A\) on the two absolute coordinates.

Fix one row and branch. For \(S=2^s,\ s=p-j\) choose the
low \(v_0\bmod S\) and invert \(g\) at \(E_r-a_e(v_0)\)
modulo \(S\) by precision doubling. This groups exactly
\(2^j\) original classes, since each of the low graphs is
bijective. The [rotation](prime_norm_half_lottery_lifts.md)
also preserves the valuation of the difference in its iterate
indices. Thus this group is one arithmetic progression of
indices modulo \(S\). With \(v=v_0+Sx,\ t=t_0+Sy\) the exact
affine test through \(4S^2\) is
\[
 (12v_0+6e-1+6S)x+(16t_0+3)y
     =(E_r-a_e(v_0)-g(t_0))/S\bmod 4S .
\]
Its homogeneous spatial lattice has determinant \(4S\).
Gauss-reduce to \(u_1,u_2\) in increasing length order.
Take a representative \(P_0\) centered in the real basis
\(Su_1,Su_2\) by rounding its two coordinates. All possible
points in the rectangle have form
\(P=P_0+S(x_1u_1+x_2u_2)\) with
\[
 |x_i|\le H_i=\left\lfloor\frac{2A}{\sqrt3 S\|u_i\|}\right\rfloor,
 \qquad H_1H_2\le\frac{A^2}{3S^3}=\frac{2^{3j-11}}3.        \tag{1}
\]
Indeed the sine is at least \(\sqrt3/2\), and for an
integer \(x_i\) and centered fractional coordinate
\(\theta_i\), \(|x_i|\le2|x_i+\theta_i|\). Use the
determinant for the product. This pointwise estimate handles
all aspect ratios when both widths are positive.

### A five-dimensional relaxation

The residual
\[
 Q(x_1,x_2)=\frac{a_e(v)+g(t)-E_r}{4S^2}
          =c+\alpha\cdot z,\quad
 z=\left(x_1,x_2,\binom{x_1}2,x_1x_2,\binom{x_2}2\right)
\]
is integer-valued. Compute the coefficients by differences
at the origin, the two first and second steps and the mixed
step. For \(H_2>0\), put
\[
 U=(H_1,H_2,H_1^2,H_1H_2,H_2^2),\qquad
 q=F/(64S^2).
\]
Any hit requires \(\alpha\cdot z=-c\bmod q\). Temporarily
allow the five entries of \(z\) to be independent integers
with \(|z_i|\le U_i\). A true hit satisfies these bounds
even at negative endpoints.

Strip the common divisor of all coefficients and \(q\),
rejecting an incompatible constant. If the reduced modulus
is one, the origin is a witness. Otherwise one coefficient
is odd. Solve the corresponding coordinate modulo the reduced
modulus in terms of the other four. This gives an integral
offset and a full kernel basis. Scale axis \(i\) by \(1/U_i\),
clearing denominators, LLL-reduce, and round in reverse
orthogonal order to approach zero. Reject if the normalized
squared length of the returned vector exceeds **160**.

To see the guarantee, any feasible point \(y\) has squared
length at most five. At the last basis index \(i\) where
its integer coefficient differs from the rounded one, its
orthogonal component has magnitude at least \(r_i/2\).
The rounded components through this index are at most
\(r_h/2\) for \(h\le i\), and the later components agree.
Since \(r_h^2\le2^{i-h}r_i^2\), the returned squared length
is at most \(2^i\|y\|^2\le160\). The replay checks the
length inequalities in exact rational arithmetic. A pass
requires further work. On the independent modulus-512
control, \(\alpha=(207,-191,73,18,99)\), \(H_1=H_2=1\)
and target 169, the true index \((-1,1)\) works but the
returned squared length is seven. Using five as the cutoff
would lose that solution.

### Exact resolution of thin classes

If \(H_2=0\) clip the remaining integer parameter on the
actual signed rectangle. A singleton is a direct substitution.
Otherwise solve the ordinary integral quadratic \(2Q(x_1,0)\)
modulo \(F/(2S^2)=2^{2(k-30-s)}\) with the [compressed
root solver](prime_norm_half_lottery_lifts.py). For step
\(u_1=(a,c')\) the leading term is \(3a^2+4c'^2\).
With two clipped points both differences are shorter than
\(4S\), so the homogeneous congruence forces equal valuations
\(d_1\) of the two components. The leading valuation is
exactly \(2d_1\).

Remove the common powers of two, at most \(2d_1\) unless
the whole modulus divides every coefficient. An odd linear
coefficient gives simple roots. Otherwise complete the
square at an odd leading coefficient. At exponent \(u\)
the square-root set is a union of at most two progressions
of period at least \(2^{\lfloor u/2\rfloor}\), by separating
the zero target, odd valuation and unit cases and merging
a free high bit. Thus each progression has step at least
\(2^{k-30-s-d_1}\), also valid when this is below one.
The second-coordinate span in the parameter is below
\(.644\cdot2^{k-20-s-d_1}\). Put \(a_*=k-30-s-d_1\).
If there are two progressions, the reduced leading coefficient
must be odd and \(a_*\ge1\). Indeed an even leading term
with content removed gives at most one simple class, or no
solution. The odd-leading modulus has exponent \(2a_*\).
Two simple classes have period \(2^{2a_*}\). For two square
classes the unit precision \(2(a_*-t)\) after removing a
square \(2^{2t}\) is at least four, so their period
\(2^{2a_*-t-1}\) is at least \(2^{a_*+1}\). Thus one class
costs at most \(\lceil.644\cdot1024\rceil\) and two at most
\(2\lceil.644\cdot512\rceil\). Both give **660 substitutions**
including all off-core turns. Compute each turn exactly, retaining
only \(0\le i<n\). Equation (1) forces this line case by
\(j=0\). There is no assumption about a turn guard or
the number of representations on a line.

### Work accounting with dependent levels

At fixed slope expose the low \(2s+2-b\) bits of the
uniform anchor \(a\). This fixes the entire chart and the
nonconstant coefficients. The remaining \(h\) bits move
\(c\) by successive multiples of \(-G\), an odd step.
On the original draw \(h=67280637+2j\). On the unguarded
draw below \(h=110730901+2j=\log_2 q\) for either proof
depth. In both cases all \(2^h\) residues are distinct.

Every pass witnesses an integral tuple with \(|z_i|\le13U_i\).
For fixed low data and positive widths there are at most
\[
 \prod_i(26U_i+1)\le27^5(H_1H_2)^4
             \le3^{11}2^{12j-44}<2^{12j-26}
\]
such tuples. Each covers one constant residue. A thin
class terminates immediately. Hence the unconditional chance
of needing children at such a node is at most \(2^{12j-26-h}\),
uniformly over its row, low coordinate and slope.

Start at \(j=J_0\) from the protocol. Write \(d'=J_0-j\)
and visit the next level at
\(d''=\min(J_0,12+2d')\) only on a pass. Stream all
\(2^{d''-d'}\) refinements of that low coordinate.
The root margin \(h(0)+26-10J_0\), where \(h(0)\)
is evaluated at \(j=0\), is 43 guarded or 27 unguarded.
A visit at depth \(d''\) requires the corresponding parent
to pass its stand-alone test. Relative to the initial count,
its level therefore has expected cost at most
\(2^{d''-27-10d'}\le2^{-15-8d'}\).
This counts every level without assuming any conditional
independence. The 20 deeper levels together cost less than
\(2^{-14}\) of the initial calls in expectation.

The initial counts are \(2^{104002886}\) guarded and
\(2^{99657858}\) unguarded per complete packet, with the
factor \(2R\) already included. Cap the two-packet total
of additional calls at \(2^{99657859}\). Markov costs
less than \(2^{-14}\) in success probability even if we
charge both independent packets up front. Each node uses
only polynomial bit operations on \(O(k)\)-bit quantities
in fixed dimension. The physical algorithm streams the
children and uses polynomial space. The small replay instead
materializes the hits for verification.

This saving compares to the preceding \(2^{110730937}\)
rotation scan. The [rank-four per-label method](prime_cube_quotient.md)
on a different population already has a similar \(3k/5\)
leading exponent. [Higher degrees](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejets.md)
approach \(k/2\). The new calculation gives a common empty
test for every turn in a row at once. The costs of reduction
at each dimension and bit length still differ.

## Exact selection without the odd guards

The reader returns the integer turn of every representation.
Discard all turns outside \([0,n)\) explicitly. This permits
\(G=1\), saving 835,582 guard primes and enlarging the random
anchor word. Keep \(R=1024,\ n=32767,\ P=2^{25}-1\).
At \(d=110731001\) or \(166096019=k-401\) set
\[
 \begin{aligned}
 b&=d-4,\quad B=2^b,\quad K=2^{m-b-4},\quad J=K/2^{36},\\
 E_0&=401408F+(2^{d-5}-1)/3,\qquad
 B\lambda_0=nF\bmod P,\quad 0<\lambda_0<2P,\quad
 \lambda_0\text{ odd}.
 \end{aligned}
\]
Draw independent uniform \(a<K,\ u<J\), and set
\(\lambda=\lambda_0+2Pu,\ E_r=E_0+B(a+\lambda r)\).
Both \(d\)'s are odd. Since \(2PR<2^{36}\),
\(401408F\le E_r<401408F+2BK=401408F+F/8\).
The distinct labels in one packet are
\(96(E_r+iF)+31\), still between \(9\cdot2^H/2^{37}\)
and \(2^{H-33}\), with exactly 100 million decimal digits.
They are \(2^d-1\bmod 2^{d+1}\) and seven modulo 24.
There is no pre-sieve beyond the two and three condition.
Assume zero prior exclusions. Independent packets may overlap.

The [two-endpoint GRH estimate](quadratic_line_radius_strip_grh.md)
and [ordinary mark bounds](prime_norm_half_lottery_euler.md)
apply with prime probabilities bracketed by
\(p_-=1.30288\cdot10^{-8},p_+=1.30289\cdot10^{-8}\)
and false-mark probability at most \(e=1.259\cdot10^{-9}\).
The unit class now has label step \(6\cdot2^d\).
At the shorter word length, \(\log_2 K=k+342\) and
\(\log_2 J=k+306\). A marginal endpoint error below
\(2^{k+29}/K\) and a cross-row error below \(2^{k+30}/J\)
both fit \(2^{-200}\). The composite check sums at most
\(2^{128}\) such marginal errors after division by square
cofactors. Its combined endpoint error is below \(2^{-185}\).
With the large-cofactor tail it fits the separate \(2^{-126}\)
allowance. The first code check incorrectly compared the
summed error to the per-marginal \(2^{-200}\) allowance.
The final check uses each bound where it enters the proof.

For the [trace-four proof](prime_cube_certificate.md)
the odd cofactor cycles uniformly modulo \(2^d\) at each
fixed slope and position. Apply the same distance screen of
\(2^{H-2d}\) from \(2^d\mathbb Z\). The total loss on all
positions is below \(2^{-60}\), since \(3d-H-29\ge60\).
The number of proof-eligible prime anchors at each position
under Dirichlet GRH exceeds \(K/2^{27}\).

Write \(z\) for the number of prime positions and \(l\)
for the number of false marks. Keep the same [within-row
and cross-row calculation](prime_norm_half_lottery_euler.md)
with both guard ratios one. Put \(a_Z=\lfloor(\log_2 K)/2\rfloor-110\).
For the cross-row excess form the set of primes above three
dividing \(Pu\) at each \(1\le u<R\). Its maximum
\(2^{\#\text{primes}}\prod p/(p-1)\) is below 106.325.
Take
\[
 \begin{aligned}
 \mathbb E z&\ge\mu=Rn p_- =.4371606421504,\qquad
 \mathbb E l\le\epsilon=Rn e=.042243740672,\\
 \mathbb E[z(z-1)]&\le\nu=
 Rn(n-1)\frac{18(1+2^{-190})1.12}{(a_Z\log 2)^2}
 +R(R-1)n^2\left[p_+^2(1+106.325/n)+2^{-200}\right].
 \end{aligned}
\]
The code uses the exact maximum in the last expression.
There is no independence assumption on positions inside
one packet.

Toggle a bitmap at bit \(nr+i\) on every retained hit.
Thus multiple representations give the ordinary parity
mark exactly. Continue only on an empty bitmap. From the
first nonempty bitmap select a uniformly random set bit.
For \(w\) marks, accept a uniform 128-bit word below
\(w\lfloor2^{128}/w\rfloor\) and use its residue modulo
\(w\) as the rank. A rejection ends the attempt and costs
less than \(2^{-103}\). Allow one proof attempt.

For continuation value \(0\le t\le1/2\), the ideal payoff
is \(z/(z+l)\) on nonempty and \(t\) otherwise. It is at least
\[
               t+(1-t)z(3-z)/2-l/2 .
\]
For \(z=0,1,2\) check \(l=0,1\) and use nonnegativity
for larger losses. At \(z=3\) only \(l=0\) can give a positive
right side. For larger \(z\) it is nonpositive. Start at zero
and apply \(t\mapsto t+(1-t)(\mu-\nu/2)-\epsilon/2\)
twice. The first lower bound is below \(1/2\) and can be used
for the continuation by monotonicity. One packet alone has
success at most \(Rn p_+<.438\) by the first moment.
Subtract .002002, the distance and rank losses and \(2^{-14}\)
for the shared work cap. For comparison use the original
four-packet parity and field answer with its original debits,
prior to any extra block-work cap.

| Proof depth \(d\) | Anchor bits | Slope bits | \(\nu\) upper | Four parity floor | Two bitmap floor with cap |
|---:|---:|---:|---:|---:|---:|
| 110,731,001 | 221,461,780 | 221,461,744 | .19530765 | .55065752 | .52661300 |
| 166,096,019 | 166,096,762 | 166,096,726 | .19823391 | .54500176 | .52464718 |

The bitmap occupies **4,194,176 bytes** and is reusable.
Charge four actions per position per packet at .001 seconds
each for preparation, packed visits, bitmap output and rank
scan, 26 final output bits at the same rate, and both input
words per packet plus one 128-bit word overall. Use the
[existing pilot prices](prime_norm_half_lottery_euler.md),
16–80 seconds per 41,524,201 input bytes rounded up,
10,800 seconds setup, 75 reserve days, one primary proof and
an independent signed replay. Each path has \(2b'+d-2\)
squares and \(4b'+d\) linear steps, \(b'=H-d-34\),
at .0066899224 and 0–.001 seconds respectively.

| \(d\) | Input bytes | Squares per path | Linear steps per path | Seconds left in one year |
|---:|---:|---:|---:|---:|
| 110,731,001 | 110,730,897 | 553,654,609 | 996,578,221 | 15,375,589–17,368,916 |
| 166,096,019 | 83,048,388 | 498,289,591 | 830,483,167 | 16,448,608–18,109,703 |

The remaining seconds must buy the full calculation, including
label construction, all reductions and substitutions, intermediate
bitmap toggles, memory, residual checks, retries and handoffs.
The probabilities above require all this work within its budget.
Even writing one bit per initial node of a single packet at
320 decimal GB/s would take more than \(2^{99657791}\) years.
A dense \(5\times5\) array at 130 million bits per entry alone
would take over 400 MB. This illustrates arithmetic scale,
with actual entry lengths and working memory dependent on
the chart and reduction. No annual capacity follows from
the reduction counts.

## Replay and decision

Run the [exact replay](prime_norm_half_lottery_runs.py) in
the same offline environment.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_runs.py
~~~

* Twelve small orbits gave 896 updates. No single matrix,
  centered pair of changes or signed product at lengths
  1, 2, 4, 8 and 16 repeated within its orbit. In 21
  three-class windows both endpoints were empty and the
  middle had a hit on branch zero.
* On 13,600 independent relaxation targets there were 4,133
  rejections and 8,725 ambiguous passes with no true index.
  Exact membership in the enlarged box alone gave 6,019
  false hits. The unexpanded squared cutoff five lost 14
  feasible boxes, one with a true index. All 7,920 line
  period checks passed, including 313 with two progressions.
* All 96 planted chart tests passed, and all 96 high-word
  alternatives were rejected. A fresh test with seed 164
  placed 36 actual core representations in scaled versions
  of the unguarded sampler at \(p=251,501\), including the
  first and last columns and rows. All passed. All 36 new
  uniform high-word alternatives were excluded.
* The 24 small signed panels with one-bit refinements made
  8,832 visits. All 4,128 relaxation tests were inconclusive
  and the lines produced 38 hits, 11 off-core. With 100 more
  bits of turn spacing and jumps of three bits, another 24
  panels gave 4,800 visits. There were 288 certified rejections
  among 1,056 tests, avoiding 5,376 fine classes, and 47 hits
  including 26 off-core. Both sets matched exhaustive signed
  enumeration. Folding instead of checking turns changed four
  bitmaps in each set. The independent positive norm count
  agreed on five core hits with eight additional turns removed.
  All 65,280 reduced rank words and 200 payoff tests passed.
* Five low-priority M4 invocations used **10.95 CPU seconds**,
  11.84 summed wall seconds and 64,323,584 bytes peak RSS.
  The last full replay used 3.31 CPU seconds and 3.88 wall.
  Two prime-researchers independently supplied and checked
  the product obstruction, the five-variable relaxation and
  work accounting, the thin-line bound and the two-packet
  selection estimate. No model training or large-number search
  was performed. These panels test equalities and the cost
  argument, with no measured prime enrichment.

The [priced direct calendar](prime_near_precision.md) still
gives **139,017–159,354 years for 50%** on one M4 thread and
one T4 with independent final survivors. On December 20 the
[EFF award page](https://www.eff.org/awards/coop) and
[rules](https://www.eff.org/awards/coop/rules) both returned
HTTP 200. The $150,000 tier remains listed. Priority among
valid claims goes by earliest verifiable discovery, with the
UTC time of the first deterministic proof of the distinct
integer. The claim requires an already published paper in
an approved refereed journal, unrestricted disclosure for
reproduction and cooperation with EFF-selected verification.
There is no qualifying discovery here.

### Next decisive test

At the five-variable stage the biggest loss comes from
treating \(x,y,\binom{x}2,xy,\binom{y}2\) as independent.
Try multiplying the residual by \(x\) and \(y\), keeping
a shared set of cubic coefficients and enforcing all three
congruences together. The apparent volume improvement
counts the same high anchor three times. Establish a valid
bound by eliminating that single anchor and counting the
two remaining relations on the polynomial coefficients,
including singular low classes. Test the conditional count
against exact enumeration and a shuffled independent-constant
control. Compare the resulting exponent with the per-label
higher-degree benchmark before scaling.
