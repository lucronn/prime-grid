# A complete rank window from one low coordinate

## Protocol · 2026-12-20

Continue the [secant](prime_norm_window_secants.md),
[real strip](prime_norm_window_annuli.md) and
[regular coordinates](prime_norm_window_regular.md)
with the same guarded starts. The goal is to compute
a parity with its address weights on a whole progression,
including all translations. Compare a small-degree
floor statistic, a dyadic filter on an entire curved
band, and the exact equality. Require equality of
integer multiplicities before projection, including
multiple sites, signed axes, strict lower edges,
correction progressions and every retained rank.
Use tiny offline controls and a single low-priority
M4 thread. No GPU, Colab, production candidates,
historical exclusions, model fit or predictive holdout.

1. On a positive arc take \(v=v_0+Si\), where
   \(S=2^{\lceil a/2\rceil}\) and the norm must
   match a fixed class modulo \(B=2^a\). Predict
   a **single affine lift** of the normal coordinate.
   Count the exact number of points in the full
   closed real band on each progression using two
   secants, independent Euclidean floor sums and one
   clipped arithmetic progression per edge. Test
   the weighted parity of the block without listing
   the columns. Check wrong endpoint rounding,
   omission of the correction and failure of a
   smaller step on actual examples. Compare against
   the mixed binomial degree needed before lifting.
2. Try the opposite scale, \(S=A=2^{110730963}\)
   and \(B=A^2\). Use the same formula on the
   **entire signed coordinate box**. The free index
   runs over a progression of length
   \(2^{55365439}\). Check that at a supplied
   \(v_0\bmod A\) even the linear congruence can be
   solved by one line per rank across all four
   translates, then enforce the exact quadratic
   equality by directed roots. Test positive and
   negative points, ambiguity, endpoints, weights,
   rank multiplicity, and full-period translation
   aliases. Include planted cases and enumerate
   every residue of several short physical analogues.
3. Try one three-dimensional lattice per low word
   shared across ranks and quartets. With
   \(H=T/A\), test a nearest-plane calculation
   scaled by \(H,H,4n\). Price the risk of a
   short lattice vector by counting low words
   satisfying its congruence under the physical
   norm class \(N=1\bmod8A\). Handle vanishing
   discriminants, axes, even vectors and odd
   multipliers. Debit every true site on a word
   where the short-vector condition could fail.
   Check the uniformity of the low words on the
   original sampler, including all candidate
   positions and the proof guard. Require the
   full 56-quartet schedule still clear .50.
   Also compare a few shorter moduli, accounting
   for the rank multiplier and precision change.
4. Price preparation of an exhaustive bank of
   low words and the number of surviving words
   before the last equality test. Test a
   subtraction of the close translates as a
   control. Require a cost for finding the occupied
   words, charging all inputs, proof attempts,
   independent replay, false competitions and
   verification. A fast answer for one supplied
   address alone earns no discovery-time credit.

### Controls fixed before replay

Use complete small dyadic grids for the lifted
graph and its linearization, and exact column
comparisons on a separated arc with \(T\) up to
\(2^{32}\) plus deliberately placed boundary
hits. Check Lucas binomial coefficients by a
binary subset transform. On signed boxes use
a direct rank scan and count the possible linear
solutions separately from the exact sites.
Compare the rank-shared reduction to complete
small lists and to larger planted labels. Require
all expected identities and counterexamples for
ignoring the quadratic, omitting a direction,
changing a carry or assuming unconditional
nearest-plane correctness. Cross-check the
discriminant bound over elementary congruence
samples, and the probability and cost arithmetic
at the actual binary exponents.

### Clarifications before the first parent run

The physical congruence in item 3 is
\(N=1+4A\bmod8A\) because \(3+18u\) is odd.
Use this for determining \(t\bmod A\). The
discriminant proof needs only \(N=1\bmod S\)
for \(S\mid A\). Test the other lift as a control.

For a weighted curved strip use
\(v=v_0+Si,\ x=x_0+\lambda i+Bj\), and test a
general affine congruence \(a i+b j=c\bmod m\)
on both boundaries. Include negative \(j\), nonunit
coefficients, arbitrary positive \(m\), constant
tests, and a correction landing exactly on the
selected class. Use the same two secants for all
masks. On \(S=A/2^e\) use a separate lattice with
rank multiplier \(2^e M_0\). Test whether a supplied
word needs any rank or translate bits at all. Include
the cost of the final ordinary equality check even
if a modular solution is unique.

### Further comparison before measuring

The [earlier signed rows](prime_norm_window_joint.md)
already have a rank-shared congruence for a different
stride. Reuse their slope, reduction and line formula.
The new linear sampler lacks the very even rank
multiplier of that proof. Replace its odd-discriminant
step by averaging roots over primitive displacements.
Seek a short-row probability uniform down to shift
valuation zero. Test vanishing and highly divisible
discriminants separately.

To price the **post-lift** population test a discrete
Fourier calculation. At \(S=A\), center nonnegative
triangles of radius \(T/8\) on the two signed axes,
and vary the high target digit modulo \(S\). Predict
that conditioning on this digit groups all spatial
frequencies \((a,b)\) by
\(a/(4x_0+1)\bmod S\) with the additional constraint
\(b(4x_0+1)=a(18v_0-2)\bmod S\).
Check the grouping and Parseval directly for every
digit on miniature systems. Derive a variance bound
using the exact permuted slope distribution and
triangular Fourier tails. Compare with treating the
four translates as independent. Count distinct low
words left even after removing the uncertain words,
duplicate proposals and every repeat across quartets.
Use an explicit high-probability bound for a physical
scan. Keep the last integer equation outside this
lower bound.

### Refinement after the first box and arc controls

The first 384 planted blocks each gave exactly
one site. All 2,688 weighted equalities passed, but
the sign coverage assertion failed twice since every
tested quotient was nonnegative. Shift the horizontal
origin by an integral multiple of the modulus on
alternate trials and widen one third of the bands
by \(\lfloor T/(16h)\rfloor\) levels of size \(B\)
to exercise multiple sites. Keep strict endpoints,
all previous masks and the comparison to direct
columns. The initial signed box and degree tests passed.

For the high-digit count also test the independent
researcher's exact decimation of the tent transform.
Use a first variance check by the slope permutation
and then compare grouping by the common quadratic
length of the spatial frequencies. A bound using
just the former suffices to price the full bank.


### Additional checks before the Fourier replay

The independent short-row audit uses the odd change
of slope for one parity and two more bits of the norm
for the other. Test that \(Z^2=E\bmod 4m\) on the
second parity, that \(Z\bmod 2m\) fixes the word
modulo \(m/2\), and that the root count and layer
inequalities cover primitive pairs, including zero
discriminant. Try reducing the address by eight bits.
Do not omit the short-row check without charging it.

In the Fourier test let \(s=A2^b\) for additional
depth \(b\ge0\). The odd norm may now differ from
one modulo \(s\). Test the spectral inequality for
arbitrary odd norms from the permitted low target.
The variance exponent predicted by the paired
frequency calculation increases by five per added
bit. Check for a surviving lower bound after up to
44 million **additional** bits of the target are
enforced, including all repetitions in the 24
quartets. At a longer modulus count the old low
words modulo \(A\), where the rank decoder applies.
Charge conditioning on the high word explicitly.


### Extension to the whole rank stride

The dyadic replay passed, including the 44,292,000-bit
extension. In its first printout the two smallest
collision bounds underflowed the decimal format.
Report those values as a fixed positive upper bound
times an explicit binary power. Also use the actual
four translated histograms as the covariance control.

The odd wheel can distinguish the four translates.
Before a second replay, test the same post-lift
claim with **all** of \(M_0\) enforced in addition
to \(s^2\). Use the old low-word safety test at
\(A\). Require an explicit tail on the accepted
distribution. At odd additive frequency with
reduced denominator \(q\mid M_0\), predict that
both spatial indices are multiples of \(M_0/q\).
After removing this factor the reciprocal frequency
phase depends on \(9a^2+2b^2\bmod q\). Check by
direct sums at primes, a square and a product.
Check both signs, the rank and translate shifts,
the high-digit carry, the common frequency classes
and the conditional mean using complete miniature
spatial histograms. Require failures when the odd
phase is lost. Do not treat the wheel classes as
unrestricted without debiting the density. Test
whether the physical margin permits another
4,800,000 bits above the squared low modulus even
with the **full** odd condition.


### Joint high and low words

The full-wheel variance passed its controls. Now
place disjoint, translated square tents on the
positive arc to also enforce a long leading word
of the exact target. Choose the centers from
a high prefix of the random seed, independent of
the remaining low digits. At a boundary prepare
both directions and debit both possibilities.
Require that every point of the selected squares
has the same quotient as the target on division
by a prescribed power of two. Test two choices
of direction, a wrong sign, endpoint ties, variation
through a low-word block and the phase of translated
tents on miniature grids. Test three million high
bits alone, and 1.5 million high plus 2.4 million
extra low bits, with the entire odd condition in
both cases. Charge all exceptional rows and repetitions
on the resulting noncentral regions.


## Results

* A weighted curved band on a lifted progression
  needs two rounded secants, each with a single
  progression of exact corrections. Each affine
  residue weight needs one Euclidean floor sum and
  one congruence per edge.
* One supplied low word of \(v\) gives a certified
  decoder for all 32,768 ranks and all four translates.
  With a charged omission the address can shrink
  to 110,730,955 bits. The conditional success floor
  is then .50000015505. This is a different
  coordinate system from the [shorter segment
  addresses](prime_norm_window_hulls.md).
* Even with the entire odd wheel and 4,906,000
  additional dyadic bits above \(A^2\), the first
  decision has more than \(2^{56708840}\) distinct
  surviving words modulo \(A\) with probability
  above \(1-2^{-54}\). With 2,400,000 additional
  low bits **and** 1,500,000 leading bits fixed,
  more than \(2^{57714832}\) survive with probability
  above \(1-2^{-52}\). In the latter result every
  counted site is a near miss to the ordinary equality.

These are bounds for explicitly visiting the
relaxed solutions. A method evaluating the final
parity directly need never produce this list.

## Draw and notation

Use the [linear sampler](prime_norm_window_strips.md)
with \(T=2^r,\ r=166096404,\ A=2^k,\ k=110730963,\)
\(P=T^2/2^{18},\ K=AM_0,\ M_0=WJ\).
Here \(W\) contains the primes from five through
\(2^{25}\), the 7,284 inert guards have product
\(J\) of 116,055 bits, and
\(2^{48116051}<M_0<2^{49116055}\).
There are no historical exclusions. Write
\[
\begin{aligned}
 u&=c_*+J^2(y_0+(W/J)z),\qquad
 0\le z<Y=2^{221229713-\operatorname{bits}(W/J)},\\
 t_0&=(T^2+1+4A(3+18u)-17)/72,\\
 t&=t_0+iK+dP,\qquad 0\le i<n=32768,\quad 0\le d<4,\\
 F(x,v)&=f(x)+b(v)=2x^2+x+9v^2-2v .
\end{aligned}
\]
The passing wheel word \(y_0<W/J\) and high word
\(z\) are independent uniform draws on their
permitted sets. The 56 quartets draw independently.
At a site \(F=t\),
\[
  N=72t+17=9(4x+1)^2+2(18v-2)^2
   \equiv1+4A\pmod {8A}.
\]
In particular \(9t\equiv A/2-2\bmod A\).
The [parity mark](prime_norm_window_translates.md)
includes every prime and a false mark requires a
prime times a nontrivial square. The first decision
asks for the XOR over the first 24 quartets.

## Affine lifts on a curved band

Let \(B=2^a,\ S=2^{\lceil a/2\rceil}\).
For \(F=t_*\bmod B\) and \(v=v_*+Si\), first
solve \(f(x_*)=t_*-b(v_*)\bmod B\) by precision
doubling. Its difference quotient is always odd.
Every solution has the form
\[
 x=x_*+\lambda i+Bj,\qquad
 \lambda=-S(18v_*-2)/(4x_*+1)\bmod B .
\]
Indeed \(S\mid\lambda\) and \(B\mid S^2\), so both
quadratic corrections vanish. Halving the step
without restoring second differences need not work.

A scalar low-degree control shows why a lift helps.
Over the binary field the graph indicator is
\(\prod_{\ell<a}(1+x_\ell+\pi_\ell(v))\) for the
required \(x=\pi(v)\bmod B\). Assign weight
\(2^\ell\) to bit \(\ell\) on either axis. This
is exactly mixed binomial index under Lucas.
For \(f\) in both coordinates each \(\pi_\ell\)
is the current bit plus a function of lower bits,
since each axis permutes every dyadic precision.
For \(b\) the same holds at bit zero, but
\(b(v+2^\ell)=b(v)\bmod 2^{\ell+1}\) for
\(\ell\ge1\). A function of lower bits has weight
at most \(2^\ell-1\). Thus in both cases the
mixed binomial degree is exactly \(B-1\). There
are \(B\) top monomials for two permutations and
two in the present graph. Their variables are
distinct, so Boolean reduction cannot cancel them.

### Edge arithmetic

On \(T/128\le v\le T/64\) use the positive
root \(y(v)\) of \(f(y)+b(v)=t'\) at the upper
edge and at the lower edge **minus one**. Fix
the same residue and lift for both. In quotient
coordinates the boundary is
\[
 J(i)=(y(v_*+Si)-x_*-\lambda i)/B.
\]
The [curvature bound](prime_norm_window_secants.md)
gives \(0<-J''\le148/T\) since \(S^2/B\le2\).
Take \(2\le h,\ 64h^3\le T,\ 100B\le Th^2\),
and block length \(1\le l\le h\). Round the two
endpoint values down to multiples of \(h^{-2}\)
with integer square roots, and interpolate by \(G\).
Then
\[
 0\le J-G\le h^{-2}+148l^2/(8T)
       \le E=h^{-2}+37/(128h),\qquad hE<1 .
\]
The shear \((i,j)\mapsto(i,j-G(i))\) preserves
triangle determinants. Integer points in
\(0\le i<l,\ G(i)<j\le G(i)+E\) have all
triangle determinants smaller than one in absolute
value. Thus they lie on one line. Recover their
progression with [two floor sums and bisection](prime_norm_window_floors.py).
Every candidate lies on the positive side since
\(y>.075T\), endpoint rounding loses at most
\(B/h^2\le T/100\) in \(x\), and physical secant
sag is at most \(74(T/128)^2/(8T)\). Substituting
the progression into \(F\le t'\) clips one interval
by a quadratic. This leaves exactly the upward
unit corrections to the affine floor.

For a weight \(\alpha i+\beta j=\gamma\bmod m\),
put \(g=\gcd(\beta,m)\). Solve
\(\alpha i=\gamma\bmod g\) first. If feasible,
write \(i=i_0+s u\) and
\(j=j_0+d u\bmod m/g\) by dividing by \(g\)
and inverting the remaining coefficient. Sum
\[
 \left\lfloor\frac{G(i_0+s u)-j_0-d u}{m/g}\right\rfloor
\]
over the allowed columns by one Euclidean floor
sum. Add the count of retained correction pairs
satisfying the same weight, a linear congruence
on one progression. Subtracting the two primitives
gives the exact band count even for negative
quotients. The edge calculations are shared by
all such masks. For \(h=2^{55365466}\) and
\(S\le A\), the arc takes \(O(S+T/h)\) blocks.
This calculation enforces a dyadic condition and
the stated affine weight. The [independent
full-step filter](prime_norm_window_secant_lines.md)
prices a different rounded graph with the odd
part present.

## All signed coordinates from one low word

Take \(S=A/2^e,\ 0\le e\le9,\ H=T/S,\ Q_0=H/8\).
For a supplied \(v_0\bmod S\) take the least
nonnegative \(x_0\) with \(F(x_0,v_0)=t_0\bmod S\).
The signed box \([-T/8,T/8)^2\) contains all actual
sites by the norm bounds. Write
\(x=x_0+S l,\ v=v_0+S j,\ -Q_0\le l,j<Q_0\).
With \(L=4x_0+1,\ D=18v_0-2\), the test modulo
\(S^2\) is
\[
  L l+D j-2^e M_0 i
  =(t_0-F(x_0,v_0))/S\pmod S .                 \tag{1}
\]
All four translates share it since \(S^2\mid P\).
Use the full carry on the right. For fixed \(i\)
the rectangle has side \(H/4\) with squared length
less than \(S\). Inverting \(L\) and applying the
same thin-strip calculation gives one progression.
Each of the four **ordinary equalities** now has
at most two integer roots along the line, found by
checking the discriminant, divisibility and bounds.
An empty or singleton line is immediate. This is
an exact fallback even on every ambiguous word.

### One lattice per word

The [earlier signed row](prime_norm_window_joint.md)
has a related linearization with a highly even rank
multiplier. Here the multiplier can be odd. The
kernel of (1) is shared across all starts since
\(t_0\bmod S\) is fixed. Center the rank at \(n/2\)
and scale the three coordinates by the reciprocal
widths \(1/H,1/H,1/(4n)\). Multiply through by
their common denominator for [integer reduction](prime_norm_window_blocks.py).
Check the determinant and that each squared
Gram–Schmidt length is at most twice the next.
Use normalized lengths below.

Every feasible vector has norm at most
\(\sqrt3/8<1/4\). If all orthogonal lengths are
at least \(1/2\), nearest-plane rounding from the
last row recovers any such vector. At each step
its projection is strictly within half the spacing.
Thus the answer is unique for **all ranks together**.
Test the box and then check whether
\(F-t_0-iK\) equals one of \(0,P,2P,3P\).
If the length check fails, the first basis row has
length below one by the adjacent inequalities.
One can revert to (1) rank by rank or explicitly
charge dropping the word.

### A uniform short-row charge

A short vector implies
\[
 Lu+Dv=c=2^e M_0 p\bmod S,\quad
 |u|,|v|<H,\quad 0\le p<4n
\]
after an optional sign change. Here \(|c|<H2^{-6000000}\).
The two spatial coordinates cannot both be zero.
Set \(2^w=\gcd(u,v,S)\), which must divide \(c\).
Divide through to obtain \(x,y,z\) respectively
from \(u,v,c\), modulus \(m=S/2^w\) and bound
\(Q=H/2^w\ge2\). At least one of \(x,y\) is odd.

If \(y\) is odd, the function \(xL+yD\) on words
has difference valuation exactly one plus the
valuation of the word difference until saturation.
Indeed \(x_0\) respects dyadic congruences and
\(L\) has a factor four in its difference, while
the slope of \(D\) is 18. There are at most
\(2\cdot2^w\) words per pair. There are \(Q\)
odd choices of \(y\) and at most \(Q\) choices
of \(x\equiv z\bmod2\). Summing over \(w\) gives
less than \(4H^2\) words per \(p\) in this case.

Otherwise \(x,z\) are odd, \(x=z\bmod4\) and
\(w=e+\nu_2(p)\le e+16\) is forced. This case
requires \(p>0\). Put
\[
 k'=2x^2+9y^2,\quad Z=9yL-2xD,\qquad E=k'-18z^2 .
\]
Since \(9L^2+2D^2=1\bmod4S\), one has
\[
 Z^2=k'(9L^2+2D^2)-18(xL+yD)^2=E\bmod4m .
\]
Also \(xZ=9yz-k'D\bmod2m\). As \(\nu_2(k')=1\),
each \(Z\bmod2m\) fixes \(v_0\bmod m/2\). There
are half as many possible \(Z\bmod2m\) as square
roots modulo \(4m\). Hence at most \(2^w\) times
that root count words are possible.

For \(E\ne0\) the root count is at most
\(4\cdot2^j,\ j=\lfloor\nu_2(E)/2\rfloor\),
by removing the square of the common two-part
and using at most four odd roots. The bound
also covers \(E=0\bmod4m\). Since \(|E|<16Q^2\),
\(j\le\log_2 Q+1\). At fixed even \(y\) the sum
of \(2^j\) over the admissible \(x\) with \(E\ne0\)
is below \(5Q\). To see this, expand
\(2^j=1+\sum_{a=1}^j2^{a-1}\).
The base and first two layers cost at most
\(4(Q/2)=2Q\). At layer \(a\ge3\), two eligible
\(x,x'\) obey \(2(x^2-x'^2)=0\bmod4^a\)
and \(\nu_2(x+x')=1\). They agree modulo
\(4^{a-1}\). The remaining layers cost at most
\[
 \sum_{a=3}^{\log_2 Q+1}2^{a-1}
             (2Q/4^{a-1}+1)<3Q .
\]
There are fewer than \(Q\) even choices of \(y\).
The nonzero contribution is below \(20\cdot2^w Q^2\).
For \(E=0\), at most \(10|z|\) pairs are possible
by \(|y|\le\sqrt2|z|\) and at most two \(x\)
per \(y\). There are at most \(2\sqrt m\) roots.
The resulting charge is below \(2^w Q^2\) since
\(|z|/Q<2^{-6000000}\) and
\(\sqrt m/Q=2^{w/2}\sqrt S/H<2^{55}\).

Combining both parities, the fraction of uncertain
words is at most
\[
 \delta_e=(4+21/2^e)\,2^{17}H^2/S
          =(4+21/2^e)\,2^{-64+3e}.              \tag{2}
\]
At \(e=0\) this is \(25\cdot2^{-64}\). The
[physical area calculation](prime_norm_window_load.md)
gives less than \(1/S\) expected exact sites
per word per position, conditional on any passing
wheel class. It applies because the bad set depends
only on the fixed low target. The area factor is
between .9999847023904 and .9999847024338, with
relative error below \(2^{-6000000}\). The same
union charges every deleted site, including any
change to a composite parity.

| Removed bits | Debit over 7,340,032 slots | Conditional net |
| ---: | ---: | ---: |
| 0 | \(9.95\cdot10^{-12}\) | .500027405546 |
| 4 | \(8.66\cdot10^{-9}\) | .500027396897 |
| 7 | .000003474765 | .500023930792 |
| 8 | \(7315/2^{28}\) | .500000155058 |
| 9 | .000215813518 | .499811592039 |

The ninth bit misses the threshold with this bound.
Independent review supplied the two extra bits in
the discriminant congruence and the parity split.


## How many words survive the lift?

The following count is on actual guarded draws.
Take \(s=A2^b\), with \(b\) an added precision,
and \(m=1\) or \(M_0\). Require
\[
                 F=t\bmod B,\qquad B=s^2m .
\]
This includes (1) at \(S=A\). The case \(m=M_0\)
also imposes the full rank stride. For these
depths \(s^2\mid P\). The four translates give
identical dyadic tests, but their odd residues
are distinct when the wheel is imposed.

Let \(R_0=sh\) be a dyadic radius and use
\(\tau(x)=(1-|x|/R_0)_+\) on each axis,
with arbitrary fixed integer centers \(x_c,v_c\).
The supports fit inside the signed box in every
use below. Put
\[
 Z=\frac{m}{h^2}\sum_{F=t\bmod B}
                \tau(x-x_c)\tau(v-v_c).
\]
These weights give lower bounds for ordinary
counts. For \(m=1\) put \(\Gamma=1\), and for
\(m=M_0\) use the [unit conic count](prime_norm_window_annuli.md)
\[
 \Gamma=\prod_{5\le p\le2^{25},\ p\ {\rm prime}}
             (1-\chi_p(-2)/p),\qquad 1<\Gamma<2 .
\]

### Conditional distribution

Write \(t=t_*+sc\bmod s^2\), \(0\le t_*<s\),
and \(z_m=t\bmod m\). A high-word increment moves
\(t\) by \(AM_0\), with \(M_0\) odd. Since
\(s^2/A\mid Y\), even after fixing the quotient
of the high word by \(s^2/A\), the target is
uniform modulo \(s^2\) in its prescribed class
modulo \(A\), independently of the passing wheel
word. Thus conditional on \(t_*\), \(c\) is
uniform modulo \(s\). For the odd calculation
\(z_m\) is uniform on a subset of density
\[
 \frac{(W/J)\prod_{p\mid W/J}(1-4/p)}{WJ}
       >2^{-232138}
\]
by the [four-residue bound](prime_norm_window_translates.md).
Indeed the wheel increments are \(AJ^2\), giving
an injection of passing residues modulo \(W/J\)
into the classes modulo \(WJ\). The passing
classes make \(72z_m+17\) a unit at each odd prime.

Conditional on \(t_*,z_m\) average first over
\(c\). There are \(s\) low pairs modulo \(s\)
and \(m\Gamma\) odd pairs for each permitted
\(z_m\). On either axis a tent on one class modulo
\(sm\) sums to \(h/m\) within one, by summing its
interval level sets. The high digit costs \(1/s\).
Consequently
\[
 \Gamma(1-m/h)^2\le\mathbb E_c Z
                     \le\Gamma(1+m/h)^2
\]
when \(h\ge m\). For \(m=1\) the mean is exactly
one by the integer width. For the full wheel
\(h/m>2^{3000000}\) at all stated cutoffs.

### Conditional variance by joint frequencies

Use \(e_j(u)=\exp(2\pi i u/j)\). First average
over **all** \(z_m\), retaining the fixed \(t_*\).
We bound
\[
 V=\mathbb E_{z_m}\operatorname{Var}_c Z
   < 2^{154}s m^2/h^4 .                            \tag{3}
\]
For \(m=1\) replace 154 by 153. For the wheel
increase the exponent by 232,138 when conditioning
on accepted residues. This prices an average over
the actual draw, with no uniform assertion about
a single adversarial odd class.

Expand the tents modulo \(B\). Apart from the
center phase their spatial coefficients are
\(R_0 w(a)/B\), where
\[
 w(a)=\left|R_0^{-1}\sum_{j<R_0}e_B(aj)\right|^2 .
\]
All sums with only an upper index start at zero.
After normalization the two-axis prefactor is
\(1/(s^2m)\). At a low pair
\(F(x_0,v_0)=t_*\bmod s\), write \(L=4x_0+1\)
and \(D=18v_0-2\). Orthogonality on the two
upper coordinate digits gives a contribution to
the \(c\)-frequency \(\omega\) precisely at
\[
          a=\omega mL,\qquad a'=\omega mD\pmod s .
\]
Indeed \(L l+D j=c+(t_*-F(x_0,v_0))/s\bmod s\);
the dyadic additive character has multiplier
\(m^{-1}\bmod s^2\) by CRT. Summing on this line
leaves a phase and the factor \(1/s\) per low
pair, with the odd conic sum divided by \(m\).
Only \(\omega\ne0\) enters the variance.

For comparison, at \(m=1\) the absolute sums
on each class \(a\bmod s\) are bounded by
\(W(a)=|h^{-1}\sum_{j<h}e_s(aj)|^2\). These
weights have sum \(C=s/h\) and \(W(0)=1\).
With \(g=\gcd(\omega,s)\ge C\), \(W(\omega L)=0\).
For \(g<C\), summing \(W(\omega D)\) over the low
words gives \(C\) by decimation since \(2g\mid C\).
This bounds each unnormalized nonzero coefficient
by \(C\). Their total absolute mass before dividing
by \(s\) is at most \(C(C-1)\), by summing first
over \(a=\omega L\) and using that \(D/L\) takes
all even values twice by the [odd slope quotient](prime_norm_window_strips.md).
Parseval gives the simpler bound \(C^3/s^2\).
The following refinement uses both coordinates.

### The odd phase and two simultaneous length conditions

Put \(d_0=(s^2)^{-1}\bmod m\). For the normalized
odd sum expand the equality with additive frequency
\((m/q)u,\ q\mid m,\ u\) a unit modulo \(q\).
The expression is
\[
 m^{-2}\sum_{x,v\bmod m}
 e_m\big((m/q)u(F-z_m)+d_0(ax+a'v)\big).
\]
It vanishes unless both modes are divisible by
\(m/q\). Write \((a,a')=(m/q)(\alpha,\beta)\).
The two complete quadratic sums modulo \(q\)
give a scalar of modulus \(1/q\) and phase
\[
 e_q\left(-u(z_m+17/72)-d_0\alpha/4+d_0\beta/9
             -d_0^2(9\alpha^2+2\beta^2)/(72u)\right).
\]
Fractions here denote modular inverses. The
Gauss magnitudes are \(\sqrt q\) even for odd
prime squares, by squaring and using orthogonality
on the difference coordinate. Their phases are
common to all spatial modes at that frequency.
For \(q=1\) take the trivial character.

Parseval over \(z_m\) separates all these reduced
frequencies. In the sum of squares over \(u\),
invert \(u\) and extend the resulting nonnegative
sum to all residues. Orthogonality gives a factor
\(1/q\) on squared amplitudes grouped by
\(9\alpha^2+2\beta^2\bmod q\). All other phases
may be discarded **after** this step.

Fold the positive weights first across aliases
modulo \(sm\). Translation phases may be bounded
by one within each class, since both congruences
and the odd length are unchanged. The sum of the
weights in one class is exactly
\[
  \sum_{a'\equiv a\bmod sm}w(a')
    =\left|h^{-1}\sum_{j<h}e_{sm}(aj)\right|^2 .
\]
This follows by orthogonality on differences
divisible by \(s\), using \(R_0=sh\).
Let \(g=\gcd(\omega,s),\ N=s/g,\ u_*=\omega/g\)
odd. Write \((\alpha,\beta)=g(X,Y')\) in centered
coordinates modulo \(Nq\). The paired length
\(\lambda=9X^2+2Y'^2\) satisfies
\[
        \lambda=(72t_*+17)q^2 u_*^2 \pmod N .
\]
The low pair has at most \(2g\) preimages since
\(Y'=q u_*(18v_0-2)\bmod N\).
For each odd length there are at most four
\(u_*\bmod N\) since the multiplier is a unit.
Thus the two conditions together group lengths
modulo \(Nq\), with at most four frequency choices
per length. The factor \(g^2\) is a unit modulo
\(q\). These statements include every even
frequency through its own \(g\).

### Summing the shells

For fixed \(N,q\) put \(U=Nq/h\). Use a first box
of radius \(U\) in the maximum norm and successive
shells with outer radius \(L_j=2^j U\). A shell
with \(j>0\) has weight at most \(4^{-j}\)
since \(|\sin\pi y|\ge2|y|\) for \(|y|\le1/2\)
on the larger coordinate of the folded tent.
The bound is one at \(j=0\). There are fewer
than \(2^{26}\) shells since \(h\le2^{55365438}\).
Empty shells with \(L_j<1\) cost zero.

For \(L=L_j\ge1\), the number of representations
of \(\lambda\) is at most \(2\tau(\lambda)\)
in the norm-Euclidean ring of the [equal-radius
calculation](prime_norm_window_strips.md).
Here \(\lambda\le11L^2\), so the sum of squared
multiplicities is at most
\(44 L^2(1+\log(11L^2))^3\) by
\(\tau^2\le\tau_4\) and three harmonic sums.
There are at most \(1+11L^2/(Nq)\) lengths
per residue. By Cauchy the Euclidean norm over
these Fourier coefficients contributed by one
shell is bounded by
\[
 \frac{2}{N\sqrt q}\,4^{-j}
 \sqrt{4(1+11L^2/(Nq))\,44 L^2(1+\log(11L^2))^3}.
\]
Indeed \(2g/s=2/N\); the factor four inside
the root is the bound on \(u_*\). The logarithmic
factor before cubing is below \(2^{28}\) since
\(L\le sm\) on the chosen integer ranges.
Summing the norms at fixed \(N,q\) gives at most
\[
      2^{47}\frac{\sqrt q}{h}
             \left(2+2^{28}\frac{\sqrt{Nq}}h\right).
\]
Square with \((a+b)^2\le2(a^2+b^2)\). The two
terms are bounded by \(2^{97}q/h^2\) and
\(2^{151}Nq^2/h^4\). Sum over the powers
\(2\le N\le s\) and \(q\mid m\). There are
fewer than \(2^{28}\) such powers with sum
below \(2s\), and \(\sum q\le\sum q^2<2m^2\)
by the convergent reciprocal-square sum. Since
\(s/h^2\ge2^{87}\), this proves (3), including
the improved constant for \(m=1\). The odd
projection and shell estimate were separately
audited. The [phase calculation](prime_norm_window_tent_phases.md)
further averages the extra dyadic target bits
in the case without an odd condition.


### From weighted counts to distinct old addresses

Use \(R_0=T/8\), centers zero, \(G=24\) quartets,
and \(d_*=1\) for \(m=1\), \(d_*=4\) for the
full wheel. Write \(L_0=G d_* n\Gamma h^2/m\).
The next table gives upper binary exponents on
the variance averaged on the accepted distribution,
and lower binary exponents on the number of distinct
addresses \(v\bmod A\) retained with probability
above \(1-2^{-54}\). No independence between ranks
or between translates enters the calculation.

| Odd condition | Extra bits \(2b\) | Variance exponent | Distinct exponent |
| --- | ---: | ---: | ---: |
| None | 0 | −110730636 | 110730893 |
| None | 44,000,000 | −730636 | 66730893 |
| None | 44,292,000 | −636 | 66438893 |
| Full | 0 | −12266387 | 61614840 |
| Full | 4,800,000 | −266387 | 56814840 |
| Full | 4,906,000 | −1387 | 56708840 |

Chebyshev at \(\Gamma/2\) costs at most 16 times
the variance bound per slot. A union over all
\(G d_*n\) slots costs below \(2^{-500}\).
The total raw count is then at least \(L_0/2\).

For a fixed old word and slot the expected
unweighted count in a square of radius \(R_0\)
is at most
\[
  c_0\frac{\Gamma h^2}{mA},\qquad
     c_0=4\ \ (m=1),\qquad c_0=4.01\ \ (m=M_0).
\]
Indeed fixing \(v\bmod A\) fixes \(x\bmod A\).
Impose any permitted odd target first. The
\(m\Gamma\) odd pairs give at most
\(m\Gamma(2R_0/(Am)+1)^2\) locations by CRT.
Each then passes with probability \(A/s^2\).
For \(m=1\) the coordinate counts are exact.
The same upper bound holds for a translated square,
independent of the residual digits of the draw.

Delete every word failing the safety test at
\(S=A\). Markov charges at most \(8c_0\delta_0\)
for losing more than \(L_0/8\) sites. The others
have at most one solution to (1) per quartet over
all ranks. With the wheel, the odd condition
also identifies at most one translate. Without
it we count one shared proposal, which must be
checked against all four integer targets before
taking parity. The expectation of the number of
occurrences on repeated addresses across quartets
is bounded by the ordered pair count
\[
        G(G-1)A\left(d_*n c_0\frac{\Gamma h^2}{mA}\right)^2.
\]
Independence here is only across quartets. Markov
at \(L_0/8\) costs at most
\(96468992\cdot2^{-87-2b}\) in the dyadic case
and less than \(2^{-500}\) with the wheel. Thus
the total loss probability is below \(2^{-54}\).
Even removing **all** occurrences of repeated
words leaves at least \(L_0/4\). In particular
a cancellation between quartets at a common
address cannot remove those remaining.

### Also match the leading bits

Take the full wheel. Require in addition
\[
          \lfloor F/U\rfloor=\lfloor t/U\rfloor,
              \qquad U=T^2/2^a .
\]
This fixes the first \(a\) bits in the \(2r\)-bit
representation, including leading zeroes. Fix
the high-word quotient by \(s^2/A\), and take the
reference target \(t_{\rm base}\) for each slot
by setting the remainder and \(y_0\) to zero.
This reference is used for geometry. The true
target satisfies
\[
      0\le t-t_{\rm base}<s^2M_0<U/128
\]
since \(AJ^2 y_0<AM_0\). The remaining dyadic and
odd distributions are precisely the ones used above.

Choose \(R_0=T/2^{a+6}\). Tile the positive arc
\(T/128\le v<T/64\) by \(L=2^{a-2}\) disjoint
intervals of width \(2R_0\). At each midpoint
\(v_c\) prepare two square centers. For sign
\(\sigma=\pm1\), take \(x_c\) to be the floor
of the positive root at
\(t_{\rm base}+\sigma 3U/16\).
The rectangles are in the signed box. On this
small extension of the arc both partial derivatives
are less than \(T\) in absolute value. Rounding
and the two coordinate changes cost less than
\(3TR_0=3U/64\), and the target changes by less
than \(U/128\). Hence throughout each square
\[
                 U/8\le\sigma(F-t)\le U/4 .
\]
Use the positive sign if \(t\bmod U<U/2\), and
the negative sign otherwise. Every point in the
selected squares has the correct quotient and
**fails** the exact equality. Both choices have
already been covered uniformly before observing
the residual draw.

| High bits \(a\) | Extra low bits \(2b\) | Variance exponent per square | Distinct exponent |
| ---: | ---: | ---: | ---: |
| 3,000,000 | 0 | −266375 | 58614832 |
| 1,500,000 | 2,400,000 | −266375 | 57714832 |

Here \(h=R_0/s\). For either sign Markov on the
*fraction* of squares below \(\Gamma/2\) charges
at most \(8\cdot16V\) for more than one eighth
to fail, where \(V\) includes the wheel density.
The union over both signs and all slots costs
below \(2^{-500}\), irrespective of dependence
between squares. At least \(7L L_0/16\) occurrences
remain, defining \(L_0\) with this smaller \(h\).
For the bad-word loss, use both signs and Markov
at \(L L_0/16\), costing at most
\(16\cdot2\cdot4.01\delta_0\). For the repeat
loss use the preceding ordered pairs with \(2L\)
times the old single-slot bound, and threshold
\(L L_0/8\). This costs below \(2^{-500}\).
The total exception probability is below
\(2^{-52}\). At least \(L L_0/4\) distinct
addresses survive. Their counts exceed the powers
of two in the table using \(\Gamma>1\) and
\(M_0<2^{49116055}\). This lower bound uses only
the stated modular and leading-word gates. A more
selective test on the middle digits is outside it.

## Replay and calendar

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_progressions.py
~~~

The [replay](prime_norm_window_progressions.py)
uses fixed seeds 270 and 27017, exact integer
arithmetic for the decoders and direct counts,
and floating Fourier comparisons at absolute
tolerance at most \(10^{-10}\).

* The 64 binomial transforms covered 699,040
  entries. Halving the lift step failed 2,040
  times. The extended arc run covered 31,311
  columns, 387 sites and 2,688 weighted counts,
  including 195 negative quotients, three blocks
  with multiple hits and 341 edge corrections.
  Ignoring corrections changed 664 parities.
  Using the closed lower boundary in the subtraction
  changed 403. The first two runs failed a coverage
  assertion before the origin and width refinement.
* On 2,592 signed words, 10,368 lines gave 1,265
  relaxed positions, including 38 multiple lines.
  All 145 exact sites matched direct enumeration,
  93 on displaced translates. Dropping a direction
  changed 12 tags and premature cancellation failed
  on 11. Across 448 planted lattices and 1,344
  cosets, all 224 certified lattices agreed with
  the complete short lists. Unconditional rounding
  missed 84 plants. A wrong carry lost all 448.
* The short-row controls checked 225,792 relations,
  75,264 strengthened lifts, 68,916 root fibres
  and 2,701 layer sums. There were 1,120 zero
  discriminants and 14,944 nonzero multiples of 64.
* The 30 dyadic histograms matched at all 1,320
  digits, including 105,360 paired modes. Every
  one contradicted a factor-four variance saving
  from the four translates. The odd checks covered
  59,218 modes at 5, 7, 25 and 35, including
  16,224 forced zeros. All 528 mixed coefficients,
  140 energy bounds and 108 rank/translate checks
  passed over 2,648,832 spatial pairs. Dropping
  the reciprocal phase changed 464 coefficients.
  The unshifted subset had 51 separations in 72
  rank/translate checks, rising to 78 in 108 with
  shifted centers.
* All 46,080 selected high-word tests passed on
  30,720 squares including 6,144 boundary ties.
  The wrong direction failed 18,432 times. The
  earlier printout of tiny collision terms rounded
  them to zero. The replay now keeps their powers
  of two explicit.

The final single-thread M4 run used 1.55 CPU and
1.60 wall seconds with peak RSS 91,783,168 bytes.
Seven parent runs including development used 7.59
CPU and 8.32 summed wall seconds with peak RSS
105,267,200 bytes. No GPU, Colab, production
labels, learning or predictive holdout.

The [23-bit plan](prime_norm_window_zero.md) has
7,340,032 slots, at most 1,548,608,600 input bytes
and over \(2^{221229661}\) prime starts per slot
under Dirichlet GRH. Its first-prime pair coefficient
is 12.052 at mean .01756899585806903 per quartet.
The nominal floor .500027405556 charges .002002
execution loss, a false-mark bound \(2^{-23}\)
times the mean per quartet, digits, proof guard
and seed risks. Table (2) uses this same plan,
with the additional short-row loss. Exact fallback
avoids that loss. The projected base-3 deterministic
proof and independent base-6 replay cost 2,444,125.94
and 2,555,016.36 T4 seconds. Charge 75 reserve days,
one CPU second, 4,700 seconds for each of 224 real
starts and .0010003 per position. The remaining
19,018,314.47 seconds must pay for obtaining the
answers, all lattice setup and decoding, input,
transfer, records and overruns.

Even the joint high and low gate leaves vastly more
addresses than this budget can visit. No acquisition
cost fits yet. The [direct calendar](prime_norm_window_reciprocal.md)
still gives about 138,222 years for .50 on one T4
with a concurrent M4 thread. For the next test use
a joint character on the unfixed middle interval
and the affine lifted row. Require a way to evaluate
the actual integer equality or its parity without
materializing the modular survivors.
