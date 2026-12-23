# One-third cuts and complete periods

## Protocol · 2026-12-20

Continue the [two-level split](prime_norm_half_lottery_primitives.md).
For odd \(h\ge5\) set \(m=2^{(h-1)/2}\),
\(U=m^2,\ Q=2U,\ K=(Q+1)/3\).
Use \(y=g(x)\) on
\(18x^2+3x+24y^2+9y+1=0\) over the dyadic
integers and \(v(t)=(g(-2t)-1)/2\).
The two-bit residual \(R_h\) is the XOR of
bits two and three of \(z=\lfloor v(t)/U\rfloor\)
on \(0\le t<K\). The earlier correction word
\(P_h\) uses bits zero and one of
\(\lfloor(v(t)+U/2)/U\rfloor\) there.

1. Compare three exact changes to whole periods.
   Multiply \(t\) by three and retain a ternary
   residue weight. Try replacing it by a
   difference of two complete periods displaced
   by \(1/3\), including the derivative class
   and the endpoint. Also increase the period
   to read each output as a difference of two
   complete second binomial moments. Test all
   local masks and the aggregate. Seek sharp
   minimum degrees for formulas valid on the
   actual graph under input translation.
2. For the ternary weight, test the full
   permutation \(w(s)=v(s/3)\). Use its implicit
   polynomial to recover every high bin from
   only the low root. Also test whether first
   carry moments twisted by an order-three
   character admit a small system of recursions
   reading low output digits. Challenge a count
   of distinct rows by allowing a linear summary
   and arbitrary scalar factors. Seek a quantitative
   physical bound, pricing a summary of the whole
   weight separately from a single coefficient.
3. On the shorter interval itself, try removing
   both an input parity split and part of the
   prefix sweep. Predict one affine progression
   plus an explicit correction per prefix, with
   stride \(m\) for \(R_h\) and \(m/2\) for \(P_h\).
   Charge the first lift, slope generation and
   all remaining Euclidean work. Compare both
   bits against their earlier implementations
   and the original two branches. Any reduction
   must include all real end conditions.

Use all odd \(h=5,\ldots,15\) for literal
checks, including independent polynomial
inversion, two original branches at the next
depth and both sides of the real cut. Check
the faster readers through 23. Test incorrect
carry, omitted class, missing intercept, lower
degree and parity controls. For cyclic ranks
and linear summaries start with widths 16
through 256 and include 512 if affordable.
Use exact integer or binary-field arithmetic.
Reject an exact rule after one discrepancy.
Record the alternative hypotheses and charge
the full discovery model. Use one low-priority
M4 CPU thread offline. No prime-label training,
production-sized candidate or accelerator.

### Before the first replay

The prime-researchers derived formulas for the
two displaced primitives and low-root carry
and proposed checking a dyadic tree with
order-three colors. On a square split of the
tree, try taking a cyclic autocorrelation over
the four-element field **without conjugation**.
This should erase arbitrary row shifts. Test
if a coset of the units one modulo eight has
odd support, forcing a full set of independent
autocorrelations, even though the original
rows may be dependent. Check the actual
permutation, synthetic zero intercepts and
a second set of translated rows. Compare
with ordinary ranks by elimination.

### After the first rank replay

The square splits through 512 gave measured
ranks from 14 to 511. Seek a stronger bound
on an unequal split. Take \(N\) suffixes and
\(H\ge N^2/8\) prefixes. Count collisions of
the actual slope and intercept by differencing
two prefix roots a fixed gap apart. Test a
target of \(N/9\) distinct intercepts for at
least one fixed slope at the physical sizes,
which would imply a linear rank bound on the
coefficient array as well. Verify the exact
coset and multiplicity, compare actual collisions,
projections on every sampled slope, and ranks
through \(N=64\), \(H=N^2/8,N^2/4,N^2/2,N^2\).
Include the largest gap valuations.

For the short reader, a quadratic second
difference predicts the universal bit
\(2\binom{i}{2}\bmod4\) after replacing \(i^2\)
with \(i\) in the slope. Try using one
rotation for two rows with a common slope
modulo the denominator. Measure the count
of initial lifts, slope inversions, floors
and divisions as well as CPU time. Test
whether two binomial moments on a clipped
interval can share a single Euclidean descent.
For the aggregate obstruction test translated
outputs of both bits via binary Newton
differences and the actual ternary selector.

### Matched outputs and constructive bound

The initial timing compared each shorter
two-bit answer with a reader returning three
pairs. Add a matched calculation of
\((P_h,C_h,R_h)\) in one traversal at stride
\(m\) and compare it with the full earlier
method, counting exactly eight standard
floor calls per prefix. Include an independent
two-call alternative for \(P_h\) from the
previous branch reader where possible, and
avoid credit for producing fewer outputs.

A prime-researcher proposed picking one
slope equal to one and a progression of
prefixes to improve the unequal-split bound.
Test \(N/4\) distinct intercepts at \(H=N^2/8\)
and \(N/2\) for \(H\ge N^2/4\). Use actual
Taylor coefficients and include the cubic at
the shortest width. Compare to the separate
collision calculation. Test the large-exponent
inequalities at both physical depths.

### Before checking cancellation in the final answers

The coefficient matrix concerns the whole
measure. Test a separate bound on **each
nonzero linear combination of the four joint
calibration outputs**. Move the vertical
window by \(-c\) ordinary positions, keeping
the prescribed target and the actual original
branch masks. On odd \(c\) a difference of
consecutive windows should select an odd
horizontal coordinate, so the two odd-branch
corrections have zero change there. Predict
the four-bit jump from a single bin number.
Retain the low-coordinate correction which
was summed out at \(c=0\) in the previous
inverse formula.

Split the \(8M\) shifts into a low coordinate
of length \(H\) and a high one of length \(N\),
with \(H\ge N^2/2\). Seek \(N/16\) independent
rows of the differences for each of the 15
linear combinations. Require rank at least
\(N/16-1\) for each table of absolute answers.
Compare every vertical origin by the literal
two-branch formulas and the inverse graph,
using odd depths \(11,13,15\), the largest
admissible \(N\), and every shift including
the wrap at zero. Test the omitted phase
control, the progression chosen by one
derivative and the respective large exponents.
A bound on all origins needs separate
justification to apply to one scalar.

### Sharpness check for the vertical tables

The first three samples gave exactly
\(dN/8+1\) for combinations whose last set
bit is in position \(d=1,2,3,4\), counting
from one. The physical split has \(H=2N^2\)
in both cases. At this ratio choose two
possible initial points separated by \(N\)
but with derivative \(1+N\bmod2N\) in both.
One of the two should give a constant-floor
run longer than \(N/2\). Predict all these
ranks exactly using the leading difference
of each main weight and the smaller degrees
of the odd corrections. Test also \(h=7,9\)
where the split has \(N=8,16\), and extend
the physical ratio to \(N=128\) by direct
evaluation of the selected samples only.
Check all shifts at \(N=32,64\) for the
physical ratio. Include the endpoints of
the constant-floor run and the last extra row.

The ratio \(H=2N^2\) with \(N=64\) would
require even \(h=16\), outside the prescribed
family. Use \(h=15\) for its full panel at
\(H=N^2\), then \(N=128,512\) at the exact
ratio by explicit Newton sampling on the
chosen rows. At widths below 32 compare
the measured ranks directly to the upper
bound, without presupposing the two-origin
construction.

## Results

The ternary substitution removes the real
interval at the cost of a residue weight.
The unweighted version uses complete binomial
moments of degrees five and nine with parity
dispatch, or second moments at a larger
modulus. A linear summary of the whole twisted
series needs exponentially many states.
After combining the four calibration outputs,
we can calculate the **exact binary rank** of
every nontrivial combination as the vertical
origin varies. These bounds leave the one
required origin open.

A direct calculation halves the floor calls
for the same three two-bit outputs. At depth
23 its three-repeat CPU median was 23.246 ms,
against 45.394 ms for the earlier split.
The number of required prefixes remains
exponential.

## Complete periods for the two high bits

Write \(B_j(z)=\binom zj\bmod2\), allowing
signed integers and dyadic arguments by Lucas's
rule. In this note \(B_j(z)\) with an argument
denotes a function. The two branch corrections
\(B_2,B_3\) without arguments are the quantities
from the [previous calculation](prime_norm_half_lottery_primitives.md).
Bit sums are over the binary field. The notation
\(\lfloor v/P\rfloor\) on a dyadic input strips
the low residue modulo a power of two \(P\).
Recall
\[
 \begin{split}
 P_h&=\bigoplus_{0\le t<K}\lfloor(v(t)+U/2)/U\rfloor\bmod4,\\
 R_h&=\bigoplus_{0\le t<K}\lfloor v(t)/(4U)\rfloor\bmod4,\\
 C_h&=\bigoplus_{0\le t<U}
  \left(\lfloor(z+2)/4\rfloor\mathbin{\oplus}
        \lfloor(z+5)/4\rfloor\right)\bmod4,\quad z=\lfloor v(t)/U\rfloor,\\
 P_{h+2}&=2\mathbin{\oplus}C_h\mathbin{\oplus}R_h .
 \end{split}
\]
All two-bit words are written as integers,
low bit first in the formulas. In particular
\(P_h=(B_2,B_2+B_3)\).

### Tripling the input

Put \(s=3t,\ w(s)=v(s/3)\). The conic becomes
\[
  C(s)=s-4s^2=B(w(s)),\qquad B(y)=48y^2+57y+17 .
\]
Both polynomials permute every dyadic precision
by odd divided differences. Here \(C,B\) are
ordinary integer polynomials, distinct from the
indexed masks. The accepted inputs are exactly
the multiples of three in \([0,Q)\), the last
being \(Q-2\). For \(r=w(s)\bmod Q\) the
quotient \(Z=\lfloor w(s)/Q\rfloor\) satisfies
\[
 Z=\frac{C(s)-B(r)}Q
   =\left\lfloor\frac{C(s)}Q\right\rfloor-
    \left\lfloor\frac{B(r)}Q\right\rfloor\bmod8 .               \tag{1}
\]
This uses \(B'(r)=1\bmod8\) and the identical
low residues. Thus \(R_h\) is the XOR of
\(\lfloor Z/2\rfloor\bmod4\) on the selected
class. Equation (1) removes all high lifts.
The second floor still needs the pairing
between the two low permutations.

For either high bit set \(D=4,8,\ P=DU\) and
\(f(s)=\lfloor w(s)/P\rfloor\bmod2\). Over
\(\mathbb F_4\) take \(\omega^2+\omega+1=0\).
Then \(1_{3\mid s}=1+\operatorname{Tr}(\omega^s)\)
with trace to the binary field. Here is a
version at an enlarged complete period using
only a first carry with the order-three weight.
Write \(l(s)=\lfloor w(s)/P\rfloor\) and
\(e(s)=1_{3\nmid s+P}\). Define
\[
 J(a)=\sum_{s=a}^{a+P-1}
         \left(B_2(l(s))+e(s)f(s)\right).
\]
The required bit is
\[
                 J(0)+J(Q)+\sum_{s<Q} e(s+P).                 \tag{2}
\]
In fact \(w'=1\bmod8\), hence \(l(s+P)=l(s)+1\bmod4\).
The two complete periods differ only on their
ends. The second moment contributes \(f(s)\)
there. The first carry contributes
\((e(s)+e(s+P))f(s)+e(s+P)\), and the coefficient
in parentheses is \(1_{3\nmid s}\).
On the original input \(v'=3\bmod4\), so one
can instead take two **unweighted** complete
second moments of \(\lfloor v/P\rfloor\) starting
at 0 and \(K\). Their sum is the desired bit
plus one, since \(B_2(d-1)+B_2(d)=1+B_1(d)\)
and \(K\) is odd.

### Returning to width U

Let \(t=(s+K)\bmod U,\ 0\le s<U\),
\(e=t\bmod2=1-s\bmod2\). Then
\(s+1/3=t+U(1_{t<K}-2/3)\). Taylor expansion,
\(v'(t)=11+8t\bmod16\) and \(16\mid U\) give
\[
 z'=\lfloor v(s+1/3)/U\rfloor+2
           =z+(11+8e)1_{t<K}\pmod{16}.                         \tag{3}
\]
The following masks are written as sums of
the \(B_i\) at their argument.
\[
 \begin{aligned}
 F_4&=B_5+B_4+B_2+B_1,\\
 F_{8,e}&=B_9+B_8+B_6+B_5+B_3+B_1+e(B_2+B_1).
 \end{aligned}
\]
For each residue \(z\bmod16\), the difference
of these masks under \(z\mapsto z+11+8e\)
is \(B_4(z),B_8(z)\), respectively. This is
a finite identity, checked for all 32 inputs
in the replay. Equivalently expand each shifted
term by Vandermonde's formula. Hence the two
whole sums on \(z,z'\) give the two bits of
\(R_h\), including the endpoint \(K-1\).
To remove the parity tag put \(L=B_9+B_{10}\).
The change of \(L\) on adding eight is
\(B_1+B_2\). Evaluate \(L\) at the old argument
and at the argument with its input advanced
by \(U\) and its output reduced by 11. Their
sum is precisely the parity-dependent term.

### Degree cost after taking the aggregate

A binary word on a dyadic period has Newton
degree equal to the largest \(i\) with a
nonzero coefficient of \(B_i\). Its translates
span dimension one more than that degree.
Indeed a unit difference lowers positive
degree by exactly one, by Vandermonde, and
vanishes on constants. A compatible dyadic
permutation preserves the degree and leading
term. Its \(i\)-th bit is that bit of the input
plus a function of strictly lower bits. The
lower-bit functions have weighted degree at
most \(2^i-1\), assigning bit \(j\) weight
\(2^j\). Products of distinct input bits give
the Newton basis by Lucas's rule.

Translate the input by an integer \(a\), reading
\(v(a+t)\) on the entire dyadic cycle. The bit
with \(P=DU\) has degree \(DU\), retained by
the sum of the odd number \(K\) of translates.
At width \(U\) a whole period of a height mask
of degree \(l\) has degree at most
\[
                  lU-(U-1) .
\]
The initial degree is at most \(lU\) by Lucas.
A length-\(U\) sum along any fixed odd stride
is a difference of order \(U-1\), since
\(1+X+\cdots+X^{U-1}=(1+X)^{U-1}\) in
characteristic two. A tag on the parity of
the argument adds at most one degree. If
tagged instead by the summation index, split
the two progressions of step two, losing
\(U-2\) degrees. Therefore a fixed XOR of
such periods valid for **all input phases**
needs degree at least \(D+1\). The two formulas
in (3) attain it, with the parity tag for
degree nine. After an input translation by
\(a\), use \(e=(a+t)\bmod2\) in both aligned
periods, since this is the parity controlling
the derivative. At width \(P\) the same argument
requires at least degree two, attained above.
This bound concerns aggregate identities with
fixed periods, strides, offsets and masks.

For just the two periods (3), with no parity
tag and only the extra translations by integer
multiples of \(U\), degree ten is necessary
for the **pointwise** upper bit. On the two
sides of the cut the difference identifies
a primitive under \(z\mapsto z+11+8e\),
unique up to a constant since the shift is
odd. The two primitives for \(e=0,1\) differ
by \(B_2+B_1\) up to a constant. In any
untagged combination of the allowed translations,
switching \(e\) shifts each argument by zero
or eight, losing at least eight degrees.
Thus degree below ten fails. This uses all
64 combinations of side, parity and \(z\bmod16\).
They already occur at \(h=11,13,15\). At the
physical depths apply the [interval completion](prime_norm_half_lottery_unpaired.md)
to \(v\) modulo \(16U\), on one parity class.
Its derivative difference has valuation three
plus the input-gap valuation, by the derivative
of \(g\) at arguments differing by twice that
gap. Restricting parity costs one further
stationary bit. Each cell has main count at
least \(U/100\) and error below
\(2^{20}(h+4)^2\sqrt U\) by the same completion
and rescaling. The real cut cannot supply a
missing cell there.

## Linear summaries of the order-three weights

Let \(u=w^{-1}\). At a dyadic width \(p\)
give the output residue \(y\) the mass
\[
       \mu_p(y)=\frac{1+\omega}{1+\omega^p}
                      \omega^{u(y)\bmod p}\in\mathbb F_4 .
\]
The mass sums to one. The two lifts of \(y\)
pull back to the two lifts of \(u(y)\), so
their masses sum to \(\mu_p(y)\). It follows that
\[
             G(X)=\sum_{y<p}\mu_p(y)(1+X)^y\bmod X^p
\]
defines one consistent infinite series. For
\(W(p)=\sum_{s<p}\omega^s B_1(\lfloor w(s)/p\rfloor)\)
we have
\[
             [X^p]G=\frac{(1+\omega)W(p)+\omega^p}{1+\omega^p}.
                                                                    \tag{4}
\]
Indeed take precision \(2p\). The coefficient
sums the masses in the upper half. The lift
from \(s\) contributes if the carry bit is
one and the lift from \(s+p\) contributes if
it is zero. Summing the geometric constant
term gives (4). This isolates a twisted first
carry of (2) in one coefficient.

### The digit split

Write \(p=HN\) with dyadic factors, \(y=r+Hj\)
for \(r<H,\ j<N\). Splitting coefficients of
\(G\) in the same way amounts to left and
right multiplication of the mass matrix by
invertible triangular binary Pascal matrices.
This follows from
\(B_{i+Hk}(r+Hj)=B_i(r)B_k(j)\).
The two matrices have identical rank over
\(\mathbb F_4\). For \(H\ge N\), up to a nonzero
scalar depending on \(r\), each row is
\[
        \eta^{(a_r j+b_r)\bmod N},\qquad
        \eta=\omega^H,\quad
        a_r=u'(r)\bmod N,\quad b_r=\lfloor u(r)/H\rfloor\bmod N .
                                                                    \tag{5}
\]
Here \(u'=(96r+57)/(1-8u)\), and the difference
of two derivatives has valuation three plus
the input-gap valuation. The numerator change
has valuation five plus that valuation and
the denominator change has exactly three
extra bits. So every slope one modulo eight
occurs. For fixed slope, different offsets
give independent rows. After permuting columns
they are translates of the geometric vector,
whose sum is nonzero. Its polynomial is a
unit modulo \(X^N-1=(X+1)^N\).

### Square split, even with arbitrary offsets

Select one row for each of the \(N/8\) slopes.
For its polynomial \(F(X)\), use
\(F(X)F(X^{-1})\) in the cyclic ring, with no
conjugation of coefficients. Up to nonzero
scalars the original polynomial is a monomial
times \(1/(1+\eta X^{a^{-1}})\). Multiplying
removes the monomial and gives
\[
               (1+X^{a^{-1}}+X^{-a^{-1}})^{-1}.
\]
At position \(j\) this equals zero precisely
when \((aj\bmod N)\bmod3=-N\bmod3\), and one
otherwise. At slope one this solves the
three-term recurrence with a unit impulse
at zero. Substitution gives the other slopes.
Restrict to \(j=3\bmod8\). With \(l=N/8\)
the zero positions \(3+8t\) have \(t=-l\bmod3\).
For \(l=2,4\bmod6\) their count is odd, and
so is the weight on this coset. The units one
modulo eight form a cyclic group of order
\(l\) generated by 9, since
\(\nu_2(9^{2^i}-1)=i+3\). The selected rows
are its translates of an odd-weight word,
hence independent. If the original rank is
\(r_*\), all the products are spanned by
\(r_*\) diagonal products and the symmetrized
cross products of a basis. Thus
\[
                       r_*(r_*+1)/2\ge N/8 .
\]
This bound is insensitive to every intercept.

### Unequal split on the actual graph

Take \(N\ge16,\ H\ge N^2/8\). There are at
least \(N/5\) distinct offsets at one fixed
slope by a collision count. An equal-slope
gap \(l\) must be divisible by \(N/8\).
The divided difference of \(u\) across it is
\[
       \frac{96r+48l+57}{1-4(u(r+l)+u(r))}.
\]
As \(r\) varies by a nonzero gap \(z\), the
denominator difference has valuation
\(3+\nu_2 z\), since both divided differences
of \(u\) are one modulo four. The numerator
change has two more bits. Thus
\(u(r+l)-u(r)\) on \(0\le r<H\) fills one
coset of step \(S=8\cdot2^{\nu_2 l}\) modulo
\(HN\), with exact multiplicity \(S/N\).
Equal offsets require circular distance below
\(H\). For \(S\le2H\) this leaves at most
\(2H/N\) choices. The only larger case is
\(l=H/2,\ S=4H\), with at most one coset
point and only half the starts, giving the
same bound. Counting both gap signs gives
fewer than \(H+32H^2/N^2\) ordered collisions.
Cauchy–Schwarz and the \(N/8\) slopes give
the stated result.

A constructive argument improves it. Write
\(L=H/N\), and choose \(r_0<L\) with
\(u'(r_0)=1+NE\) for a dyadic integer \(E\).
Choose \(E\) odd when \(L\ge N/4\), possible
by the derivative census. Put \(r=r_0+Lt\)
for \(0\le t<N\). The quadratic coefficient
is \(4C=(48+4u'^2)/(1-8u)\), \(C\) odd.
The cubic coefficient has valuation five,
and order \(i\) has valuation at least
\(2(i-1)\) by the implicit quadratic recursion.
Modulo \(HN\) the cubic vanishes except at
\(L=N/8\), where it contributes \(HN t/2\)
by parity. Absorb that contribution in \(E\).
With \(\beta=(u(r_0)\bmod H)/H\) the offsets
are therefore
\[
       b_0+Et+\lfloor\beta+t/N+(4CL/N)t^2\rfloor\bmod N.
\]
Only the residue of \(C\) to the needed
precision is used in this ordinary floor.
At \(L=N/8\) choose one class \(t=\epsilon\bmod4\)
making \(E+C\epsilon\) odd. Within this class
the polynomial difference has valuation
\(\nu_2(t-t')\) because its multiplier is
\(E+C(t+t')/2\). The half-integral fractional
part is fixed, so the remaining floor changes
by at most one, insufficient for a collision.
At larger \(L\) take all even \(t\) and use
the odd multiplier \(E+(4CL/N)(t+t')\).
This proves rank at least \(N/4\) at the
smallest split and \(N/2\) at larger ones.

For the coefficient list of length \(2P=2^l\)
in (4) choose \(N=2^{\lfloor(l+3)/3\rfloor}\).
For \(P=4U,8U\) respectively the resulting
lower exponents are 36,910,332 and 36,910,333
on the first packet, 55,365,338 and 55,365,339
on the other. A digit-by-digit linear system
for the whole series has to factor this matrix
through its intermediate state space, so its
dimension grows exponentially. In particular
the series cannot have a fixed finite system
of binary coefficient sections. The calculation
of an isolated coefficient has a different
requirement.

## Exact ranks after combining the original outputs

Here the origin is the vertical input window
of the two original branches at the prescribed
target. Translate it to
\([-M/2-c,M/2-c)\), with \(M=2^h=Q\).
Keep every weight evaluated at its original
argument, including both cuts. Let
\[
 \mathcal A(c)=(A_2,A_3,A_4+B_2,A_5+B_3)(c).
\]
For any nonzero linear combination let \(d\)
be the last participating position, numbered
from one. Put \(8M=HN,\ H=2N^2\). At both
physical depths this holds with \(N=2^{36910333}\)
or \(2^{55365339}\). The binary matrix with
low row \(l<H\), high column \(j<N\) and that
combination at \(c=l+Hj\) has rank **exactly**
\[
                             dN/8+1 .                           \tag{6}
\]

### Upper bound

Write \(f=g^{-1}\) in the original conic
coordinates and \(s=N/8=M/H\). Increasing
\(c\) by one inserts \(y=-M/2-1-c\) and removes
\(y+M\). Put
\[
 f(y)-1=r+Mn,\quad 0\le r<M,\quad D=-(1+4r)n .
\]
The [pointwise mask](prime_norm_half_lottery_primitives.md)
at the inserted point has
\(X=(1+4r)D+2r+4\bmod8\), and the removed point
has \(X-(1+4r)\). This follows directly from
\(g'(1+r)=1+4r\bmod8\) and (1) of that note.
The correct phase \(2r+4\) matters. The two
odd corrections are gated by \(r\bmod2\)
and by the cut \(r<(M-2)/3\).

For fixed \(l\) and varying \(j\), \(f(y)\)
is affine with odd slope in increments of
\(H\) modulo \(8M\), by Taylor expansion.
Thus \(r\bmod4\) is fixed. In the main
coordinate of position \(d\), the change of
\(B_{d+1}(X+1)\) under the odd increment has
degree \(d\) in \(n\), with leading coefficient
one. As a function of \(j\) this has degree
\(ds\) with the same leading coefficient.
Indeed \(n\) strips \(\log_2 s\) digits from
an affine dyadic permutation of the high
index. The odd corrections change with degree
at most two in \(n\), with the gate of period
\(s\) contributing at most \(s-1\) more. They
only enter positions three and four, hence
cannot touch the leading term. All single-step
differences therefore have degree \(ds\) in
the high column, including low-row wraps,
which merely translate \(j\).

The high-column difference of a row of absolute
answers sums \(H\) consecutive single-step
differences. Their leading terms cancel.
This gives degree at most \(ds-1\) for the
high-column difference, hence at most \(ds\)
for the row. All rows lie in the same space
of dimension \(ds+1\).

### Matching lower bound

For odd \(c\) the new \(y\) is even, \(f(y)\)
is odd, and \(r\) is even, so both correction
changes vanish exactly. The four main jumps
are \(B_i(-n+\gamma),\ i=1,\ldots,4\), with
\(\gamma=2r+4\bmod8\).

The derivative difference of \(f\) has valuation
two plus the input-gap valuation by the
[implicit derivative identity](prime_norm_half_lottery_sections.md).
Choose \(0<y_0<N/2\) with
\(f'(y_0)=1+N\bmod2N\). The derivative census
gives exactly one such class. It is even by
reduction modulo eight. At zero we have
\(f(0)=3\bmod4\) and
\(\nu_2(f'(0)-1)=3\), so the chosen representative
is nonzero when \(N\ge32\). The same derivative
condition holds at \(y_0+N\), and
\[
             f(y_0+N)-f(y_0)=N+N^2\bmod H .
\]
The quadratic coefficient is even and higher
terms vanish at this precision.

For \(r_*=y_0\) or \(y_0+N\) use low vertical
inputs \(y_t=r_*+2Nt,\ 0\le t<N\). They
all have derivative one modulo \(N\).
Write \(f'(r_*)=1+NE\), \(E\) odd,
\(c_2=f''(r_*)/2\) even and
\(\beta=(f(r_*)\bmod H)/H\). Their high
intercepts are
\[
 \left\lfloor f(y_t)/H\right\rfloor
   = b_0+Et+2c_2t^2+\lfloor\beta+t/N\rfloor\bmod N .
\]
The higher terms vanish modulo \(HN\) by
the Taylor coefficient bounds. The two
possible \(\beta\)'s differ by \(1/2+1/(2N)\)
modulo one. They cannot both have the step
at exactly \(t=N/2\). Thus one choice admits
\(N/2+1\) consecutive \(t\)'s with constant
last floor. The polynomial part is a dyadic
permutation because its difference multiplier
is odd. Its first \(N/2\) values are distinct
modulo \(N/2\) and the last differs from the
first by \(N/2\bmod N\).

For these low inputs the phase \(\gamma\) is
constant. The high columns, after a common
reversal and translation, are translates of
one word of degree \(ds\), with precisely those
intercepts. To see that they span the full
\(ds+1\) dimensions, write the translation
operator as \(1+Z\). A degree-\(ds\) word
has annihilator \(Z^{ds+1}\). The first
\(N/2\) selected powers form a basis modulo
\(Z^{N/2}\) by their distinct residues, since
\((1+Z)^{N/2}=1+Z^{N/2}\). Adding the last
power supplies \(Z^{N/2}\) modulo \(Z^{N/2+1}\).
Project onto the shorter quotient if necessary.
Finally the low rows corresponding to \(y_t\)
are \(H-1-y_t<H-1\), as \(H\mid M/2\).
Each selected difference is the sum of two
actual rows of absolute answers, with no
column carry. This proves (6).

This is a bound on representing many vertical
starts by a common linear factorization. In
particular all four outputs retain large ranks
after the odd corrections and their cancellations.
The required \(c=0\) scalar could still have
a separate formula.

## Shorter scalar calculation on the original interval

Take stride \(b=m\) for \(R_h\) and \(b=m/2\)
for \(P_h\). Put \(n=4b,\ W=nb\), adding
an output offset \(c=0,W/2\) respectively.
At \(t=r+bi,\ 0\le r<b\), we need the
low two bits of \(\lfloor(v(t)+c)/W\rfloor\).
The quadratic Taylor coefficient is
\(4/(16g(-2r)+3)^3=12\bmod64\).
The cubic has valuation at least seven and
higher terms vanish at the precision below,
including on the half step. Indeed in the
implicit equation for \(v\) the coefficient
of the square is 48 and the linear derivative
is odd. After degree two each new coefficient
is a convolution with this extra factor 48.
Thus
\[
 \begin{split}
 L_r&=\lceil(K-r)/b\rceil,\qquad
 a=v'(r)+3n,\quad B=\lfloor(v(r)+c)/b\rfloor,\\
 \left\lfloor\frac{v(r+bi)+c}{W}\right\rfloor
    &=\left\lfloor\frac{ai+B}n\right\rfloor+
                    2\binom i2\bmod4,\quad 0\le i<L_r .       \tag{7}
 \end{split}
\]
This uses \(3(i^2-i)=6\binom i2\). The
correction toggles only the high bit and
has total parity \(\binom{L_r}3\).
The two ordinary floor calls have moduli
\(n,2n\) on the same interval. On the larger
stride one can also recover \(P_h\) from
moduli \(m,2m\), offset \(B+m/2\), since
the whole quadratic is then a multiple of four.
The two parts of \(C_h\) each use the same
pair of floors as (7), at length \(m\) and
with offset increased by \(2m\) or \(5m\).
The two extra top-bit corrections cancel.
Thus the matched triple costs **\(8m\) floors**
in place of \(16m\).

### Setup and the shared partial descent

Use the [rotation](prime_norm_half_lottery_lifts.py)
at precision \(64b^2\) on the limiting conic.
Start at horizontal coordinate zero, taking
every second point until \(b/2\) have been used.
The horizontal argument of the old rotation is
\(-x=2t\) here. The rotation visits the dyadic
classes in a single cycle at every precision.
Consequently these points give each class
of \(t\bmod b/2\) once. Compute \(v(t)\) from
the ordinate and
\(d=(1-24t)/(16g(-2t)+3)\bmod32b\).
The second point, at \(t+b/2\), has value
\(v(t)+d b/2+3b^2\bmod16b^2\) and derivative
\(d+12b\bmod16b\). To recenter from \(t=r+jb\)
use \(v(t)-djb+12b^2j^2\) and \(d-24bj\).
These give the parameters of (7), with equal
slopes modulo \(n\). There is one initial
root lift, a linear number of rotation steps,
and one slope inversion per pair.

For an optional joint descent on an arbitrary
clipped length \(l\), let \(y_i=\lfloor(ai+B)/n\rfloor\).
Keep the three binary sums \(S=\sum y_i\),
\(T=\sum\binom{y_i}2,\ V=\sum i y_i\).
Write \(a=qn+r,\ B=pn+s,\ rl+s=n l'+s'\)
with least nonnegative remainders. The child
is the progression of length \(l'\), denominator
\(r\), slope \(n\), intercept \(s'\).
An empty child gives three zeros. For the part
with slope \(r\) and intercept \(s\) recover
\[
 S_0=S',\qquad T_0=(l'-1)S'+V',\qquad
 V_0=(l-1)S'+T' .
\]
For threshold \(l'-j\), the indices meeting it
are a final segment of length
\(\lfloor(nj+s')/r\rfloor\), giving these three
identities by counting and summing the indices.
Restore the integer part \(qi+p\) by
\[
 \begin{aligned}
 S&=S_0+q\binom l2+pl,\\
 T&=T_0+qV_0+pS_0+q\binom l3+
               \left(\binom q2+pq\right)\binom l2+\binom p2l,\\
 V&=V_0+(q+p)\binom l2 .
 \end{aligned}
\]
These follow from Vandermonde and
\(i^2=i\bmod2\). The pair shares slope
divisions, dropping an interval when empty.
It spends two additional divisions per active
interval and level. The ordinary control uses
three divisions per level per floor in the
instrumented loop. Timings below use uninstrumented
ordinary floors. The smaller division count
did not give a measured win at this size.

## Reproduction and measurements

Run the [offline replay](prime_norm_half_lottery_thirds.py)
on one low-priority Apple M4 thread.

~~~sh
/usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_thirds.py
~~~

The original two branches confirmed \(P_h\)
and \(P_{h+2}\) at every odd \(5\le h\le15\).
The \(R_h\) outputs were \(3,1,0,0,3,0\).
The two displaced periods gave the same
21,840 individual masked points. Ignoring
the parity tag changed 3,651 and dropping
the additive offset changed 19,123. Of
43,680 quadratic lifts, the first marginal
alone gave 32,817 wrong high pairs. Omitting
the ternary weight failed at four of six
depths, deleting the last selected term at
three. Both larger-period formulas agreed
on all 12 bits. The translated tests covered
130,944 cyclic windows and 70 degree checks.
Independent prime-researcher calculations
also reproduced the first four residuals.

For (4) the replay compared 14 coefficients
with the direct twisted sums and the two-lift
identity. On square splits \(N=16,32,\ldots,512\)
the ranks on masses and Pascal coefficients
were \(14,27,60,125,254,511\). All 18 sets
of selected slopes with three intercept choices
passed, with 4,032 individual autocorrelations.
The unequal splits checked 1,668 gaps on
3,166,880 starting positions, 56 separate
slope ranks and 196 explicitly selected offsets.
At \(N=64,\ H=512,1024,2048,4096\) the largest
numbers of distinct offsets on one slope were
44, 59, 64, 64. The full ranks were all 64.

The original and inverse weights agreed on
349,184 translated window differences using
the two branch tables and an independent
conic permutation. At phase zero the original
six sums also matched the earlier reader.
Omitting \(\gamma\) changed 87,296 odd-origin
differences. All 75 projected tables at
\(h=7,9,11,13,15\) had rank \(dN/8+1\).
At the physical aspect ratio, the extra tests
used \(N=32,128,512\), initial points
14, 6, 166 and floor-step positions 28,
114, 471. The 17, 65 and 257 explicitly
selected offsets verified the sharp ranks.
Only the 32 case of these three needed a
full branch table. The proof of equality
above uses the exact physical aspect ratio.

The short reader agreed through \(h=23\)
with the prior split and the correction bits
from the earlier shared algorithm through
25. Direct Newton lifting checked 29,124
terms across 378 rows. Ignoring the bend in
(7) changed 14,310 terms. The three-sum
recursion passed 27,760 additional signed
interval pairs including zero lengths.

| Computation at depth 23 | Median CPU ms, three runs |
|---|---:|
| Previous \(P_h,C_h,R_h\) | 45.394 |
| Matched triple with one rotation | 23.246 |
| \(P_h\), two ordinary floors per original class | 10.026 |
| \(P_h\), half stride, ordinary | 4.377 |
| \(P_h\), half stride, shared | 4.646 |
| \(R_h\), ordinary | 7.965 |
| \(R_h\), shared | 10.063 |

The first two earlier matched comparisons were
42.066 versus 22.426 and 43.821 versus 22.060 ms.
The third was 46.196 versus 24.805 ms. All
include root setup and row generation, with
imports complete. For \(P_h\) the 512 pairs
used 50,355 ordinary or 20,905 shared divisions.
For \(R_h\) the 1,024 pairs used 95,550 or
40,131. The final replay used 1.78 CPU seconds,
1.81 wall seconds. Eight runs used **9.70 CPU
seconds**, 10.08 summed wall seconds and
135,086,080 bytes peak RSS. Independent
in-memory controls were untimed. No accelerator
or cloud use.

## Discovery accounting

The separate \(P_h\) computation still visits
\(2^{55365496}\) or \(2^{83048005}\) pairs,
and \(R_h\) and the joint triple each take
twice that. These calculations concern two
corrections and their recurrence. The previous
[six-moment calculation](prime_norm_half_lottery_primitives.md)
already includes both corrections in its
\(m/2\) paired descents. The measured saving on
this diagnostic gives no end-to-end improvement
or observed prime enrichment.

Keep the two independent [draws](prime_norm_half_lottery_runs.md)
of 1,024 by 32,767 positions, possible overlap,
conditions at two and three, zero prior exclusions
and the [screen through \(2^{22}+1\)](prime_norm_half_lottery_sharing.md).
Charge prime generation, reductions, 2,048 starts
per prime and all strikes. Under Dirichlet GRH
the supply per slope and position exceeds
\(2^{221461753}\) or \(2^{166096735}\) proof-eligible
prime starts. The [cost model](prime_norm_half_lottery_strands.md)
charges 110,730,897 or 83,048,388 input bytes,
10,800 seconds setup, four .001-second actions per
position, a 4,194,176-byte bitmap, selection,
output and 75 reserve days. Deterministic proof
and independent signed replay each use 553,654,609
or 498,289,591 squares plus 996,578,221 or
830,483,167 linear steps at .0066899224 and
0–.001 T4 seconds respectively. The conditional
.52667404 and .52470821 floors need acquisition,
including screening, calibration, final labels,
retries and handoff, within 15,375,589–17,368,916
or 16,448,608–18,109,703 seconds. Neither method
fits those budgets.

The [direct model](prime_near_precision.md)
gives **139,017–159,354 years for 50%** at pilot
prices on one M4 thread and one T4 with independent
final survivors, proof and replay. The December
20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
checks apply. The $150,000 award requires a
distinct prime of at least 100 million decimal
digits, earliest verifiable UTC proof, deterministic
verification, public reproducible methods and
code, hardware and timing records, unrestricted
redistribution, independent checking and publication
after EFF-approved refereed review. No discovery.

## Next decisive experiment

The large ranks concern complete coefficient
lists and vertical shifts. At the required single
origin in (4), try extracting the coefficients
at \(2^k\) only. For these coefficients the
first \(k\) low binary indices are zero.
In the mass representation this operation
sums the low output residues, permitting
cancellations across different intercepts.
Derive the exact folded mass after this sum
for the real permutation and order-three
weight. Compare with (1) and both displaced
moments. Test whether summing the intercepts
first leads to a closed recursion at growing
precision. Include all starting values and
the cost of the remaining untwisted terms in
(2).
