# One low-address section in an Artin–Schreier basis

## Protocol · 2026-12-19

Use the cubic \(U=Y(1+Y)^2\) of the
[translated spectral sum](quadratic_line_radius_strip_singular_grid_cmrootcut.md).
Try replacing its additive bands by powers of \(U\).
Take
\[
 \Lambda=Y+U\sum_{a\ge1}((1+Y)/Y)^{2^a},\qquad
 \Lambda^2+U\Lambda=1+U^2 .
\]
Predict that in a low-zero section at \(J=2^k\)
only coefficient classes zero and \(2^j-1\) for
\(1\le j\le k\) in this basis contribute. Check this
on the actual translated root traces. The new cutoff
will differ from truncation in the additive variable.
Include its complementary tail before comparing to the
signed group answer. Compare with omission of the
tail, the correction to \(Y\), or the cyclic wrap.
Use small odd lengths 5 and 7, then 11 and 13, on
every odd high coordinate at dyadic widths through
64. Compare a short prefix against direct closed
walks as a separate control.

Try computing the inner coefficients as residues of
partial spectral sums over intervals of root indices.
Require equality with direct triangular inversion
and exact reconstruction at every tested digit.
Check the filters individually, including the empty
interval and the last exponent of a block. Combine
all low bands in one section and compare its final
weight with a folded pair of cubic states. Test the
short period on further addresses beyond two full
cycles without constructing the group ring at those
widths. Price the alternate length 332981293, counting
construction of the partial sums, state and final
reads. No production powers, large arrays, fitted
model, candidate testing or accelerator.

## Combining a complete interval of inner degrees

Put \(Y=1+z,\ U=Yz^2=Y^3+Y\). All series are binary.
For a dyadic width \(D=2^e\) work modulo \(z^D=Y^D+1\).
Use the [normalized spectral pairs](quadratic_line_radius_strip_singular_grid_cmslope.md)
at odd length \(n\), writing
\[
 W_i=z^n\operatorname{Tr}_{4/2}\big((Y^{-i}\gamma_i)^n\big),
 \qquad F=\operatorname{tr}(\mathcal A^n)=\sum_{i\ge0}U^{ni}W_i.
\]
We compute the contribution from **all** inner degrees
below \(J=2^k\) in the \(U\)-basis, for an address \(r=JH\),
\(H\) odd, \(1\le k<e\). Write \(B=D/J=2^b\).
The cutoff is made on \(W_i\), including its initial \(z^n\).
An initial rowwise cutoff gives two arrays of \(n+1,n\)
bits. The stronger **absolute block cutoff** below gives
two \(n\)-bit arrays from just two prefix parities at
each of \(n\) cuts of the actual characteristic
determinant. Both sets of arrays are independent of \(H,B\).

Define the convergent \(z\)-adic series
\[
 C=\sum_{a\ge1}(z/Y)^{2^a},\qquad \Lambda=Y+UC .
\]
Indeed \(C^2+C=z^2/Y^2\), so
\(\Lambda^2+U\Lambda=Y^4+z^6=1+U^2\).
Also \(\Lambda=1+z+O(z^4)\). Every binary series
has a unique expansion
\[
                   W_i=P_i(U)+\Lambda Q_i(U).
\]
The two successive basis elements \(U^j,(1+\Lambda)U^j\)
have respective orders \(2j,2j+1\) with leading one.
Thus truncation of both coordinates below degree \(J\)
retains exactly \(2J\) digits of information. Higher
additive digits of these truncated polynomials are fixed
by the basis.

Use the [translated period](quadratic_line_radius_strip_singular_grid_cmrootcut.md)
\(W_{i+J}=W_i\bmod z^{2J}\).
Write \(\widehat W_i=P_i^{<J}+\Lambda Q_i^{<J}\).
The sum of all truncated inputs and the remaining tail are
\[
 \begin{aligned}
 F_{<J}&=\frac{P(U)+\Lambda Q(U)}{1+U^{nJ}},\\
 P&=\sum_{i<J} U^{ni}P_i^{<J},\qquad
 Q=\sum_{i<J} U^{ni}Q_i^{<J},\\
 F&=F_{<J}+\sum_{i\ge0}U^{ni}(W_i+\widehat W_{i\bmod J}).
 \end{aligned}                                                     \tag{1}
\]
One may obtain (1) by summing adjacent dyadic blocks:
for a cutoff \(2J\) the previous numerator is repeated
twice, with multipliers \(1,U^{nJ}\), and the new block
starts at inner degree \(J\). Dividing by
\(1+U^{2nJ}\) cancels the old repetition factor.
Consequently no intermediate band boundary needs to be
retained. The remainder in (1) starts at order at least
\(2J\) and can affect the actual answer.

## The sparse section

Let \({\cal C}_J\) keep only powers of \(Y\) divisible
by \(J\) and divide their exponents by \(J\), writing
\(T\) for the new variable and \(u=T^3+T\). This is well
defined with the cyclic periods \(D,B\). For any
integer \(m\), \(U^m\) contains only \(Y\)-exponents of
parity \(m\), since \(U=Y(1+Y)^2\). Thus by successive
even sections,
\[
 {\cal C}_J(U^m)=[J\mid m]u^{m/J}.
\]
For negative exponents this reasoning takes place first
in the Laurent field in \(z\). Its even section is the
unique decomposition \(f=a^2+Yb_1^2\mapsto a\) with
the output variable renamed. It agrees with the
polynomial operation and descends to each compatible
finite precision on integral series. The only negative
powers introduced below are strictly greater than
\(-J\), so none contributes.

Iterate \(\Lambda=U^{-1}+U+U^{-1}\Lambda^2\) to obtain
\[
 \Lambda=\sum_{j=1}^k U^{1-2^j}+(k\bmod2)U
                              +U^{1-J}\Lambda^J .
\]
With subscripts now denoting coefficients of the *summed*
polynomials \(P,Q\) in (1), put
\[
 \begin{aligned}
 P_*&=\sum_{q=0}^n u^q
       \left(P_{qJ}+\sum_{j=1}^{k-1}Q_{qJ+2^j-1}\right),\\
 Q_*&=\sum_{q=0}^{n-1}u^q Q_{qJ+J-1}.
 \end{aligned}
\]
The degree of both \(P,Q\) is at most \((n+1)J-n-1\).
It follows exactly that
\[
 \boxed{{\cal C}_J F_{<J} =
   \frac{P_*+(1+\Lambda(T)+(k\bmod2)u)Q_*}{1+u^n}.}          \tag{2}
\]
In particular only \(k+1\) residue classes occur for
each input row across the two coordinates. The same
two arrays serve every start, signed shift and lag at
the given \(J,n\) when the address has this valuation.

## Constructing the two arrays from the determinant

For a Laurent series define
\(\mathcal R(f)=[z^{-1}]f/Y\). This functional is
preserved by the even section. Indeed
\(\mathcal R(a^2+Yb_1^2)=[z^{-1}]a^2/(1+z)\)
is the sum of the negative coefficients of \(a\),
which is \(\mathcal R(a)\).
Thus \(\mathcal R(U^t)=0\) for all integral \(t\):
odd exponents die, even exponents halve and the
constant has zero residue. Also
\(\mathcal R(\Lambda U^t)=[t=-1]\). For even \(t\)
the result is zero since \(\Lambda\) is \(Y\) times
a square. For odd \(t\) use
\(\Lambda U=(\Lambda+1+U)^2\) to replace \(t\)
by \((t-1)/2\). The fixed case is
\(\Lambda/U=z^{-2}+C\), with residue one.
Consequently if \(W=P_0(U)+\Lambda Q_0(U)\),
\[
 \begin{aligned}
 [U^j]Q_0&=[z^{2j+1}]Y^{-j-2}W,\\
 [U^j]P_0&=[z^{2j+1}]Y^{-j-2}(\Lambda+U)W .
 \end{aligned}                                                 \tag{3}
\]
Here the second formula also uses
\((\Lambda+U)\Lambda=1+U^2\).

For a required summed coefficient at index \(l\ge0\)
let \(D_0=1\) for \(Q_l\), \(D_0=\Lambda+U\) for \(P_l\).
The input rows in (1) occupy a *single interval*
\[
 c=\max(0,\lceil(l-J+1)/n\rceil)
       \ \le i\le \min(J-1,\lfloor l/n\rfloor).
\]
Summing (3) with \(j=l-ni\) gives the requested bit as
\[
 [z^{2l+1}]Y^{-l-2}D_0
            \sum_{c\le i<J} z^{(2i+1)n}
                        \operatorname{Tr}_{4/2}(\gamma_i^n).   \tag{4}
\]
The omitted upper test \(ni\le l\) holds automatically
by the leading order. An empty interval contributes zero.

To construct (4) without extracting any individual
spectral roots, take the [actual characteristic
determinant](quadratic_line_radius_strip_singular_grid_cmcycle.md)
\(K(X,z)=\det(1+X\mathcal A)\). At an integer boundary \(a\)
form the formal Laurent polynomial series
\[
 A_a(X,z)=z^{2a^2}X^{-2a} K(X z^{-2a},z),
 \qquad L_a(z)=[X^n]\frac{X\,\partial_X A_a}{A_a}.
\]
By the proved Newton orders, the coefficient at \(X^v\)
has order exactly \(\lceil v^2/2\rceil\) when \(v\ge-2a\),
and is absent otherwise. Thus \(A_a=1\bmod z\).
Products and the quotient at a fixed \(z\)-precision
have finite Laurent support. Factoring the determinant
over the four-element coefficient field gives
\[
         L_a=\sum_{i\ge a}z^{(2i+1-2a)n}
                       \operatorname{Tr}_{4/2}(\gamma_i^n).
\]
Indeed in the logarithmic derivative a root of slope
above \(2a\) expands in positive powers of \(X\).
A slope below \(2a\) contributes only a constant and
negative powers, by factoring out the root times \(X\).
No slope equals \(2a\).

Accordingly compute (4) by XOR of the two expressions
\[
         [z^{2(l-an)+1}]Y^{-l-2}D_0 L_a,\qquad a=c,J,         \tag{5}
\]
taking a negative index as zero. The second boundary
is needed only at the last block \(q=n\). Every
nonnegative coefficient index in (5) is below \(2J\).
At that relative precision only entries
\(|v|<2\sqrt J\) of the normalized determinant can
enter. An implementation must retain enough *absolute*
digits of each original entry before applying its
normalization. The small replay checks this condition
against the available 64 digits, including the unseen
tail by the convex order formula.

## Telescoping the sparse classes to two prefix parities

An independent derivation of the same Laurent derivative
in [the two-cut calculation](quadratic_line_radius_strip_singular_grid_cmcutpair.md)
suggests a better cutoff. Collect **absolute** blocks
of consecutive \(U\)-degrees first. In this section use
the input with \(z^n\) already included and retain the
Artin–Schreier basis. Write
\[
 Z_t=\sum_{tJ\le ni<(t+1)J}U^{ni-tJ}W_i,\qquad
 \pi_J(P+\Lambda Q)=P^{<J}+\Lambda Q^{<J}.
\]
Then \(\pi_J Z_{t+n}=\pi_J Z_t\) by the same
period of \(W_i\) under \(i\mapsto i+J\). Hence
\[
 F^\mathrm{abs}_{<J}=\frac{\sum_{t<n}U^{tJ}\pi_J Z_t}
                            {1+U^{nJ}},\qquad
 F+F^\mathrm{abs}_{<J}=\sum_{t\ge0}U^{tJ}(Z_t+\pi_J Z_t).
\]
This rearrangement changes the retained terms, so
use its own remainder. Put
\[
 a=\lceil tJ/n\rceil,\quad x=na-tJ,\qquad
 R_h=[z^{h-1-2x}]\frac{L_a(z)}{1+z}.
\]
An empty interval or a negative coefficient gives zero.
The upper endpoint of the block starts at additive
order at least \(2J+n\), giving the one-cut identity
\[
                Z_t=Y^{-tJ} z^{2x}L_a \bmod z^{2J}.
\]
The two arrays replacing those of (2) are exactly
\[
 \boxed{
 P_*^{\mathrm{abs}}=\sum_{t<n} R_J u^t,\qquad
 Q_*^{\mathrm{abs}}=\sum_{t<n}
       \left(R_{2J}+(1+(t\bmod2))R_J\right) u^t.}              \tag{6}
\]
Here \(R_h\) refers to the boundary for the current \(t\).

To see this write \(Z_t=P_t+\Lambda Q_t\) locally.
For \(1\le j<k\) the coefficient \([U^{2^j-1}]Q_t\)
in (3) is \(R_{2^{j+1}}+R_{2^j}\), since
\(Y^{-2^j}=1+z^{2^j}\bmod z^{2^{j+1}}\), and
\(Y^{-tJ}\) contributes only its constant there.
Also \([U^0]P_t=[U^0]Q_t=R_2\), using
\(Z_t(0)=0\). Summing telescopes to \(R_J\), even
at \(k=1\). At \(j=k\), the extra multiplier
\(Y^{-tJ}=1+(t\bmod2)z^J\bmod z^{2J}\) gives the
second bit of (6). Every intermediate dyadic section
has canceled. Formula (2) with the new arrays applies
to the entire absolute-block low portion.

## Final trace with no cycle cache

Write \(\langle G\rangle\) for the sum over the poles
of \(1+u^n\), equivalently the constant \(T\)-coordinate
and then the zero \(u\)-coordinate of the
[cubic algebra](quadratic_line_radius_strip_singular_grid_cmcubic.md).
The cyclic \(\Lambda(T)\) is
\[
       T+u\sum_{j=1}^{b-1}(1+T^{-2^j}).
\]
Set \(C_0=T^{-H}(T/(1+T))^B,\ C_1=T^B C_0\) and
\[
 D_w=C_w\sum_{\substack{1\le j<b\\[H+2^j\ge B]=w}}
                       T^{-2^j}\qquad(w=0,1).
\]
In (2) every numerator term after removing the indicated
Laurent shift has degree at most \(3n\). Its polynomial
quotient is therefore constant. Every requested
\((H+2^j)\bmod B\) is odd, so these constants disappear.
The simple-pole formula gives (2) at \(H\) as
\[
 \left\langle C_0\big(P_*+(1+T)Q_*\big)+
     uQ_*\big((k+b-1\bmod2) C_0+D_0+D_1\big)\right\rangle .  \tag{7}
\]
Here \(D_0\) is the unwrapped sum, separate from
the residue filter of (4).

Let \(p\) be the common squaring period. Reduce
\(H-(1+w)B,-B\) modulo \(2^p-1\), obtaining paired
digits \(x_j,y_j\). Reduce the summation indices of
\(D_w\) modulo \(p\) with parity, giving mask bits
\(m_j\). Starting with \(C'=1,D'=0\), read all
\(p\) places from high to low, updating
\[
 C'\gets (C')^2 T^{-x_j}(1+T)^{y_j},\qquad
 D'\gets (D')^2 T^{-x_j}(1+T)^{y_j}+m_j C'/T
\]
with the **new** \(C'\) on the right. The quotient
\(D'/C'\) squares and adds \(m_j/T\), which proves
the filter. The wrap threshold is monotone, so each
mask is just a folded interval. Formula (7) uses
the two cases serially, accumulating a scalar
between them.

## Price and remaining obstruction

At the [nearby height](quadratic_line_radius_strip_singular_grid_cmlength.md)
\(n=332981293,\ d=165309974,\ k=d-2=165309972\).
The physical multiplier \(27+90v+j2^{W-a}\) is odd,
so the group exponent has precisely this valuation.
At root lag 22, \(b=1180650\). The two arrays occupy
**83,245,324 bytes** together. With current and next
triples for two states, 14 packed arrays occupy
582,717,268 bytes before overhead. Four times 504
single-triple updates at six array transfers per
update amount to 4,027,741,720,128 bits or **1.574
seconds** rounded up at nominal 320 GB/s. The terminal
dot products take a further constant number of array
reads. The figure assumes fused shifts and ideal
bandwidth and excludes address generation.

Constructing (2) by (5) has \(n(k+1)+k=\)
55,045,128,720,645,061 coefficient requests before
zero terms or reuse. The absolute form (6) reduces
this to 332,981,293 boundaries, two prefix parities
each, shared across starts. The complementary
\(U\)-degrees of each cutoff are also unpriced.
There is no measured improvement in the time to obtain
the complete prime-search parity.

### A limit on constructing the arrays from individual columns

An independent researcher suggested applying the
[separate-column obstruction](quadratic_line_radius_strip_singular_grid_cmcutpair.md)
directly to (6). Suppose the algorithm accesses individual
characteristic coefficients \(K_j(z)\) and must work
for every series with their prescribed Newton orders.
Even at the true input the second bit at \(t=1\)
is sensitive to at least **\(2^{82654985}\)** different
columns. This concerns construction of the two arrays.
The final scalar might ignore this particular bit.

Indeed take \(a=\lceil J/n\rceil,\ x=na-J\). For each
\(1\le h\le\sqrt J=2^{82654986}\) with
\((n+h)\bmod3\ne2\), perturb \(A_a\) by
\[
             X^{-h} z^d,\qquad d=2J-1-2x-n-h.
\]
This changes only column \(2a-h\), preserving its order
since \(d>\lceil h^2/2\rceil\). At every different
boundary \(a'\) in (6) the order of this perturbation
becomes \(d+2(a-a')^2-2(a-a')h>2J\), since the
boundaries are at least \(\lfloor J/n\rfloor\) apart.
Here \(2d>2J\), so modulo \(z^{2J}\) the exact change
to \(L_a\) is \(z^d[X^{n+h}]A_a^{-1}\) by logarithmic
differentiation and oddness of \(n\).
The inverse coefficient starts at degree \(n+h\):
equality between order and \(X\)-exponent in \(A_a\)
is possible only at exponents \(0,1,2\), each with
leading one. The corresponding coefficients for the
inverse are therefore those of \(1/(1+w+w^2)\), whose
repeating pattern is \(110\). This flips exactly
the last digit used in \(R_{2J}\), leaving \(R_J\)
unchanged. More than half the tested \(h\)'s meet
the congruence. Even one bit per sensitive column
exceeds the \(2^{61}\)-bit allowance. A joint evaluation
using further identities between the true columns
remains outside this model.

## Reproduction

At odd lengths 5, 7, 11 and 13 the
[replay](quadratic_line_radius_strip_singular_grid_cmartin.py)
matched 10,912 individual residues against triangular
inversion and reconstructed every tested folded word
from the low portion and the remaining inputs.
The 228 odd high coordinates included 41 low ones.
Omitting the remainder changed 82 coordinates and
deleting the shifted wrap contribution changed 16.
Using \(T\) alone as the projected basis element
changed 24 bits across the full projected words.
The direct and folded states agreed across 268 shifts
at depths beyond two periods.

The separate cone determinant of depth five at \(J=4\)
provided all 160 boundary coefficients for lengths
1, 3, 5, 7, including 37 ones. Omitting the \(a=J\)
subtraction changed 12 of those coefficients. The
reference words are the original closed walks before
any small-length correction to a signed coordinate.
At the target height that correction is the identity.

The absolute-block replay used all six lengths
1, 3, 5, 7, 11, 13 and matched 200 two-bit cuts,
including 40 compared through the direct determinant.
The odd-\(t\) adjustment changed 13 second bits.
Of 342 odd high addresses, 52 had a nonzero low
part and 108 changed on omitting the remainder.
The first extended replay called the generic period
routine at \(n=1\), outside its range. In that case
\(T^3+T+1\) is irreducible, giving period three.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmartin.py
~~~

The first replay, extended control and corrected
replay used 1.67, 1.56 and 1.82 M4 CPU seconds,
total **5.05 CPU seconds**, 5.20 summed wall,
peak RSS 23,429,120 bytes. No production powers,
large polynomial arrays, GPU, cloud or label fitting.
The next test is to compute the two prefix parities
in (6) directly at an interior slope without a
materialized Laurent window.
