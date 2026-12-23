# A common signed difference across a full prime panel

## Protocol · 2026-12-20

At the [mixed split](prime_norm_window_mixed.md) try the
signed gap between the two indices in place of their pair.
First move to \(s^2+16m^2=5N\). Require both variables odd,
choose their signs by the residue at three and delete the
terms with \(5\mid m\). Check the parity including labels
divisible by five. A direct competitor has one full
triangular interval of \(2^{166096411}\) entries in the
[previous calculation](prime_norm_window_chirp.md).

Replace the old panel by \(2^{28}\) positions in a single
class modulo \(8P,\ P=L^2,\ L=3^{69863310}\). Draw a
common residual class and two independent high words, using
the affine map on an entire ternary period. Use a
Dirichlet GRH second moment to control the extra 17 possible
shared low trits. Compare the maximum overlap with the
scale at which the argument stops working. Require a
net probability floor over .60 assuming timely computation
and retain deterministic verification. Do not rely on
independence of the prime indicators.

For each signed difference modulo \(2L\), try one modular
line in the remaining two coordinates. Report just the
occupied positions by Euclidean floor sums and interval
bisection. Check the exact quotient, both coordinate
limits, signs, nonunit slopes, wrap in the high address,
the last slot and repeated positions. Seek a uniform
output bound using the distribution of shortest lattice
vectors over the actual slopes. Target a count below
\(2^{110731370}\) before polynomial arithmetic costs.
Compare the earlier higher-degree results on their own
laws. Price address recovery, final verification and an
independent replay.

Use reduced exact integer tests and one low-priority
offline CPU thread. Compare every mark to direct positive
counts and trial primality on the smallest examples.
Exercise both tight and loose boxes, deliberately remove
carries and exclusions, and verify every small conditional
pair distribution. Check variance constants by directed
bounds. Preserve the previous prediction holdouts, without
physical labels or GPU work.

### Coarser shared calculation after the line replay

The full-line pass agreed on all 6,615 reduced positions.
The line population itself is too large. Try applying the
[earlier five-coordinate search](prime_norm_window_blocks.md)
on the signed gap with a sixth variable for the entire
candidate index. Choose a lower base \(q=3^{62877112}\),
retaining \(D\mid q^2\mid P\). Average the number of
expanded tuples over the combined unrevealed digits of the
common class and the high start. Cover extremely long thin
regions by a direct scan when the second width is zero.
Require a full traversal bound, including rejected prefixes,
below \(2^{99657869}\) nodes and thin sites except on a
set of probability below \(2^{-120}\), with polynomial
arithmetic per node. Verify congruences, quadratic
dependence and agreement with the clipped two-dimensional
reader and every selected candidate on small analogues.
Check six-dimensional spherical enumeration independently
and rerun its existing five-dimensional controls.

### Can choosing a smaller modulus save the pass?

The six-coordinate reader passed its 45 slots and the
selection controls passed 30 more. Before attempting a
larger test, adapt the [occupied-class argument](prime_norm_window_blocks.md)
to all powers of three between \(\sqrt D\) and \(L\).
A late slot can nearly exhaust its own normalized width.
Use the angle of the two reduced vectors to retain slack
in a spatial coordinate. Test this on signed sites with
both widths at least 32, including an extremal slot.
Charge exceptions from all remaining narrow classes across
all cuts. Use kernel differences to bound the number of
leaves in every occupied broad class, even after an
arbitrary choice of cut. Test the predicted floor of
\(2^{90598037}\) visits for complete successful passes.
Allow stopping between completed classes and up to
99,657,500 bits of choice among orders under a separate
\(2^{67}\)-visit budget. Try to bound the resulting
probability of obtaining even a single true site.

## Decision

One modular search can return the bits for all 268,435,456
positions. The conditional probability floor for finding and
certifying a prime is **.64535442** given timely acquisition,
Dirichlet GRH and the execution assumptions below. The exact
reader fails the time requirement. Its chosen modulus requires
over \(2^{99657863}\) separate initial calculations. Changing
the modulus leaves a lower bound of \(2^{90598037}\) visits
on successful full passes outside a set of probability below
\(2^{-585}\). The latter bound is unconditional for this
enumeration algorithm. Retire this traversal as a practical
shortcut.

## Common low digits and independent high digits

Start afresh with
\[
\begin{aligned}
 H&=332192840,\quad X=2^H,\quad g=3^{209590327},\\
 D&=3^{69863450},\quad L=3^{69863310},\quad P=L^2,\\
 T&=P/D=3^{69863170},\quad J=g/P=3^{69863707},\quad n=2^{28}.
\end{aligned}
\]
Draw \(r<T,\ a,b<J\) independently and uniformly from the
nonnegative integers in range. For \(0\le u<n\), set
\[
 x_u=(a+bu)\bmod J,\qquad
 N_u=8g+1+4D+8D(r+T x_u).
\]
All labels lie in \((Y,2Y)\), \(Y=8g>2^{H-30}>10^{99999999}\),
\(2Y<X,\ D^3>2X\). They equal one modulo \(D\) and five
modulo eight. No prior exclusions. Each position is uniform
on \(K=TJ>2^{221461860}\) labels. Repetition requires
\(J/\gcd(b,J)<n\), of probability at most \(3^{17}/J\).
The moment calculation counts positions even in this event.

Mark odd positive representation count for \(N=x^2+4y^2\).
By the [Gaussian counting argument](prime_norm_window_chirp.md)
each prime is marked and a composite mark requires \(N=p f^2\)
with \(p\) prime and \(f>1\) coprime to six. Define
\[
 p_-=\frac3{H\log 2}-2^{-180},\quad
 p_+=\frac3{(H-34)\log 2}+2^{-180},\quad
 c_*=\frac{3\cdot.096622712}{(H-290)\log 2}+2^{-126}.
\]
Under Dirichlet GRH each marginal prime probability is in
\([p_-,p_+]\) by the [two-endpoint bound](quadratic_line_radius_strip_grh.md)
with step \(8D\). The absolute counting error is below
\(2^{H/2+30}\). In particular each slot admits more than
\(2^{221461833}\) prime-producing indices. For \(1<f\le2^{128}\)
the square condition fixes one index class modulo \(f^2\).
Its prime quotient progression still has step \(8D\).
Count over the endpoints divided by \(f^2\). Sum the errors
over \(2^{128}\) denominators before dividing by \(K\).
The main coefficient uses \(\pi^2/9-1<.096622712\).
For larger \(f\) sum \(1/f^2+1/K\) up to \(\sqrt X\).
Together these give a composite mark probability below \(c_*\).

### Controlling the dependence

For distinct positions \(u,v\), let \(h=v_3(u-v)\le17\),
\(C=T3^h,\ J_h=J/3^h\). The shared low index \(d\) is
\(r+T(x_u\bmod3^h)\), uniform below \(C\).
Given \(d\), the two remaining high words are independent
uniform draws below \(J_h\). Indeed \(x_u\) is independent
of \(b\), and \((v-u)b\bmod J\) runs uniformly over all
multiples of \(3^h\). Conditional prime and composite-mark
probabilities in the resulting class are \(p_d,e_d\).
Pointwise progression errors at this new step would be too
large. We need only an average over the shared class.

Put \(m=8DC\), so \(mJ_h=Y\). All \(C\) classes are distinct
reduced residues modulo \(m\). With \(\delta=2^{-64}\), take
the multiplicative convolution of the indicator of
\([Ye^{-\delta},2Y]\) with the indicator of \([1,e^\delta]\)
divided by \(\delta\), using \(dx/x\). It majorizes the
indicator on the target interval and has Mellin transform
\[
 F(s)=\frac{((2Y)^s-(Ye^{-\delta})^s)(e^{\delta s}-1)}
             {\delta s^2}.
\]
Here \(F(1)\le(1+3\delta)Y\), so
\(F(1)/(\varphi(m)J_h\log Y)\le 3/((H-34)\log 2)\).
Use the weighted von Mangoldt sum including prime powers
as an upper bound on the prime count times \(\log Y\).

For completeness, the [smoothed explicit formula](prime_norm_window_depths.md)
gives error below \(2^{41}\sqrt X\) per character. Apply
Mellin inversion to the primitive inducing character and
shift the logarithmic derivative contour as in that note.
The only main term is \(F(1)\) for the principal character.
The double denominator makes the zero sum absolutely
convergent and the singularity of \(F\) at zero is removable.
On GRH,
\[
 |F(\rho)|\le 6\sqrt X
       \min(1/|\rho|,1/(\delta|\rho|^2)),\qquad \rho=1/2+i\gamma .
\]
At real argument \(1/2+2t,\ t\ge1\), the real part of
\(1/(1/2+2t-\rho)\) is at least \(2/(5t)\) for
\(|\gamma|\le t\). The completed logarithmic derivative,
bounding the Euler term by \(-\zeta'(2)/\zeta(2)<1\),
the gamma term by \(\log(2t+3)/2\) and allowing both
pole terms, bounds the number of these zeros by
\[
 \frac{5t}{2}\big(\tfrac12\log(m(2t+3))+4\big)
                         \le4t\log(2Xt).
\]
The band through one and each of the 64 doubling bands
from there to \(2^{64}\) cost at most
\(48\cdot2^{28}\sqrt X\) each. The tail band starting
at \(2^{64+i}\) costs at most
\(96\cdot2^{-i}(2^{28}+i)\sqrt X\).
The trivial zeros cost at most
\(\sum_{j\ge0} F(0)(Ye^{-\delta})^{-j}<2\).
Removing induced-character powers of two and three costs
less than \(4\log X\). These fit the claimed bound.

Parseval over all reduced classes, followed by restriction
to the \(C\) selected classes and division by \(J_h\log Y\),
therefore gives
\[
 \mathbb E_d[(p_d-p_+)_{+}^2]
 \le \frac{2^{82}X}{C J_h^2(\log Y)^2}
 <\frac{2^{28}X}{C J_h^2}<2^{-320}.
\]
The last bound has binary logarithm
\(-348.1442475\ldots+h\log_2 3\). At 17 it is below
\(-321.19\), at 18 above \(-320\), and at 220 above zero.
These thresholds describe this estimate. Since
\(p_d+e_d\le1\), Cauchy gives
\[
 \Pr(N_u\ {\rm prime},\ v\ {\rm marked})
 =\mathbb E_d[p_d(p_d+e_d)]\le p_+(p_++c_*)+2^{-160}.
\]
In particular we only need the marginal bound on false marks.

### Selection and proof

Let \(Z,W\) count primes and all marks. Choose uniformly
among the marked slots or fail if empty. For integer \(W>0\),
\(1/W\ge(9-W)/20\), since \((W-4)(W-5)\ge0\).
Thus the probability of a prime selection is at least
\[
 \frac{8np_- - n(n-1)(p_+(p_++c_*)+2^{-160})}{20}
 >.72827597.
\]
This uses \(ZW=Z+\) the ordered distinct-position count
with a prime first and any mark second. The expected number
of primes exceeds 3.49740079, the expected extra marks are
below .337929 and the ordered count is below 13.413687.

For a uniform base \(1\le h<N\), compute \(w=h^{(N-1)/3}
\bmod N\). Require \(w^2+w+1=0\bmod N\). Every prime divisor
then has an element whose order contains the full power of
three in \(N-1\), so is one modulo \(D\). A composite would
have \(N=(1+Dx)(1+Dy)\) with \(x,y>0\), and \(x+y\le xy+1<D\)
by \(2N<D^3\). Divide \((N-1)/D\) by \(D\) to obtain the
product and sum. Reject if the corresponding quadratic has
positive integral roots, including a repeated root. Together
the two tests prove primality deterministically. Two uniform
independent base attempts give acceptance probability \(8/9\)
at a prime. Replay the accepted base and root test independently.

Use at most 80 attempts of minimal bit length on each of
six draws, for \(r,a,b\), the selection and two bases.
Sampler failure, discarding repeats and the traversal cap
proved below together cost less than \(2^{-60}\) by a union
bound on the original draw. Applying the [earlier execution
model](prime_norm_window_chirp.md) gives a floor above
\[
       (8/9)\cdot .7282759777-.002002-2^{-60}>.64535442
\]
given timely exact processing. The full rational calculation
uses the unrounded expression. This models prime discovery
and verification, excluding competition and publication.

The input budget is 9,965,789,250 packed bytes. A packed
bitmap would occupy 33,554,432 bytes. The miniature uses a
byte per slot. Charge three five-bit-window paths, including
replay. Each has \(H+1\) squares and up to
\(\lceil H/5\rceil+30\) products at two squares apiece,
or 3,111,282.4581 seconds per path at .0066899224 seconds
per T4 square. Reserve 75 days, three setup hours, 120
input seconds and .001 second per position. This leaves
**15,442,797 whole seconds** for acquisition, all other
arithmetic, transfers and overruns. The prices are projections.

## Turning two positive coordinates into a signed difference

In \(x^2+4y^2=N\), choose relative sign so \(m=(x-y)/2\)
is odd, and global sign so \(s=x+4y>0\). Then
\[
 s^2+16m^2=5N,\qquad x=(s+8m)/5,\quad y=(s-2m)/5 .
\]
For positive odd \(s,|m|\), integrality requires
\(s=2m\bmod5\). Exactly one sign works when \(5\nmid m\)
since \(s^2=4m^2\bmod5\). When \(5\mid m\) both signs
work, giving two distinct pairs which cancel. The inverse
coordinates are odd and nonzero. The surviving absolute
pairs have both coordinates units at three because
\(5N=2\bmod3\). Choose each sign independently so
\(s=m=1\bmod6\), retaining the union \(s=\pm2m\bmod5\).
This chooses one representative per surviving pair.

### Full precision by modular lines

Write \(A=8g+1+4D+8Dr\). For \(m_0=1\bmod6\) in
\([0,2L)\) take the unique odd \(s_0\) in that interval
equal to one modulo three with
\(s_0^2=5A-16m_0^2\bmod L\). Lift the simple root at
three. Write \(m=m_0+2Li,\ s=s_0+2Lj\),
\(\Delta=5A-s_0^2-16m_0^2\). The necessary and sufficient
condition modulo \(4P\) is
\[
 j=c+\kappa i\bmod L,\qquad
 c=\frac{\Delta}{4L}s_0^{-1},\quad
 \kappa=-16m_0s_0^{-1}\pmod L .
\]
The \(L/3\) slopes run through every residue two modulo
three once. Equal slopes imply equal \(m_0^2\bmod L\)
by cross multiplication, squaring and cancellation of
the unit \(5A\). The chosen roots and odd lifts coincide.

Use \(|m|<\sqrt{5g}, |s|<\sqrt{80g}\). There are four
allowed classes of \(i\bmod5\), each with two choices
for \(j\bmod5\). Substitute them and divide out five,
keeping the slope. To count the resulting points with
\(i\) in a prefix and \(j\in[l,h)\), sum
\[
 \left\lfloor\frac{h-1-c-\kappa i}{L}\right\rfloor-
 \left\lfloor\frac{l-1-c-\kappa i}{L}\right\rfloor
\]
with the updated intercept. Euclidean floor sums give
each prefix count. Binary search on increasing rank locates
the next occupied row. Stream its points and restart after
it, keeping a constant count of large integers. The replay
uses endpoint differences for ranges wider than machine words.

Return to the original \(i,j\). The high address is exactly
\[
 x=\frac{j^2+16i^2+(s_0j+16m_0i-\Delta/(4L))/L}{10}.
\]
The linear quotient is essential. The signed odd and
mod-five conditions guarantee integrality. Keep \(0\le x<J\).
Solve \(bu=x-a\bmod J\) by dividing by \(\gcd(b,J)\)
when compatible. Toggle every resulting \(0\le u<n\),
including repeated positions on test cases.

### Size of the line search for every start

For the determinant-\(L\) lattice of one slope let
\(\lambda\) be its shortest length. Pigeonhole on
\([0,\lfloor\sqrt L\rfloor]^2\) gives \(\lambda\le\sqrt{2L}\).
At most \(3t^2\) slopes have \(\lambda\le t\). For \(t<L\),
choose first coordinate \(1\le d\le t\), changing sign as
needed. The second coordinate must be divisible by
\(\gcd(d,L)\), giving at most \(3t/\gcd(d,L)\) choices
and at most \(\gcd(d,L)\) slopes each. Larger \(t\) is
immediate. Integrating the minimum of \(3t^2,L/3\) against
\(dt/t^2\) gives \(\sum1/\lambda\le2\sqrt L\).
Keeping only \(\lambda<t_0\) gives at most \(6t_0\) by
partial summation.

For a convex region of area \(V\) and diameter \(B\), the
lattice count in any translate differs from \(V/L\) by
at most \(B/\lambda+1+B\lambda/L\). Use parallel lines
along the shortest vector, spaced \(L/\lambda\). On each
line rounding contributes at most one. The superlevel
sets of the chord length are intervals by convexity.
Integrating their rounding errors costs at most
\(B/\lambda\) more. For each rescaled rectangle or ellipse
\(B<2\sqrt J\), so the sum of these errors over slopes is
below \(60\sqrt{JL}\).

Before dividing each coordinate by five the large rectangle
has area \(20J\) in index space, and the outer ellipse has
area \(5\pi J\), twice the inner ellipse. Multiply by
\(8/25\) for the residue choices and by \(1/3\) for the
combined lattice density. As \(J/L=3^{397}>2^{629}\),
the uniform totals, with multiplicity, are
\[
 \text{reports}=(32/15\ \pm 2^{-304})J,\qquad
 \text{in-range addresses}=(4\pi/15\ \pm 2^{-304})J .
\]
The first binary logarithm is \(110731356.84948\ldots\).
This is already too large before the cost of a single
large-integer operation.

## One search with the slot included

Take \(q=3^{62877112}\), so \(D\mid q^2\mid P\). Put
\(M=P/q^2,\ r=r_0+(q^2/D)r'\), with least nonnegative
\(r_0\). Conditional on \(r_0,b\), \(r'+Ma\) is uniform
modulo \(MJ=g/q^2\). Use the same chart construction with
\(q\) in place of \(L\) and \(A_0=1+4D+8Dr_0\) in place
of \(A\). A chart fixes \(m_0\), the root and the affine
line. Gauss reduce the line lattice to vectors \(\ell,t\)
of determinant \(\pm q\), \(|\ell|=\lambda\le|t|\),
\(|\ell||t|\le 2q/\sqrt3\). Translate
\((m_0,s_0+2qc)\) by multiples of \(2q\ell,2qt\) to
center both basis coordinates within a half. Every point
has the form
\[
 (m,s)=v_0+2q(y\ell+zt).
\]
Write \(B=\sqrt{20g}/q^2\) and
\(a_0=\lfloor1/2+B|t|\rfloor,\ b_0=\lfloor1/2+B\lambda\rfloor\).
The determinant formula for \(y,z\) and
\(\|(m,s)\|\le\sqrt{80g}\) prove \(|y|\le a_0,\ |z|\le b_0\).

If \(b_0=0\), scan \(y\) and check the exact norm,
divisibility by five, high address and slots directly.
Here \(\lambda<t_0=1/(2B)\). Summing \(2a_0+1\) over these
charts costs at most
\(6t_0^2+24Bqt_0/\sqrt3<8q\) sites by the shortest-vector
bounds above, since \(q^3/g\le L/J\).
For \(b_0>0\), rounding gives
\[
               5g/q^3\le a_0b_0\le 160g/(\sqrt3 q^3)<93g/q^3 .
\]
In the latter case define the integral quadratic
\[
 W(y,z)=\frac{s^2+16m^2-5A_0}{4q^2}.
\]
The constant is integral by the affine lift. Both linear
coefficients are integral because the two lattice directions
annihilate \(16m_0\,dm+s_0\,ds\bmod q\). For the required
norm and slot it is necessary that
\[
                 W(y,z)-10Mbu=10(r'+Ma)\pmod{10g/q^2}.       \tag{1}
\]
The term \(8g\) and the wrap of \(a+bu\) vanish at this
modulus. Relax the six entries
\[
 (y,z,y^2,yz,z^2,u),\qquad
 U=(a_0,b_0,a_0^2,a_0b_0,b_0^2,n)
\]
to independent integers \(v_i\), with
\(\sum_i(v_i/U_i)^2\le6\). All true sites are included.
At a leaf restore the three quadratic identities, actual
bounds, \(5\nmid m\) and the full equality
\(s^2+16m^2=5N_u\). Toggle the slot for each success.

### Accounting for all prefixes

Use [mixed modulus reduction and enumeration](prime_norm_window_blocks.md).
The integer HNF of the coefficients and modulus gives a
compatibility test, lift and full kernel even if every
coefficient is a nonunit. Scale by \(1/U_i\) with a common
denominator. Apply LLL and verify the adjacent squared
Gram-Schmidt length ratios are at most two. Enumerate
coefficient choices in reverse order using the remaining
squared radius at every step. These operations have
polynomial bit cost in the label length in fixed dimension.

Let \(A_{20}\) count all solutions of the relaxed congruence
in \(|v_i|\le20U_i\). There are at most \(7+6A_{20}\)
nodes per chart. At a depth with multiple prefixes a
branch has occurred, at a squared orthogonal length at
most 24. At that level and all later enumeration levels,
rounding the remaining coefficients to nearest in reverse
order gives a completion of squared norm at most
\(6+6\sum_{k=1}^5 2^k=378<20^2\).
At a fixed depth distinct prefixes give distinct completed
points. Singletons cost at most seven nodes total.
This argument also charges empty searches.

For fixed \(r_0,b\) and a fixed expanded tuple, (1) has
probability at most \(q^2/g\) over \(r',a\). The expanded
box contains at most \(41^6(a_0b_0)^4n\) tuples. Hence
\[
 \mathbb E[A_{20}\mid r_0,b]\le
 41^6 93^4 n g^3/q^{10}<2^{87}g^3/q^{10}<2^{-133}.
\]
Across at most \(q/3\) charts the probability that the
expanded total exceeds \(q/2\) is below \(2^{-133}\)
by Markov. Therefore \(7q/3+3q+8q<16q<2^{99657869}\)
bounds nodes plus thin sites except at that cost. Apply
the limit directly to the traversal, without computing the
expanded counts. Also charge all \(q/3>2^{99657863}\)
chart setups, input and proof. Abort repeated-slot draws
before the production pass. The reduced tests exercise
their exact multiplicities.

The [earlier five-dimensional calculation](prime_norm_window_blocks.md)
used \(2^{99657852}\) initial coordinates and 15 windows
on another law. The [higher-degree calculation](prime_norm_half_lottery_cubics.md)
reached 83,055,034 initial bits at much larger dimension.
Neither provides an affordable comparison. For this pass
even charging one bit per setup at 320 decimal GB/s for
a year would leave a factor above \(2^{99657796}\).

## A lower bound when the modulus can change

Allow **any** ternary cut \(\sqrt D\le q\le L\), even
selected after reading the draw. Count both chart setups
and traversed leaves. Use the same complete six-coordinate
enumeration in every chart with \(b_0>0\).

**Narrow charts.** If \(b_0<32\), then
\(\lambda<t_1=32/B\). The total number of index pairs
in their boxes is at most
\[
 63(6t_1^2+24Bqt_1/\sqrt3)<2^{15}q .
\]
This follows by summing
\(2a_0+1\le2+4Bq/(\sqrt3\lambda)\) and using
\(q^3/g\le L/J<2^{-629}\). Conditional on \(r_0,b\)
each pair and slot can satisfy (1) with probability at most
\(q^2/g\), including thin charts. A union over all slots
and all powers of three gives a probability below
\[
                2^{15}n(27/26)L^3/g<2^{-585}                \tag{2}
\]
of any genuine site here. No assumption on prime distribution
enters this bound.

**A real hit in a broad chart.** Suppose \(b_0\ge32\).
The two unit normals to the reduced basis have absolute
inner product at most \(1/2\). The sum of squared projections
of a unit vector onto them is at most \(3/2\). One projection
is therefore bounded in absolute value by \(\sqrt{3/4}\).
For the corresponding coordinate of a true pair, including
centering and rounding, its absolute value divided by its
width \(w\ge32\) is at most
\[
              \frac{.5+\sqrt{3/4}(w+.5)}w < .9 .
\]
The other five normalized coordinates have absolute value
at most one, even at the last slot. The squared norm is
at most 5.81. Any perturbation of at most \(1/64\) in
each normalized coordinate keeps it below six, since
\(5.81+6(2/64+1/64^2)<6\).

Map integer tuples from \([0,U_i/64]\) in each dimension
to residues of the linear part of (1). Take a largest
fiber and subtract one fixed member from all its members.
The differences are distinct kernel vectors. Adding each
one to the genuine tuple gives an enumerated leaf, usually
violating some quadratic dependencies. Their number is at
least
\[
 \frac{n(a_0b_0)^4 q^2}{64^6\cdot10g}
                      >2^{-3} g^3/q^{10}.                    \tag{3}
\]
This counts actual leaves inside the original sphere.
Consequently off (2), every successful full pass costs at
least
\[
 \max(q/3,2^{-3}g^3/q^{10})
 \ \ge\ (2^{-3}g^3/3^{10})^{1/11} > 2^{90598037}.
\]
The floor even applies when a genuine site would eventually
cancel in the returned parity.

**Stopping between completed charts.** Under a cap of
\(2^{67}\) visits, (3) rules out a completed broad hit
at \(q<2^{99657835}\). For larger \(q\) a fixed broad
chart contains at most \(9a_0b_0\) index pairs. Conditional
on \(r_0,b\) its probability of any hit is at most
\(9\cdot93n/q<2^{38}/q\). At each cut allow any set of
up to \(2^{99657500}\) orders chosen from that cut's
\(r_0,b\) and independent coins before the high words are
revealed. Permit arbitrary selection among them, arbitrary
allocation across cuts and adaptive stops after completed
charts. Every attempted chart, even an incompatible one,
costs at least one visit. Giving each order its first
\(2^{67}\) charts and summing over ternary cuts bounds
the chance of any returned hit by
\[
  2^{-585}+\tfrac32\, 2^{99657500+67+38-99657835}
                                               <2^{-228}.
\]
A new method that processes many charts implicitly, uses the
nonlinear identities during descent or returns a hit before
the chart is complete falls outside these enumeration bounds.

## Reproduction and accounting

[Reader and controls](prime_norm_window_gap.py) and
[dimension-independent enumeration](prime_norm_window_blocks.py).

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_gap.py
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -c 'from prime_norm_window_blocks import small_spheres; small_spheres()'
~~~

* Direct positive counts matched for 3,125 labels. Keeping
  the discarded multiples of five once would change 247
  parities. The line tests reproduced 17,198 points on 280
  rectangles plus two sparse controls of width \(2^{100}\).
  On 23 reduced panels there were 1,627 rectangle reports,
  634 in-range addresses, 747 address checks and 6,615 slot
  checks. Omitting the carry changed all 634 retained
  addresses. Omitting the wrap changed 221 test arrays.
* All 364 slopes and 85 short-vector bounds passed. The pair
  law agreed for 43,011 draws over 91 index pairs and 270
  marginal labels. Independent controls checked 12,500 labels,
  including 2,500 multiples of five, 652 slots over 13 panels,
  597,870 chord bounds and 9,100 root lifts. A separate
  centered-basis check covered 117 bases, 3,785 true pairs
  and 1,053 relaxed tests.
* A direct six-dimensional ball agreed on all 4,023 solutions
  across 45 target classes, including six incompatible targets,
  over 7,661 nodes. There were 168 charged completions
  outside the original sphere. The five-coordinate regression
  reproduced 2,005 solutions in 158 classes over 4,191 nodes.
  The coarse pass covered 1,782 charts on 12 panels. Its 45
  slot bits agreed with direct counts and the full line reader.
  Of 15,273 leaves, 13,709 failed quadratic dependence.
* In the additional 30-slot selection check, one panel was
  empty. All 12 primes and five composite marks were tried.
  Fixed bases two and three accepted five primes each on
  first and second attempts respectively. Both missed two
  primes. All five composites failed. All 29 attempts agreed
  with independent right-to-left powering and a direct small
  divisor check. This test does not estimate random-base rates.
* Three reduced cuts gave 22,762 narrow box sites, 216
  narrow hits, 108 broad hits including two in the final
  slot, and 324 verified extra leaves from equal residues.
  The first test start had no last-slot hit. The replay
  uses a start with a known last-slot pair at \(N=881893\).
  The physical inequalities use directed or rational
  arithmetic. The target-size search was not run.
* Five timed reader runs used 3.96 CPU seconds and 4.19
  summed wall seconds with peak RSS 74,334,208 bytes on
  one low-priority M4 thread. The five-coordinate regression
  used .41 CPU and .43 wall seconds. Two timed diagnostics
  added .82 CPU and .86 wall seconds. Other exploration and
  separate checks are additional. No GPU or cloud spend.

### Next test

Keep the full dependence of the quadratic monomials during
descent. At a partial assignment of low digits, study whether
one aggregate parity can be updated from child counts without
reporting the individual sites. Price the number of distinct
boundary conditions as precision increases. Compare against the
occupied-chart floor before any large replay.
