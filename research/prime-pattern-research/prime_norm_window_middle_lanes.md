# Two middle intervals in one weighted character

## Protocol · 2026-12-20

Use the [progression decoder](prime_norm_window_progressions.md),
including all translates and the full odd wheel.
At \(F=f(x)+b(v)=t\bmod\Delta,\ \Delta=cA^2M_0\),
try a single character of the ordinary quotient
\((F-t)/\Delta\) in characteristic two. Compare the
following methods on the **same** clips and starts.

* A ternary root of order \(3U\), with \(U=3^j\),
  filters a lattice of spacing \(H=U\Delta\) by a
  relative trace. A bare trace mixes the two nearest
  unwanted levels with the target. Test a single
  binary scalar projection and a two-valued weight
  on the horizontal unary alone. Predict an exact
  answer for \(H\ge1830P\), including every
  displacement \(|u\Delta|\le4P\). Use independent
  clips \([0,3648P)\) and the cut at \(f+12P=H\).
  Test integer multiplicities before parity, both
  signs, all four translates, rank tags, endpoint
  ties and simultaneous decisions on many targets.
* Use a cyclic product modulo \(q^\Delta-\zeta\)
  for the whole first query. Check both direct
  twisted reduction and a change of variables onto
  the ordinary cycle. Recover several shifted
  answers from coefficients of one field element.
  Test an independent Frobenius trace by explicit
  powers. Remove the weight, interchange the two
  values, reverse the shift, omit the negative
  quotient carry, change the bin boundary and use
  a short period. Require errors in the broken
  controls. Compare the number of scalar binary
  coordinates used with the rank of a universal
  input mask.
* Price the physical character **after** combining
  the true site counts, every rank and translate and
  all 24 independent quartets of the first query.
  Even after equal powers cancel and the ternary
  relation is applied, predict more than \(2^{67}\)
  nonzero coefficients with probability above .65
  under Dirichlet GRH, assuming only the existing
  one- and two-prime estimates. Use a fixed subset of
  positive displacements coprime to three, normalize
  the different marginals before taking the second
  moment and retain all dependence across shifts in
  each quartet. Test full degree and resistance to
  residue-class shifts and sparse basis changes.
  Distinguish the cost of materializing the character
  from that of obtaining one specified projection.
* Check the physical bound with \(c=1\), then spend
  about 80 extra bits on \(c\) to align \(H\) to
  the required cut. Charge the entire extra residue
  cycle. Examine one or more longer prefix partitions
  on the same support if justified by the replay.

Use exact small arithmetic and directed estimates.
Require success on every positive control. Record
errors and revise the protocol if a refinement is
needed. Work offline on one low-priority M4 thread.
No GPU, Colab, full-size candidate tests, model
training or predictive holdout.


### Refinement before measurements

In addition to the two bins, try **four** with
the same number of changes to the horizontal
weight. Use \(\beta\) of order 15 with
\(\beta^4+\beta+1=0\), \(U=3^a5^b\), and
\(\zeta^{-U}=\beta\). At \(H=\Delta U\)
use four bins of width \(H\), a factor one in
the first and \(1+\beta\) in every other bin.
Select the constant basis coordinate in \(\beta\).
Require \(4H\ge3660P\). Verify the order and
minimal polynomial using lifting and actual
small fields. Vary the exponent of five to
bound the rounding error uniformly when \(c=1\).
Compute both a guaranteed mesh and the actual
optimal product at the physical wheel. Charge
the whole cycle and compare a direct binary cycle
with the same width. Check the dual construction
at other small irreducible polynomials. Separate
any proof using arbitrary integer inputs from
a proof on the actual conic supports.


### Direct control before replay

For the four-bin calculation \(5\mid\Delta\).
Test the obstruction to an untwisting inside the
same field and a lift to a field of degree five
times as large. The direct twisted product needs
neither a fifth root nor that extension. Compare
to the same-width ordinary binary cyclic control.
Also check the independent researcher's cheaper
support-specific gate. For each \(v,t\) solve for
the unique centered \(x\bmod A^2\). Gate the whole
unary by the single possible value of \(F\), then
read an ordinary cycle carrying exactly the requested
displacements. Charge the root evaluations.

Compute the physical wheel log by segmented sieving
and integer truncation, with a deterministic error
bound. Search the whole \(3^a5^b\) width family
with Euclidean floor sums. Certify the rounded
minimum against the runner-up. Compare allowed
periods without forming the actual long fields.


### Binary subfields after the first physical replay

The four-bin optimum uses positive exponents of
both three and five. Test the stronger obstruction
allowing arbitrary sums from **all proper binary
subfields**, even the subfield of index two over
which the base constant functional is not visibly
invariant. Use \(\sigma:z\mapsto z^{2^{2U}}\) and
seek a base phase \(\beta^\delta\) that restores the
functional on conjugating. Use short disjoint pairs
\(u,v\) of actual shifts related by this phase and
by \(\sigma\). Bound the probability that many
pairs disagree even after summing the 24 quartets.
Target probability above .45 without assuming
independence across different pairs. Include all
proper-subfield additions and a sparse list of
arbitrary single powers. Verify the projected
trace both directly and by a carry comparison on
small fields. Include a failed control dropping
the restoring phase if it is nontrivial.

For actual coefficients, use the full signed
range of the shifted labels. Require the
conditional second moment for any fixed set of
at least 40 distinct shifts and a large-set
bound. Test the covariance envelope, pair
normalization, the dependence of two shifts
on the same quartet and binary transforms at
every primitive root of the two orders. Include
a change of basis permuting the root powers and
a short-coordinate control outside that model.


### Can the extra projections find a prime?

Use \(g\) independent quartets and \(k\) shifts
\(0,\ldots,k-1\) of the **same** character with
\(c=1\). Test \(2\le k\le256,\ 1\le g\le56\).
Compare a second moment on the \(k\) answer bits,
the exact Fourier envelope through four bits, and
the researcher's collision bound. For the latter
bound the chance that a quartet is nonempty by an
integer moment of its Hamming weight. Charge the
extra slack for singleton bitmaps against the
collision probability of nonempty replies. For
two or more nonempty replies, convolution cannot
increase the maximum collision bound. Test sharpness
on small laws and compare with the full XOR
distribution. Check both actual wraps and the
risk on the physical draw.

When any projection is odd, bisect the indicated
window to one marked label even on a multiple hit.
Check exhaustively on short words and compare to
using the address XOR on multiple hits. Price
\(k+\lceil\log_2 g\rceil+17\) binary answers,
charge every shifted position, a full 4,700 seconds
per translated start even on a derived shift and
the union of all false marks. Compare the least
\(g\), least number of scalar answers, and smallest
\(gk\) reaching .50 **after** all charges. Count
a result toward the mission only with an affordable
way of computing those answers.


### Refinement after the first window comparison

At two shifts 35 quartets suffice with 25 scalar
answers. The crude tail bound on collisions costs
extra quartets. Replace it by conditioning on at
least two active copies. Include the researcher's
three-return calculation at eight shifts, with
sharp counterexamples for two through eight at
one fewer quartet, using the supplied rounded
moment box. At larger \(k\), try applying a second
integer moment to the intersection of **two** iid
bitmaps. The first integer moment also bounds the
total mass far from its two supporting weights.
Use both to limit the return probability and
check whether 14 quartets can fit positive calendar
slack for a single shared first character. Charge
all of its scalar projections. Compare with checking
each seed separately in a stopped search and
bisecting the first odd reply. Price the latter
at \(gk+17\) scalar answers in the worst case.


## What the calculation buys

The two-valued weight works. One field element gives
all the needed shifts of any masked sum, including
negative shifts. Its binary dimension times the
residue length can be made within \(9.14\cdot10^{-9}\)
relatively of the \(3660P\) interval used here.
An ordinary binary cycle of the same total width
also works. Explicitly forming the field element
is prohibitive even after the actual cancellations.
For the mixed root, under Dirichlet GRH, with
probability above .46225 a sum of every proper
binary subfield still needs more than
\(2^{62211861}\) extra root powers to express it.

The successive coefficients can themselves be
used to choose a prime. One first character with
54 requested projections combines **14 independent
quartets**. With exact answers in time, 21 more
binary queries and one deterministic proof attempt,
the conditional net floor exceeds .50047. This
uses 99,090,432 positions. The [existing schedule](prime_norm_window_zero.md)
needs 23 binary answers in total, on 7,340,032
positions. Neither acquisition cost fits by
any explicit expansion tested here.

## Exact equality over the whole signed range

Use the [linear draw](prime_norm_window_strips.md).
Let \(r=166096404,\ T=2^r,\ X=T^2,\ P=X/2^{18}\),
\(A=2^{110730963},\ D=4A,\ M_0=WJ,\ K=AM_0\).
The wheel \(W\) contains every prime from 5 through
\(2^{25}\), with the [7,284 guards](prime_norm_window_translates.md)
in \(J\) taken a second time in \(M_0\). Let
\[
\begin{aligned}
 C&=W/J,\qquad Y=2^{221229713-\operatorname{bits}(C)},\\
 h&=c_*+J^2(y_0+Cz),\qquad
 t_0=(X+1+D(3+18h)-17)/72,\\
 t&=t_0+iK+d'P,\quad 0\le i<n=32768,\quad 0\le d'<4,\\
 f(x)&=2x^2+x,\qquad b(v)=9v^2-2v,\qquad F=f(x)+b(v).
\end{aligned}
\]
Each quartet uses a uniform allowed wheel word
\(0\le y_0<C\) and an independent uniform \(0\le z<Y\).
At a site, \(72F+17=9(4x+1)^2+8(9v-1)^2\).
The parity of the number of sites marks every
prime at the given congruences. A false odd mark
requires a prime times a nontrivial square. Keep
every translate and permit any subset of the
targets, with repetitions in sums counted modulo two.

Put \(\Delta=cA^2M_0,\ H=\Delta U\). Use \(d=2\)
with \(U=3^a\) or \(d=4\) with \(U=3^a5^b\).
Require \(dH\ge3660P\). Clip each unary energy
independently to \([0,3648P)\). All desired levels
\(t+u\Delta\) for \(|u\Delta|\le4P\) are in these
clips since \(3640P\le t<3644P\). In particular
no exact representation loses a coordinate.

### Character and projection

Choose \(w=\zeta^{-1}\) of order \((2^d-1)U\)
with \(\beta=w^U\) satisfying \(\beta^d=1+\beta\).
Both base polynomials are primitive. The order of
two modulo \(3^{a+1}\) is \(2\cdot3^a\), and
modulo \(5^{b+1}\) it is \(4\cdot5^b\), by lifting
the two base orders. Their least common multiple
in the second construction is \(4U\). Thus
\(w^{dU}+w^U+1=0\) has the full binary degree
\(dU\). Over \(\mathbb F_{2^d}\) the degree is
\(U\) and all \(U\) roots of \(Z^U-\beta\)
are conjugates. In particular
\[
 \operatorname{Tr}_{2^{dU}/2^d}(\zeta^j)
       =[U\mid j]\,\beta^{-j/U}
\]
where a failed divisibility test denotes zero.
The multiplier \(U\) on a surviving term is odd.

Write \(L\) for the constant coefficient in the
power basis of \(\beta\). Put \(\alpha(f)=1\)
when \(f+12P<H\), and \(1+\beta\) otherwise.
Compute in the quotient \(q^\Delta=\zeta\) the
coefficient of residue zero of
\[
 \left(\sum_x\alpha(f(x))q^{f(x)}\right)
 \left(\sum_v q^{b(v)}\right)
 \left(\sum_{t\ {\rm selected}}q^{-t}\right).
\]
The resulting field element is
\[
 S=\sum_t\ \sum_{F\equiv t\bmod\Delta}
              \alpha(f)\zeta^{(F-t)/\Delta}.
\]
Use Euclidean quotients even at negative exponents.
Then
\[
 L\operatorname{Tr}(\zeta^{-u}S)
      = Y_u=\bigoplus_t\#\{(x,v):F=t+u\Delta\}\bmod2 .
\]

Indeed \(f+12P\) and \(t+u\Delta-b+12P\) are
both in \([0,dH)\). Let their bins of width \(H\)
be \(i,j\). On surviving the relative trace their
difference is \((i-j)H\). For \(i=0\), the weight
gives \(L(\beta^j)=[j=0]\). For \(i>0\) the
weight gives \(L(\beta^{d+j-i})\). At equality
this is one. For \(j<i\) the power is between
one and \(d-1\), and for \(j>i\) the expansion
\(\beta^{j-i}+\beta^{j-i+1}\) also has zero
constant coefficient. This proves the indicator
identity separately at each site. For two bins
one may also use weights \(\beta,1\) and take
the constant coefficient in the \(\beta^{-1}\)
basis, since \(\beta^{-1}=\beta+1\).

Expanding \(S=\sum_{j<U}C_j\zeta^j\) gives
\(Y_u=L(C_u)\) for \(0\le u<U\) in the allowed
range. For other representatives use the base
phase from Euclidean division. When \(\Delta\)
is invertible modulo the root order one can
substitute \(q=\zeta^{1/\Delta}Q\) with
\(Q^\Delta=1\). At \(c=1,d=4\), five divides
\(\Delta\) exactly once. A fifth root of \(\zeta\)
has order \(75U\), of binary degree \(20U\).
Thus this untwisting would require an extension
of relative degree five. The twisted quotient
itself is well-defined over the original field.

### Comparison to other coordinate systems

For any monic binary polynomial \(p\) of degree
\(D_0\), define \(D_i(w)\) by discarding terms of
degree at most \(i\) and shifting down by \(i+1\).
The top coefficient of \(w^jD_i\bmod p\) is
\([i=j]\) for \(0\le i,j<D_0\). When \(j<i\)
the degree is too small, at equality it is monic
of degree \(D_0-1\), and for \(j>i\) subtract
\(w^{j-i-1}p\) to get degree at most \(j-1\).
The sparse trinomial above makes a single cut
sufficient for the constant-coordinate reader.

Ordinary binary reduction modulo \(q^{dH}-1\)
recovers the same range by direct coefficients.
For arbitrary inputs on \([0,dH)\) the equality
matrix is the identity of rank \(dH\), or rank
\(d\) on the \(d\) lifts of a fixed residue
modulo \(H\). These ranks apply to bilinear
pairings of independent dense inputs. The conic
support allows a shorter target-dependent rule.

In fact let \(R_0=\lfloor4P/\Delta\rfloor\Delta\).
Given \(v,t\), solve \(f(x_0)=t-b(v)\bmod A^2\)
in centered representatives. The difference
quotient of \(f\) is odd, so the solution is unique.
The horizontal clip fits strictly inside this
centered interval. Keep \(v\) only if \(x_0\) is
clipped, \(F(x_0,v)\equiv t\bmod\Delta\), and
\(|F(x_0,v)-t|\le R_0\). Now an ordinary cycle
of length \(2R_0+\Delta\) works. A modular match
forces \(x=x_0\), and only one lift lies in the
window. Explicit gating still calls for more than
\(2^{166096400}\) roots per target, since even
\(|v|<T/32\) is clipped.

## Fitting the physical period

The [replay](prime_norm_window_middle_lanes.py)
sieves the odd indices through \(2^{25}\), using
2,063,687 primes and the additional guard factors.
It takes products in 32,388 batches of at most 64
factors, keeping the leading 160 bits after each
batch. The multiplicative error per truncation
is below \(1+2^{-159}\), hence the total base-two
log error is below \(2^{-141}\). At \(c=1\),
\[
 \log_2 M_0=48518971.16164856042\ldots,\quad
 \log_2\Delta=269980897.16164856042\ldots .
\]
For four bins minimize \(a\log_2 3+b\log_2 5\)
above \(\tau=\log_2(915P/\Delta)\). Up to the
last \(b\) with \(b\log_2 5\le\tau\), the excess
is the residue of \(b\log_2 5-\tau\) modulo
\(\log_2 3\). Test the next \(b\) separately.
With all logs scaled by \(2^{96}\) and floored,
the number of residues below \(l\) is a difference
of two Euclidean floor sums with intercepts \(-t\)
and \(-t-l\), where \(t\) is the scaled target.
Binary searches recover the first two order
statistics and the index of the first minimum.
No residue is within \(2^{50}\) scaled units of
a wrap, and the gap to the runner-up exceeds
\(2^{50}\) units. The accumulated unscaled error
from rounding the logs is below \(10^{-20}\).

* The optimum is \(a=8676634,\ b=20870484\),
  \(\log_2 U=62211902.67597938593\ldots\).
  The factor over the threshold is 1.00000000913233.
  The runner-up gives 1.00000002416825. Even the
  first 4,096 exponents of five give a largest
  circular gap with factor below 1.000401 for
  targets above their span.
* With two bins at \(c=1\) the least exponent
  is 39,251,342 and the factor is 2.82255555.
  Taking 39,251,291 and
  \(c=763029787748873803857371\) gives excess
  below \(1.814\cdot10^{-24}\) at the price of
  multiplying the full residue length by \(c\).


## Density after actual cancellation

### Moment bounds for related shifts

Use the [first-prime sieve](prime_norm_window_translates.md)
and [linear gap average](prime_norm_window_zero.md).
Write \(H_0=2r+1,\ \mu=4n/(.03240017066179\,H_0\log2)
=.01756899585806903\ldots,\ \alpha_0=2^{-23}\).
For a single quartet let \(X_u\) be its odd reply
on all the ranks and translates for shift \(u\).
All shifted labels preserve the wheel and the
guard squares. For any distinct \(u,v\) in the
signed range the gap after division by \(72A\) is
\[
 M_0[(v-u)Ac+j-i]+(d''-d')P/A .
\]
A zero gap first forces equal translates by
reduction modulo \(M_0\), then equal shifts
and ranks by \(|j-i|<A\). At a prime past
the wheel, for each fixed first position and
second translate, at most one second rank gives
a zero residue. This also holds for two different
positions of the same shift.

All endpoints are between \(X/2\) and \(2X\).
The shifts change the endpoints of the progressions,
preserving lengths, moduli, and the four local
wheel restrictions. Use \(2r-1\) in the lower
logarithm. The one-position estimates under
Dirichlet GRH retain relative tolerance \(10^{-6}\)
and the false allowance \(\alpha_0\) times the
nominal rate. For example the small-square
main-term ratio is at most
\(H_0/((2r-121)2^{25})\), with the same negligible
endpoint and large-square tails. The log gap
average with \(D_*=n\) gives pair coefficient
\[
 \frac{H_0^2}{(2r-1)27564654}
 \left(1+1.3\left(\frac{v_*}{n}
        +\frac{H_0}{40(2^{40}-1)}\right)\right)
 +2^{-200}<12.05175<12.052 ,
\]
where \(s=40\log2,\ v_*=\log(1.782(s+.5/s)
\cdot.03240017180909)\). Normalize ordered
within-shift counts by the square of the full
position count, with zero for the diagonal.

A singleton prime forces an odd reply in the
absence of a false mark. An odd reply needs
a prime or a false mark. By the two factorial
moment bounds and a union over false marks,
\[
\begin{aligned}
 p&=.01384888998
 <(1-10^{-6}-\alpha_0)\mu-12.052\mu^2
 \le \Pr(X_u=1)\\
 &\le(1+10^{-6}+\alpha_0)\mu<p_+=.01756901553,\\
 \Pr(X_u=X_v=1)&\le12.052\mu^2+2\alpha_0\mu
 <q_*=.0037200904 .
\end{aligned}
\]
No independence across shifts enters these bounds.

### After XOR across independent quartets

Let \(a,b\) be the single-quartet biases
\(1-2\Pr(X_u=1),1-2\Pr(X_v=1)\), and
\(c'=a+b-1+4q_*\). For \(g\) independent
quartets the first mean is \(m_u=(1-a^g)/2\).
The covariance divided by the product of means
is at most
\[
 \frac{(c')^g-(ab)^g}{(1-a^g)(1-b^g)} .
\]
Indeed the joint sign expectation is nonnegative
and bounded by \(c'\) before taking powers. This
envelope increases with either bias. At the
cap \(c'\ge ab\) since \(q_*\ge p_+^2\).
The numerator derivative in \(a\) is
\(g((c')^{g-1}-b(ab)^{g-1})\ge0\) and the
denominator decreases. This argument also applies
to the relaxed constants below.

For \(g=24\) even replacing \(p,q_*\) by
\(.0138,.00373\) gives \(m_u>m=.24458\) and
normalized covariance below \(\rho=.46741\).
Take any fixed set of \(L_0\) distinct shifts.
The average of \(Y_u/m_u\) has expectation one
and variance at most
\[
 \rho+(1/m-1-\rho)/L_0 .
\]
If at most .001 of the shifts are occupied,
that average is at most \(.001/m\). Cantelli
with the unrounded constants gives probability
of exceeding this density greater than .65048
for 40, .67850 for 1,024 and .67969 for at least
\(2^{67}\) shifts.

Let \(B_0=4P/\Delta,\ B=\lfloor B_0\rfloor\).
Among \(1\le u\le B\) take just the units
modulo 15, more than \(B_0/4\) choices. For
the mixed optimum \(\log_2 B_0=62211894.83835144
\ldots\). Thus even after all genuine cancellations
more than \(2^{62211882}\) of the \(C_u\) must
be nonzero with probability above .67969.
Taking only units also works for the ternary
root, with the adjusted \(B_0\) for its multiplier.
A new primitive generator permutes these residue
cells up to nonzero base factors. A representation
with at most \(l\) such cells per basis vector
needs at least the occupied count divided by \(l\)
active terms. No restriction on arbitrary dense
basis changes follows.

### Allowing all proper binary subfields

At the mixed optimum let \(Q_3=3^{a+1}\),
\(Q_5=5^{b+1}\), so \(Q_3Q_5=15U\). Every
proper subfield is contained in one of the
three maximal fields of indices 2, 3, 5. For
\(j=3,5\) the field \(\mathbb F_{16}(\zeta^j)\)
has index \(j\) and contributes zero at every
unit cell. For index two put
\(\sigma=\mathrm{Fr}^{2U}\) and
\(\gamma=4^U\bmod15U\). Lifting gives
\(\gamma=1\bmod Q_3,\ \gamma=-1\bmod Q_5\),
and \(\gamma=4\bmod15\).
On the base field
\[
 L(\beta^{12}z^4)=L(z)
\]
by checking the four basis elements. It follows
that every element fixed by \(\sigma\) has equal
projected bits at shifts \(u,v\) satisfying
\(v=\gamma u+12U\bmod15U\). Indeed its relative
trace after the second shift is \(\beta^{12}\)
times the fourth power of the first trace.
The correspondence is an involution. The phase
12 is required for this particular functional.

Choose differences \(D'=v-u\) and sums \(E'=v+u\)
with
\[
\begin{aligned}
 B/4\le D'<B/2,&\quad D'=2Q_3\bmod10Q_3,\\
 B\le E'<5B/4,&\quad E'=12U\bmod Q_5,\quad E'=2\bmod6 .
\end{aligned}
\]
These give distinct pairs of units in \([1,B]\)
with the required correspondence. Both values
are integral, the difference is nonzero modulo five,
and the sum is nonzero modulo three. The involution
and positive difference ensure disjointness.
Since \(B\) exceeds \(80Q_3\) and \(48Q_5\), the
two progression counts are at least \(B/(80Q_3)\)
and \(B/(48Q_5)\). This gives more than
\(B_0^2/(65536U)>2^{62211871}\) pairs.

A single-quartet mismatch has probability at least
\(2(p-q_*)>.02024\) and at most \(2p_+<.03516\).
Two disjoint mismatches have joint probability
at most \(4q_*<.01489\). Apply the same covariance
argument to mismatches. The mean is above .31453,
the normalized covariance below 1.15591, and
the probability of mismatch density above .001
exceeds .46225. A single term \(a'\zeta^j\)
with \(a'\in\mathbb F_{16}\) can affect at most
one of the disjoint pairs. This proves the stated
bound of \(2^{62211861}\) additional terms even
after adding arbitrary elements of **all** proper
subfields. On this event \(S\) has full binary
degree. These are bounds on representing \(S\).
They leave open computing just a few projections.


## Using the shifts as search windows

From now on \(c=1\). Ask for the \(k\) bits
\(Y_0,\ldots,Y_{k-1}\) of the first character
with \(g\) independent quartet draws. Here
\(2\le k\le256,\ 1\le g\le56\). A shift adds
\(Au\) to \(z\) since \(K=AM_0\). For each
shift, reducing the new high word modulo \(Y\)
preserves its uniform law. On the entire draw,
the probability of any wrap is at most
\(gA(k-1)/Y<2^{-100}\). One may fail on a wrap.
The moment estimates above apply directly to the
unwrapped targets. The coupling is used for the
input, digit and proof checks. Neither the shifts
nor the ranks within a quartet are independent.

If any reply is odd, choose its first such shift,
then query the left half of its list of positions.
Continue in the left half on an odd answer and
in the right otherwise. The retained set is always
odd. At most \(\lceil\log_2 g\rceil+17\) further
queries reach one mark even in the presence of many
marks. Every mask can be applied inside the same
identity, but its new scalar answer still needs
to be acquired. Using a simultaneous address XOR
would require extra conditions on multiple hits.

### Return probability of the first vector

Let \(X\) denote one quartet's \(k\)-bit reply,
and \(X_1,\ldots,X_g\) independent copies. A miss
is \(\bigoplus X_i=0\). The normalized second
moment above gives a first success bound
\(k/(1/m+(k-1)(1+\rho))\) by Cauchy, using the
given \(g,p,q_*\) for \(m,\rho\).

For \(k\le4\) a Walsh character supported on
\(l\) bits has expectation in
\([0,1-2l(p-(l-1)q_*)]\) by the singleton
inequality. Thus failure is at most
\[
 2^{-k}\sum_{l=0}^k {k\choose l}
      (1-2l(p-(l-1)q_*))^g .
\]
The abstract law assigning \(q_*\) to each
two-bit word, \(p-(k-1)q_*\) to each one-bit
word and the balance to zero attains equality.

For \(k\ge5\) write \(x=\Pr(X\ne0)\), \(w_z=\Pr(X=z)\),
\(W_1=\Pr(|X|=1)\), and \(E=\sum_{z\ne0}w_z^2\).
Here \(|X|\) denotes Hamming weight. Put
\[
 h=1+\lfloor(k-1)q_*/p\rfloor,\quad
 a=\frac{k(2hp-(k-1)q_*)}{h(h+1)},\quad \delta=x-a.
\]
By the integer inequality
\[
 0\le\sum_{z\ne0}w_z(|z|-h)(|z|-h-1)
        \le h(h+1)\delta ,
\]
we have \(x\ge a,\ W_1\le(h+1)\delta/(h-1)\).
Each atom of weight at least two has mass at
most \(q_*\). Hence
\[
 E\le\min\{p_+ x,\ q_*x+(p_+-q_*)W_1\}.
\]
Conditional on exactly \(j\ge2\) nonzero copies,
the probability of zero XOR is at most \(E/x^2\).
Condition on all but two and apply Cauchy to
the two remaining translated mass functions.
Exactly one active copy always succeeds. This
gives failure at most
\[
 (1-x)^g+V_g(x)E,\qquad
 V_g(x)=\frac{1-(1-x)^g-gx(1-x)^{g-1}}{x^2}
 =g(g-1)\int_0^1 t(1-tx)^{g-2}\,dt .
\]
For \(g=1\) use \(x\ge a\) directly. Otherwise
on \([a,b]\), \(b=1.5a\), freeze the decreasing
\(V_g\) at \(a\). Using the linear weight bound
on \(W_1\) leaves a convex upper envelope, so
only both endpoints matter. For \(x\ge b\),
use \(E/x^2\le p_+/b\). The resulting bound
\((1-x)^g+(p_+/b)(1-(1-x)^g-gx(1-x)^{g-1})\)
is maximized at \(b\) or one, since its derivative
has the sign of \(-(1-x)+(p_+/b)(g-1)x\).

### Counting intersections of two replies

For two iid copies let \(l\) count their common
one bits. Sum over outcomes with **both** vectors
nonzero, without renormalizing. For integer \(s\),
\[
 0\le \mathbb E[(l-s)(l-s-1);\,X,X'\ne0]
 \le k(k-1)q_*^2-2skp^2+s(s+1)x^2
\]
for \(s\ge0\). Indeed the single and joint
probabilities of occupying each coordinate or
pair are squared. Add \(4q_*\) times the previous
single-vector weight slack. Restrict the left
side to equal nonzero vectors. For a weight
\(j\ge2\) the contribution per squared mass is
at least
\[
 (j-s)(j-s-1)+4(j-h)(j-h-1).
\]
For \(j=1\) replace 4 by \(4q_*/p_+\).
Call the least of these bounds \(M\). The
quadratic minimum over integers is attained
at one of the two integers bracketing
\((s+4h)/5\), with the singleton checked separately.
For \(h\ge5\) use \(s=\lfloor(k-1)(q_*/p)^2\rfloor\).
Then
\[
 E\le
 \frac{k(k-1)q_*^2-2skp^2+s(s+1)x^2
               +4q_*h(h+1)(x-a)}{M}.
\]
This too gives a convex upper bound on failure
on \([a,b]\) after freezing \(V_g\). The replay
tries it at \(12\le g\le17\).

At \(k=54,\ g=14\) we get \(h=15,\ s=3\),
\(a=.049117929345,\ M=114\) at \(j=13\).
With \(V_g(a)=61.61993833\ldots\) the respective
endpoint failure bounds are .49752159514 and
.41294910620. The tail is below .40834939230.
An independent rational calculation checked the
three bounds and the conditional net .50047482150.

### A sharper certificate for eight shifts

For \(k=8,\ g=18\) an independent researcher
obtained a tighter bound by separating returns
from exactly three nonzero copies. Here \(h=2\).
Write \(p_i,q_{ij}\) for actual marginals and
pair probabilities, \(w_l\) for total mass at
weight \(l\) in this subsection. The exact slack is
\[
 \delta=\tfrac23\sum_i(p_i-p)+\tfrac13\sum_{i<j}(q_*-q_{ij})
       +\sum_{l\ge1}\tfrac{(l-2)(l-3)}6 w_l .
\]
The total mass at one or at least four is at most
\(3\delta\). Put \(e=2p-7q_*,\ A'=e+3\delta,\)
\(P'=4e+6\delta,\ T'=8(7q_*-p)/3\).
The two-bit mass at a given vertex is at most
\(A'\). Expand \(2p_i-\sum_{j\ne i}q_{ij}\),
drop twice the singleton contribution and restore
the \(l-3\) contributions from weights \(l\ge4\)
using the slack identity. Summing before applying
the slack gives \(w_2\le P'\), using
\(l(l-3)\le2(l-2)(l-3)\) for \(l\ge4\).
Also \(3w_3\le2\sum q_{ij}-\sum p_i+w_1\),
so \(w_3\le T'+\delta\).

At a vertex, the incident three-bit weights divided
by \(q_*\) form a fractional matching on the other
seven vertices, since the loads are bounded by one.
The sum of squared edge weights is at most three.
At an extreme point the positive edges are disjoint
unit edges and odd cycles at half weight. To see
this, the incidence columns restricted to saturated
vertices must be independent. A tree component with
more than one edge has at least two unsaturated
leaves. A non-tree component must be unicyclic with
all vertices saturated, hence a cycle, and alternating
perturbations exclude even cycles. The claimed bound
then follows by counting vertices. Summing over
vertices and dividing by three bounds the three-bit
collision mass \(E_3\) by \(E_*=8q_*^2\).
Consequently \(E\le U'=E_*+A'P'+9\delta^2\).

The unnormalized three-copy return from a bad
weight is at most \(9\delta E\), and that from
three pairs is at most \(P'^2A'\). Two triples
can return with a pair only if the triples share
two bits. For a given triple of mass \(t\), the
others sharing two bits have total mass at most
\(3(q_*-t)\). This bounds the remaining contribution
by \(9A'(q_*w_3-E_3)\), including the three possible
positions of the pair.

Put \(V=V_{18}(a)\), \(K'={18\choose3}(1-a)^{15}\).
On \(0\le\delta\le.001\), the coefficient of \(E\)
after removing exactly three active copies is at
most \(V-K'a\), since \(x(1-x)^{15}\) increases
there. The coefficient of \(E_3\) after collecting
terms remains positive, with \(V-K'a-9K'A'>64\).
Thus failure is at most
\[
 (1-x)^{18}+(V-K'a)U'
 +K'\{9A'(q_*(T'+\delta)-E_*)+P'^2A'+9\delta U'\}.
\]
This is convex in \(\delta\), since the polynomial
outside the first term has nonnegative coefficients.
Test both endpoints and use the preceding linear
collision bound on \([a+.001,1.5a]\) and the same
tail as before. The gross floor exceeds .50230544.

### What the given moment bounds certify

For two through eight shifts the first \(g\)
certified by these bounds is sharp within the
rounded abstract moment box. The last column uses
one fewer copy and a feasible law giving that
success probability before debits. These witnesses
concern the information in the moments alone.

| Shifts | Copies | Gross lower bound | Shorter witness |
| ---: | ---: | ---: | ---: |
| 2 | 35 | .50413950 | .49632806 |
| 3 | 25 | .50894443 | .49614510 |
| 4 | 22 | .50752646 | .49224207 |
| 5 | 22 | .51163373 | .50091713 |
| 6 | 20 | .51069126 | .49938136 |
| 7 | 19 | .51058435 | .49968133 |
| 8 | 18 | .50230544 | .49112404 |

For five and eight the witness is uniform within
weights two and three, with total triple mass
\(k((k-1)q_*-p)/3\) and the pair mass making
the first moment \(kp\). At six and seven the
[exact masks and numerators](prime_norm_window_middle_lanes.py)
use denominator 300,000,000,000. All witnesses
have the specified marginal \(p\) and pair \(q_*\)
at every coordinate and pair. Their Walsh
coefficients are positive, so the witnesses
exclude every smaller copy count as well.


## Calendar and replay

No prior exclusions. Under Dirichlet GRH the
[full accepted draw](prime_norm_window_translates.md)
offers more than \(2^{221229661}\) prime starts
per position. The exact slot label is \(N=72(t+u\Delta)+17\).
For these small nonnegative shifts it lies between
\(X\) and \(2X\), has 100 million digits and is
17 modulo 24. Each candidate within a draw of
one seed is distinct by the gap argument. Across
seeds we sample with replacement and charge every
position.

Use the [Euler proof and independent replay](prime_norm_window_quartets.md)
with the [linear digit cap](prime_norm_window_strips.md).
When \((N-1)/D\bmod D\) is at most
\(2^{H_0-2\log_2 D}\), skip the proposal and
count the loss. Otherwise the base-3 Euler
congruence to minus one forces every prime factor
to be one modulo \(D\). A composite grouping
\((1+Dx)(1+Dy)\) would have
\(x+y\le xy+1\le2^{H_0-2\log_2 D}<D\), contrary
to the remainder. A prime passes both bases 3
and 6 by its residue. Replay independently at 6.

The shift changes the remainder by \(18AM_0u\),
zero or \(D/2\) modulo \(D\). There are at most
two short skip intervals per seed before wrapping.
For simplicity charge the original per-quartet
skip, seed and digit bounds for **all** \(56\cdot256\)
possible shifted quartets using the uniform coupling.
The digit tail is below \(2^{-252}\), and the sum
of these risks including wraps is below \(2^{-60}\).
The false union costs \(gk\alpha_0\mu\), even
for unselected positions, and execution costs .002002.
The remaining numerical allowance is \(10^{-18}\).
The [replay](prime_norm_window_middle_lanes.py)
uses 64 significant decimal digits for these bounds.
The displayed net floors are rounded down.

The projection uses 332,192,807 squares and at most
110,890,419 small products per power. It charges
.0066899224 T4 seconds per square, .002 seconds
per primary product and .003 for the independent
replay product, with one second per handoff.
This gives 2,444,125.938668 and 2,555,016.357668
seconds respectively. Deduct both, one CPU second,
75 reserve days, 4,700 seconds for each of \(4gk\)
translated starts and .0010003 per position from
365.25 days. Input uses \(27653725g\) bytes at
most. The remaining seconds must cover the queries,
input, any preparation overruns, decoding, transfer
and records.

| Shifts | Seeds | Scalar answers | Positions | Net floor | Seconds left |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 35 | 25 | 9,175,040 | .50213735 | 18,753,278 |
| 3 | 25 | 25 | 9,830,400 | .50694228 | 18,658,623 |
| 8 | 18 | 30 | 18,874,368 | .50030314 | 17,352,376 |
| 16 | 16 | 37 | 33,554,432 | .50489289 | 15,232,092 |
| 54 | 14 | 75 | 99,090,432 | .50047482 | 5,766,536 |
| 64 | 14 | 85 | 117,440,512 | .50345343 | 3,116,180 |

The smallest \(gk\) in the certified grid is
70 and the fewest scalar answers are 25. The
least certified seed count with a positive residual
is 14 at 54 shifts, using 387,152,150 bytes. The
intersection calculation lowered this seed count
from 15 in the preliminary sweep. These minima
describe the tested bounds and pricing. For a
separate reader per seed one can stop at the first
nonempty vector and bisect within that quartet.
Then \(1-(1-a)^g\) suffices before debits. At 14
seeds and 44 shifts this gives .50037064 net on
80,740,352 positions, up to 633 answers and
8,416,892 seconds left.

The original 56-quartet plan has net .500027405556
conditional on exact answers and the same model,
with 19,018,314.47 seconds left. The first character
for its 24-quartet decision already exceeds
a year's transfer at 320 GB/s on the density
events above, even at one bit per active term.
The new plans have no priced implicit reader.
The [direct search projection](prime_norm_window_reciprocal.md)
remains about 138,222 years for .50 on one T4 and
one concurrent M4 thread, assuming local density,
independent surviving prime flags and the cited
hardware rates.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_middle_lanes.py
~~~

* The small fields passed 480 trace, 80 bin,
  272 primitive permutation, four fifth-root and
  170 general dual checks. The dense control
  compared 720 pairs including 34 boundary ties.
  Moving the cut gave two errors and overfilling
  the period gave six.
* There were 577 sites across 800 slot checks,
  154 multiple-hit slots, 1,081 rejected aliases,
  125 tag comparisons and 15 untwists. Omitting
  the weight changed 273 point tests and reversing
  it changed 488. A wrong carry changed 25 sums
  and a reversed shift changed 46 replies.
  The support gate used 2,496 roots on 45 positions
  with 25 sites. Dropping the gate changed 23 bits.
* The 80 direct two-bit convolutions all differed
  from independence by more than .01 in normalized
  covariance magnitude. The subfield checks included
  152 fixed-field comparisons, 56 direct conjugations,
  280 odd-index checks, 33 constructed disjoint pairs
  and 76 wrong replies without the restoring phase.
* Bisection worked on 8,191 odd inputs through
  length 13. The address XOR failed on 5,047.
  The coupling checked 12,960 shift images and
  392 wrapped starts. Direct XOR convolutions
  reproduced 108 sharp elementary bounds and
  passed 36 further collision comparisons.
  Independent rational checks reproduced the
  small witnesses, the eight-shift endpoints
  and the 54-shift intersection certificate.

Five low-priority M4 runs used 5.22 CPU seconds
and 5.57 summed wall seconds, peak RSS 87,244,800
bytes. Separate moment checks used .60 CPU seconds,
.88 summed wall seconds and at most 79,527,936 bytes.
No physical prime tests, training, inference, holdout
use, GPU or Colab. A next test is to evaluate just
the consecutive low coordinates of the twisted
product by transposing the coefficient functional
through the sparse trinomial. Check how many
distinct unary correlations occur **after** all
their signs are combined, and price their acquisition.
