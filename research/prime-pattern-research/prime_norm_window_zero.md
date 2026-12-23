# Recovering the first decision from structured sums

## Protocol · 2026-12-20

Keep the [linear strip and 56-quartet sampler](prime_norm_window_strips.md)
including the guard squares, wheel through \(2^{25}\), no prior
exclusions, and first decision on 24 independent quartets.
Use the [prime-first estimate](prime_norm_window_translates.md)
on the full accepted law. The target of this test is the parity
at row zero, including every cancellation. Test three alternatives
before assigning any discovery credit.

* At \(n=32768\), replace the rank sum by a pair of displaced
  prefix sums. Compare with one centered binomial coefficient
  per reply bit, including all 17 address bits, and with two
  shifted geometric sums over the four-element field. Require
  exact agreement at both endpoints, all four translates,
  zero address and multiple hits. Check wrong shift, missing
  copy, missing wrap and raw tag controls. Test all submask
  identities on complete small periods.
* Test adaptive binary linear summaries, with nonlinear decoding,
  for \(n=32767,32768\). Use a legal shift of the uniform high
  word to bound the bias of every nonempty row combination.
  First bound wrong decisions, then test the stricter event of
  losing a genuine singleton on draws where the exact tree
  would succeed. Condition on empty physical rows and use
  a rank process on the projected answers. Compare grids
  of 15 and 16 bits, arbitrary sparse combinations and
  depths three through six. Check the projected rank bounds
  against exact small distributions. Distinguish a lost credit
  above the schedule's slack from a bound on all possible
  discovery methods.
* For the centered coefficient, test expanding the actual
  origin of the first quartet by Lucas submasks. Condition
  on the middle 8,192 bits, charge the loss in sieve level,
  and test endpoint cancellation, repeated submasks, carry
  and the 32,767-rank near collision. Target a lower bound
  above .50 on needing more than a whole T4 year at
  320 GB/s, after summing the 24 quartets per term.
  This concerns an explicit implementation.

Use single-thread offline arithmetic and small exact controls
only. Count setup, proof and independent replay. A cheap
description earns no speedup until evaluation is priced.
No production draws, fitted labels or holdouts.

### Refinement before the parent replay

For five probes, try splitting the projected law into
uniform pairs and affine planes. Peel planes until the
remaining support has no four distinct points of zero
XOR. Use the minimum weight of its linear dependencies
to bound the mass left outside the mode. In dimension
three use the sum of three coordinate masses. Check
transition slopes \(1,2,3,5/2,3\) and compare the
joint probability of an empty quartet and of a usable
singleton by counting nonempty quartets directly.

For explicit expansions compare a common origin with
24 separate origins. Use a 16-point template for
the gap estimate. Test that carrying into a rank bit
and using one fewer rank without an endpoint correction
both break naive versions. For non-dyadic length use a
fixed rank factor and full order \(P-1\).

### Refinement after the first controls

The submask loop initially removed only one bit at a time.
Check every subset independently for all 64 small words.
Use exact fractions for convolution comparisons because
dimension one can attain equality. Extend the plane argument
to dimension six using the length bound on binary relations
of minimum weight five. Also replay arbitrary large grids for
support up to 8,192 using the weaker rank-only collision count.
Keep the depth-six result even if its lower bound falls short.

The rank-only sparse estimate exceeded .011456 at its
worst support. Apply the same conditional bound to both
classes. Test a separate obstruction for any number of
proper-period binary probes by forcing a specified single
changed coordinate in each of two quartets. Charge every
false mark in both endpoint blocks.

## Result

On the 32,768-rank schedule, **one centered coefficient**
gives each desired bit. The address needs just 17 of these,
even internally. The coefficients can also be written as
differences of two range counts. The problem is evaluating
them. In the direct expansion using actual offset bits,
even after grouping the terms over all 24 quartets, the
probability of exceeding a full year of T4 traffic is
above .52685 under Dirichlet GRH.

For the first 24-versus-32 decision, replacing the exact
bit by five adaptive binary linear summaries of the 15-bit
residual grid loses at least **.0000300799** of the exact
tree's singleton credit if the probes never span the bit.
This exceeds the entire .0000274056 margin of the better
23-bit schedule. The bound allows any decision function
of the replies. It also holds on much larger grids if
every relevant combination has at most 8,192 extraneous
rows. New success credit elsewhere, more probes, or use
of additional candidate data would require another analysis.

## One coefficient for each bit

Use the [previous definitions](prime_norm_window_strips.md).
Write \(r=166096404,\ X=2^{2r},\ P=X/2^{18}\),
\(a=110730965,\ D=2^a,\ A=D/4,\ M_0=WJ,\ K=AM_0\).
Here \(W\) contains the primes from 5 through \(2^{25}\),
\(J\) is the 116,055-bit guard product and \(C=W/J\).
For one quartet use
\[
 \begin{aligned}
 u&=c+J^2 y,\qquad y=y_0+C v_0,\quad
 0\le v_0<Y=2^{221229713-\operatorname{bits}(C)},\\
 t_0&=(X+1+D(3+18u)-17)/72,\\
 F&=f(x)+b(v)=2x^2+x+9v^2-2v .
 \end{aligned}
\]
The wheel draw uses a uniform permitted \(y_0<C\) and a
uniform independent \(v_0\). A mark is the parity of the
number of sites at \(F=t_0+iK+dP\), \(0\le i<n,\ 0\le d<4\).
It includes all primes at \(N=72F+17\). A false mark
requires \(N=p' f'^2\) with prime \(p'\) and \(f'>1\).
The two unary sums \(L(q),V(q)\) contain one monomial
per integer with respective exponent \(f(x),b(v)\) in
\([0,3644P)\). The [guard squares](prime_norm_window_translates.md)
exclude every other translate even on partially clipped levels.

Take \(n=2^{15}, Q=4P,\ U=M_0^{-1}\bmod Q\).
Over the binary field in \(q^Q=1\), set \(q=1+z\)
so \(z^Q=0\). Put
\[
  Z(q)=q^{-1+Ut_0}L(q^{-U})V(q^{-U}),\qquad
  m=P-1-(n-1)A .
\]
At one site let \(R=U(F-t_0)\bmod Q\). Its exponent is
\(Q-1-R\). By Lucas, the coefficient at \(z^m\) equals
one exactly when \(R\) has zeros wherever \(m\) has
ones. The free bits are 15 consecutive rank bits starting
at \(A\), and the two top bits. Hence
\[
 R=iA+d'P,\quad d'=Ud\bmod4,
 \qquad [z^m]Z(1+z)=\text{quartet parity}.
\]
Indeed multiplying by \(M_0\) gives the desired levels
modulo \(4P\) and the guards remove spurious lifts. XOR
the 24 shifted products for the first query.

At each free place \(2^j\), the coefficient at
\(m+2^j\) selects the same sites with that bit zero.
For a singleton, complement these 17 bits and recover
\(d=M_0d'\bmod4\). When the multiplier is three modulo
four, XOR the low translate bit into the upper bit.
The all-zero reply is a valid address. No parity bit
is needed to decode a singleton. On other inputs the
probes return the XOR of complemented tags. As before,
only singleton successes enter the schedule.

### Two displaced sums

For any sequence of binary weights of total XOR zero
let \(c_i=\bigoplus_{j=0}^i w_j\). On the circle
modulo \(P\) define \(C(r)=c_{\lfloor r/A\rfloor}\)
on \([0,nA)\), zero elsewhere. With
\(r=U(F-t_0)\bmod P\), sum \(C(r)+C(r-1)\).
Only the desired rank boundaries survive, with weight
\(w_i\). Both the initial and final edge use a zero
outside prefix. All weights below have zero total.

* Parity uses even prefix bins. The low rank bit uses
  \(A\le r\bmod4A<3A\). Higher rank bits use even
  bins with the corresponding bit of the index set.
  This follows from the four cases \(i,1,i+1,0\)
  for the prefix XOR of consecutive integers.
* For a translate bit use even bins times the chosen
  bit of \(\lfloor F/P\rfloor\bmod4\), held fixed
  in both copies. The surviving bins start at 3,640
  modulo the real period count, divisible by four.

Thus a path can be evaluated by at most \(2\cdot55\)
quartet parity subcounts and 34 terminal subcounts.
There are at most three simultaneous cyclic interval
conditions per subcount. Splitting wraps into boundedly
many boxes and using offline dominance counting takes
\(O(2^r\log^2(2^r))\) comparisons per subcount on
explicit unary lists. Just one of those lists is too
large. The equal share of the remaining budget is
132,071.625 seconds per subcount.

A second identity uses the residual rows \(Y_h\)
at shifts \(hK/B\), \(B=2^s\le A\), after summing
all 24 quartets, ranks and translates. In the field of
four elements let \(\lambda^2=1+\lambda\), and put
\[
 Z_j=\sum_{h=0}^{B-1}\lambda^h Y_{h+j}.
 \qquad Z_0+\lambda Z_1=Y_0+\lambda^B Y_B .
\]
The right endpoint is the window shifted one **whole**
rank. Since \(3\nmid B\), \(1,\lambda^B\) are a
binary basis and the first coordinate returns \(Y_0\).
This uses a displaced window, so restrictions to a
fixed set of residual rows need not apply. Computing
either sum by expanding the rows inherits the
[explicit-list cost](prime_norm_window_strips.md)
at 70 remaining bits.

### What nearby coefficients reveal

For \(0<\delta<B\), the lower order \(m-\delta A/B\)
frees just the extra submask bits of \(\delta\).
It therefore gives \(\bigoplus_{h\subseteq\delta}Y_h\)
where inclusion is bitwise. The \(B-1\) masks are
independent by triangularity and have even weight.
They span precisely the even-weight subspace. This
formal calculation alone would allow the possibility
that the actual draw resolves the ambiguity. The
next bounds use its probability law.

## Wrong decisions on actual draws

Keep the [full-draw prime-first bound](prime_norm_window_translates.md)
under Dirichlet GRH. Denote the nominal single-slot
rate, its relative tolerance and the false charge by
\[
 H=2r+1,\quad p=1/(.03240017066179\,H\log2),
 \quad \epsilon=10^{-6},\quad \alpha=2^{-23},\quad
 \mu=4np .
\]
For each quartet let \(X_h\) be its contribution to
\(Y_h\). Rows can depend on each other arbitrarily.
Quartets are independent. Use ordinary unconditioned
draws after seed acceptance. All results below refer
to the two short schedules, \(n=32767,32768\).

### Sliding the high word

Changing the physical target by a fractional rank
generally fails to preserve the draw. Instead pair
\(v_0\) with \(v_0+l\bmod Y\), \(1\le l\le n\).
Both have the same law. Except on probability \(l/Y\),
this adds exactly \(lK\) to the target. For the XOR of
any \(k\) distinct rows, the difference then uses
only the ranks in \([0,l)\cup[n,n+l)\), and each
translate contributes \(2lk\) slots. All labels still
lie in the required bins and preserve all odd
congruences. Put \(x=8lkp\).

For the ordered second moment normalize by the full
rectangle size squared, with diagonal contribution
zero. At an off-wheel prime fixing a first slot and
a second translate leaves at most one second rank per
row, because the interval containing both blocks is
shorter than the prime. On \(B\le65536\) there is
also at most one row per rank, since the row varies
in an interval shorter than the prime. Thus the
fraction of possible second slots is bounded by
\(1/D_*\) where \(D_*=\max(k,2l)\), or \(D_*=2l\)
for arbitrary integral grids. With
\[
 \begin{aligned}
 z_0&=27564654,\qquad K_0=H^2/(2r z_0),\\
 v&=\log\big(1.782(40\log2+.5/(40\log2))
                   \cdot.03240017180909\big),\\
 \eta&=H/(40(2^{40}-1)),
 \end{aligned}
\]
the mean log gap factor is at most \(v/D_*+\eta\).
The chord of the exponential has slope below 1.3
through \(v+\eta\). A safe pair coefficient is
\[
 K_e=12.05153+7.382/D_*
 >K_0(1+1.3(v/D_*+\eta))+2^{-200}.
\]
For a second slot in a single physical row of
\(n+l\) consecutive ranks, use \(D_*=n+l\)
and round up to 12.052.

A singleton prime and no false marks in the difference
force a flip. The flip probability is at least
\[
             b=x(1-\epsilon-\alpha)-K_e x^2-l/Y .
\]
The two signs have probability at least \(b/2\)
each by equality of marginal laws. Thus any nonzero
character has absolute bias at most \(1-b\).
For every integer support size the [replay](prime_norm_window_zero.py)
uses both adjacent integers to \(38690/k\), clipped
to \([1,n]\), keeping the better bound. With all
rounding outward the minima exceed .0184389 for
15 bits and .0107562 for 16 bits. This is a
one-sided certificate, without optimizing \(l\).

### Charging a real lost singleton

Let \(E\) be the event that a quartet's physical
row has neither a prime nor a false mark. For a
mask of \(k\) **nonzero** rows, require both
endpoints of the coupling to satisfy \(E\). The
union of their physical slots has nominal mean
\(y'=4(n+l)p\). Count an edge prime first, debit
other edge primes and physical primes against it,
then charge all false marks and any wrap. This gives
\[
 b_E=x(1-\epsilon)-K_e x^2-12.052xy'
                        -\alpha(x+y')-l/Y .
\]
On this event the alias parity flips with both
physical rows empty. The two sign masses jointly
with \(E\) are each at least \(b_E/2\). For \(k\le3\)
one can instead count a single prime in the alias
window and no others in either window. The bounds
on the two masses are then
\[
 k\mu(1-\epsilon)-12.052k(k+1)\mu^2
       -\alpha(k+1)\mu,\quad
 1-(k+1)\mu(1+\epsilon+\alpha).
\]
The rank range here gives \(D_*=n\) even on large
grids. For the shift use the two adjacent integers
to \(30500/(k+1/2)\), clipped as before. Twice the
lesser joint mass exceeds .011456 in both cases below.

| Allowed nonzero rows per combination | Worst \(k\) | Conservative bound |
| --- | ---: | ---: |
| All on a 15-bit grid | 20,331 | .01145671 |
| Up to 8,192 on any integral grid | 4 | .01145676 |

For \(a_E=\Pr(E)\), the first two prime moments give
\[
 a_E\le1-\mu(1-\epsilon)+12.052\mu^2/2<.9843 .
\]
After conditioning on \(E\), every such character has
absolute bias at most \(1-q\), \(q=.011638\), since
\(.011456/.9843>q\).

## From bias to adaptive decoding

Allow a decision tree whose questions are binary linear
masks of the XOR of the first 24 quartets. Its masks,
stopping rule and final output may depend on previous
replies and independent randomness. The tree gets no
other candidate information. Freeze the randomness.
At each consistent leaf discard linearly dependent
questions, leaving rank \(d\). The leaf has weight
\(2^{-d}\) under a uniform input, so these weights
sum to one. Write \(w_*\) for the weight of leaves
where the queried masks do not span the desired
coordinate \(e_0\). Bounds below multiply by \(w_*\).

First consider a fixed projection of rank \(c\)
whose every nonzero character has absolute bias
at most \(1-q\). To sample a summand, take two
independent copies and choose one with a fair coin.
At remaining codimension \(c\) the difference
violates each of the \(2^c-1\) nonzero annihilators
with probability at least \(q-q^2/2\). Any difference
outside the existing span violates \(2^{c-1}\) of
them. A fresh uniform direction therefore enters
with probability at least
\(2(1-2^{-c})(q-q^2/2)\).
Once all directions are present the XOR is uniform.
This argument can be repeated in successive quotients,
with the fair bits hidden from subsequent choices.

Let \(F_0(t)=1,\ F_c(0)=0\) for \(c>0\), and use
\[
 F_c(t+1)=F_c(t)+s_c q\big(F_{c-1}(t)-F_c(t)\big).
\]
With \(s_c=2(1-2^{-c})(1-q/2)\), \(F_c(t)\)
lower bounds a uniform component after \(t\)
summands. Apply it at each unresolved leaf to the
\(d\) masks plus \(e_0\), for the wrong output tuple.
Summing leaf masses gives at least
\(w_* F_{d_{\max}+1}(24)/2\) probability of a
wrong decision. Rounded down for \(w_*=1\) this gives

| Grid | \(q\) | 3 probes | 4 probes | 5 probes | 6 probes |
| --- | ---: | ---: | ---: | ---: | ---: |
| 15 bits | .01840 | .0018483 | .00025577 | .00002889 | .000002697 |
| 16 bits | .01070 | .00025849 | .00002107 | .000001393 | .000000075 |

### Stronger uniform component through six dimensions

For the conditional law with \(q=.011638\), use instead
\[
                (s_1,\ldots,s_6)=(1,2,3,5/2,3,7/2).
\]
Here is a coupling proof. In the current quotient
translate the modal atom to zero. If the nonmodal
mass is at least \(s_c q/2\), pairing with the mode
gives a fair nonconstant pair with probability at
least \(s_c q\) when the mode has mass at least half.
If all atoms have mass at most half, pair antipodal
points of a circle partitioned into consecutive arcs
of their masses. The points are then distinct almost
surely. Either procedure gives the required progress.

Otherwise greedily subtract uniform affine two-planes
from the distribution, exhausting at least one atom
at a time. Let \(w\) be the probability mass removed.
The mode remains dominant since each plane takes at
least three quarters of its mass away from zero.
The remaining support contains zero and has no
four distinct elements summing to zero. If its
nonzero points have mass \(b'\), pair them with
the mode. We now get a one-dimensional jump of
probability \(2b'\) and a two-dimensional jump of
probability \(w\).

For \(c\ne3\) one has \(b'\ge s_c(q/2-w)\).
It suffices to consider \(w<q/2\), so the residual
support spans, as every nonzero functional has
mass at least \(q/2-w\) at one. Call this lower
bound \(h\). With \(m'\) nonzero points, the binary
relations have dimension \(m'-c\) and minimum
weight at least five. Indeed weights one and two
are impossible and weights three and four give
a forbidden plane. For relation dimension \(j>0\)
the length is at least
\(\sum_{i=0}^{j-1}\lceil5/2^i\rceil\).
To see this, remove the support of a minimum-weight
relation of weight \(d'\). Only its span is lost,
and adding it to a lift leaves at most \(d'/2\)
positions inside that support for one of the two
lifts. The remaining distance is at least
\(\lceil d'/2\rceil\). Iterate.

Thus for \(c\le5\) there is at most one relation,
and for six there are at most two. Independent
points cost at least \(h\) each by the dual basis.
With one relation of length \(l'\ge5\), every pair
in it can be isolated by a functional and every
point outside it can be isolated singly. This costs
at least \((l'/2+m'-l')h\). With two relations
in dimension six there are eight points. The three
nonzero relations have total weight at least 15
and at most 16, necessarily 16, so their weights
are \(5,5,6\). Grouping by the two relation bits
gives classes of sizes \(3,3,2\). Each within-class
pair can be isolated, giving at least \(4h\).
These bounds suffice for the displayed slopes.

For dimension three the residual nonzero points
are independent. Extend them to a basis. Each plane
is balanced on at least two of the three coordinate
functionals, so the sum of the three one-masses
removed is at most \(2w\). Hence
\(b'\ge3q/2-2w\), even if the residual span drops.

Finally, for every \(0\le t\le22\) the replay
checks
\[
 F_{c-2}(t)-F_c(t)\ \ge
 L_c\big(F_{c-1}(t)-F_c(t)\big),\qquad
 (L_2,\ldots,L_6)=(4,4,5,6,7).
\]
The corresponding minimum positive-denominator
ratios exceed \(5.35,5.51,5.32,8.33,9.06\).
Thus the gain from the plane jumps compensates
for all mass lost from the pair estimate, proving
the recurrence by induction. Dimension one uses
just the pair argument. This construction can be
done on projected atoms, lifting within each coset
by its conditional law. Previously hidden uniform
bits absorb any component inside the old span.

### Actual singleton losses

Let \(T_1\) be the event of exactly one physical prime,
no false marks, and a usable code in one quartet.
Conservatively debit one possibly unaddressable slot
at \(u_1=(1+\epsilon)p\) even on the exact schedules.
Write \(t_1=\Pr(T_1)\). For the prime and false
counts \(C_1,F_1\), use both the singleton moment
bound and
\[
 2[C_1+F_1>0]-C_1-2F_1\le[C_1=1,\ F_1=0].
\]
Consequently
\[
 \begin{aligned}
 a_E&\ge a_0=1-\mu(1+\epsilon+\alpha),\\
 t_1&\ge\max(t_*,\,2(1-a_E)-b_*),\\
 t_*&=\mu(1-\epsilon-\alpha)-12.052\mu^2-u_1,\qquad
 b_*=\mu(1+\epsilon+2\alpha)+u_1 .
 \end{aligned}
\]
For \(24t_1 a_E^{55}\) the minimum of this envelope
occurs at \(a_0\) or \(1-(t_*+b_*)/2\), since the
linear branch times the power can have only an
interior maximum, and the other branch increases.
Both sizes give \(24t_1a_E^{55}>.13912859\).

At any unresolved leaf, deleting column zero preserves
rank \(d\), since otherwise a combination equals
\(e_0\). Condition on one usable singleton in the
first 24 quartets and the other 55 empty. The
projected answers from 23 independent empty quartets
have a uniform component at least \(F_d(23)\).
Adding the singleton preserves that component. If
instead the sole singleton is in the other 32,
one can also use 23 independent empty quartets.
For each leaf take whichever event puts the sole
prime opposite the branch chosen. The exact parity
tree succeeds on this draw, whereas a one-primary
search confined to the chosen branch misses it.
The probability charge at that leaf is at least
\(24t_1a_E^{55} 2^{-d} F_d(23)\). This allows any
subsequent processing within the chosen branch.

The following floors multiply by \(w_*\). They
apply to all binary linear summaries on the 15-bit
grid. On larger grids every combination at the
leaf, after deleting column zero, must involve at
most 8,192 rows for this same proof.

| Probe cap | Uniform component | Lost singleton probability |
| ---: | ---: | ---: |
| 4 | .00167471795 | .0002330011 |
| 5 | .00021620283 | .0000300799 |
| 6 | .00002579931 | .0000035894 |

At five probes this exceeds both exact schedules'
margins for \(w_*=1\). This includes using any
five of the lower submask orders, even adaptively.
The depth-six estimate falls short. This prices the
loss against a particular exact selector on common
draws. A different selector could earn credit on
draws where the exact one fails. Also the proof,
seed, and execution debits already include possible
overlaps, so one cannot subtract the table from a
net lower bound to infer an upper bound on success.

### Arbitrarily many proper-period probes

For \(2\le B\le65536\) dyadic, take
\(l=\max(1,32768/B)\) in the high-word coupling.
Both endpoint blocks now consist of \(lB\) consecutive
fractional indices per translate. At each off-wheel
prime at most one index per block can match. Thus
the pair constant 12.052 applies for a specified
first row against the full union. With \(x=8lBp\)
the probability of a single changed coordinate at
a specified row is at least
\[
 (x/B)(1-\epsilon-12.052x)-\alpha x-l/Y
 >\pi_B,\qquad
 \pi_B=\begin{cases}.0201/B&B\le32768,\\
                     .0101/B&B=65536.\end{cases}
\]
Use 24 independent pairs and fair orientations.
Thin the two disjoint outcomes for rows zero and
\(B/2\) to exactly \(\pi_B\) each. If both occur,
toggling the two orientations preserves the reply
of **every** proper-period mask on the cyclic grid
and reverses the target. All proper periods divide
\(B/2\). Counting just one of each outcome gives
error at least
\(24\cdot23\,\pi_B^2(1-2\pi_B)^{22}/2\),
above .000026849 at \(B=64\) and
\(6.55\cdot10^{-12}\) at \(B=65536\).
This concerns proper-period masks. General even
masks need not respect this pair of coordinates.

## Expanding the actual origin

A remaining implementation would directly sum the
nonzero Lucas terms of the offset. Test two versions.
In the first, factor the origin of the first quartet
from the whole sum. In the second, expand each actual
origin separately and group equal submasks. The
following bounds already include cancellation inside
each grouped term.

### Conditioning on the middle word

Use the block of \(d_0=8192\) bits beginning at
place \(A\) of the exponent \(-1+Ut_0\bmod 4P\).
Denote this word by \(\delta\). Up to a fixed additive
offset it is \(C^{-1}y\bmod2^{d_0}\), since
\(UJ^2=C^{-1}\bmod4P\). Each word is exactly uniform
even at fixed passing \(y_0\), by the independent
high word. Condition on the words of all 24 quartets.
The remaining draws are independent.

In the [prime-first calculation](prime_norm_window_translates.md)
this leaves \(C Y/2^{d_0}\) consecutive progression
terms before the wheel, with slope multiplied by
\(2^{d_0}\). All odd residue counts and density
ratios persist. Use
\(z'=27564654-d_0/2=27560558\) in the Selberg square.
The combined modulus exponent satisfies
\[
 a+5+2\cdot116055+d_0+3200+2z'<r .
\]
After the 128-term-degree wheel bound, the signed
endpoint error divided by the progression length
has binary exponent at most
\(r+32+3456+2z'-(221229712-d_0)\le-512\).
At fixed passing wheel class there are still
more than \(2^{r+6000000}\) terms. Shifts of either
sign by up to \(2^{d_0}+2n\) ranks preserve the
guard squares and the high bin. All shifted labels
are between \(X/2\) and \(2X\), so using
\((2r-1)\log2\) for the lower logarithm preserves
the \(10^{-6}\) tolerance and \(2^{-23}\) false
charge, including the previous square-divisor tail.

### The grouped terms are endpoint differences

Factor \(q^{A\delta}\) from the product and write
the remainder as \(Z_b\). For the dyadic schedule
use order \(m\) as before. Equivalently for either
rank count use order \(P-1\) with the fixed extra
factor \(\sum_{i<n}q^{Ai}\) inside \(Z_b\).
For the dyadic length this factor is exactly
\(z^{(n-1)A}\). The short length needs the missing
endpoint correction. Call the chosen order \(m_*\).

For each \(j\subseteq\delta\) a grouped summand is
\([z^{m_*-Aj}]Z_b(1+z)\). Even when expanding the
full origin, summing over all submasks of the
exterior bits first gives precisely this grouping.
A nonzero group needs at least one nonzero original
term. The identity
\[
 \sum_{b\subseteq j}(1+z)^{Ab}=z^{Aj}
\]
expresses the coefficient as the XOR of the original
rank windows shifted by \(b-\delta\) for all
\(b\subseteq j\). With a common origin the same
shift applies to all 24. With separate origins
the shifts are specific to each quartet.

With probability at least \(15/16-2^{-90}\), the
lowest set bit is at \(e\le3\) and at least 3,584
further ones occur outside positions \(0,1,2,3,15\).
This follows by Hoeffding on 8,187 unconstrained
bits. Write \(B'=2^e,\ j=B'+u'\), choosing \(u'\)
from those further ones. For each \(b\subseteq u'\)
the two shifted windows differ at just
\[
             [b,b+B')\ \cup\ [b+n,b+n+B')
\]
before the common translation by \(-\delta\).
All intervals are disjoint. Starts are multiples
of 16, and any overlap across endpoints would
require two starts differing by 32,768, impossible
since bit 15 was omitted. This also treats the
near collision at \(n=32767\).

Reserve \(3-e\) fixed active bits in \(u'\). In
eleven disjoint pools of 256 further ones each,
select one per pool, with the eleven indices summing
to zero modulo 256. This gives \(256^{10}=2^{80}\)
choices. Each has 32,768 endpoint ranks. Two
different choices differ in at least two pools, so
at most a quarter of the ranks coincide. Their
symmetric difference has 49,152 to 65,536 ranks
per translate, and consists of disjoint copies
of the same 16-point template given by the two
endpoints, the \(B'\) local offsets and the reserved
bits. The blocks from common choices cancel as units.

### Averaging the gaps on the template

Within one translate the off-wheel part of any
nonzero gap divides a rank difference of magnitude
below \(2^{d_0+2}\). Its contribution to the log
factor is at most
\(u_*=(d_0+2)/(25(2^{25}-1))\).
Across translates, outside the prime divisors
of the 120 nonzero template differences, at most
one point in each template can match a specified
residue. Those exceptional primes cost at most
\(120u_*\) in total. Normalizing again by all pairs
and treating the diagonal as zero gives
\[
 L_1\le u_*+\tfrac34(v/16+120u_*+\eta),\qquad
 \frac{H^2}{(2r-1)z'}(1+1.3L_1)+2^{-200}<12.414 .
\]
For \(k'\) endpoint ranks put \(\nu=4k'p\).
The chance that two grouped bits of one quartet
differ is at least
\(\nu(1-\epsilon-\alpha)-12.5\nu^2>.01767213\)
by concavity and both endpoints. It is below
\(1/2\) by a union bound. Let \(\rho\) be one
minus twice the smaller endpoint bound.

With the first quartet's common word, pairwise
signed correlations after all 24 quartets are
bounded by \(\rho^{24}\). If at most \(2^{67}\)
of the \(2^{80}\) grouped terms are one, or at
most that many are zero, the absolute signed
average is at least \(1-2^{-12}\). The second
moment therefore gives probability at least
\[
 (15/16-2^{-90})\left(1-
       \frac{\rho^{24}+2^{-80}}{(1-2^{-12})^2}\right)
 >.54202
\]
of exceeding the limit for both values.

For separate words discard from each family's
\(2^{80}\) choices every \(j\) also contained
in any other word. Its weight is \(15-e\ge12\),
so the expected discarded fraction conditional
on the generating word is at most \(23/4096\).
By Markov the expected fraction of quartets
with at least \(2^{79}\) unique groups is at least
\(\beta=(15/16-2^{-90})(1-46/4096)\). Such a
group cannot cancel against another quartet.
Given all the words, each qualifying quartet
independently fails the two-sided threshold with
probability at most
\[
              f_*=(\rho+2^{-79})/(1-2^{-11})^2 .
\]
If \(b\) quartets qualify, use the concave chord
\(1-f_*^b\ge(b/24)(1-f_*^{24})\).
Thus the probability of more than \(2^{67}\)
surviving groups is at least
\(\beta(1-f_*^{24})>.52685\).
Even one transferred bit per such group exceeds
the annual 80,787,456,000,000,000,000 bits at
320 GB/s. This retires explicit lists of these
terms. It leaves open a direct contraction that
avoids forming them.

## Calendar, replay and decision

Use the [linear schedule](prime_norm_window_strips.md)
with no historical exclusions. There are more than
\(2^{221229661}\) prime choices per position under
Dirichlet GRH. The 56 independent quartets contain
7,339,808 or 7,340,032 positions and use at most
1,548,608,600 input bytes. With exact timely replies
the respective conditional floors are .500020524640
and .500027405556. The second now uses 17 internal
tag coefficients. The same schedule charges the
whole false union, seed, proof guard and digit tails,
and .002002 execution loss. It allows one deterministic
primary at base 3 and independent replay at base 6
with the [remainder criterion](prime_norm_window_quartets.md).
The projected costs are 2,444,125.938668 and
2,555,016.357668 seconds. After 75 reserve days,
one CPU second, .0010003 seconds per position and
4,700 per real start, the remaining 19,018,314 seconds
must cover acquisition, input, decoding, transfer,
records and any setup overruns. Counting formal
coefficients supplies no timing for an implicit
implementation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_zero.py
~~~

The [replay](prime_norm_window_zero.py) matched
24,576 cyclic sites, 192 hits, six zero tags,
294,912 submask bits, 288 shifted streams,
1,473 grouped orders and 828 exact convolution
steps. Wrong shift and missing copy gave 384
and 1,728 errors. Reading the raw field bit
failed 72 streams. Moving the endpoint broke
176 grouped orders. Six short-length replies
failed without the correction. The original
subset iterator missed branches, and decimal
rounding stopped an equality check. The final
controls enumerate all subsets on six bits and
use exact rational comparisons. Five low-priority
single-thread M4 parent runs including both stops
used 3.66 CPU seconds, 3.85 summed wall seconds
and 62,308,352 bytes peak RSS. No GPU, Colab,
production tests or predictive holdouts.

Independent prime-researchers checked the prefix
and single-coefficient identities, the endpoint
groups and their gap estimate, the field projection,
the conditional edge bounds and the five-dimensional
coupling. Separate small checks included 2,048
binomial tags, 360 field decodes and 5,502 grouped
submasks. These are arithmetic checks, with no
measured enrichment claim.

No qualifying prime or annual method follows.
The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
require the first discovery of a distinct qualifying
prime for the $150,000 award. Record verifiable UTC
priority at deterministic proof, preserve the
reproducible certificate and all screening, software,
hardware and timing details, enable unrestricted
independent replication and verification, and obtain
EFF-approved refereed publication. The [direct
projection](prime_norm_window_reciprocal.md) remains
about 138,222 years to 50% on one T4 and a concurrent
M4 thread. Next test whether the centered unary
sections admit a low-rank contraction or a direct
count without listing sites or origin submasks.
