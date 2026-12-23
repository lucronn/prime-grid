# Counting extra carries after keeping the entire wheel

## Protocol · 2026-12-20

Keep the [paired TF25 law](prime_norm_cyclic_guards.md),
zero historical exclusions and the normalized clips
of the [matched-root test](prime_norm_matched_roots.md).
Compare two ways of avoiding explicit lower-depth
lists. Require exact identities except where a draw
probability is stated. Run tiny offline checks on
one M4 thread without target labels or cloud work.

* Fix a first coordinate once for both rows and
  use one low inverse. Test a quadratic formula
  through \(3h+7\) bits for the second coordinate.
  At \(2h+3\) bits seek a common affine constraint
  on the slot and the high lift. Require a way
  to find every possible exact hit on a row by
  two endpoint searches and at most one linear
  or quadratic solve. Include initial carry,
  negative coordinates, repeated residues, gaps
  of nonprimitive integer length, one-point and
  horizontal lines, empty boxes and both anchors.
  Compare to direct summation and positive norm
  counts. Test affine extrapolation, an extra
  bit of quadratic precision, taking an integer
  primitive direction and dropping the determinant
  condition. Require a failing example for each.
  Price the shared scan against the earlier
  [low-class algorithm](prime_norm_half_batch.md).
* Let \(P=(m/96)2^j\) be largest with
  \(96P\le X/2^{70}\). First count prime witnesses
  at offsets from 1 through \(2^{69}\) in the
  first .49 fraction of each row. Then take
  \(\lfloor1.99\cdot2^{69}\rfloor\) signed nonzero
  offsets inside the row interval at every slot.
  Require more than \(2^{67}\) false contributions
  for each of the 44 fixed binary output masks on
  both rows simultaneously except with probability
  below .005 under Dirichlet GRH. Use the original
  moment constants, the same-slot large sieve and
  a charge for all 88 masks. No independent prime
  flags. Compare with counting source pairs after
  combining equal carries by XOR. On small rows
  check the signed offset construction, frozen
  first-label decomposition and independent prime
  marks by positive counts. Test a false carry
  that disappears after combining terms.
* Challenge sharing a short coordinate window even
  within one slot. Use the prime-researcher's
  displacement and midpoint condition, retaining
  all TF25 prime residues. Bound every possible
  clipped pair, allowing equal carry integers.
  Target spacing \(2^{2056600}\) per axis with
  failure below \(2^{-150}\). Check the implied
  local square test on small fields and its upper
  count for every unit norm, both axes, both signs
  and every displacement. Test the two-root bound
  along a primitive line and the need to remove
  common powers of two. Check small anchored lists
  by exhaustive signed pairs, including repeated
  anchor intervals. Use exact integer, rational
  or directed upper bounds at the physical sizes.

No price for explicit matches applies automatically
to a sum with cancellation. Keep the wheel modulus
and the final guard modulus distinct. Reject the
proposed algorithm or count on any contradiction
within its stated hypotheses.

### Line panel adjustment

The inverse and direct equality comparisons passed
in the first replay but its combined coverage
assertion failed. The clips preclude the selected
large strides needed for a horizontal repeat.
Add \(k=10,h=5,n=3\) including jump 128 on the
high word, and print the individual control counts.
Preserve the original cases.

The expanded panel hit 34 horizontal cases.
The first imprimitive examples also failed to
exercise the negative control. For low precision
14 the largest tested scale \(2^{10}\) still
distinguished four low index bits. Include
\(2^{13},2^{14}\) as common steps in that control.

## Result

One low inverse and a common slope suffice at a
fixed \(u\) for **both full rows**. All exact
solutions at that \(u\) come from at most one
quadratic per row, with a linear case on horizontal
lines. Scanning the first coordinate is still
more expensive in leading class count than the
earlier joint scan.

Alternatively the complete odd wheel together
with a dyadic modulus giving \(X/2^{71}<96P\le
X/2^{70}\) leaves more than \(2^{67}\) false
prime contributions to **each** fixed binary lag
before cancellation, except with probability
below .004624 under Dirichlet GRH. Writing one
bit per survivor for just one lag takes over
1.826 years at 320 decimal GB/s. There is no
such implication for a computation that combines
the survivors before visiting them.

### A line for every first coordinate

Use the [paired parameters](prime_norm_matched_roots.md)
\(k=166096420,\ H=2k,\ X=2^H,\ n=2^{22}-1,\)
\(h=d-4\in[110944625,111817598]\).
Write \(B=2^h,\ f(u)=u(3u-1)/2,\ g(t)=8t^2+3t\).
All targets \(\rho_i=(N_i-31)/96\) agree modulo
\(B\) on both rows. Put \(r=g^{-1}(\rho_0-f(u))\bmod B\),
\(0\le r<B\), and write \(t=r+Bz\). Set
\(\beta=(16r+3)^{-1}\) in the dyadic integers and
\(c_i=(\rho_i-f(u)-g(r))/B\). The equation
\((16r+3)z+8Bz^2=c_i\) gives
\[
  z=\beta c_i-8B\beta^3 c_i^2\bmod 2^{2h+7}.
\]
Substitution cancels the quadratic term, leaving
terms divisible by \(2(8B)^2\). The linear
coefficient of the inverse problem stays odd.
This reaches \(3h+7>H\) bits on \(t\), even at
the smallest \(h\).

Already modulo \(Q=8B\) the high word \(z\) is
affine in \(i\), with common slope
\(\beta s/(96B)\) for both starts. The enlarged
signed \(t\) box leaves a consecutive interval
\([l,l+U)\) for \(z\), \(U=2^{k-3-h}\).
For any two differences of solutions, the
determinant in the \((i,z)\) plane is divisible
by \(Q\), and smaller than \(2nU<Q\) in magnitude.
Thus every solution on a row lies on one line.
When both rows have two or more points their
directions are parallel by the same argument.

For \(z=ai+b\bmod Q\) count a prefix \(0\le i<j\)
by summing
\[
 \left\lfloor\frac{ai+b-l}Q\right\rfloor-
 \left\lfloor\frac{ai+b-l-U}Q\right\rfloor
\]
with two [Euclidean floor sums](pell.py). If
the total is positive, binary search for the
first and last slots. For more than one point
divide their difference by the count minus one.
Indeed the intersection of a lattice coset with
a line is a coset of a one-dimensional lattice,
and the box cuts a consecutive segment. Dividing
by the ordinary coordinate gcd instead may insert
points outside the congruence. Substitute this
progression into \(f(u)+g(t)=\rho_i\). The
quadratic coefficient is positive unless \(t\)
is constant, in which case the increasing slot
and positive stride give a nonconstant linear
equation. Check roots against the interval and
the full equality. True hits are automatically
inside the individual clips by nonnegativity.

This avoids a slot loop, including on long lines.
It takes polynomial work per first coordinate,
but the enlarged box has \(2^{k-2}\) of them.
Even the clipped list contains \(2^{k-6}\)
small positive or zero coordinates. Compare
\(2^{110730954}\) setups of a different kind
in the [earlier batch](prime_norm_half_batch.md).
Neither scan fits the deadline.

### A modulus close to the full height

Now consider an explicit congruence list modulo
\[
   P=(m/96)2^j,\qquad X/2^{71}<96P\le X/2^{70}.
\]
Here \(m=2^{d+1}W'\), with the full repeated
TF25 odd wheel. The [step bounds](prime_norm_prefix.md)
still give \(2^{k-458}<m<2^{k-456}\) after
the prescribed adjustment of \(d\).
Consequently \(k+386\le j\le k+387\),
\(K/2^j\le2^{14}\) for \(K=2^{k+400}\), and
\(\nu_2(P)=h+j\ge277041431\).
The modulus includes \(W'/3\), since the
factor three is already in 96. It is different
from the final pure dyadic guard cycle
\(2^{H-25}\). This result also covers explicit
matches at every divisor of \(P\).

Let \(\Delta_0=\lfloor255X/(256nm)\rfloor,\)
\(s=m(\Delta_0+b)\) for the shared random word
\(0\le b<2^{k+368}\). Put \(\gamma=\Delta_0/2^j\).
At physical slot \(i\) use the first
\(T=\lfloor1.99\cdot 2^{69}\rfloor\) nonzero
integers in increasing order in
\[
      [-\lfloor i\gamma\rfloor,
         \lfloor(n-1-i)\gamma\rfloor].
\]
There are enough since
\((n-1)\gamma\ge(n-1)(255\cdot2^{70}/(256n)-1)>T+2\).
Every shifted label \(N_i+96Pq\) stays within
the original row endpoints for every slope.
The one-sided control uses \(1\le q\le2^{69}\)
and \(0\le i<.49n\). The unused distance to the
last slot in this case exceeds \(2^{69}\) turns
by the same stride bound. All labels retain their
wheel units. A shifted prime has one positive norm
representation by the [ordinary mark](prime_row_lambert.md).
Both of its unary degrees fit the real clips.
It is a genuine match modulo \(P\) with nonzero
carry at this slot.

### Probability per lag

Assume Dirichlet GRH and use the [shared-slope
bounds](prime_norm_shared_phase.md)
\[
 u=.2811038975/2^{21},\quad v=.2811039304/2^{21},
 \quad c=.0790194197/2^{42}.
\]
The shifted prime probability lies in \([u,v]\)
at every slope. At distinct slots the pair upper
is \(c\) after averaging the slope, even for
different fixed offsets. Freezing the first
index \(a+ib\) leaves a contiguous interval of
slopes and second step \(m(i'-i)\), with unchanged
prime support, units and endpoint bounds. The
offsets were fixed independently of the draw.

For two shifts of the same slot the gap in
anchor units is \(2^j(q-q')\). The offset
difference is smaller than \(2^{71}\) since
the entire row length is below \(X\). At most
two prime factors exceed \(2^{25}\). In the
[fixed-gap large sieve](prime_norm_prefix_message.md)
the extra harmonic loss is at most
\((1-2^{-25})^{-2}\), giving
\[
 \eta=\frac{2\cdot31^2(1+2^{-820})(1-2^{-25})^{-2}}
                 {(83048000\cdot .69314)^2}
       <5.801\cdot10^{-13}.
\]
This step does not assume independent marks.

On \(I_0\) fixed slots let \(Y\) count shifted
primes divided by the number \(T\) of shifts.
Expanding all ordered pairs yields
\[
 E Y\ge I_0u,\qquad
 \operatorname{Var}Y\le I_0^2(c-u^2)+I_0(\eta-c)+I_0v/T.
\]
Use the one-sided variance bound with gap
\(I_0u-2^{67}/T\). The [circle Fourier estimate](prime_norm_one_index.md)
bounds every nontrivial character sum above by
92,701 over \(2^{22}+1\) elements. Each of the
44 lag coordinates is a nonzero linear functional
by the invertible lag basis change. Dropping the
two nonphysical ages leaves at least
\((2^{22}+1-92701)/2-2=2050800\) active slots.
Keep any fixed subset of that size on each lag.

| Slots | Shifts | Lower mean of \(Y\) | Upper probability of at most \(2^{67}\) |
|---:|---:|---:|---:|
| 2,055,209 | \(2^{69}\) positive | .2754818249 | .001804 |
| 4,194,303 | \(T\) signed | .5622076609 | .00001276 |
| 2,050,800 | \(T\) signed | .2748908390 | .00005254 |

The exact rational union over 88 lag events is
below .004624. This counts individual contributions.
Different slots can share a carry integer, and
an even total can vanish under XOR. It yields
no lower bound on the number of surviving XOR bits.

### Separation within a single slot

The following draw bound covers **all** pairs
of clipped matches modulo \(P\), even for the
same carry and without assuming primality or GRH.
With failure below \(2^{-161}\), distinct matches
in the same slot differ by more than \(2^{2056600}\)
in each coordinate. The [cross-slot bound](prime_norm_matched_roots.md)
at 265 million bits already applies between slots.

Fix the slope. Write
\(f(u)+g(t)=\rho_i+Pq\) and similarly for primed
coordinates. There are fewer than \(2^{74}\)
signed differences \(l=q-q'\) since both sums
lie in \([0,2I]\) with \(96I<X\).
An identical projected coordinate would imply
the same pair by dyadic injectivity. Orient a
nonzero small gap \(\delta\) as positive.
For \(u-u'=\delta\) and \(t-t'=\delta\)
respectively, the two equations are
\[
 \begin{aligned}
 (t-t')(8(t+t')+3)&=Pl-f(u)+f(u-\delta),\\
 (u-u')(3(u+u')-1)&=2Pl-2g(t)+2g(t-\delta).
 \end{aligned}
\]
Each right side is nonzero. The slopes in the
remaining coordinate are \(-3\delta,-32\delta\).
A smaller absolute factor \(e>0\) on the left
is at most \(2^{k-3}\) or \(2^{k-2}\) respectively
since the products have absolute values at most
\(I,2I\). There are four choices of factor and
sign. Fixing this factor makes the other left
factor affine in \(t\) or \(u\), with nonzero
integer slope. Hence the base points are on an
integer line. The free coordinate on the right
lies in one progression of step at least
\(e/(32\delta)\) by divisibility. The line has
parameter span at most \(2^k32\delta/e\) in a
primitive integer parametrization within the box.

Two independent restrictions make this count
small.

1. On a primitive direction \((a,b)\) the
   coefficient of degree two in \(2f+2g\) is
   \(3a^2+16b^2\) with valuation at most six.
   The tied valuations occur when \(a/4,b\)
   are odd, giving exactly six. Since the base
   target is prescribed modulo \(2^h\), the
   line parameter occupies at most two classes
   modulo \(2^\lambda\), \(\lambda=\lfloor(h-6)/2\rfloor\).
   Otherwise take three roots distinct at that
   precision. Their second divided difference
   would force the leading coefficient to have
   valuation at least \(h-2(\lambda-1)>6\).
   Thus a fixed signed factor contributes at most
   \(2+2\cdot2^k32\delta/(e2^\lambda)\) points.
2. To bound the constant two in that estimate,
   write \(x=6u-1,\ y=16t+3\). Both points have
   \(4x^2+3y^2=N_*\ne0\bmod p\) at every wheel
   prime \(p\ge5\), using the common wheel unit.
   Flip the sign of the appropriate coordinate
   of the second point if the selected factor
   is a sum. The squared norm of the displacement
   is \(Q=A\delta^2+B e^2\) with
   \((A,B)=(144,768),(144,12),(768,144),(768,16)\).
   The difference and sum vectors are orthogonal
   in the metric \(\operatorname{diag}(4,3)\).
   Their Gram determinant forces
   \(12Q(4N_*-Q)\) to be a square, allowing zero.
   This quartic in \(e\) is never a scalar times
   a square polynomial over the algebraic closure.
   The quadratics have disjoint roots and at most
   one has a repeated root. The Weil bound for
   quadratic character sums gives at most
   \((p+3\sqrt p+4)/2\) allowed residues, including
   up to four zeroes. In the repeated-root case
   removing the square costs at most one exceptional
   argument.

There are \(N=2063687\) such primes by the
[wheel census](prime_norm_half_occupied.md).
For the increasing sequence \(p_i\ge3i\) by
the residues modulo six. Hence the CRT density
of allowed small factors is at most
\[
     2^{-N}\exp(6\sqrt{N/3}+(4/3)(1+\log N))
            <2^{-2056476}.
\]
The replay rounds \(\log N\) up to 15, \(\log 2\)
down to .69314 and the square root upward.
The period is below \(2^{48574163}\), so rounding
either full interval up to complete periods
costs a factor below two. Summing the constant
two over both interval lengths and four signs
and choices costs at most
\(6\cdot 2^{k-2056476}\). In the other term
ignore the odd sieve and sum \(1/e\) harmonically.
Even at the largest gap the factor \(2^{-\lambda}\)
saves over 55 million bits before the gap and
harmonic losses. Thus fewer than \(2^{k+3-2056476}\)
pairs remain per gap and carry difference.

Each base point fixes one anchor residue modulo
\(2^j\), so there are at most \(2^{14}\) choices
among \(K=2^{k+400}\). This grouping by the
**difference** handles overlapping offset
intervals. Sum over fewer than \(2^{24}\)
slots, \(2^{74}\) differences and \(2^{2056600}\)
positive gaps. The failure exponent is at most
\(24+74+14+2056600+3-2056476-400=-161\).
The bound counts ordinary coordinate windows.
An implicit weighted sum can still use relations
between far-apart points.

### Reproduction and calendar

Run [the replay](prime_norm_wheel_carries.py)
with the [offline command](prime_near_stream_order.md)
substituting its filename and omitting arguments.
The local checks passed 10,752 inversions and
32,768 line panels with 566 exact hits and
664 independent positive counts. A linear lift
failed 10,304 times, one extra precision bit
failed 5,376 times, an ordinary primitive step
failed 39 times and wide strips gave 48 nonzero
determinants. Of 5,400 shifted labels, 1,623
were prime witnesses and 480 contributions
disappeared under per-carry XOR. All 2,970
frozen-pair counts matched.

There were 1,082,880 Gram tests, 31,872 local
residue counts, 80 primitive directions and
5,780 anchor differences, including 135
same-carry pairs. Dropping 12 broke 786,048
square tests. Two imprimitive controls failed.
Three low-priority M4 runs including the two
coverage adjustments used 3.45 CPU seconds,
3.65 summed wall seconds and 50,659,328 bytes
peak RSS. No GPU, cloud or target arithmetic.

The [paired budget](prime_norm_cyclic_guards.md)
retains .57910896 under Dirichlet GRH conditional
on two exact timely replies, zero prior exclusions
and the stated execution model. There are over
\(2^{k+377}\) eligible prime anchors at each
slot and slope. Each T4 proof and independent
signed replay uses at most 553,441,047 squares
at .0066899224 seconds and 774,689,257 linear
steps at zero to .001 seconds. With reserve,
input, setup, handoff and visits, 16,082,413–
17,631,792 seconds remain. Neither calculation
supplies the needed answers at this price.
