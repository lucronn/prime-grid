# Matching clipped roots on the two affine rows

## Protocol · 2026-12-20

Use the [paired TF25 guard law](prime_norm_cyclic_guards.md)
and the [two clipped unary lists](prime_norm_cyclic_rank.md).
A slot has a pair whenever their sum agrees with the
requested degree through \(D\) bits. Charge all surviving
pairs if the proposed reader visits them individually.
Try sharing either coordinate across slots, sharing short
windows, describing projections by arithmetic progressions,
or predicting the next carry from the leading location bits.
Compare with the [joint affine scan](prime_norm_half_batch.md).
Keep acquisition and the final prime proof separate.

* Extend the [complete graph phases](prime_norm_half_uniform.md)
  to a second moment over the **actual** anchor coset.
  Use shifted triangular windows and equal-frequency
  collisions. Require at least \(2^{67192823}\) matches
  per slot at depth 265,000,000 with probability above
  \(1-2^{-1685000}\). At depth 250,000,000 require
  at least \(2^{72192823}\) matches on each of the
  first \(2^{2000000}\) blocks per axis of a specified
  inner square for every six-million-bit carry suffix.
  Debit the union over all cells and both rows.
  No prime-density or independence assumption.
* The prime-researcher checked ten Fourier modes through
  conductor ten by complex sums. Recheck by exact
  cyclotomic counts at conductors six through nine,
  including negative modes, nonzero starting classes and
  two values of the shared low precision. Compare the
  linearized coordinate with the original uniform word.
  On translated triangular windows compare the exact
  target histogram with inversion and the grouped
  Fourier variance. Test the collision bound and require
  failure of at least one control omitting cross terms.
* At \(k=9,h=4,D=11\) independently repeat the agent's
  four-slot panel \(1+16\cdot5(a+ib)\) over both
  seven-bit words. Expect 12,288 common first and
  24,576 common second coordinates over unordered pairs.
  Test nonzero offsets and a second independent row.
  Include a frozen zero slope and compare clipped
  positive norm counts against the signed pairs.
  Bound the chance of separation below \(2^{1700000}\)
  at 250 million bits and \(2^{31700000}\) at 265 million
  bits by \(2^{-10700}\) each. These are distinct-slot
  comparisons. Check the distinction from a within-slot
  comparison and from independent flags.
* For a progression of accepted coordinates in the
  union of all physical slots, use a high divided
  difference of the implicit quadratic branch. Try
  order 1,024 on input increments of valuation 181,000
  and 35-bit indices. Seek a maximum length below
  \(2^{181037}\) from depth 186,000,000 onward.
  Check the predicted leading valuations at powers
  of two through 1,024 using the Catalan terms.
  At small orders through sixteen check by implicit
  recurrence and lifted outputs at irregular and
  consecutive indices. Test low precision and a
  non-power order as controls. Retire only exact
  covers with no extraneous points or cancellation.
  No restriction on how the steps are chosen.

Reject any claimed identity on one discrepancy. Use
small offline calculations on one low-priority M4
thread. Keep zero prior exclusions, proof and replay
allowances and the current calendar model. No prime
yield fitted from these arithmetic controls.

### Additional prediction before replay

An independent review predicts exact valuations at
**every** order, adding the binary digit sum minus
one to the minimum linear cost. Test all orders
through 1,024 and check dropping that correction
as the non-power control. Reprice the progression
threshold at a larger order if the identity holds.

### High-step correction after the first replay

The first local checks all passed. The proposed
universal progression length at depth 186,000,000
is **false**. The independent review identified an
affine construction when the step already has very
high valuation. Check the construction on small
grids and give a target-scale existence argument.
Retain the original result only for ordinary runs
and low-valuation steps.

For \(250000000\le D\le265000000\) combine the
orders two through 2,048 at a 35-bit index cut.
Use the actual count of slot and parity colors.
Require overlapping allowed valuation intervals
from 117,000 to \(\lfloor D/2\rfloor-40\).
Count high-valuation pairs separately by first
fixing their coordinate differences. Test the
bound per difference and the anchor expectation
on full small graphs, including transitions through
\(D-w-2=h\). Compare with freezing the high word
and assuming the two coordinates were independent.
Require more than \(2^{67075000}\) progressions
even in a mixed cover at 265 million bits, with a
simultaneous bound for the stated range. Distinguish
the mass of points covered from maximum length.

## Result

**Both coordinate projections are expensive to list
even as unions of progressions with arbitrary integer
steps.** At a 265-million-bit match the union over
both rows needs more than \(2^{67075785}\) such
progressions per axis. Almost all of the points
are on different slots' widely separated lists
in the sense quantified below. Fixing substantial
high bits of both coordinates still allows every
one of millions of subsequent carry bits to vary
jointly. These are statements about explicitly
describing the low matches, before the final test.
They leave open a sum which cancels whole classes
without forming either projection.

### Match law

Write \(k=166096420,\ H=2k,\ X=2^H,\ n=2^{22}-1\).
Use the two independent anchor words of length \(k+400\)
and one common slope word of length \(k+368\) from
the [paired law](prime_norm_cyclic_guards.md). For
the repeated odd wheel \(W'\) let
\(m=2^{d+1}W',\ h=d-4,\ m/96=2^h(W'/3)\).
The [wheel bounds](prime_norm_cyclic_prefix.md)
give \(110944625\le h\le111817598\).
For each of the \(2n\) physical slots put
\[
 \rho=(N-31)/96,\quad I=\max\rho,\quad
 f(u)=u(3u-1)/2,\quad g(t)=8t^2+3t.
\]
Keep \(f(u),g(t)\le I\) separately and match
\(f(u)+g(t)=\rho\bmod2^D\). The clips fit in
\([-2^{k-3},2^{k-3})\) and
\([-2^{k-4},2^{k-4})\), respectively.
Each list is injective on its entire enlarged
box for \(D\ge k\). For \(g\) the difference
quotient is odd. For \(2f\) the two factors are
\(u-u'\) and \(3(u+u')-1\) of opposite parity,
both smaller than \(2^k\) in absolute value,
and the second is nonzero. Each parity branch
\(f(2x+\epsilon)=6x^2+(6\epsilon-1)x+\epsilon\)
is itself a dyadic isometry in \(x\).

At \(D\le h+k+368\), even for a fixed slope each
target is uniform on one class modulo \(2^h\).
This remains true after a fixed translation.
We use no prime assumptions in the match counts.

### A second moment with ordinary coordinate windows

Inside the clips restrict to \(u=2v\) with
\(0\le v,t<2^{k-7}\). The last physical position
gives \(I>X/128\), so every such point fits.
Split each axis into \(2^s\) equal blocks. In any
fixed block take its lower endpoint plus the sum
of two independent uniforms below \(2^l\) where
\(l=k-8-s\). Use the two axis laws independently.
Put \(r=-3v,\ A=3\rho\), so the equation becomes
\[
      2r^2+r+24t^2+9t=A\bmod 2^D.
\]
Let \(Z\) be \(2^D\) times the triangular probability
of a match at the given target. For the stated
depths and \(0\le s\le2000000\),
\[
 E Z=1,\qquad
 E|Z-1|^2\le
 2^{244}\left(2^{D-2k+2s}+2^{2D-4k+4s+h}\right).       \tag{1}
\]

For a proof use the [complete graph transform,
formula (2)](prime_norm_half_uniform.md).
In the Fourier expansion of \(Z\) the constant
is one. Each reduced primitive graph sum of
conductor \(m_0\) bits is divided by \(2^{m_0}\)
and multiplied by the two probability transforms.
All positive conductors \(m_0\le l\) vanish by
the complete periods in at least one margin.
Write \(q=2^{m_0}\) at higher conductors.
Only odd \(a,b\) with \(a=b\bmod4\) contribute,
with normalized magnitude \(2^{1-m_0/2}\)
before the probability weights and phase
\[
  (CW-12a-9b)/48,\quad W=12a^2+b^2,\quad
  C^2=(93+96A)/W,\qquad bC=9\bmod16 .
\]
The other phase factor is independent of \(A\).

Let \(A=A_*+2^h w,\ N_*=93+96A_*\). Write
\(C=C_*(1+2^{h+4}y)\), so
\(N_*(y+2^{h+3}y^2)=3w\). This change permutes
each dyadic quotient by its odd difference
quotient. The varying phase is now
\(2^h C_*W y/3\). Thus each contributing mode has
mean zero. Two modes at the same conductor are
orthogonal unless \(C_*W\) agree modulo
\(2^{m_0-h}\). Squaring then forces equality of
\(W\) in that ring. With \(a'\) the signed residue
of \(-3a\) and \(b\) signed, this gives equality
of \(3W=4(a')^2+3b^2\) modulo the same power.

For \(j\ge0\) use shells with upper radius
\(B=2^{j+m_0-l}\) in the maximum norm and lower
radius \(B/2\) excluded when \(j>0\).
The geometric sum for a uniform interval has
normalized magnitude at most
\(\min(1,q/(2^{l+1}|a'|))\) at a nonzero frequency,
and similarly for \(b\). Squaring for the two
uniforms bounds the product of the weights by
\(2^{-2j}\). The number of ordered collisions
in this shell is at most
\[
 (1+7B^2/2^{m_0-h})\,36\cdot7B^2(1+\log(7B^2))^3 .
\]
Indeed each form value \(z\) has at most \(6\tau(z)\)
representations by embedding \(2a'+b\sqrt{-3}\)
in the Eisenstein integers and counting the six
units and the split-prime choices. Apply Cauchy
within each residue, then use \(\tau^2\le d_4\)
and sum over three divisors harmonically.

Consequently each shell has squared norm at most
\[
 4\cdot36\cdot7\cdot2^{87}
 \left(2^{m_0-2l}+7\cdot2^{2m_0-4l+h}\right).
\]
Here \(1+\log(7B^2)<2^{29}\). The triangle
inequality over fewer than \(2^{56}\) nonempty
conductor and shell pairs costs less than
\(2^{112}\) on the squared bound. Inserting
\(l=k-8-s\) proves (1).

If \(Z\ge1/2\) there are at least \(2^{2l-D-1}\)
matches since the product weights are at most
\(2^{-2l}\). Charge four times (1) for failure.
The two following panels each cost less than
\(2^{-22567812}\) after union over all physical
slots and all indicated blocks and suffixes.

* At \(D=265000000,\ s=0\) each slot has at least
  \(2^{67192823}\) matches.
* At depth 250,000,000 take \(s=2000000\) and use
  (1) at \(D=256000000\) for **every** translated
  target \(\rho+j2^{250000000}\),
  \(0\le j<2^{6000000}\). Each pair of coordinate
  blocks at each slot has at least \(2^{72192823}\)
  matches for each specified suffix of the carry
  \((f+g-\rho)/2^{250000000}\).

### Separation between physical slots

For different slots in the same row condition on
the first low target. The uniform anchor leaves
the slope word uniform. The second target is then
uniform on its compatible class modulo \(2^{h+e}\)
where \(e=\nu_2(i-i')\le21\). Across rows condition
on the slope and use \(e=0\). For a fixed \(u'\)
the enlarged \(t\) box has exactly \(2^{k-3-h-e}\)
compatible entries by isometry. They are distinct
at depth \(D\). The probability of a hit on a fixed
\(u\) and a specified translated \(u'\) on the other
slot is therefore \(2^{2k-6-2D}\). On reversing
coordinates the two parity branches give
\(2^{2k-4-2D}\). Extend only inside the boxes.

Sum over the first coordinate, both axes and fewer
than \(2^{45}\) unordered slot pairs. For any one
fixed signed offset the bound is \(2^{3k+39-2D}\).
For absolute differences below \(2^B\) multiply
by \(2^{B+1}\). At depths 250,000,000 and
265,000,000 take \(B=1700000\) and \(31700000\)
respectively. Each failure probability is below
\(2^{-10700}\). This includes all same-index
cross-row pairs, even a draw with equal anchors.
The assertion concerns the draw law. Freezing a
common slope to zero modulo the match modulus
would give quite different odds within one row.

### Low-valuation progression steps

Color each accepted coordinate by one witnessing
slot and the parity of \(u\). There are at most
\(4n<2^{24}\) colors. For the first projection
fix the parity by subsampling, then let \(x=(u-\epsilon)/2\)
and \(y=t\). For the second use \(x=t\) and
\(y=-3v\) for \(u=2v\), or \(y=3v+1\) for
\(u=2v+1\). In the latter direction multiply
the target by three, using \(3f(u)=2y^2+y\).
In either direction \(F(x)+G(y)\) has odd
linear coefficients and the leading coefficient
valuations \((A,C)\) are \((1,3)\) or \((3,1)\).
The chosen integer outputs satisfy \(|y|<2^k\).

At a fixed input \(x_0\) there is one dyadic
output for the chosen target. Its change at
\(x_0+z\) satisfies
\(Y=\eta z+\xi z^2+\gamma Y^2\) where the three
valuations are \(0,A,C\). The coefficient of
order \(r\ge1\) has valuation exactly
\[
 c_r=\operatorname{popcount}(r)-1+
 \min_{0\le j\le r/2}((r-j-1)C+jA).
\]
Indeed the Catalan term at \(n_0=r-j\) has
multiplier \(\operatorname{Cat}_{n_0-1}\binom{n_0}j\)
of valuation
\(\operatorname{popcount}(r-2j)+\operatorname{popcount}(j)-1\).
This is at least \(\operatorname{popcount}(r)-1\),
with equality at both endpoints. The linear
minimum is unique, so cancellation cannot change it.
The series converges for even increments.

Take \(r+1\) nodes of a single color among
\(4nr+1\) consecutive progression indices, all
below \(2^{35}\) for \(r\le2048\). Write \(w\)
for the valuation of the step on \(x\). If
\(w>c_r\) the divided difference at these indices
has valuation \(rw+c_r\). The leading degree
contributes exactly this and higher terms have
valuation at least \((r+1)w\), since the divided
differences of integer monomials at integral
nodes are integral. Replacing each output by its
representative modulo \(2^D\) preserves the
valuation if \(D>rw+c_r+35r\). Each denominator
is a product of \(r\) nonzero index differences.

Multiplication by the integer Vandermonde gives
a nonzero integer divisible by \(2^{rw+c_r}\).
Cofactor expansion bounds its magnitude by
\((r+1)2^{k+35\binom r2}\). This is impossible
when \(rw>k+\operatorname{bits}(r)+35\binom r2\).
Order 1,024 and \(w=181000\) work already at
depth 186,000,000. For \(D=250000000\) the
[integer check](prime_norm_matched_roots.py)
verifies that the permitted intervals for
\(2\le r\le2048\) overlap from 117,000 through
\(\lfloor D/2\rfloor-40\). The last endpoint
continues to grow with \(D\) by order two.
A smaller step valuation can be raised to
117,000 by taking a power-of-two substep. Include
one doubling if needed to freeze parity on the
first axis. Thus any progression of this type
has fewer than \(2^{117037}\) terms.

### What happens for larger step valuations

The first proposed universal length bound fails.
At \(D=186000000\) take an interior match from
the above inner square at higher precision. On
the even branch put \(w=D/2\). Vary \(x,t\)
in multiples of \(2^w\). Only a homogeneous
linear congruence on the two steps modulo \(2^w\)
remains. Two of the \((2^{w/2}+1)^2\) pairs in
a square have the same image. Their nonzero
difference has both coordinates nonzero by the
odd derivatives. Its multiples give an actual
progression with at least \(2^{k-3w/2-10}\) terms
inside the clips. This exceeds \(2^{26596400}\).
A large existing valuation cannot be reduced by
subsampling.

Instead count the points such high steps can
cover. Fix a color and use \(x=(u-\epsilon)/2,t\)
on that branch. If two different matches share
either low coordinate through \(w_0=\lfloor D/2\rfloor-40\)
bits, both differences have the same valuation
\(w\ge w_0\) by isometry. For fixed signed
differences \(2^wp,2^wq\) with \(p,q\) odd the
base point obeys
\[
   pF'(x)+qg'(t)+2^w(6p^2+8q^2)=0\bmod 2^{D-w}.
\]
After dividing its variable part by four this
fixes \(x\) as an affine function of \(t\) modulo
\(2^L,\ L=D-w-2\), with slope divisible by four,
or has no solutions. In the first target equation
modulo \(2^h\), substitution through \(\min(L,h)\)
bits determines \(t\) uniquely to that depth,
since \(g\) has odd difference quotient and the
other variation is even. If \(L>h\), lift \(t\)
freely and recover \(x\bmod2^L\). If \(L\le h\),
lift \(x\) freely and recover \(t\bmod2^h\).
There are at most \(2^{2k-h-L}\) base points,
as \(h,L\le k\) here. Each has probability
\(2^{h-D}\) of matching the full target.

There are at most \(2^{k-w}\) differences of
exact valuation \(w\) per axis, counting signs.
Sum the resulting geometric bound on ordered
pairs over \(w\ge w_0\). Per color it is below
\(2^{2H-2D-w_0+3}\). Flag all endpoints of these
pairs. The number of flagged points is at most
the ordered count. With probability of failure
below \(2^{-42807075}\) at any one depth in
the range, fewer than \(2^{H-D-18}\) points
are flagged over all colors, by Markov.
Apply (1) at each depth as well. There are fewer
than \(2^{24}\) depths. Except with probability
below \(2^{-22567000}\), simultaneously at each
one, the projection of even a single slot has
at least \(2^{H-D-18}\) unflagged coordinates
on each axis by injectivity.

An original progression with a higher step
valuation has at most one unflagged point per
color, including when flagged points intervene.
All other original progressions satisfy the length
bound above. Thus **any exact union** covering
the projection needs more than \(2^{H-D-117055}\)
progressions, over \(2^{82075785}\) at 250 million
bits and \(2^{67075785}\) at 265 million bits.
This does not price signed covers with cancellation,
covers allowing arbitrary extraneous points, or
direct parity queries. Even one bit per progression
at the latter depth takes over \(2^{67075718}\)
years at 320 decimal GB/s.

### Checks and cost

Run the [replay](prime_norm_matched_roots.py)
with the [offline single-thread command](prime_near_stream_order.md)
substituting its filename and omitting arguments.
All 5,040 exact phase comparisons passed. Fitting
a linear raw-word phase failed 896 times. Six
shifted window variances matched after grouping
28,160 modes, with 604 bins containing distinct
form values. Ignoring cross terms failed all six.
The replay matched 2,731 positive counts, the
predicted 12,288 and 24,576 overlaps and both
nonzero offsets. A frozen zero slope gave
393,216 overlaps per axis.

The valuation tests covered 2,101,248 Catalan
terms and 378 implicit coefficients. Omitting
the digit correction changed 4,072 predictions.
All 90 determinants agreed and one bit less
precision failed 51 times. The high-step panels
verified 1,560 progression terms. All 480
difference boxes and 240 nonempty mean panels
agreed. Fixing one high word gave deviations in
204 panels and the naive independent difference
rate failed all 240. Two low-priority M4 runs
used 2.17 CPU seconds, 2.45 summed wall seconds
and 52,756,480 bytes peak RSS. No GPU, cloud
or target-size tests.

The [paired schedule](prime_norm_cyclic_guards.md)
has over \(2^{k+377}\) eligible prime anchors
per slot and slope under Dirichlet GRH with zero
previous exclusions. Its .57910896 conditional
chance assumes exact timely acquisition, primary
proof and independent signed replay. These bounds
supply no reader within the remaining
16,082,413–17,631,792 seconds. The
[direct calendar](prime_near_stream_order.md)
still takes 138,830–159,129 years for 50% under
the independent-survivor model.
