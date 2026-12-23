# Short geometric sums after independent digit repairs

## Frozen checks · 2026-12-18

For the [repaired sampler](quadratic_line_radius_strip_repair.md),
take five words of \(n=2^{20}\) slots, \(Q=PH\), and the
full signed fold. Test whether exact synthesis of the
weighted high polynomial needs at least 599,000 arithmetic
progression pieces of length at most \(n\), with joint
probability above .9999. Allow different steps, off-support
terms, varying signs, cancellation and sharing between words.
Charge the lower tail of changed slots, exterior clipping,
all-hit digits, small cofactor order, mixed-sign triples,
duplicates and independent repair coincidences. Test the
bound both before and after clipping to the prize core.

* For width four and synthetic digits 5 and 7 with forbidden
  classes \(1,-1\), enumerate every start and step, every
  subset of available slots, and every repair choice at
  nonsingular digits. Compare the first two conditional
  moments for new strikes with the independent-coordinate
  calculation. Verify the conditional triple bound over
  every pair of digit draws. Require a triple of repaired
  slots that really remains collinear, and test for a
  four-point match involving a repair.
* At cofactor 37 take every placement of three of four
  slots in four progression positions and every sign triple.
  Vary the lone intercept across the cofactor at fixed
  strides. Check the unit-coefficient count for mixed signs
  and for two arrays. Require a spurious index alignment
  when the stride has small order.
* For actual signed arithmetic take \(X=2^{13}, L=1\),
  factors 7 and 17 and cofactor 37. Visit each intercept
  once at step \(29a+3\bmod Q\), with deterministic allowed
  digits for the control. Check the exact folded high
  polynomial against direct positive point counts and
  test the effect of forgetting high carries. Small local
  arithmetic only, no new prime labels or fitting.

## Which scalar is being synthesized?

Use the [repaired sampler](quadratic_line_radius_strip_repair.md)
with \(n=2^{20},\,M=5n\). Each array \(r\) uses independent
uniform \(a_r,b_r\bmod Q\). At \(j_{ri}=a_r+b_ri\bmod Q\),
replace every forbidden digit modulo \(p\mid P\) by a
fresh independent uniform allowed digit. Write \(j'_{ri}\)
for the CRT result and \(y'_{ri}=1+2j'_{ri}\bmod 2Q\)
in \([-Q,Q)\). In particular
\[
        j'_{ri}=a_r+b_ri\bmod H,\qquad Q=PH,\quad (P,H)=1.
\]
Call a slot repaired when at least one digit changed.
Every struck digit changes, and the other digits of that
slot stay fixed. The [four-class census](quadratic_line_window.md)
has 494,573, 494,894, 494,342 and 494,856 split primes
through \(2^{26}\), none dividing \(A\). Remove the 41,003
wheel primes to get 1,937,662 factors of \(P\), each
with two forbidden digits. Thus \(P<2^{50379212}\) and
\(H>2^{31913546}\) from \(Q>Y>2^{82292758}\).
Since \(PH=1\) modulo the primorial through \(n\), every
nonzero difference of two slot indices is a unit modulo
\(H\). Use the production bounds
\[
 .76788\le s=\prod_{p\mid P}(1-2/p)\le .77061,\qquad
 \lambda=\sum_{p\mid P}2/p\le-\log s<.265 .
\]

Let \(X=2^{166096417},\, A=X-1,\, Y=A/(L\sqrt X)\).
At \(T(y)=(y^2-1)/8\) put \(J=X/8-1\) and
\[
 B_h=[q^{1+X(8h+5)}]\Delta^9,\qquad B(z)=\sum_{h=0}^J B_h z^h.
\]
Choose the full positive cutoff \(Y_*=Y\) or the core
\(Y_*=(1-2^{-27})Y\). With the fixed order-\((2^{32}+1)\)
element \(\alpha\) and vector basis \(e_r\), the five
words equal a single vector coefficient
\[
 [z^J]B(z)F(z),\qquad
 F(z)=\sum_{r,i:\,|y'_{ri}|<Y_*}
               e_r\alpha^i z^{T(Ly'_{ri})}.
\]
Indeed \(1+X(8(J-T(Ly))+5)=A^2-XL^2y^2\).
After reducing both arguments to signed representatives,
write \(y'=y+2v\). The exact high address is
\[
       T(Ly')=T(Ly)+L^2\left((y+1)v/2+v(v-1)/2\right).
\]
The last term includes the cross terms between all digit
changes and the wrap. The small check below detects the
loss when the address is updated only linearly.

A piece uses a progression \(u+dt\bmod Q\) at consecutive
times \(0\le t<\ell\le n\). Its terms enter the same
signed fold and address map with arbitrary field or vector
weights, which includes geometric sums. Allow distinct
starts and steps, omitted terms, cancellation between
pieces and reuse across words. The lower bound concerns
exact synthesis of \(F\), equivalently an identity valid
for arbitrary section bits at its eligible addresses.
It also applies to representing the correction to the
original array, since a repaired site has a different
address from every original site on the event below.

## At least 1,198,000 repaired core slots

Let \(D\) count all repaired slots before clipping.
Its mean is \(M(1-s)\ge1202664.2432\). The strike sets
are independent across array–prime pairs by CRT. For
each \(p\), any two distinct slots in one array have
independent strike indicators since their difference
is a unit modulo \(p\). Include the event of a zero
slope at this prime.

Expose one array–prime pair at a time. Conditional on
the past let \(U\) be the slots in that array still
untouched, \(Z\) the number of them struck now, and \(w\)
the product of survival fractions at the as yet unseen
primes of this array. Put \(x_p=2/p\). The increment of
the conditional expectation of \(D\) is
\[
        w(Z-|U|x_p),\qquad
        \operatorname{Var}(Z\mid U)=|U|x_p(1-x_p).
\]
Its negative is at most \(nx_p<2\). Summing the
conditional variances, use
\(1-(1-x_p)^2\ge(2-2/n)x_p\) to telescope the squared
suffix products. The sum is bounded by
\[
       V=M(1-.76788^2)/(2-2/n)<1075736 .
\]
For a centered increment \(R\le2\) and \(0<\theta<3/2\),
\(e^{\theta R}\le1+\theta R+\theta^2R^2/(2(1-2\theta/3))\)
by the quadratic upper bound on the negative half-line
and the exponential series on the positive half-line.
Apply this to the negative increments and iterate
conditional expectations. Taking \(\theta=t/(V+2t/3)\)
at \(t=1202664.2432-1198010\) gives
\[
       \Pr(D<1198010)\le
        \exp[-t^2/(2(V+2t/3))]<.000043643 .
\]

The short cofactor progression has stride at most
\(2^{2n}\) by the dyadic central binomial bound for
the primorial. Its fewer than \(2^{22}\) extra steps
give \((Q-Y+1)/Q<2^{-100}\). For a uniform survivor
the chance of falling outside the core is therefore
at most \(e=(2^{-27}+2^{-100})/.76788\). The positions
after independent repairs are pairwise independent.
Even counting unrepaired positions, the probability
that eleven or more fall outside the core is at most
\(\binom M2 e^2/\binom{11}2<.000023526\).
Together these bounds retain at least 1,198,000
repaired positions inside both cutoffs.

## No third repaired site on a short progression

### The cofactor fixes the sign and index order

Write \(Y_{ri}=2a_r+1+2b_ri\bmod H\). These are
pairwise independent uniform residues. Exclude zeros
and coincidences up to sign between distinct slots,
at cost at most \((M+2\binom M2)/H\). Thus all final
addresses are distinct. A repaired position also
cannot match its own old address by reflection, since
that would require \(Y_{ri}=0\bmod H\), or by equality,
since a digit changed.

If the same piece contains three different repaired
addresses then, at three distinct times \(t_j\), its
odd coordinate modulo \(H\) takes values
\(\epsilon_j Y_{r_j i_j}\) with signs \(\epsilon_j=\pm1\).
Equality of the squared addresses permits **both** signs.
An affine function of time necessarily satisfies
\[
      \sum_{j=1}^3(t_{j+1}-t_{j+2})\epsilon_jY_{r_j i_j}
                    =0\bmod H
\]
with cyclic subscripts. If the three arrays are not all
the same, one array occurs exactly once and its intercept
has unit coefficient. For one array with mixed signs,
the coefficient of its intercept is a signed four times
a nonzero time difference, again a unit. Each such
equation costs \(1/H\) over the original uniform draws.
The union over **all** triples of slots, times and signs
costs at most \(8M^3n^3/H\), even for steps chosen after
seeing the repairs. It suffices to consider a single
array and a common sign.

Exclude additive order at most \(R=2n^2\) for any
\(b_r\bmod H\). There are at most \(d\) elements of
order \(d\) in a cyclic group, giving a charge
\(5R(R+1)/(2H)\). These three cofactor exceptions
together cost less than \(2^{131}/H\). On the remaining
event the congruence forces
\[
       (t_2-t_1)(i_3-i_1)-(t_3-t_1)(i_2-i_1)=0
\]
as an **integer**, since its magnitude is below \(R\)
and multiplication by \(2b_r\) kills it modulo \(H\).
Thus slot indices and piece times are collinear,
even when intervening terms of the piece lie elsewhere.

### Two independent digit constraints

At prime \(p\), a zero stride and forbidden intercept
would strike every position. The charge across the
five arrays is at most
\[
             5\sum_{p\mid P}2/p^2\le 5\lambda/n
                <.000001264 .
\]
All other prime coordinates hit at most two slots,
since \(p>n\). For a matched triple, the common sign
and integer collinearity imply that its repaired digits
are affine in the original slot indices modulo every
\(p\). In fact all nonzero time and index differences
are units modulo \(p\). If exactly one of those three
digits changed, the two unchanged digits uniquely
determine the original line, contradicting that change.
In particular four matches with even one repair on a
common line are impossible, since any affected prime
would have at least two unchanged matches.

For a triple of **three repaired slots**, each relevant
prime must strike exactly two of the three. At least
two distinct primes must do so. Their two pairs meet
at a vertex. Condition on all original draws. For a
vertex with \(d_i\) struck digits, each unordered pair
of its primes specifies at most one possible triangle,
since each prime has at most one other hit. At each of
the two specified primes, after fixing the other digits,
affineness uniquely determines one replacement, with
probability at most \(1/(p-2)\). The two constraints use
independent replacements. At a fixed vertex the original
digit strikes are independent across primes, so
\(\mathbb E\binom{d_i}2\le\lambda^2/2\). Summing, the
probability of any surviving triangle in the absence
of all-hit digits is bounded by
\[
         \frac M2\left(\frac{\lambda}{n-2}\right)^2
                   <.000000168 .
\]
The expectation here uses the full original law, so
no independence assumption after excluding a singular
draw is needed.

## Consequence and costs

The [replay](quadratic_line_radius_strip_pieces.py)
sums the unrounded bounds. Joint exception probability
is below **.000068599**. Outside those exceptions the
folded high polynomial has at least 1,198,000 distinct
nonzero repaired core terms. Each short progression
can touch at most two of them. Thus even arbitrary
overlaps and cancellations require **599,000 pieces**
across the five words. This holds for a single scalar
combination of the words with all five coefficients
nonzero as well. Longer pieces of lengths \(\ell_j\)
obey \(\sum_j\lceil\ell_j/n\rceil\ge599000\) by
partitioning. Pairing repaired sites gives two-term
pieces if arbitrary starts, strides and weights are
available. The incidence bound is sharp for representing
the repaired terms alone under those rules.

The [streamed sieve product](quadratic_line_radius_strip_repair.md)
further gives \(s<.76937\). The mean therefore increases
by at least \(M(.77061-.76937)>6500\) relative to the
conservative lower bound. Retaining the same gap \(t\),
variance bound and clipping charges gives **1,204,500**
repaired core terms and **602,250 pieces**. Both conclusions
hold for the ideal draws. Coupling to the actual cap of
\(2^{21}\) repair digits and the random block limits costs
at most another \(.000002774+2^{-100}\). The probability
of sampler failure or a workload exception is then below
**.000071373**. This union bound does not condition the
moment calculation on acceptance.

The workload probability is separate from the discovery
model. No exceptional arrays are discarded. Use the
[sampler's full costs](quadratic_line_radius_strip_repair.md)
with 75 days for setup, drawing and applying repairs,
lookup, retries and validation, 1 ms per original
slot, and two paths of \((4k-1)s_0+2k\delta\) seconds
for the deterministic proof and its independent replay.
Here \(k=83048208,\ s_0=.0066899224\) is the projected
square time and \(\delta\) is the modular doubling time.
The remaining annual budget gives the following seconds
per unit, allowing each column the whole budget.

| Doubling | Whole word | Short piece | Repaired tap | Piece at streamed bound |
| --- | ---: | ---: | ---: | ---: |
| Free | 4,121,213 | 34.400782 | 17.200391 | 34.215141 |
| 1 ms | 4,054,775 | 33.846203 | 16.923102 | 33.663555 |
| One square | 3,676,744 | 30.690692 | 15.345346 | 30.525072 |

These are ceilings for an implementation that also
pays for untouched positions and shared arithmetic.
An arithmetic identity specific to the section bits
could bypass polynomial synthesis. Direct evaluation
within these prices remains unverified. The bound
uses no trained model or empirical prime mean.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_pieces.py
~~~

The control checked 566 digit outcomes and 32 conditional
moment pairs. Four all-hit draws occurred across the two
synthetic primes. Among 1,081 nonsingular digit pairs,
96 draw–triple combinations had positive probability of
a collinear repaired triple. This falsifies a deterministic
two-site rule. The cofactor tests included 192 aligned,
576 mixed-sign and 768 two-array placements. Dropping
the order requirement gave 84 spurious alignments.
All 4,403 actual folded words agreed with positive
point counts, including 131 positive repaired positions.
Omitting the quadratic carry changed 34 answers.
An initial assertion detected a factor-of-two mistake
in the miniature address update. After correcting the
step to \(y'=y+2v\), the full replay passed. The final
run included the streamed bound and sampler cap. The
three M4 runs used .19 CPU seconds, .22 wall seconds
and at most 19,742,720 bytes peak RSS per process.
