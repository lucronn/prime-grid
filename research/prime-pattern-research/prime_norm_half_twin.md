# One more anchor bit with two masked norm replies

## Protocol · 2026-12-19

Construct a two-row version of the [fixed TF25
sampler](prime_norm_prefix.md). Each row has \(n\)
positions, the same slope, independent anchors
and the current unit residues. Keep the physical
stride computed for capacity \(2^{22}\) even at
smaller widths. Reveal the full slope and all
but the top bit of each anchor. Allow one final
proposal, with its actual integer used for
verification after the choice. Can disclosing
just one more anchor bit, on A alone, change
the available probability bound from strictly
below half to above half?

* Initial arithmetic for \(n\) near 3,720,508
  suggests a narrow crossing. Use the
  [same-slot sieve](prime_norm_prefix_message.md)
  for the negative direction, including any
  selector of a position. For the construction
  try two ordinary 45-bit replies. Use the real
  A row. Fold both completions of B, attaching
  the same address to a slot under either bit.
  Retain a random fraction of B by a pairwise
  independent affine binary mask on the slot
  and completion. Start at 7/8, try 27/32, then
  optimize the bound. Charge both B completions
  and false marks. Test common widths \(7L/4\),
  3,720,508, and a discrete sweep near the
  crossover, \(L=2^{21}\).
* Credit A singleton or pair, and B singleton
  or pair at half rate on A empty. Also use
  the prime-researcher's refinement crediting B
  on A triples detected by the cubic checksum.
  Compare the crude empty-row bound and the
  proof using the second-moment slack at four
  or more A hits. Include corrections from
  same-slot twins, execution and proof distance.
  Bound the overlap of bad slopes before
  averaging the two replies. Test the conditional
  inequality on small correlated count laws,
  the pointwise thinning bounds, and an adverse
  slope mixture against multiplying average rates.
* Compare an independently coded two-lift
  selector with positive counts and FLINT primes
  on toy progressions. Exercise the two high
  words, no answer, address zero, twin collisions,
  false marks, odd checks and the two mask sizes.
  On the physical inputs charge the packed random
  words, all potential labels, seed, selection,
  proof and replay. Require a timed way of obtaining
  the two replies before crediting any speedup.

## Result

With **3,670,016 positions per row**, if both
highest anchor bits are hidden, even with free
unlimited computation on every other bit the
probability of selecting one prime is below
**.49987244**. Reveal A's top bit. Two specific
45-bit sums suffice for a net floor above
**.50012757**, including proof distance, false
marks, twins and the execution debit, provided
both sums can be obtained and checked in budget.
At 3,720,508 positions the corresponding bounds
are .49999928 and .50269834.

This is an information comparison on a specified
sampler. The positive result still needs a fast
reader of the two sums. In particular it costs
work on both possible B completions. A direct
calculation has the high bits of both rows.

### Inputs and negative comparison

Use the same [fixed TF25 origin and stride](prime_norm_prefix.md)
as for the [full-width design](prime_norm_half_quotient.md).
The capacity used in computing the stride stays
\(2^{22}\). Draw the two independent anchors
uniformly below \(K=2^{k+400},\ k=166096420\).
For \(L=2^{21}\) put
\[
 u=nU/L,\quad v=nV/L,\quad F=n(n-1)C/L^2,
 \qquad U=.2811038975,\ V=.2811039304,\ C=.0790194197 .
\]
Assume Dirichlet GRH and zero prior exclusions.
At fixed slope each row has mean prime count
\(\mu\in[u,v]\). The ordered second moment has
upper \(F\) after averaging over the slope.
The proof uses the [original moment bounds](prime_norm_half_mix.md).
Both rows have the same conditional law.

If both high bits are hidden, the probability
that a row contains a prime in either completion
is at most \(2v<1\), conditional on every slope.
The two possible menus are independent at fixed
slope. Any selected slot can then be prime on
at most half of the high-bit draws, except for
a twin prime occurrence at the **same** slot
under both high bits. The [fixed difference
sieve](prime_norm_half_aliasloss.md) bounds that
probability by \(\eta=7.15\cdot10^{-13}\)
per slot. For any choice of one slot from the
visible information the resulting upper is
\[
             \frac{1-(1-2v)^2+2n\eta}{2}.                 \tag{1}
\]
This is increasing through the stated interval.
The last integer width for which (1) certifies
a strict gap below one half is 3,721,602.

### Construction after revealing A's high bit

For an address \(x\) use its natural 22 bits
in the [verified binary field](prime_norm_half_tags.md).
The tag is \((1,x,x^3)\). XOR one tag per ordinary
mark, the parity of the positive solutions of
\(4X^2+3Y^2=N\). Compute two words.

1. For A use the actual marks on the \(n\) slots.
2. For B evaluate both high completions of
   the disclosed low word. For each potential
   occurrence use its 22-bit slot index and
   one completion bit as a 23-bit input. Apply
   five independent uniform binary affine forms
   and keep the occurrence when the resulting
   integer is from zero through 26. The tag uses
   the slot index alone. XOR all the retained
   marks together. The true high bit of B
   enters only after the proposal.

The affine mask takes 120 random bits. Distinct
inputs give linearly independent augmented
vectors with a final one, hence pairwise
independent outputs with retention \(p=27/32\).
Write \(q=1-p\). An alternative uses three forms
and keeps nonzero outputs.

For a word \((P,T,V_*)\), on odd parity require
\(V_*=T^3\) and a valid index \(T\) for a
singleton. On even parity with \(T\ne0\) solve
for the [two addresses](prime_norm_half_mix.md)
and check the indices. Return the first valid
A proposal. If A has zero word or its odd check
fails, try the B word. On B choose a slot before
revealing which completion is actual. Verify the
one proposed integer by the deterministic primary
and independent signed replay. Unsolved cases may
abort. Address zero is included. Three distinct
A hits always fail the odd check, because
\[
 x^3+y^3+z^3+(x+y+z)^3=(x+y)(y+z)(z+x)\ne0 .
\]
This additional fallback matters at the shorter
width.

The B read has a two-level description. At slot
\(j\) set \(A_{j,0}=(N_{j,0}-31)/32\), and let
\(D=(m_0/32)K/2\), where \(m_0\) is the physical
anchor step. On the signed norm graph require
\(E\equiv A_{j,0}\bmod D\) and retain only
\((E-A_{j,0})/D=0,1\). Apply the mask to the
index and that quotient. Both exact levels must
be recovered. The unrestricted modular count
can include other levels.

### Correlations and the thinning bound

First work with true prime hits. At fixed slope
let \(Z_A\) be A's count, \(a=\Pr(Z_A=1,2)\),
\(f=E[Z_A(Z_A-1)]\), and put
\[
        r=\mu-a,\qquad d=f/2-r .
\]
Both are nonnegative. Pointwise
\(\binom z2-(z-1_{z=1,2})\) is zero through
three and at least two for \(z\ge4\). The A
fallback probability is therefore at least
\[
            \Pr(Z_A=0,3)\ge1-\mu+r-d/2.                   \tag{2}
\]
This compares prime counts only. False ordinary
marks are charged once below.

For B let \(Z\) count true prime occurrences
across both high values and \(f_B=E[Z(Z-1)]\).
Its mean is \(2\mu\) by partition of the uniform
anchor. The [different-slot estimate](prime_norm_half_aliasloss.md)
for each of the four high-bit pairs gives
\(E_{\rm slope} f_B\le4F+2n\eta\), including
both orders of each twin. The possible B count
is independent of A conditional on the slope.
No independence between completions is required.

Let \(c\) be the probability of one or two
retained B occurrences, and write
\[
             H=c-2p\mu+p^2 f_B/2 .
\]
For fixed original count \(z\) the indicator
of one or two retained dominates the retained
count minus its binomial pair count. This
gives \(H\ge0\). Equality holds pointwise in
the thinning expectation for \(z\le3\).
More precisely,
\[
                       c+H\ge2\mu p q .                  \tag{3}
\]
For \(z=1,2,3\) the corresponding conditional
probability is \(pz-p^2\binom z2\ge pqz\).
At \(z\ge4\), even if \(c_z=0\) the required
inequality follows from
\(p^2\binom z2-pz\ge pqz\) whenever \(p\ge4/5\).
This explains why only two-point independence
of the mask was needed.

Aside from a twin, a retained B singleton or pair
identifies a slot prime for at least one possible
high bit. The unknown actual bit stays fair given
all the preparation. Credit one half on these
fallbacks. At each slope the gross bound before
twin and other charges is at least
\[
 \begin{aligned}
 a+(1-\mu+r-d/2)c/2
 &\ge\mu-f/2+(1-\mu)c/2+rc/2+3d/4\\
 &\ge\mu-(1-\mu pq)f/2
             +(1-\mu)(2p\mu-p^2 f_B/2)/2 .
 \end{aligned}                                             \tag{4}
\]
Indeed \(rc/2\ge\mu pq r-\mu H/2\) by (3) and
\(r\le\mu\). Substitution leaves the nonnegative
terms \((1-2\mu)H/2\) and \((3/4-\mu pq)d\).
A prime-researcher audited the conditional proof
and derived this stronger use of the A checksum.
Without it the crude comparison uses
\(\Pr(Z_A=0)\ge1-\mu+2r/3\), giving the same
bound with \(2\mu pq/3\) in place of \(\mu pq\).

Only now average over slopes. Using \(u\le\mu
\le v<1/2\) and monotonicity of \(\mu(1-\mu)\)
gives the net lower bound in (5).
\[
 \begin{aligned}
 u-(1-u p q)F/2+p u(1-u)
    -(1-u)p^2(4F+2n\eta)/4
       -n\eta-3n\epsilon/L-.002002-2^{-60}.              \tag{5}
 \end{aligned}
\]
Here \(\epsilon<8.4\cdot10^{-9}\) is the
[ordinary composite term](prime_norm_prefix.md).
The two B halves jointly cost twice the single
row allowance, even before thinning. The extra
\(n\eta\) drops the entire event of a B twin,
including cases where the mask would remove it.
The remaining terms pay execution and the
proof-distance condition on the actual labels.

### Exact comparison and acquisition price

The expression (5) is a concave quadratic in
\(p\). At the short width its real optimizer
is .8479479366 to the shown digits. At the
larger example it is .8356488544. Keeping
27 out of 32 outputs maximizes the bound
among the permitted five-bit choices in all
four checked widths.

| Width of each row | Upper (1) | Crude 7/8 | Checksum 7/8 | Checksum 27/32 |
|---:|---:|---:|---:|---:|
| 3,670,016 | .499872435 | .497827143 | .499997252 | .500127574 |
| 3,686,400 | .499933676 | .498593852 | .500793155 | .500970799 |
| 3,720,508 | .499999280 | .500160588 | .502421504 | .502698342 |
| 3,721,602 | .499999999853 | .500210187 | .502473098 | .502753132 |

The last upper rounded out is .499999999852649
at finer precision. The first lower crossing at
the listed short width depends on both the cubic
fallback and the tuned mask. The unmasked case
at this width also fails the sufficient bound.

For \(n=3670016\) the actual supply is 7,340,032
positions. At \(n=3720508\) it is 7,441,016.
Each has over \(2^{k+377}\) eligible prime anchors
at fixed slope by the original GRH argument.
The original slot law and distance guard apply
to the eventually selected actual integer.
The possible positions cost \(3n\) reads before
thinning. Charge .001 seconds per possible
position even on the discarded inputs, 62,286,319
packed bytes for the two anchors, slope and seed,
16–80 input seconds, 10,800 setup seconds and
75 days reserve. Price [primary and independent
signed replay](prime_cube_compact.md) at 546,863,877
squares and 761,534,917 linear actions each with
.0066899224 seconds per square and zero to .001
per linear action on the T4 projection. That
leaves 16,194,086–17,717,220 seconds at the
short width and 16,193,934–17,717,068 at the
larger example for the entire remaining reader,
mask, recovery and retries. A pair of 45-bit
outputs does not price those computations.
There is no measured calendar improvement.

### Independent checks

Run [prime_norm_half_twin.py](prime_norm_half_twin.py)
and [prime_norm_half_twin_replay.py](prime_norm_half_twin_replay.py)
using the [single-thread runner](prime_norm_half_mix.md).
The conditional test checked 6,840 rational laws
with correlated high completions. In a two-slope
control the actual fallback-times-retention
probability was .384655 rounded, whereas the
product of the separate averages gave .408043.
The analytic proof avoids that replacement.

The independent integration used \(K=8,n=4\),
\(N=127+480(a+j\Delta)\), slopes 1 through 16
and all anchors. All 4,096 abstract support
pairs passed, including 1,024 A triples rejected
by the cube check, 32 B recoveries after empty A,
128 after A triples and 15 twin cancellations.
The 512 signed labels and 512 clipped lifts
matched positive norms. Omitting the lift clip
gave 152 wrong parities. There were 47 ordinary
composite marks and 158 counts above one.

Exact multiplicity tables covered all 4,096
three-bit and 1,048,576 five-bit affine masks,
with 52 and 192 different retention sets.
On clean B proposals FLINT verified 97,391
of 193,536 and 26,477,727 of 52,418,064 possible
worlds. Every such pair had at least one prime.
Including composite marks gave just 339,304 of
722,092 and 87,940,752 of 185,836,524. Every
credited mark address was recovered. These
overlapping toy labels check the logic and
the need for the composite debit. The physical
floor comes from (5). The rational run and
two integration runs used **.82 M4 CPU seconds**,
.97 summed wall seconds and 34,291,712 bytes
peak RSS. No GPU, cloud or physical prime test.

## Follow-up · one omitted eighth

Try skipping the same consecutive eighth of
both B completions. This needs just three fair
bits, and leaves at most two intervals in each
completion. At \(n=3702784\) the blinded upper
is .499975624 and the new net lower exceeds
**.50062480** with the same cost assumptions.
The whole input is 62,286,304 packed bytes,
and all \(3n\) potential labels are charged.
The same reader would have 16,193,988–17,717,121
seconds. At the shorter 3,670,016 width the
sufficient bound drops to .49906706.

For a fixed configuration of \(z\) B occurrences
let \(I\) count unordered pairs in the same eighth.
The expected retained pair count is
\(3\binom z2/4+I/8\). Define \(H\) as in (3)
with this actual pair term. Pointwise
\(c+H\ge z/8-I/8\). Through three hits this
follows by writing out the exact success probability.
From four on, \(3\binom z2/4-7z/8\ge z/8\).
At fixed slope put \(J=2E I\). In (4) the
\(rc/2\) term now contributes at least
\(\mu r/8-\mu H/2-\mu J/32\).
The other pair term costs \((1-\mu)J/32\)
for the repeated block. Thus in (5) replace
\(pq\) by \(1/8\), \(p^2\) by \(3/4\), and
subtract a further
\[
         \frac{4n(n/8-1)C/L^2+2n\eta}{32}.
\]
This already includes both orders of every
same-slot twin in the pair calculation.
The [replay](prime_norm_half_twin.py) checked
3,003 multiplicity patterns and the adjacent
multiples of eight 3,689,544 and 3,689,552,
which straddle half. A prime-researcher derived
the same block bound independently. The extra
run used .36 M4 CPU seconds, .39 wall seconds
and 33,292,288 bytes peak RSS.
