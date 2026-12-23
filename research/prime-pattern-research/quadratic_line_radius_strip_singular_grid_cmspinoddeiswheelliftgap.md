# Differences of the actual binary answer under changing the free lift

## Protocol · 2026-12-19

The [previous list bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsplithigh.md)
do not constrain a scalar answer using both
parts of the lift. Test the root bit itself on
the entire physical shell at a given height and
wheel class. Let \(L=2^{54952291}\) be the number
of lifts of that class. Can we omit high lift
bits, use a cyclic linear recurrence, or fit a
shorter period that only rarely fails? The
[earlier finite-stream analysis](quadratic_line_radius_recurrence.md)
uses forced local zeros. Seek a quantitative
**average error** bound on the actual sampling
law from the prime moments instead. Use the
same credited prime positions and all the
previous composite, endpoint and proof debits.

* First combine the two halves of the lift word.
  Check the exact identity with the wheel at
  \(q=2^{17}\), including negative slots and
  local exclusions. Aim to force a difference
  probability over .0003 assuming Dirichlet GRH.
  Derive the consequence for the cyclic linear
  complexity over characteristic two, including
  approximations and a sequence of fresh draws.
* Then allow **any** nonzero fixed cyclic shift
  of the lift. Assume neither independent prime
  positions nor a uniform distribution of the
  parity across shifts. The mixed prime-pair
  sieve sees a large displacement whose residual
  prime divisors could change the local factors.
  Control the total extra weight by summing over
  the possible gaps in slot indices. Treat wrap
  and the class modulo three explicitly. Require
  a difference probability above .0002 for
  every such shift, or record where the estimate
  fails. Scope the permitted dependence of the
  shift and distinguish contemporaneous predictions
  from draw-adaptive stopping.
* For exact identities independently compare
  the translated cyclic table with direct
  integer products and the prime/composite labels
  on the four previous miniature shapes, including
  every shift. Add a pure control with more lift
  bits. Check the prime singleton inequality for
  pairs, comparing true differences, mistaking
  parity for nonemptiness, an uncorrected wrap,
  and an omitted sign. Test all cyclic binary
  streams through length 16 for the complexity
  cutoff and best periodic approximation.
  Check collision-weight bookkeeping with direct
  small products and include adverse shifts with
  multiple large divisors. Reject an exact
  formula after one mismatch. Use directed
  integer arithmetic for production probabilities.
  No production powers or fitted prime labels.

Before the arithmetic checks also investigate
whether the same restrictions allow **cheaper
sampling by paired reads or reuse**. Price any
change using the full 386-draw plan including
extraction, reserve, proof and independent replay.
Use only low-priority local toy calculations.

### Additional controls before the difference replay

Use the [global pair level](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.md)
82,820,000 for all estimates. For a fixed shift
test the agent's upper of 3,726 excess partners
per first position and one extra endpoint after
unwrapping. Check the original width and the
new 176,000. In the latter case the initial
upper gives no useful difference guarantee.
As proposed by an independent prime-researcher,
limit credit for the first centered copy to
\(N<X/2\), and keep the same full read and all
partners. Use the smaller of the height and the
new inner radius as the lower endpoint for this
piece. Test a difference probability above .001
at that width, and retain the result with full
credit as a control. Also replay the half shift
as one doubled-width read with the same first
credit restriction. Check the extra address
bit, unranking and pair-error constants. Make
no new prime-independence assumption.

Check the two paper arguments for [open
recurrences](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelwordfold.md)
and [height isolation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcellheight.md)
by independent arithmetic. For the first use
two small assigned primes, check every second
digit, the multiplicative zero filter and
the number of distinct frequencies. For the
second check the exponent margins and a
miniature direct enumeration of physical
companions with the exact height and address
congruence. Include boundary and content cases.

### Follow-up on bit toggles

For the new width, use the paper audit's
centered first-copy interval
\(2r^2\le N/X<1/5,\ |x|<y\). Charge two
unrestricted mixed bounds to cover the two
translations implementing any one bit flip.
Test for a lower above .000275, compare its
implication for approximate bit probes, and
check the two-translation cover for all toy
lifts. Keep all physical partners throughout.
For the one miniature shape with no free bit
include an adjacent shape with one bit by
halving the width.

## Results for the unmasked row

At fixed height and local wheel data write
\(C=MD,\ x_0=a+C\lambda,\ 0<a<C,\ 0\le\lambda<L=R'/C\).
The lift is uniform in this group. Write \(F(\lambda)\)
for the actual parity of the full physical read.
The following probabilities average over **both** the
group and the lift, under the same Dirichlet GRH
hypothesis as the [prime moments](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair.md).
They do not require that all groups have varying
parity.

| Width and endpoint | Free bits | Half-shift difference lower | Any fixed nonzero shift lower |
| --- | ---: | ---: | ---: |
| 65,536 and 175/1024 | 54,952,291 | .0043159305 | .0042446447 |
| 176,000 and 2809/16384 | 54,952,289 | .0020535827 | .0019400922 |

The new-width proof changes only which singleton
primes receive credit. It applies to the full
physical sum. A different read with positions
removed needs its own check.

### Combining the two halves exactly

For \(0\le\lambda<L/2\), the slots in the two
rows at \(\lambda\) and \(\lambda+L/2\) partition
the progression with start \(a+C\lambda\) and
stride \(R'/2\) into its even and odd indices.
This holds for negative indices too. The physical
cut, multiplicity and exclusion at three are
functions of the actual \(x,y\), hence the XOR
equals one root read with \(q'=2q,\ s'=s+1\),
the same \(T'\) and half as many lifts. Folding
a uniform input to the lower half gives its
exact draw law. The difference probability is
at least \(A_{2q}-B_{2q}-f_{2q}\).

For the larger width, limit credit to \(N<X/2\).
Thus the credited mass is \(1/2+2/9-2^{-127}\).
At normalized height \(z\) and address magnitude
\(h\) the centered credit uses
\(\min(z,\sqrt{(2z^2-1/2)_+})<h<z\).
The other two pieces already have \(N/X<2/9\).
The earlier rule with all credits gives only
\(3.95\cdot10^{-8}\) on this doubled width.
Removing the high centered credits from the
lower-bound calculation reduces the pair cost
more than the first moment. The doubled case
has \(s'=19\) at most, so the short side after
division by \(3M\) still exceeds \(2^{K-\ell-22}\).
The largest within-row index gap is under
\(3\cdot352000<65537^2\). The cofactor tail
and tiny-norm charge still fit \(2^{-80}\) at
this width by the bounds in the global calculation.

### Arbitrary translations and the collision price

Let \(0<t<L\) be fixed. For a member \(i\) of
the first credited list, write the second row
without wrapping as \(x_0+tC+jR'\). Its full
progression is invariant under reindexing when
the new start crosses \(R'\). With
\(a_i=\lceil\sqrt2 q z_{\rm top}\rceil\) on the
slice, the partner indices lie in
\([-a_i-1,a_i)\). This adds at most one position
to the full list of size bound \(F_i\), since
the forbidden class modulo three is now determined
by \(x_0+tC\). The enlarged class is fixed after
conditioning on the slice and residues modulo
\(3M\). There are fewer than \(3q\) consecutive
possible gaps \(m=j-i\).

The displacement is \(C(mL+t)\ne0\).
The two rows have disjoint addresses, and
opposite addresses cannot agree up to sign
since all are 1 modulo four. At residual
split primes a coincidence costs at most
\[
              R_m=\prod_{\substack{p>65536\\p\mid mL+t}}
                           (p/(p-1))^2 .
\]
Including inert primes here only enlarges it.
No bound on the size of the least common
multiple of different gaps is required.

* Each displacement after cancelling \(C\)
  has fewer than 54,952,311 bits up to a
  unit of rounding, and fewer than 3,435,000
  different primes above 65,536. For \(n\)
  distinct such primes their total contribution
  to the logarithm is at most
  \(1/32768+\log(1+(n-1)/32768)\) by summing
  \(2/(p-1)\) over the first \(n\) possible
  odd integers. Hence \(\log R_m<4.67\).
* Since \(L\) is a power of two, a prime
  has only one possible gap class modulo \(p\).
  In a run of at most 528,000 positions it occurs
  at most nine times. There are at most
  \(528000\cdot3435000\) distinct primes across
  the run. The preceding logarithmic estimate
  is below 18 on this many distinct primes,
  so \(\sum_m\log R_m<162\).
* Convexity on \([0,4.67]\) gives
  \(e^v-1\le23v\). Consequently the aggregate
  excess \(\sum_m(R_m-1)\) is below 3,726
  per first position. The arithmetic check
  bounds both exponential comparisons using
  rational Taylor sums and a geometric tail.

Write \(c_i\) for the credited bound after
the optional norm cut and \(b_0=2(I/(\delta_s
\gamma(J_0-40)))^2\). The mixed debit is
\[
        B_{\rm mix}= b_0\frac{\sum_i c_i(F_i+1+3726)}
                                {4096}+2^{-256}.
\]
All offsets are fixed before applying the
global discrepancy estimate. For the reverse
ordered pairs first relabel the uniform lift
by the translation and use \(L-t\). The shift
may depend on the slice, wheel pair and height
class at three, or independent earlier history
and randomness. Those data are preserved by the
translation and already conditioned in the proof.
The class of \(x_0\) modulo three is conditioned
anew for each direction. Dependence on the exact
height or address in choosing the shift would
need a different argument.

For the union of both rows let \(Z_c,Z_p\) be
the total credited and retained prime counts.
The pointwise lower \(Z_c(2-Z_p)\) for the XOR
of prime parities costs one within-row and one
mixed moment in each direction. Allow either
actual read to disagree, at cost \(2f\). Thus
\[
     \Pr(F(\lambda)\ne F(\lambda+t))
                    \ge 2(A-B-B_{\rm mix}-f).
\]
At the original width \(B_{\rm mix}<.000675396\).
At the new width the unrestricted right side
was negative, about \(-.000191341\). With the
half-norm credit, \(A>.00545887381,\ B<.00221607291,\)
\(B_{\rm mix}<.00227254072\). This proves the table.

### Approximation, repeated draws and extraction

A binary word with a proper cyclic period dividing
\(L\) is invariant under the half shift. Conversely
one can fit each pair by its first bit. Thus the
best such approximation has mean error exactly
half the true half-shift difference probability.
This also characterizes the words annihilated
by a cyclic linear recurrence of order at most
\(L/2\) in characteristic two. The minimal
annihilator divides \(X^L-1=(X+1)^L\), and
\((X+1)^{L/2}=X^{L/2}-1\). This includes a
different fitted word for each group.

Even with fresh adaptive choices of such a
predictor based on previous draws, the conditional
error on the next independent draw is at least
the same lower \(e\). The probability of at
least one error in a fixed sequence of \(m\)
fresh predictions is at least \(1-(1-e)^m\).
At the old width this exceeds .56563 for 386
draws. At the new width it exceeds .14369 for
151 draws. A policy stopping at an earlier
success need not make all these predictions.
These estimates concern bit accuracy. The
effect of errors on actual discovery could
depend on which bit was wrong.

Paired reads without a combined evaluator use
two calls to obtain the XOR. A single doubled
read uses the existing wider root, and extracting
which half contains an odd start requires one
additional child if one needs that information.
At width 65,536 the doubled layout is exactly
the 162-start, 19-lift, 181-call layout already
priced, assuming the wider evaluator. Two
separate 65,536 reads per draw with the two
answers retained use up to \(324+18=342\)
calls for that same union guarantee, against
404 at the earlier level and 267 with the new
level at 65,536. At width 176,000 the half-cut
doubled bound is below .002054 per start,
so even 300 calls cannot get its lower to .50.
These variants do not improve the 170-call
whole-row plan. Proof, independent replay,
reserve and setup still leave the same
15,612,801–17,612,443 T4 seconds for the reads.

### Individual lift bits

For a measure-preserving permutation covered by
two fixed nonzero translations, bound each mixed
term by the sum of both unrestricted mixed terms.
The inverse is covered by the two negated shifts.
All single-row terms still use their original
marginal laws. In particular toggling a fixed
bit \(j\) uses shifts \(\pm 2^j\). The two
branches may depend on the bit itself because
their indicators were dropped in nonnegative
upper bounds.

At width 176,000 credit just the centered prime
with \(\beta=2r^2\le N/X<\alpha=1/5\). Its height
belongs to the sample and its mass is \(\alpha-\beta\).
The credited interval is between
\(H_\alpha(z)\) and \(H_\beta(z)\), with
\(H_t(z)=\min(z,\sqrt{(2z^2-t)_+})\) and
endpoint equality included when necessary.
Neither real boundary is a prime at production
scale. Outward rounding gives
\[
 \begin{aligned}
 A_c&>.00106733749,\qquad B_c<.00028202442,\\
 B_{{\rm mix},c}&<.00029308885,\\
 \Pr(F(\lambda)\ne F(\lambda\mathbin{\rm XOR}2^j))
 &\ge 2(A_c-B_c-2B_{{\rm mix},c}-f)>.0003978426 .
 \end{aligned}
\]
An independent paper audit with integral bounds
gave .000275. For example the mean of the outward
\(c_i(F_i-1)/q^2\) is below .0401 using
\(\int_r^1 z(H_\beta-H_\alpha)\,dz
=(\alpha^{3/2}-\beta^{3/2})/6\) and a \(3/4096\)
allowance for the two monotone endpoints and
the height. The directed slice calculation
above is tighter.

An adaptive bit-probe algorithm given the group
for free and using the same random coins on
the two inputs cannot distinguish them before
probing bit \(j\). For mean error \(\epsilon\)
its probability of probing each bit is therefore
at least \(.0003978426-2\epsilon\). The unrounded
bound summed over 54,952,289 positions requires
**over 21,862 distinct probes** in expectation
for exact evaluation. This is a bit-probe bound.
It is small compared with the production input
and places no prohibitive cost on word arithmetic.

## Finite checks

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelliftgap.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelliftgap.py)
checked 65,812 binary words at all power-of-two
lengths from 2 through 16, including 278 with a
proper period. The exhaustive nearest-word control
ran through length 8. All 7,056 physical starts
matched ideal parity and reflected coefficients.
Of 38,070 nonzero shifts, 18,782 changed the bit.
The 6,206 half shifts and 13,114 bit-toggle
covers all passed. Losing wrap changed 9,547
bits, omitting negative slots changed 3,227,
and confusing nonemptiness with odd parity
changed 2,604. The first attempt caught the
length-one control, now retained separately
with the additional one-bit example. Across
404 nontrivial collision gaps two had multiple
large divisors. These are exact controls on
small inputs, with no extrapolation of the
empirical change frequencies.

For the [open recurrence proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelwordfold.md)
the CRT progression at 17 and 23 began at
105 with unique second digits 10 and 3.
The four frequency bases were distinct and
352 of 391 phases blocked both slots. For
[height isolation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcellheight.md)
the separate calculation checked 11,880 points
and 35,122 ordered-by-enumeration companion
pairs, 7,989 with even content. It reproduced
the \(-532\) and \(-501\) exceptional exponents,
the relaxed size exponent 27,126,476 and
line-cover exponent 20,344,700. The two paper
results use the original 65,536-wide layout.
The replay including the failed attempt and
extended controls used **1.87 M4 CPU seconds**,
1.93 summed wall and 34,848,768 bytes peak RSS.
