# One exact guard for the pure binary window

## Protocol · 2026-12-20

Use the width-two [translated starts](prime_norm_half_lottery_slope.md)
with all 7,900,000 core labels, the original two
random words, the 69-bit seed and the 64-bit tie draw.
Require the same supply and a net floor above .50019
after all charges. Compare three treatments of the
63 extra offsets in each of the 3,950,000 rows.

* Keep the earlier two-prime probability debit as
  control. Next greedily cover offsets 2 through 64
  with inert primes in increasing order. Give each
  selected prime one residue modulo its square,
  maximizing the newly covered exact first powers
  while keeping both core positions units and
  preserving two at five. Spend an even number of
  dyadic proof bits to keep the original upper bound
  on the anchor step. Check every valuation by
  direct residues and reprice both proofs.
* Then clip both unary inputs at a common upper
  bound for the last core index. Predict just one
  surviving possible spill at offset two, eliminated
  by a single extra factor 11 in the anchor step
  and no change in the dyadic proof parameter.
  Check both the scalar window and a twisted cyclic
  coefficient. Compare a compact recurrence for
  the translated mask with explicit expansion.
  Test the actual register period, the second-power
  recurrence and the physical endpoint states.
* Use a reduced Euler stride \(2^{16}\), label
  step \(96\cdot5\cdot11^2\), three origins with
  \(a,b=0,1,2\) and translation multiplier \(2b+1\).
  Choose the least positive origin equal to 31 at
  96 and three at five. Set offset two equal to
  eleven or zero modulo 121. Clip both unary
  exponents below \(3g/2\) and compare every
  retained coefficient with independent positive
  norms. Require actual spill under the bad lift.
  Check all 64 outputs, phase, clipping and the
  geometric endpoint correction, including short
  and long masks around the degree-69 cutoff.
  Reject each identity on a mismatch. Use only
  small low-priority local arithmetic and price
  the remaining coefficient acquisition separately.

### Follow-up after the first clipping check

Keep the low-origin bound and compare the original
\(g=2^{H-14}\) with \(g=2^{H-30}\). Predict a
65,536-fold reduction of the cyclic length and
more than 220-fold reduction of each explicit
unary list. Check the maximal reduction compatible
with the same no-predecessor rule and the two
nonresidues at five. Require the same exact guard,
eligibility and cyclic phase at the new depth.

## Result

With one more factor of **11** in the anchor step,
the two clipped Euler factors need just one protected
spill per start. That spill has no norm representation.
The conditional net floor rises from .50019812 to
**.50019900**, with the same proof lengths and
41,524,218 packed input bytes. A pure binary cyclic
product suffices at length \(g=2^{332192810}\).
This is 65,536 times shorter than using the previous
stride for the same product. An explicit expansion
still exceeds the annual allowance.

For comparison the full, unclipped scalar series
can have every guard empty as well. The replay found
38 inert primes whose squares cover all 63 offsets.
This adds 263 bits to the odd modulus and costs
under five seconds extra across proof and replay at
the modeled rates. Both forms use the original TF25
prime support.

### Shared parameters

Use the [translated width-two design](prime_norm_half_lottery_slope.md)
with \(n=7900000,\ R=n/2,\ H=332192840=2k,\ X=2^H\),
\(K=2^{k+400}\), \(J=K/2^{32}\). Let \(W_0\)
be the odd TF25 primorial, \(d\ge117521799\) the
original dyadic proof parameter and \(m=2^{d+1}W_0\).
For the modified odd modulus \(W'\) and parameter
\(d'\), put
\[
 \begin{aligned}
 D'&=2^{d'},\quad m'=2D'W',\quad
 A_0=m'\lceil X/(2^{27}m')\rceil+D'c_0-1,\\
 A_i&=A_0+m'(a+i(2b+1)),\quad N_{ij}=A_i+jS,\\
 e_i&=(A_i-7)/24,\quad h=m'(2b+1)/24,\quad
 g=2^v,\quad S=24g .
 \end{aligned}
\]
Take independent uniform words \(0\le a<K\),
\(0\le b<J\). Choose the unique odd
\(0<c_0<2W'\) giving the specified CRT residues
of \(A_0\). In both versions use one at three,
two at five, three at seven and \(S\bmod p\)
at all other wheel primes except the designated
guard primes. At \(v=H-14\) the step has residues
one and three at five and seven. At \(v=H-30\)
they are one and five. Thus the core \(j=0,1\)
has the two nonresidues 2 and 3 at five, and
respectively \(3,6\) or \(3,1\) at seven. At
every other unassigned prime it has residues
\(S,2S\). Changing the odd residues preserves
the [trace-three certificate](prime_cube_certificate.md)
and its independent signed verification.

## An exact cover for the uncut series

This adapts the [squared-guard argument](prime_row_guard_price.md)
to repeated translated starts. For an inert prime
\(p\equiv2\bmod3,\ p\ge5\), choose an integer
\(r_p\bmod p^2\) and prescribe
\[
                        A_0=-r_p S\bmod p^2 .
\]
Include one more copy of \(p\) in \(W'\). Every
row has \(v_p(N_{ij})=1\) at offsets
\(j=r_p\bmod p\) with \(j\ne r_p\bmod p^2\).
Such a label has no representation \(4x^2+3y^2\).
Since \(-3\) is a nonsquare at \(p\), divisibility
forces both \(x,y\) to vanish modulo \(p\).
For the core, require \(r_p\ne0,1\bmod p\),
and at five require \(r_5=3\bmod5\).

Start with offsets 2 through 64. Take inert primes
in increasing order and choose the admissible
residue covering the most remaining offsets.
Break ties by the least residue modulo \(p\) and
then the least lift. Skip primes with no gain.
The [replay](prime_norm_half_lottery_guard.py)
prints the assignment and checks every offset
independently. For instance \(r_5=18\) covers
all guards congruent to three at five except
18 and 43. The last prime used is 383.

For \(P_*\) the product of these 38 primes,
\(2^{262}<P_*<2^{263}\). Put \(W'=W_0P_*\)
and \(d'=d-264\). Thus \(m/4<m'<m\). The
original bounds on the anchor width and error
still hold. Every core label is \(31\bmod96\)
and its successor has exact two-part \(D'\).
The proof-distance exponent
\(3d'-H-24\) remains above 20 million.
No anchor rejection is needed.

## A single empty spill after clipping

Now keep \(d'=d\) and use \(W'=11W_0\), so
\(m'=11m\). Only at eleven prescribe
\[
                        A_0=11-2S\bmod121 .
\]
Both core labels are units there and \(N_{i,2}\)
has exact valuation one. Because \(2RJ<K\)
and \(mK/X<2^{-56}\), every start satisfies
\[
      X/2^{27}<A_i<X(2^{-27}+33\cdot2^{-56}).
\]
In particular \(e_{R-1}/g<2^{-17}\) at the old
depth and \(e_{R-1}/g<.334\) at \(v=H-30\).
The starts are strictly increasing below \(S\),
so all row positions are distinct.

Set \(L_*=g+e_{R-1}\) and take the two binary
unary polynomials
\[
 U(z)=\sum_{2u(3u-1)\le L_*} z^{2u(3u-1)},\qquad
 V(z)=\sum_{j(j+1)/2\le L_*}z^{j(j+1)/2},
\]
with integer \(u\) and nonnegative \(j\).
These are the [Euler and Jacobi factors](prime_norm_prefix.md).
The use of one common rectangle extends the
[shared-clipping calculation](prime_row_shared.md).
All core coefficients are unchanged, and
\(\deg(UV)\le2L_*<3g\). For each start there
can only be terms at \(e_i,e_i+g,e_i+2g\)
in its residue modulo \(g\). The third is
identically empty even though that diagonal
may have been partially clipped. In particular
the binary cyclic product modulo \(1+z^{2g}\)
retains both core coefficients at their original
indices. For the other 62 offsets it is the
**clipped product** that vanishes.

At \(v=H-31\) the step is three at five, so no
two successive labels can both have the necessary
nonresidue. At \(v\le H-32\), \(e_0>g\) by the
low origin formula. Thus \(H-30\) is the smallest
depth with this origin, no predecessors, and
nonresidues at five for both members of the pair.
The ratio of old to new \(L_*\) is at least
\(2^{16}/1.334\). Counting integers in the two
quadratic intervals gives
\(\sqrt{2L_*/3}\) and \(\sqrt{2L_*}\) terms
respectively to within two. The relative error
is less than \(2^{-40}\) at either size, so the
shortening factor on each list exceeds 221.
The shorter list still has over \(2^{166096403}\)
terms. Even a single bit per term at 320 GB/s
takes over \(2^{166096335}\) years.

### A compact scalar mask

Use the [binary register](prime_norm_half_lottery_window.md)
\(\mathcal R,T,\ell,D^*\) of dimension 69, with
unit seed \(r\). Put \(E=e_{R-1}\), and define
\[
 M(X,Y)=\sum_{u=0}^{R-1}\sum_{t=0}^{64}
                \ell(rT^{2u+t})X^uY^t .
\]
The 64 answers are the coefficients at
\(E+(1+l)g,\ 0\le l<64\), of
\[
                         U(z)V(z)M(z^h,z^g).
\]
Indeed \(u=R-1-i\) leaves exponent \(e_i\)
at the start of the \(i\)-th row. For member
\(j\) the needed tap is \(t=1+l-j\), giving
the reversed address \(2u+1-j\) followed by
the \(l\)-th shift. All taps needed for the
two members are present. The exact single
guard rules out any other contribution.

This scalar multiplier has a short description
even at 3,950,000 starts. For \(a=0,R\) define
\[
  B_{a,t}(X)=D^*(X)
       \sum_{j=0}^{68}\ell(rT^{2a+t+2j})X^j\bmod X^{69}.
\]
The recurrence of \(T^2\) has the same polynomial
as \(T\), by squaring its binary relation.
Summing the two infinite tails therefore gives
\[
       M(X,Y)=\frac{\sum_{t=0}^{64}
                     (B_{0,t}(X)+X^R B_{R,t}(X))Y^t}
                         {D^*(X)} .
\]
This uses at most \(2\cdot65\cdot69=8970\)
binary numerator positions and a 23-term
denominator, with exponents specified by \(h,g,R\).
For each endpoint, 201 consecutive register bits
suffice for all 65 numerator polynomials. Jump
directly to \(rT^{2R}\) by binary powering.
The denominator acts on the translated starts
and the second variable uses a finite polynomial.
Expanding the mask explicitly still has \(65R\)
possible terms.

### A single coefficient with cyclic weights

An alternative returns the full word followed
by the same 64-bit projection. In the ring
\(\mathcal R[z]/(z^g+T^{-1})\) take
\[
       [z^E]\ T U(z)V(z)
                   \sum_{u=0}^{R-1}(T^2 z^h)^u .
\]
The degree \(e_i+jg\) shifted by \(uh\) becomes
\(E+jg\), so reduction attaches \(T^{-j}\).
This gives exactly the two desired powers
\(T^{2u+1}\) and \(T^{2u}\) at each row. If
only the projected answer is needed, apply
the seed and output functionals at the coefficient.

The register period \(P=2^{23}-1=47\cdot178481\)
divides \(h\) because both factors occur on the
wheel. For \(\xi=T^{-g^{-1}\bmod P}\) we have
\(\xi^g=T^{-1},\ \xi^h=1\). Set \(z=\xi y\).
The quotient becomes \(y^g=1\). Read coefficient
\(E\) after substitution and multiply by
\(\xi^{-E}\). The translated sum becomes
\[
           \frac{1+(T^2 y^h)^R}{1+T^2y^h}.
\]
The denominator is a unit since \(y^g+1=(y+1)^g\)
and each component of \(1+T^2\) is nonzero.
This needs no further field extension. The
[arbitrary-stride weight analysis](prime_norm_half_lottery_twist.md)
covers the contrasting case of a period sharing
factors with the large stride.

## Discovery bound and price

The two versions preserve the [translated prime
moments](prime_norm_half_lottery_slope.md) under
Dirichlet GRH and zero prior exclusions. At fixed
slope each core class is reduced, with \(K\)
consecutive anchor values, the same \(m'/\varphi(m')\)
and endpoints strictly between \(X/2^{27}\) and
\(511X/512\), even allowing the counting step at
the upper end. In both versions \(m'<2^{k-452}\).
The between-row frozen index has fewer than \(2K\)
values and a clipped interval in \(b\) with step
\(2m'(i'-i)\) supported on the wheel. The additional
error is at most \(2^{k+30}/J=2^{-338}\).
Within-row gaps have only wheel factors. The same
fixed-gap sieve, ordinary false-mark and proof
distance debits apply, with over \(2^{k+377}\)
proof-eligible prime anchors per slot at every slope.

Use the same shorter-alias loss, triple interpolation,
unit-seed and tie costs and execution price as
the [projected word](prime_norm_half_lottery_window.md).
The net equals the width-two packed floor
.50019900536 rounded down. The old two-prime
guard debit was bounded by
\(63R(2^{-48}+2^{-400})\), giving .50019812126.
All three keep the same two random input words
and 133 seed and tie bits. No fitted prime rate
enters these bounds.

Charge 75 reserve days, three setup hours and
16–80 seconds input. The clipped version keeps
546,863,877 squares and 761,534,917 linear
operations for each of the primary and the
[signed replay](prime_cube_compact.md). For
the uncut cover each path adds 264 squares and
528 linear operations because \(d\) falls by 264.
Use .0066899224 T4 seconds per square and zero
to .001 per linear operation. Keep the allowance
for \(n+R+69\) mask and offset actions even with
the short recurrence. At .001 seconds per action
and per slot visit the remaining annual seconds
are as follows.

| Readout | Visits | Remaining seconds |
|---|---:|---:|
| Two primes per guard | 256,750,000 | 15,936,496–17,459,630 |
| Exact uncut cover | 256,750,000 | 15,936,491–17,459,626 |
| Clipped, three positions per row | 11,850,000 | 16,181,396–17,704,530 |
| Clipped, charge every scalar term | 754,450,000 | 15,438,796–16,961,930 |
| Only core visits | 7,900,000 | 16,185,346–17,708,480 |

In the repeated calculation the first scalar
uses two positions, the other 63 up to three
each. All remaining wheel, mask and phase
generation, section or quotient acquisition,
traffic, decoding and retries must fit the
reported allowance. The [direct estimate](prime_near_precision.md)
remains 139,017–159,354 years on one M4 thread
and one T4 for 50% under the pilot extrapolation.

## Replay

Run [the script](prime_norm_half_lottery_guard.py)
using the [single-thread command](prime_norm_half_mix.md)
with this script name. For the reduced test use
the least positive label in the prescribed classes.
All 108 core bits matched direct positive counts.
The 576 scalar outputs with the exact lift agreed
with the direct register, as did both phase
expressions on the contributing degrees. The
bad lift gave seven actual spills, changing six
response words. The compact mask matched the
explicit polynomial at 1, 3, 68, 69, 70 and 113
starts, including all 65 taps at each length.
Dropping the upper term failed all 390 tests
on the six small sizes. At 3,950,000 starts
the replay checks the upper boundary directly
from the final 69 powers. It never expands that
large mask.

The clip and guard run used .34 M4 CPU seconds,
.41 wall seconds and 52,330,496 bytes peak RSS.
The reduced-depth follow-up used .37 CPU seconds,
.39 wall seconds and 52,264,960 bytes peak RSS.
The initial summary counter omitted one tested
width. Replacing it with counters in the loop
gave 455 total mask checks including 65 physical
boundary checks. The counter replay used .32
CPU seconds, .38 wall seconds and 50,249,728
bytes peak RSS.
No production label, GPU or cloud computation.
