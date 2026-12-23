# Individual lifts of the two clipped unary lists

## Protocol · 2026-12-20

At the [terminal translate questions](prime_norm_window_address_cost.md)
use \(P=S^2,\ S=2^s,\ s=166096395\) and the actual clip
\([0,3644P)\). Work on the individual lists
\(f(x)=2x^2+x\) and \(b(v)=9v^2-2v\), with signed indices.
Try to recover the block \(\lfloor f/P\rfloor\bmod4\) or
\(\lfloor b/P\rfloor\bmod4\) from a low word. Preserve
multiplicities over the binary field. Keep the period-\(P\)
matching and the acquisition cost separate from individual
coordinate recovery.

* Predict injectivity of the clipped \(f\) modulo \(128S\).
  For \(u=9v-1,\ e=\nu_2(u)\le s-9\), predict injectivity
  of the clipped \(b\) modulo \(2^{s+e+9}\). Drop one bit
  in both tests and require distinct translate tags. Check
  the reflection \(u\mapsto128S-u\) and a wrong reflection.
* Classify every physical collision modulo \(P\) via
  \(u=(S/256)j\). Count exact buckets, sizes, cancellations
  at \(P,2P,4P\), and how many erased residues first need
  a correction at either larger period. Predict a table
  of at most 10,400 small integers independent of \(s\)
  on the physical class \(s=3\bmod6\). Compare its output
  with ordinary enumeration of the whole clip at \(s=9\).
* Recover actual signed indices from the truncated low
  words. Test all clipped entries at \(s=9\), and sample
  every regular vertical valuation at \(s=15,21,27\)
  including both clip boundaries and both sides of the
  reflection. Require a detected error for lost collision
  data and the shorter prefixes. Compare direct and
  reconstructed two-bit translate tags on the whole
  \(s=9\) lists.
* At fixed passing wheel words, count pairs modulo \(WJ\)
  and show that the chance of a solution in any of the
  7,340,032 slots with \(2^k\mid u\) is below \(2^{46-k}\)
  at \(k=128\). Exhaust the unit conics modulo primes
  5, 7, 11, 13 and their squares. Check a small combined
  wheel, a horizontal dyadic congruence and the loss from
  using a nonunit target. Reject on any failed identity.

Use a single offline low-priority M4 thread and fixed tiny
arithmetic. No production search, training, labels for
prediction, holdouts, GPU or cloud.

### Refinement after the first replay

The small exceptional table passed. Next test whether
fixed shifts or reflections of either folded list can
supply the tags. Grant arbitrary computation on a short
low prefix, then adaptive membership probes at translated
or reflected residues with offsets depending on that
prefix and earlier answers. Price each nontrivial probe
via the divisor bounds for the two square sums and the
two cross norms. Test balanced low-prefix counts in
four different tag bands and both arrays at \(s=9\).
Try all signs, input and output lists, shifts
\(0,1,2,3,17,2400,128S,P-1\), and nontrivial differences.
Use odd-square dilation as a different positive control.
Test multiplier 3 on every horizontal input at \(s=9\),
and multiplier 17 for the three regular valuation strata
\(e=0,1,2\) at \(s=15\), with a direct scan of the
vertical clip for the requested transformed residues.
Omit the affine offset and require discrepancies.

### Selected-rank refinement after the second replay

For \(2^k\mid u\) with \(2k\ge s+7\), every solution
at a fixed rank \(t\) uses one common horizontal index
modulo \(128S\). Try removing this entire vertical tail
by one inversion and four small square tests, including
all the collisions at \(k=s-8\). Use \(s=27\), the
two thresholds \(k=(s+7)/2,s-8\), four planted rows at
each threshold and their one-place displacements. Plant
reflected pairs at the deeper threshold. Compare all
four translate positions with a full scan of the
corresponding tail via the horizontal discriminant.
Require agreement on zeros and multiple translates.

## Result

The horizontal list never collides modulo \(P\).
The vertical list has exactly 3,182 collision residues.
All collisions at a selected rank can be handled together
by **one horizontal inversion and at most four square
tests on nonnegative integers below \(2^{32}\)**.
A different cutoff removes a far larger tail with the same
number of tests on larger integers. On the actual draw
one may instead debit less than \(2^{-82}\) probability
for a tail that leaves at most 166,096,531 low bits
needed per coordinate to recover the lift.

These are costs of identifying the lifts. The exact
period-\(P\) residue match between the lists is still
required. The results apply before the optional odd
permutation of translate tags in the terminal code.

## Recovering a signed index

Write \(w=4x+1,\ u=9v-1\), so
\[
        w^2=8f(x)+1,\qquad u^2=9b(v)+1.
\]
The clip gives \(|x|<43S,\ |u|<182S\).
Since \(s=3\bmod6\), \(S=-1\bmod9\).
For \(f\), the difference at \(x,y\) is
\((x-y)(2(x+y)+1)\) with odd second factor. Thus \(f\)
permutes every dyadic ring. Invert at precision \(128S\)
and center the answer. The whole horizontal clip fits.
A low word of half that size fails even to distinguish
the first translate bit. Take \(x=-40S+S/256\) and
\(x+64S\). Both are clipped and have equal words
modulo \(64S\), but their block numbers are 3199 and
1152, respectively, for \(s\ge9\).

For the vertical list put \(e=\nu_2(u)\). If
\(e\le s-9\), take \(m=s+e+9\le2s\).
The low \(m\) bits of the exponent give \(u^2\bmod2^m\)
and determine \(e\) by valuation. Any other solution
\(u'\) has the same valuation. After division by
\(2^{2e}\), equality of two odd squares modulo
\(2^{m-2e}\) implies equality up to sign modulo
\(2^{m-2e-1}\), by factoring their difference. Hence
\[
                         u'=\pm u\bmod256S .
\]
In the plus case \(u'-u\) is also a multiple of nine,
so the clip forces equality. In the minus case
\(u'+u=-2\bmod9\), but the only possible multiples
\(0,\pm256S\) in the range have residues \(0,4,5\).
Thus the solution is unique. An explicit recovery takes
one odd square root, both signs and at most two
representatives per sign, testing size and residue
modulo nine. The valuation can be read first by
progressively exposing low bits until \(9b+1\) has a
one, or the reserved tail is reached.

One bit earlier the difference case still forces equality.
The sum can now be \(128S\), giving the reflection
\(u'=128S-u\). The alternatives \(0,-128S,\pm256S\)
have the wrong residue. This is attained at every
regular \(e\) by
\[
        u=64S-9(S/256+2^e),\qquad u'=128S-u .
\]
Both are \(-1\bmod9\) with valuation \(e\).
The block numbers are 454 and 455 and the difference
of the exponents has valuation \(s+e+8\).
The stated prefix lengths are sharp for these unary
recovery problems.

## All nontrivial vertical lifts at physical size

A regular entry cannot collide with any other entry
modulo \(P\), including a singular one. Put \(D=S/256\).
The only remaining indices have \(u=Dj\) with
\(j\equiv4\bmod9\), because \(D=2\bmod9\).
The exact range and block decomposition are
\[
 \begin{aligned}
      j^2 &\le 3644\cdot9\cdot256^2,\\
      j^2 &= 9\cdot256^2 a+c,\quad 0\le c<9\cdot256^2,\\
      b(v)&=aP+(D^2 c-1)/9 .
 \end{aligned}
\]
The endpoint follows from the strict integer inequality
\(u^2-1<9\cdot3644P\). The remainder \(c\) is nonzero
modulo three. It labels the residue injectively, and
\(a\bmod 2\) or \(a\bmod4\) gives each lift. For a
fixed \(c\) XOR the one-hot vectors of these residues.

The 10,302 eligible integers give 5,913 buckets, of
which 2,731 are singletons. The largest has 41 entries.
The exact small enumeration has the following output.

| First nonzero folded parity vector | Buckets |
| --- | ---: |
| \(P\) | 3,026 |
| \(2P\) | 1,819 |
| \(4P\) | 908 |
| Zero even at \(4P\) | 160 |

The three folded supports have 3,026, 6,664 and 8,484
terms. Among buckets visible at \(P\), precisely two
have three surviving \(4P\) lifts. Their four-bit masks
are 7 and 11, numbering the low block first. The other
3,024 have a unique surviving lift. Consequently a
rule retaining one correct lifted monomial per visible
residue requires 5,458 additional monomials in 2,729
buckets to give the full \(4P\) list. Erased buckets
must be supplied even when the base list is a sparse
list of ones.

### One inversion for the whole tail

There is a shorter method for the terminal rank \(t\),
where \(3640P\le t<3641P\). For \(k\le s\) with
\(2k\ge s+7\), consider all solutions
\[
             f(x)+b(v)=t+dP,\quad 0\le d<4,\quad 2^k\mid u .
\]
They have
\(f(x)=t+9^{-1}\bmod128S\).
Thus there is at most one possible \(x\) across all four
translates, obtained by the centered inversion above.
Discard it if it fails the clip. Compute
\[
 B=9(t-f(x))+1,\qquad
 H_d=B/2^{2k}+9d\,2^{2s-2k}.
\]
If \(2^{2k}\nmid B\), every answer is zero.
Otherwise the answer at \(d\) is one exactly when
\(H_d\) is a nonnegative integer square. Indeed
\(u=\pm2^k\sqrt{H_d}\), and \(u^2=1\bmod9\) forces
precisely one sign to be \(-1\bmod9\). This gives
a unique \(v\) and the prescribed energy, in the clip
by the bound on \(t+dP\). Multiple different \(d\)
can survive.

* At \(k=s-8\), the four numbers differ by \(9\cdot65536\).
  Every nonnegative one is below \(9\cdot3644\cdot65536+1
  <2^{32}\). This directly supplies all translated
  contributions from the collision region.
* At \(k=(s+7)/2=83048201\), the four numbers have at
  most \(s+9\) bits. The remaining vertical list needs
  at most \(s+k+8=249144604\) bits to recover each tag.
  This choice is exact for every input.

The large inversion has \(s+7\) bits. It does not
need a table of that length in entries. Lift an inverse
of \(2x^2+x\) by Newton doubling with odd derivative
\(4x+1\), using ordinary modular arithmetic. This costs
\(O(\mathcal M(s)\log s)\) bit work as a conservative
bound with multiplication cost \(\mathcal M(s)\).
The quotient test still requires a full square of the
recovered \(x\) and the rank label. Four small final
tests alone do not price this stage.

## A probabilistic cutoff uniform in the wheel words

Keep the [guarded draw](prime_norm_window_strips.md) and
freeze arbitrary passing wheel words. For each slot its
independent-quartet high word has \(Y\) possibilities
and its levels progress by \(K=AG\), with
\(A=2^{110730963}, G=WJ\) odd and
\(KY>X/2^{25}=P/128\) by the
[endpoint sizes](prime_norm_window_delays.md). Within
a quartet the slots share one word. A fixed pair
\((x,v)\) gives at most one high word for a fixed slot.
Count all pairs in the clip with
\(f(x)+b(v)\equiv t\bmod K,\ 2^k\mid9v-1\).

At each odd prime power \(p^a\Vert G\), the target
\(N=72t+17\) is a unit. The equation is
\[
                 [3(4x+1)]^2+8(9v-1)^2=N\bmod p^a .
\]
The affine coordinates are invertible modulo \(p^a\).
Over the prime field the number of pairs is
\(p-(-8/p)\) by the split product or the quadratic
extension norm. Each nonsingular solution has \(p\)
lifts per additional digit. The product over \(G\)
is \(G\prod_{p\mid G}(1-(-8/p)/p)<11G\), using the
[wheel Euler bound](prime_norm_window_translates.md)
and \(1+1/p\le(1-1/p)^{-1}\).

In each interval of \(2^kG\) consecutive vertical
indices, exactly one qualifying \(v\) represents each
class modulo \(G\). For that actual \(v\), the condition
on \(x\bmod A\) has one solution by the horizontal
permutation. So any rectangle of \(K\) by \(2^kG\)
indices has the same conic count, even if \(2^k<A\).
The two clip lengths are below \(86S\) and \(41S\).
At \(k=128\), both \(K\) and \(2^kG\) are below \(S\).
Cover the clips by full rectangles and divide by \(Y\).
The probability for one slot is below
\[
       \frac{87S}{K}\frac{42S}{2^kG}\frac{11G}{Y}
              <2^{23-k}.
\]
A union over fewer than \(2^{23}\) slots costs less
than \(2^{46-k}=2^{-82}\), before the adaptive choice
of a rank. No prime-distribution hypothesis enters.
After this debit, all contributing vertical tags use
at most \(s+127+9=166096531\) low bits. The tail can
be recognized by \(9b+1=0\bmod2^{256}\).
This estimate concerns contributions at the actual
targets. Dropping these terms need not preserve the
lists at other coefficients.

## Shifts, reflections and an affine dilation

Consider a reader given a live folded residue \(r\)
of one list, on the promise that its lift is unique.
Give it the low \(B\le s-4\) bits of \(r\) for free.
It may ask for membership of \(\pm r+a\bmod P\) in
either folded list, choosing the list, sign and offset
from those bits and all previous answers. It must
recover one specified bit of the block number for
every such residue. The following bound concerns this
probe model. Arithmetic on the full residue is already
a different route, as the inversion above illustrates.

Each nontrivial fixed probe succeeds on fewer than
\(2^{22000043}\) possible input residues. To see this,
count all pairs of indices in the clips before parity
cancellation. The energy sum or difference is a fixed
integer \(n\) in one class modulo \(P\), with fewer
than \(2^{13}\) choices. For a same-list difference
a nonzero \(n\) has at most \(2\tau(|n|)\) solutions
by factoring the difference of the two quadratics.
The identity probe has known answer one. Same-list
sums give two squares of sum \(8n+2\) or \(9n+2\),
hence at most \(4\tau\) of that argument. The cross
cases, with the sign of \(n\) chosen appropriately,
give
\[
            [3(4x+1)]^2\ \pm\ 2[2(9v-1)]^2
                   =72n+17\quad\text{or}\quad72n+1 .
\]
Both right sides are nonzero. The rings
\(\mathbb Z[\sqrt{\pm2}]\) are norm Euclidean by
rounding both coefficients. There are at most
\(\tau(|72n+c|)\) associate classes of the prescribed
norm by splitting each prime. In the real case the
absolute value of either embedding is at most
\(2^{11}S\), hence at least its reciprocal. Distinct
absolute values among associates differ by a ratio
at least \(1+\sqrt2\), since a positive real unit
above one has integer coefficients at least one
in both coordinates. Including signs gives fewer
than \(2^{30}\) choices per class. The imaginary
case has just two units. All absolute norm arguments
are below \(2^{2s+20}\), so the
[elementary divisor estimate](prime_norm_window_denominators.md)
gives \(\tau<2^{22000000}\). This proves the probe bound.

For horizontal input use index intervals of length
\(S/16\) starting at \(0,24S/32,32S/32,40S/32\).
For vertical input start at \(0,12S/32,16S/32,19S/32\).
The blocks on these four intervals are respectively
0, 1, 2 and 3. For either list the multiset of low
\(B\) bits is identical on all four intervals by
periodicity. Discarding the 10,302 possible exceptional
vertical entries still leaves more than \(S/32\)
disagreements with any one answer per low prefix,
for either requested bit.

On each prefix follow the path where every nontrivial
probe returns zero. With \(Q\) probes at most
\(2^B Q\,2^{22000043}\) residues can ever leave those
paths. Therefore an exact reader of this type needs
\[
                         Q>2^{144096347-B}.
\]
This also prices a fixed short combination of shifts
and reversals. More general affine queries can reveal
information immediately. For example
\[
      f(-3x-1)=9f(x)+1,\qquad b(2-17v)=289b(v)+32 .
\]
The first transformed residue belongs to the folded
list precisely when the larger energy is below the
clip, since the transformed index and any clipped one
differ by less than \(P\). In the second case assume
\(e\le s-13\). The transformed signed square coordinate
is \(-17u\). A congruent square would force agreement
up to sign modulo at least \(4096S\), greater than the
sum of magnitudes. The class modulo nine fixes the sign.
Thus that probe gives a second exact threshold gate.

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_unary_lifts.py
~~~

The [replay](prime_norm_window_unary_lifts.py) checked
43,709 horizontal, 10,303 regular vertical and all 10,302
exceptional entries at \(s=9\). All 1,171 additional
vertical inversions matched. It found all 44 shorter-word
counterexamples, 360 unit conic counts, eight nonunit
controls and 1,152 combined-wheel counts. The 48 balanced
bands and 62 nontrivial probe overlaps passed. Omitting
the affine offsets changed 16,928 of 43,709 horizontal
and nine of 63 vertical dilation answers. At \(s=27\)
the one-inversion test matched all 64 translate bits
from an independent horizontal-discriminant scan. Eight
rows were empty and four had multiple translates.

Three successive low-priority M4 runs took 1.40 CPU
seconds and 1.47 summed wall seconds, with 28,262,400
bytes peak RSS. The scaled collision counts are exact
for the physical dyadic class. The inversion cost is
an arithmetic projection without a physical timing.
Even a single horizontal band above exceeds the annual
\(2^{67}\)-bit allowance if listed. No full scalar
reader has been demonstrated. The
[terminal calendar](prime_norm_window_address_cost.md)
allows 19,018,314.47 seconds for one primary or
16,574,187.53 for two after the proof, independent
replay and other charged work. The
[direct projection](prime_norm_window_reciprocal.md)
remains about 138,222 years for half odds on one T4
and a concurrent M4 thread. A next test is whether
several affine dilation thresholds can be combined
to read block bits without explicitly visiting the
whole list.
