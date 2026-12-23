# Complete odd slopes in a short Proth batch

## Protocol · 2026-12-18

The [Proth matching](quadratic_line_proth_orbits.md)
leaves an immense table of coordinates and a long
index. Try a different distribution which contracts
the entire requested output to one short polynomial.
Keep \(K=2^k,\ k=83048208,\ X=2K^2,\ A=X-1\),
the split wheel \(L\) through \(2^{20}\) and its
755,450-bit length \(h\). Take \(n=2^r\) at
\(r=12,13\). Let \(u_0\) be the first odd integer
above \(\sqrt2 K/(2nL)\), and draw
\[
 j\ \text{uniform in }[0,2^{k-h-2r-10}),\quad
 u=u_0+2j,\quad Z=KLu,\quad N_t=A^2-2Z^2t^2 .
\]

* Predict \(2n-1/2<A/(\sqrt2 Z)<2n\). Use **all**
  positive odd \(t<2n\), including multiples of three.
  Check the smallest label against the prize threshold,
  all proper powers using the four square roots of
  one modulo \(X\), and the deterministic proof at
  base two. Try the earlier base-three test as a
  control. Include small and large endpoint corrections.
* Show that the complete ternary theta coefficient
  \([q^{A^2}]\Delta(q)^9\Delta(q^{2Z^2})\) gives
  the exact ordinary odd-coordinate parity. With
  \(T_c=c(c+1)/2\), test contracting the binary
  coefficient list along an arithmetic progression
  to at most \(n^2/2\) bits before selecting \(T_c\).
  Require all marks from that single list. Compare
  full parity, complete output and recursive residue
  classes of \(c\) on the same labels. Test signed
  odd harmonics and the effect of losing one endpoint.
  A small answer alone earns no compute discount.
* For each fixed \(t\), transfer the finite
  [square-tail proof](quadratic_line_proth_fold.md)
  to the step-two interval in \(u\). Account for
  \((A,t)\), all factors of \(t\) including powers
  of inert primes, \(Q\), the divisor count, the
  vertical interval and the reduced supply. Increase
  the auxiliary sieve to 1,200 inert primes avoiding
  \(t\). Charge the entire error on every planned
  slot, even if positions repeat or scans stop early.
* For a fixed distinct pair of slopes use a
  [two-prime upper sieve](quadratic_line_pullback.md)
  at level \(2^{41000000}\) with four roots away
  from \(A\). Target \(4.75\cdot10^{-12}\).
  Assume only that the mean true prime count per
  random batch is at least \(.87n/2^{23}\). This
  is a fresh assumption for this new distribution.
  Compare a list, parity plus bisection and independent
  direct tests. Try \(2^{23}\) slots, exact thresholds
  for the number of independent batches and the
  largest batch width covered by the same bound.
  Price seed generation, memory, all coefficient
  outputs, scans, verification and replay.
* For the arithmetic controls take \(k=4,\ldots,9\)
  and \(L=1,7\) with \(u=1,3,5,7,9,11\) whenever
  the list is nonempty. Use the actual positive
  odd slopes, even for a nonintegral radius.
  Recover the entire contracted vector by the
  dyadic lifts of the [box](quadratic_line_proth_fold.md)
  and compare the selected entries with an independent
  prime-ideal enumeration. Directly enumerate positive
  points at \(k\le6\). Check all residue branches
  and all labels. At \(k=18,24,30\) use the power-of-two
  interval construction on smaller batch sizes and
  both endpoints whenever the interval exists. Compare
  two-root and four-root tests at odd primes through 127,
  with exceptional slopes, common factors and nonunits.
  Test the first two moment inequalities on all small
  counts. One low-priority CPU thread, tiny controls,
  no target powers, GPU, training or new holdouts.

### Scalar refinement after the first replay

Compare the full list with one coefficient over
the field of size \(2^{32}\), twisting the third
theta by an element of order 65,537. The
[decoder study](quadratic_line_radius_code.md)
checks the algebra. For counts up to two the
syndrome identifies the complete set. A triple can
mimic a pair but cannot mimic a singleton. Prefer
any singleton across all batches and otherwise take
the first pair. For each false singleton charge
the extra slack of its count in the pair inequality.
Charge a false pair only when there is a later
genuine pair. Compare a further bit of ordinary
parity that rules out false pairs from triples.
Test these first-match laws on exact small
categorical distributions and the derivative of
the resulting success bound at the target. Include
one deterministic proof and replay. Count every
coefficient and every candidate recovery.

The first numerical replay bracketed a crossing
within twice the usual batch count. At \(2^{14}\)
slopes the parity plan needed more. Extend the
bracket to four times the batch count. Keep the
failed half-odds result at the original slot budget.

## The complete radius

Let \(n=2^r,\ 1\le r\le14\), \(I=k-h-2r-10\)
and \(J=2^I\). Form the exact first odd \(u_0\)
above \(U=\sqrt2 K/(2nL)\) by taking
\(\lfloor\sqrt{\lfloor X/(2nL)^2\rfloor}\rfloor\)
and advancing to the next odd integer. The endpoint
is irrational. For \(u=u_0+2j,\ 0\le j<J\),
\[
 0<u-U<2J,\qquad (u-U)/U<2^{-r-8.5},
 \qquad \rho=\frac{A}{\sqrt2 KLu}
     =2n(1-1/X)\frac Uu\in(2n-1/2,2n).
\]
In particular a uniform \(I\)-bit seed suffices
without rejection. The positive odd slopes with
positive label are exactly \(t=2c+1,\ 0\le c<n\).
For \(Z=KLu\) and \(s=Lut\),
\[
 N_t=A^2-2Z^2t^2=1+X(X-2-s^2),\qquad
 X^2>N_t>A^2/(4n)>2^{4k-17}>10^{99999999}.
\]
For the lower bound insert \(t\le 2n-1\) and
\(\rho>2n-1/2\) into \(1-(t/\rho)^2\).
Different slopes give different labels. In fact
all \(nJ\) labels are distinct. If \(ut=u't'\)
for unequal slopes the ratio of the larger slope
to the smaller exceeds \(1+1/n\), while the
ratio of the corresponding multipliers is below
\(1+2^{-r-8.5}\).

As on the [Proth line](quadratic_line_proth_fold.md),
the 41,003-prime wheel clears all primes through
\(2^{20}\). Now \(N_t\bmod9\) can vary. A square
would have a positive root below \(A\) congruent
to one of \(1,-1,X/2\pm1\bmod X\). Only the last
two survive the size bounds. They give
\(s^2=3X/4-(2\pm1)\), impossible modulo eight.
The odd multiplier in \(N_t-1\) is below \(X\),
so the odd-power argument still applies.
The proof by \(2^{(N_t-1)/4}=-1\bmod N_t\)
uses the same reciprocity and order bounds. Base
three in the classical half-exponent test can now
fail at primes because \(3\mid ut\) gives
\(N_t=1\bmod12\).

## A scalar without a slope mask

Over characteristic two put
\(\Delta(q)=\sum_{a>0,\ a\text{ odd}}q^{a^2}\).
The ordinary odd-coordinate parity of the whole
batch is
\[
             [q^{A^2}]\ \Delta(q)^9\Delta(q^{2Z^2}).
\]
Indeed Frobenius gives the coordinates \(x^2+8y^2\)
in the first two factors. The positive odd third
coordinate gives exactly the declared slopes by
the radius proof. Counting both signs would cancel
every point. The [sign argument](quadratic_line_fourth.md)
holds because the labels are nonsquares, \(N_t=1\bmod16\),
\(A=7\bmod8\), and every prime factor splits two.
A prime contributes one bit. Every false bit has
\(N_t=pw^2\) with \(p\) prime and \(w>1\).

A complete intermediate list for one batch has
only \(n^2/2\) bits. Use
\[
 a_j=[q^{A^2-2Z^2-16Z^2j}]\Delta(q)^9,\qquad
 0\le j\le\left\lfloor\frac{A^2-2Z^2-1}{16Z^2}\right\rfloor .
\]
Pad with zeros. The upper endpoint is below
\(n^2/2\) since \(\rho<2n\). Then the desired
entries are \(a_{T_c}\), \(T_c=c(c+1)/2\),
by \((2c+1)^2=1+8T_c\). Thus one complete
**4 MiB** list at \(r=13\) gives every mark.
If only parity is available, a restriction
\(c=v\bmod2^l\) replaces the last theta by its
single positive progression \(t=2v+1\bmod2^{l+1}\).
At an odd total, \(r\) further such questions
recover a mark.

A smaller requested output uses one field element
\[
       [q^{A^2}]\ \Delta(q)^9\Delta(\alpha q^{2Z^2})
          =\sum_{c<n}a_{T_c}\alpha^{(2c+1)^2} .
\]
Here \(\alpha\) has order 65,537 in the field of
size \(2^{32}\). The [finite-field decoder](quadratic_line_radius_code.md)
uses the involution \(z\mapsto z^{65536}\) on
the norm-one subgroup. The probability analysis
below allows errors on large sets. This construction
asks for one weighted ternary coefficient per batch.
It still requires a way to compute it.

## Composite charge for the new draw

Fix \(t<2n\) odd. The random argument is now \(u\)
on a step-two interval, with fixed multiplier
\(Z_t=KLt\) in the norm. The prime divisors of
\(A\) exceed \(B=2^{25}\), so \((A,Z_t)=1\)
even when \(t\) has repeated or inert prime factors.
For a false mark \(g=(A,u)\) divides \(w\),
and \(m=w/g\) satisfies \((m,A_gZ_t)=1\) where
\(A_g=A/g\). All factors of \(m\) exceed \(2^{20}\).
For \(g\le2^{256}\) count on the containing
progression in \(u/g\) of length \(V=J/g+O(1)\)
with rounding error below one. A translated start
does not affect the simple-root or endpoint counts.
The [small-square and gcd bounds](quadratic_line_proth_fold.md)
apply verbatim. In particular every cofactor for
\(m\le2^{100}\) exceeds \(2^{36000000}\) by the
new lower label bound. Primes above \(B\) are
coprime to \(2Z_t\), and the step after selecting
one root in \(u/g\) is \(2m^2\).

For clarity the remaining changes to the
[inverse-square proof](quadratic_line_differences.md)
are given here with bounds uniform through \(r=14\).
We have \(V>2^{82292463}\) and
\(X_g/(Z_tV)<2^{41}\) for \(X_g=X/g\). For
\(2^{100}<m<\lceil V/2^{300}\rceil\) use the
same \(m^{1/20}\) divisor estimate. Beyond this
cutoff take dyadic boxes \(M\le m<2M\).

* Up to \(M<2^{9000000}V\) use
  \(T=X_g^2/M^2,\ D=Z_t^2\). Then
  \(T/D<2^{682}\), \(MT/D<2^{382}V\).
  Take 1,200 inert primes at least 11 and below
  25,000 avoiding \(t\). The census has at least
  1,215 before omissions and \(t<2^{15}\).
  Their product \(Q\) has at most 18,000 bits.
  The local-square fraction is at most
  \((3/5)^{1200}<2^{-884}\). Including both
  progression endpoints and all boxes, the zero
  term is below \(2^{-473}V\).
* Use \(P=2^{32000000}(Lt)^2\) and
  \(2^{30000000}\) translates. The odd weight
  remains periodic even with repeated prime factors.
  The same exceptional-frequency and eight-root
  bounds hold because \(t\) is odd. Including
  \(Q^2\) and all boxes, the aggregate nonzero
  frequency bound is below \(2^{79206555}\).
* Thereafter drop four million powers of two from
  \(Z_t\), using \(D'=(Z_t/2^{4000000})^2\).
  Through \(m<D'\) the reduced main term over
  all boxes divided by \(V\) is at most
  \(2^{82+8000000-9000000+28}\). Bound both
  \(\omega(Lt)\) and \(\Omega(Lt)\) by
  \(41003+15\). The complete graph proof at
  an odd prime power uses at most three cube
  roots of a unit after removing any common
  prime power from the two coefficients. This
  holds at three as well since the unit group
  is cyclic. Each removed power costs at most
  that many lifts as measured by the gcd.
  The divisor bound is \(2^{27+41003+15}\).
  Thus the intermediate error is below
  \(2^{79926838}\). For \(m\ge D'\), each unit
  cofactor still has at most two roots per odd
  prime power, giving fewer than \(2^{19508330}\)
  pairs in total.

These estimates put \(m\ge\lceil V/2^{300}\rceil\)
below \(2^{-400}V\). The [earlier Euler sums](quadratic_line_square_tail.md)
over \(g\), including \(g>1,m=1\), and the
updated small-prime cutoff give contributions
at \(W=2^{23}\) positions below \(6.47\cdot10^{-27}\),
.000396260714 and \(4.46\cdot10^{-22}\) for the
large gcd, small reduced square and larger reduced
square. The total loss at \(M\) batches is at most
\(.0004Mn/W\). No independence between slopes
enters this union bound.

## A bound on two prime labels in one batch

For distinct positive odd \(t,t'<2n\), use the
[two-polynomial upper sieve](quadratic_line_pullback.md).
At any split prime \(q>B\) not dividing \(A\)
the forbidden classes in \(j\) are four distinct
roots. The coefficients \(2KLtt'\) are units and
a shared root would imply \(t=\pm t'\bmod q\),
impossible since \(t+t'<4n\). There is no large
shift-dependent exceptional product. Only \(A\)
has to be removed.

Use \(z=2^{41000000}\). For the sum \(G_1\) with
local weights \(2/(q-2)\), removing even a further
factor at each divisor of \(A\) brings the
[ideal bound](quadratic_line_triple_sum.md) to at
most \(9.636613\exp(.00003714 B/(B-1))<9.638\).
Consequently
\[
 G_1(\sqrt z)>\frac{.3115(20500000-20)\log2}{9.638}
                 >459000 .
\]
For \(G_2\) with weights \(4/(q-4)\), count the
coprime decompositions from two products through
\(\sqrt z\), discarding at most a fraction \(5/B\)
for collisions as in the two-polynomial proof.
Thus the joint prime probability is at most
\[
 \frac{1}{(1-5/B)459000^2}
   +\frac{z^2(1+\log z)^6}{J}
      <4.75\cdot10^{-12}=\pi_2 .
\]
The last term is below \(2^{-256}\).
This bound concerns the actual finite draw.

## Discovery probabilities

Let \(C\) count genuine prime labels in one batch.
The single unverified assumption for each width is
\[
             \mathbb E C\ge\lambda=.87 n/W .
\]
This is a new population, with a uniform multiplier
on a narrow interval. Every fixed \(t\) has the
same split-root counts above the wheel, and all
labels clear the wheel. Applying the [local product](quadratic_line_proth_density.md)
to the larger height interval gives
.89969000–.89972519 for \(W\mathbb E C/n\).
This supplies a projection without an empirical
confidence interval. The lower assumption on the
earlier long line alone does not establish it here.

Put \(\beta=\binom n2\pi_2\), so
\(\mathbb E\binom C2\le\beta\).
The existence and odd-count probabilities are at
least \(a=\lambda-\beta\) and \(a'=\lambda-2\beta\)
respectively by pointwise comparison at each \(C\).
For \(M\) independently sampled multipliers, use
\[
          1-(1-a)^M-.0004Mn/W
\]
for the complete list and substitute \(a'\) for
parity. This reasoning permits all dependencies
among slopes within a batch. Repeated batch
parameters have probability at most \(\binom M2/J\)
and are already included. Recovery is followed
by one deterministic proof and independent replay.

### One 32-bit coefficient per batch

First analyze the ideal behavior with true prime
flags. Deduct the composite charge only at the
end. Assign priority to the first decoded singleton
across all batches. If none occurs, use the first
decoded pair, returning either member. Reject a
word with no such explanation. For \(C=1,2\)
the unique decoded set is correct. At \(C=3\)
an apparent singleton would give a relation among
at most four distinct tags, impossible by the
pair-sum uniqueness. A triple can mimic a pair.

Write \(g=\Pr(C=1\text{ or }2)\), \(b=\Pr(C=2)\).
Let \(f_1,f_2\) be the probabilities of any
oversized set decoding as a singleton or pair,
respectively. Charge every such choice as a loss.
Since a false singleton requires at least four
marks,
\[
     g\ge a+2f_1,\qquad f_1\le\beta/6,\qquad
                    b+3f_2\le\beta .
\]
Indeed the slack of the indicator of one or two
over \(C-\binom C2\) is at least two at \(C\ge4\).
The probability of no false singleton and at
least one good set is
\((1-f_1)^M-(1-f_1-g)^M\), bounded below by
\[
     (1-M f_1)\big[1-(1-a-2f_1)^M\big].
\]
This is increasing in \(f_1\) on the required
interval. Its derivative divided by \(M\) is at least
\(2(1-M\beta/6)h^{M-1}-(1-h^M)>0\)
for \(h=1-a-\beta/3\) at the stated schedules.
The lower bound at \(f_1=0\) is \(1-(1-a)^M\).

To spoil this event via a false pair, that pair
must occur before a later real pair. The ordered
positions cost at most \(\binom M2 f_2 b\le
\binom M2\beta^2/12\) by independent draws. Subtract
this additional loss from the list floor. With a
further ordinary parity bit, discard any pair answer
of odd weight. Then every false decoded set has
weight at least four and the same \(f_1\) argument
applies to **all** false decodes, recovering the
full list floor.

### Thresholds and price

The first three rows in each width use \(Mn=W\)
for the floor column. The last column gives the
first batch count reaching half in that bound.

| Slopes | Method | Floor at \(W\) | First \(M\) |
| ---: | --- | ---: | ---: |
| 4,096 | Complete list or 33 bits | .54510453 | 1,803 |
| 4,096 | One 32-bit coefficient | .54482733 | 1,804 |
| 4,096 | Parity with descent | .50645552 | 2,011 |
| 8,192 | Complete list or 33 bits | .50650588 | 1,005 |
| 8,192 | One 32-bit coefficient | .50539735 | 1,009 |
| 8,192 | Parity with descent | .41904264 | 1,308 |
| 16,384 | Complete list | .41911492 | 654 |
| 16,384 | Parity with descent | .19487196 | 1,640 |

The last width is a negative control at \(W\).
For \(M\le4W/n\) used in the list and parity
brackets, \(Ma\le3.48\), \(a'\ge.21n/W\).
Even the smaller gain per additional batch exceeds
the linear debit since \((1-a)^{4W/n}>.03\).
For the scalar crossing use \(M\le W/n\). Its
additional loss increment \(M\beta^2/12\) is
smaller than \(.003n/W\), preserving monotonicity.
The reported floors round down.

For 8,192 slopes a seed has 82,292,722 bits.
All 1,024 draws cost 10,533,469,184 bytes after
byte alignment. Keeping the current and first
pair seeds needs 20,573,182 bytes. The 4 MiB list
would cost 4 GiB over all draws. The scalar uses
**4 KiB total output**. At 4,096 slopes the seed
uses two extra bits, with the same byte count.
The list is 1 MiB, 2 GiB total. The scalar uses
8 KiB total output. These figures exclude the
working storage of any future acquisition method.

As in the [proof price](quadratic_line_proth_density.md)
reserve 75 days including initialization of \(L,u_0\),
randomness, decoding, retries and validation overhead,
1 ms per raw slot, and two paths each with at most
\(4k-1\) modular squares and \(2k\) doublings.
The three doubling prices leave 238.460, 234.615
and 212.738 days respectively. Thus at 8,192 slopes
a single complete batch, including reconstruction
and every discarded input, must take at most
**20,120, 19,796 or 17,950 seconds on average**.
At 4,096 the corresponding budgets are 10,060,
9,898 and 8,975 seconds. A parity implementation
at that width allowing 12 extra descent calls has
10,001, 9,840 or 8,923 seconds per answer. These
are projections, including the unverified reserves.
Independent direct testing would require about
6,462,573–6,462,826 attempts and 455,418–683,154
T4-years for half odds including replay.

The literal dyadic histogram in the replay still
uses \(2X\) cells. At 320 decimal GB/s its one-bit
per cell price exceeds \(2^{166096351}\) years.
The contracted list and the scalar identify concrete
outputs of an acquisition algorithm that remains open.

## Replay

Run [the program](quadratic_line_radius.py) using the
[one-thread command](quadratic_line_supply.md).
The 65 miniature batches gave 1,528 labels, 255
primes, 17 composite marks and 74 imprimitive
inputs. Base three missed 115 primes. From 1,397,760
dyadic cells the contracted lists used 106,296
bits. Independent ideals verified every selected
entry and direct enumeration verified 1,647 list
bits. All 3,572 residue queries and 22 odd descents
agreed. Dropping the last slope changed 266 queries.
Eighteen batches had a positive even number of marks.

The endpoint controls checked 536 labels at 50
ends. Of 9,360 local comparisons, 1,025 had four
roots and 20 showed actual collisions of two nonzero
slopes. The count inequalities passed 560 tests.
There were 11,715 decoder outcome words and eight
strict gains from prioritizing singletons. A
prime-researcher independently checked the interval,
square obstruction, proof, local model and pair
normalization. The final M4 run used .68 CPU seconds,
.70 wall seconds and 68,648,960 bytes peak RSS.
Prior runs used .84, .66 and .69 CPU seconds.
No target arithmetic, new predictive labels, GPU
or cloud were used.
