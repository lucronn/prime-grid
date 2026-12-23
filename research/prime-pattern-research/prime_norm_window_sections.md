# Reading two binary sections of the rounded conic

## Protocol · 2026-12-20

Continue the [CRT coefficient](prime_norm_window_crt.md)
on its original short-slope TF25 law. A separate
[Gaussian row](prime_norm_window_chirp.md) has a
different norm, period and proof price. Use the three
grid precisions \(s=17,18,26\) with zero prior
exclusions. Work only on the congruence, the masks
and extraction. No physical labels, predictor fitting
or predictive holdout consumption. Use one offline
low-priority M4 thread and small exact controls.

1. Collapse a long run of ones in the Lucas mask by
   replacing a rounded digit with an odd-denominator
   power of \(1+z\). Use the two centered rounding
   remainders per prime. Check the entire low section,
   including its quotient carry, against ordinary
   cyclic multiplication and binomial sections. Then
   take the requested upper section. Try a direct
   point count that never constructs a full grid word.
   Compare with exact signed counts. Require failures
   on dropping a carry, forgetting a boundary, moving
   a shift through a section and multiplying isolated
   section values. Test singular and unit controls.
2. Try to make the actual long blocks repeat, including
   complements, affine permutations of local points,
   changing the odd factors to prime powers and allowing
   short blocks to move independently. Check finite
   interior bits on toy grids and the largest fraction
   of the actual modulus reusable at a common phase.
   Measure a restriction on uncompressed tuple reuse
   separately from a cost for implicit operations.
3. At the first completed run, ask how many rational
   powers survive in the actual section **after** the
   entire tagged row is summed. Their fractional indices
   should remember just the vertical coordinate. Use
   the complete energy range to force uniqueness
   within a slot. For cross-slot collisions use the
   divisor count of a nonzero difference of two
   horizontal energies. Try a variance bound with
   the zero vertical coordinate removed at each prime,
   seeking more than \(2^{166096300}\) primitive
   rational powers, a sharp algebraic degree over the
   rational function field and a rank above \(2^{140000000}\)
   at balanced cuts in this basis. Verify degree and
   rank by direct toy computations. Test cancellations
   under short truncation before inferring a cost for
   a single bit.
4. In the actual finite grid compare natural monomial
   and binary section bases, one partial product in a
   fixed prime order, and the carry-conditioned
   section at a successful tuple. Try a quantitative
   support bound for each. Check that a method which
   uses only the requested projection is charged only
   for work it needs. Require exact agreement for all
   finite identities. Test deliberately misaligned
   blocks, overprecise and undersized grids. Include
   cost of slot decoding, proof and replay and retire
   explicit routes once their minimum traffic exceeds
   the annual allowance.

### Refinement before replay

Use the exact common signed period \(H_0=M/2\)
at the two odd factors \(H_0-1,H_0+1\). Test
fusion on the signed lifts themselves, both by
four shifts of two and by packing a centered pair
as \(i+H_0t\). Predict one uninterrupted Lucas run
of length \(2\log_2 H_0\) with no rounding at
all. Test omitting the vertical clip, reducing
the period, a wrong sign, both even-grid ends and
reversing the order of the factors. Bound explicit
generation and the resulting rank after the low
coordinate has been processed. Check possible
benefits from avoiding separate CRT tables at this
alignment.

For the many-small-prime construction compare a
rational series over \(1+z\) with its actual
cyclic reduction. Give each slot one formal tag
and also check the actual tags. For \(s<26\)
use the existing high moments on the **horizontal**
rounding sum over integers. Average a discarded
integer's number of vertical choices using complete
wheel residues and character completion on the
remaining primes at the long independent anchor.
Include the cost of a large error anywhere in the
combined support. Test whether an argument for
the exact algebraic degree implies a degree bound
at finite precision. Use the proposed one-basis
finite test at a fixed prime prefix and a shortened
vertical grid, and check both bases at an actual
nonzero output.

### Aligned refinement after the first runs

The first miniature aligned panel included energies
at the omitted endpoint \(G(-H_0/2)\). Make those
an explicit negative control. Count the **clipped**
supports before pricing the approach. At \(H_0+1\)
use the permutation at three. At \(H_0-1\) use the
wheel residue \(N=3\bmod7\), checking the exact
step of the vertical progression at seven. Compare
with generic steps. Test the prime-researcher's
inverse-window identity on the cyclic group of
order \(H_0^2-1\), including the extra zero
frequency. Try using the conic's reflection on one
factor to supply the second window. Compare a
correlation of two intervals with the desired single
one. Test whether the large signed-period solution
actually shortens the remaining binary depth.

### A finite test after the rational controls

The prime-researcher suggested counting high words
with the same shortened residue at \(Q=2^{24000000}\).
A small cyclic rank at a marked slot would require an
entire progression of \(B/Q\) such words. Test the
variance proof with a complete vertical Gauss sum and
a direct horizontal collision count. Cover both
rounding sums by a mesh about each complete-conic
mean and charge the tails by 80th moments. Check the
variance, cyclic rank criterion, moment and union
constants with small direct counts and rational or
integer comparisons. Apply that claim per retained
marked slot, allowing the remaining 69-bit linear
readout to use a different procedure.

### Half-height reduction before the final replay

Tighten the aligned vertical range to
\([-H_0/4,H_0/4)\). Try period \(H_0^2/2\) and
charge both clipped lists. Repeat the shortened
period control at \(H_0^2/4\). Check the natural
monomial and coefficient weights on marked examples.
For the many-factor grid, confirm that one known
complement fixes the omitted block by rounding
both coordinates, and bound the cost of caching
nearest keys for balanced blocks.

### Unexpected quarter-period result

The shorter vertical interval produced zero quarter-period
errors, despite five failures at the previous inclusive
endpoints. The expected failure assertion tripped. Test
an exact rational lift for every spurious displacement
\(t_+-t_-=kH_0/Q\). It has vertical coordinate
\(t_*=(t_++t_-)/2-k/(2Q)\). Use the energy and the
CRT constraints **before** multiplying by 96.
Attempt to prove that all nonzero displacements at
\(Q=4\) are impossible. At \(Q=8\) locate surviving
turns or prove a second exclusion. Try also folding
the horizontal digit by two using the same method,
and a skew key if the horizontal and vertical
corrections interact. Require actual aliases before
discarding an identity. Verify shifted and centered
bounds and replay every displacement on the new
panels.

### Test after the turn census

The clipped eighth fold produced exactly two observed
nonzero turns, \(5/32,-7/32\). For general vertical
fold \(Q\) write \(m=2Q^2\) times the energy turn.
Test a [horizontal inert guard](prime_norm_half_lottery_common_guard.md)
on each possible nonzero \(m\). Require an inert
wheel prime \(p\) coprime to \(m(H_0^2-1)\) with
\(-m(H_0^2-1)\) nonsquare at \(p\). Fix a common
unit residue of the labels there, then delete the
impossible horizontal class. Try retaining a
single power without changing the stride or the
proof budget. Count guards at folds through at least
256, including every possible nonzero displacement,
endpoints and turns of either sign. Compare actual
clipped reads with signed witnesses and require a
failure when the guard is omitted. Reject any
hypothesis of a zero turn only after a proof for
the entire displacement range.

## Result

Two adjacent odd moduli give **one uninterrupted
binary section**. The first exact version uses
\(2^{332192800}\) cyclic positions. A variant
with 10,781 fixed wheel residues uses
\(2^{332192793}\) positions. This is 63 binary
levels below the deterministic rounded grid.
Even the unguarded input on one side of the
smaller product retains over \(2^{166096370}\)
odd terms. No annual acquisition price follows
from the reduction.

On the earlier grid one can skip all individual
binary steps in a run using two small centered
remainders per prime. The resulting rational series
for the **whole tagged row** usually has full
algebraic degree \(P\). This does not by itself
say how large the truncated answer is. A separate
finite bound gives cyclic translation rank above
\(2^{24000000}\) after the first run in a marked
slot. The cost of reading just its one prescribed
coefficient remains open.

### Population, signs and proof

Use the [TF25 candidate law](prime_norm_window_crt.md)
with \(k=166096420,\ M=2^{k-18}=2^b,\ b=166096402\).
Let \(W\) be the odd primorial through \(2^{25}\),
\(d=k-\ell\) for the least odd
\(\ell\ge\operatorname{bits}(W)+457\), and set
\(m=2^{d+1}W,\ K=2^{k+400},\ J=2^{k+368}\).
Draw independent uniform \(0\le a<K,\ 0\le a'<J\).
Choose an independent odd \(0<c_0<2W\) with
\(2^d c_0-1\) equal to \(1,2,3\) at \(3,5,7\)
and uniform units at the other wheel primes,
except for the fixed residues in the guarded
variant below. For \(0\le j<n=2^{23}-1\) use
\[
 N_j=m\lceil8M^2/m\rceil+2^d c_0-1+ma+jm(J+a')
       =96e_j+31,\qquad 8M^2\le N_j<8.000032M^2 .
\]
At \(e=e_j\) count the integer solutions of
\[
 G(i)+F(t)=e,\qquad G(i)=(3i^2+i)/2,\quad F(t)=8t^2+3t.
\]
This is \(N_j=4(6i+1)^2+3(16t+3)^2\) with
[one sign choice](prime_row_lambert.md). Each prime
has parity one. With zero prior exclusions an odd
composite count requires \(pf^2,\ f>2^{25}\).
Omit a position only with a certified divisor.
Use the forward tags \(T^j\) modulo the binary
polynomial hex 20820cd24a0c145433. Each of the
three field components gives a nonzero tag at
every address. Recover up to three marks by the
[locator](theta_decode.py), check the moments
and choose the smallest returned position. Give
no success credit to larger supports.

### Aligning the two runs exactly

Put \(H_0=M/2=2^{166096401}\) and
\(P_0=H_0^2-1\). The factors \(H_0\pm1\) are
coprime. Here
\[
 .33333H_0^2 < e < .33334H_0^2 .
\]
Every true site has \(|i|<.472H_0,\ |t|<.205H_0\).
Let \(C_\pm\) consist of solutions modulo
\(H_0\pm1\) in the rectangle
\[
 -H_0/2<i<H_0/2,\qquad -H_0/4\le t<H_0/4.
\]
Membership in both implies equality over the
integers since \(0\le G+F<.876H_0^2<P_0\).
A one-sided implementation takes \(a_1,a_2\)
in \([0,H_0]\) on the plus conic. Subtract
\(H_0+1\) from each value above \(H_0/2\) to
center it. This is subtraction of just two
modulo \(H_0-1\). Thus four translated checks,
including the real bounds, give the exact read.
This construction uses the entire candidate
law with no rounding or auxiliary random draw.

For a power of two \(Q\mid H_0\) put
\(D_Q=H_0^2/Q,\ X=1+z\). Try
\[
 [z^{D_Q-1}]\ X^{-1}
 \left(\sum_{C_+} X^{i+H_0t}\right)
 \left(\sum_{C_-} X^{-i-H_0t}\right).                       \tag{1}
\]
Use Laurent series in \(X\) expanded at \(z=0\).
Modulo \(z^{D_Q}\) one may reduce all exponents
modulo \(D_Q\). Lucas' theorem keeps exactly the
equal keys modulo \(D_Q\). The horizontal coordinates
therefore coincide and \(t_+-t_-=k' H_0/Q\)
with \(|k'|<Q/2\). For \(Q=2\) this already
forces equality. The shifted wrap also works with
the opposite ordering of the two factors.

#### Why a second fold is free

Write
\[
 t_*=(t_++t_-)/2-k'/(2Q)
     =t_+-(H_0+1)k'/(2Q).
\]
This rational number reduces to the two local
vertical coordinates at the corresponding odd
moduli. Consequently
\[
 v=\frac{2Q^2}{P_0}\big(G(i)+F(t_*)-e\big)
 \quad\text{is integral},\quad
 v\equiv (16t_++3)Qk'-4k'^2\bmod 2Q^2.                      \tag{2}
\]
Clear the dyadic denominator first. In the
congruence use \(P_0=-1\bmod 2Q^2\) and
\(H_0+1=1\bmod 2Q^2\), valid for the physical
folds. For \(Q=4,\ k'=1,-1\), the two possible
turns \(v/(2Q^2)\) are respectively \(1/4,1/2\)
modulo one. Yet \(|t_*|\le H_0/8+1\), so the
turn lies strictly between \(-.334\) and \(.168\).
Both possibilities are excluded. The half-open
vertical interval matters. Including both ends
also admits \(k'=\pm2\).

At \(Q=8\) the only extra turns are \(5/32\)
for \(k'=1\) and \(-7/32\) for \(k'=-1\).
For instance at \(H_0=32,\ e=334\) the pairs
\((4,1)\) and \((4,5)\) alias on the minus
eighth displacement. Folding the horizontal
range as well failed at \((-4,3),(12,3)\).
For a displacement \(x=(i_+-i_-)/H_0\)
the horizontal contribution to the fractional
turn is \((6i_++1)x/4-3x^2/8\) modulo one
once the power of two clears the cross terms.
For \(H_0=32,\ x\) an odd quarter there is
an extra \(-3x^2 H_0/4\) modulo one.

#### Protecting all positions with the same wheel

For a nonzero displacement enumerate the following
finite superset of possible \(v\) in (2).
\[
 \begin{aligned}
 v &\equiv 3Qk'-4k'^2 \pmod{\gcd(16Qk',2Q^2)},\\
 -.667Q^2 &\le v \le
 2Q^2\left(\frac1{24}+8(1/4-|k'|/(2Q))^2+.00001\right).
 \end{aligned}
\]
The upper bound uses the midpoint of two points
inside the vertical interval and the horizontal
clip. The small allowance covers all linear terms
and \(P_0\) versus \(H_0^2\). Write \(Q=2^q\).
If \(a_0=\nu_2(k')<q-2\), the valuation of the
residue is \(2+2a_0<q+a_0\). If \(a_0=q-2\),
then \(k'=\pm Q/4\), the already excluded
quarter turns. Thus zero is never a possible
spurious lift. Using just modulus \(16Q\)
for every displacement would lose this fact.

Assign each distinct \(v\) a different wheel prime
\(p\ge11\), \(p=5\bmod6\), with
\(\chi_p(-P_0 v)=-1\). Set
\[
               N_j\equiv-48P_0v/Q^2\bmod p
\]
by fixing this unit in the CRT start. This works
across every slot because \(p\mid m\).
In one of the two lists delete \(6i+1=0\bmod p\).
A true point there would require \(N_j/3\) square,
impossible by construction. A false lift has
\[
 4(6i+1)^2+3(16t_*+3)^2=N_j+48P_0v/Q^2
                                  \equiv0\bmod p .
\]
Since \(-3\) is nonsquare, this forces the deleted
horizontal class. One copy of each prime suffices
including when the lifted norm is divisible by
its square. This adapts the [inert coordinate
test](prime_norm_half_lottery_common_guard.md)
to rational displacements.

Generate the primes in increasing order, trying
the turns in increasing order and consuming failed
primes. The physical checks use the actual
\(2^{332192802}-1\bmod p\) throughout.

| Fold \(Q\) | Distinct guards | Inert trials | Last prime | Binary depth |
|---:|---:|---:|---:|---:|
| 4 | 0 | 0 | — | 332,192,800 |
| 8 | 2 | 4 | 29 | 332,192,799 |
| 16 | 11 | 31 | 293 | 332,192,798 |
| 32 | 43 | 98 | 1,187 | 332,192,797 |
| 64 | 170 | 340 | 5,039 | 332,192,796 |
| 128 | 674 | 1,346 | 24,071 | 332,192,795 |
| 256 | 2,694 | 5,333 | 112,253 | 332,192,794 |
| 512 | 10,781 | 21,473 | 518,057 | 332,192,793 |

For eight use \(N_j=8\bmod11,\ 23\bmod29\).
These guarded laws change the distribution of the
CRT start. The proof and density bounds below
hold conditionally on every allowed start. The
later high-moment results for the original grid
use its own uniform random residues.

#### Price of the actual clipped inputs

Leave the \(H_0-1\) list unguarded. At a prime slot
\(N_j\) is a unit at both moduli. A complete conic
on an odd factor \(R\) has at least \(\varphi(R)\)
points. At \(p\ge5\) use the unit norm count and
\(p\) lifts per nonsingular point per level. At
three \(G\) is a permutation by its unit difference
quotient. Also \(\varphi(R)\ge R/(1+\log_2 R)\)
by bounding the \(j\)-th distinct prime below by
\(j+1\) and telescoping.

For the minus side \(R=H_0-1=7D\) with \(D=3\bmod7\).
In each vertical fiber over \(D\) the interval of
length \(H_0/2\) gives at least three successive
lifts. Their \(16t+3\) step is \(-1\bmod7\).
Since \(N_j=3\bmod7\), the allowed residues for
that coordinate are \(1,3,4,6\). At least one of
any three successive values works. The horizontal
interval is a complete system modulo \(R\).
There are thus at least \(\varphi(D)\) clipped
points. On the plus side removing its full power
of three leaves any vertical residue liftable
through three, and the interval supplies at least
a third of the lifts. Removing the two extreme
horizontal residues costs at most \(4\sqrt{H_0+1}\)
sites. This last bound is for the unguarded plus
list only.

Within a minus key two distinct vertical residues
differ by \(k'H_0/Q\). Equality of \(F\) modulo
\(R\) gives at most \(\gcd(k',R)\le Q\) choices
of \(t\) per displacement by the linear difference
factor. Each admits at most \(2\sqrt R\) horizontal
roots by the odd prime-power square counts. In
fact at \(p\ge5\) the local number is at most
\(\sqrt{p^\alpha}\), by separating a zero square
from nonzero even valuations. At three use the
permutation or the corresponding vertical square
bound. Thus parity loses at most \(2Q^2\sqrt R\)
terms by charging ordered collisions. For every
listed fold, more than \(2^{166096370}\) odd input
terms survive. Even a successful singleton output
requires a different way to evaluate (1) than
writing this list.

A related inverse-window test gives
\[
 I_{H_0}(X) I_{H_0}(X^{H_0})=
   1+\sum_{j=0}^{P_0-1}X^j\bmod X^{P_0}-1,\qquad
 I_h(X)=\sum_{j<h} X^j .
\]
The two geometric factors multiply to an interval
of length \(P_0+1\). At nontrivial frequencies
they are inverses. The vertical involution
\(t\mapsto-H_0t-3(H_0+1)/16\bmod P_0\) preserves
the energy, but moves the prescribed clip. The
identity for two windows does not evaluate one
fixed window.

### Why short common phases fail with small factors

The two stretches of ones in the earlier Lucas mask
have lengths \(b-1,b\) independent of precision.
A common binary period \(d_0\) requires the odd
denominator product to divide \(2^{d_0}-1\).
Allowing independent sign flips makes the divisor
\(2^{2d_0}-1\). A product exceeding \(e\)
cannot use \(d_0\le b-2\). At \(d_0=b-1\)
the quotient of \(H_0^2-1\) by that product
is odd and below three, so the aligned choice
above is forced. The tuned small-factor modulus
\(P\in[.266,.270]M^2\) cannot divide \(M^2-1\)
either, since the quotient is strictly between
three and four.

There is also a finite-window obstruction. At a prime
power \(p^a\le Y\), a block of
\(\lceil\log_2(p^a)\rceil\) bits identifies the
current remainder by the injectivity of the scaled
floor. A complemented block identifies its negative.
For a nonzero digit the raw fraction bits remain
valid after dropping the lowest
\(\lceil\log_2(p^a)\rceil-1\) rounded bits. Indeed
for \(D=2^{\lceil\log_2(p^a)\rceil-1}\) and
\(1\le r<p^a,\ 0\le x<p^a\), the residual
\((Dr-x)/p^a\) lies between \(-1/2\) and
\(D-1/2\). The upper zero residue needs a
separate wrap case. For the horizontal digit
every nonzero remainder therefore forces the
signed period condition on matched interior
blocks. Sixty bits separate fractions with
different reduced denominators below \(2^{30}\)
by rational separation.

For any set of distinct prime powers at most
\(Y\) dividing \(2^R-1\) in product, grouping
by \(r=\operatorname{ord}_p(2)\mid R\) gives
\[
 \log_2 P_{\rm matched}\le \log_2 R+
  \sum_{r\mid R}\min(r,Y\log_2 Y/r)
 \le \log_2 R+\tau(R)\sqrt{Y\log_2Y}.
\]
Indeed the base powers divide \(2^r-1\), and
\(p=1\bmod r\). Additional valuations cost at
most \(\log_2 R\) by lifting the exponent.
Maximizing \((a+1)^4/p^a\) prime by prime gives
\(\tau(R)<8.5R^{1/4}\). Only \(2,3,5,7,11,13\)
can contribute factors above one, peaking at
\(5,3,2,1,1,1\) respectively.

For \(Y=245000000\), even \(R\le2^{35}\)
admits under 305 million matched bits. For
\(Y=2^{30}\), \(R\le2^{31}\) admits under
332 million bits. At an actual block displacement
\(d_0\le2(b+26)\), set \(R=2d_0<2^{30}\).
Under the current cutoff fewer than 128,500,000
bits can match. In a complete tuple all unmatched
primes need horizontal residue zero, with at most
two local partners each. Even allowing the shift
to depend on the tuple, its qualifying fraction
is below \(2^{30}2^h12/P_{\rm unmatched}
 <2^{-190000000}\) for the tuned squarefree product
with \(h<12660000\) factors. This counts tuples
before the clips. It leaves implicit methods open.

An affine relabeling of the coordinates also has
a limitation. In \(u^2+3v^2=N\) at \(p\ge5\)
and a unit label, a diagonal affine permutation
preserving the conic must have both translations
zero by comparing the two sign reflections at unit
coordinates. Two distinct squared horizontal values
modulo \(p\) exist since there are at least six
points and at most four per square. Substitution
then forces both squared scales to equal one,
also over prime powers by nonsingular lifting.

### Exact skip of any run on the rounded grid

For the remainder of the analysis return to the
[original rounded grid](prime_norm_window_crt.md)
and its **unmodified** random start. Let \(P\)
be its tuned odd squarefree modulus, \(L=2^s\),
\(B=ML\), and \(u_p=(P/p)^{-1}\bmod p\).
Use \(x_p=u_pi,\ y_p=u_pt\bmod p\) as least
residues. Its local word is \(a_p+B b_p\) with
\(a_p,b_p\) the nearest integers to \(Bx_p/p\)
and \((By_p-x_p)/p\). Define the centered residues
\[
 r_p=p a_p-Bx_p,\qquad s_p=p b_p-By_p+x_p .
\]
They require only \(B\bmod p\) and the two local
inputs. For \(X=1+z\), write a rational power
with odd denominator as the unique formal root
with constant one. Its reduction modulo \(z^q\)
for a power of two \(q\) uses the exponent modulo
\(q\), inverting the denominator there.
Consequently the product of local sums of
\(X^{(r_p+B s_p)/p}\) agrees with the original
through \(z^{B^2-1}\). Include the common factor
\(X^{-BL/2-L}\).

For the section \(\mathcal C_{q,j}\) retaining
coefficients \(qk+j\) and dividing down, let
\(a=[n/P]_q\). Then
\[
  \mathcal C_{q,j} X^{n/P}
     = [a\mathbin{\&} j=j]\,
                 X^{(n-Pa)/(qP)}.                           \tag{3}
\]
Factor off \(X^a\), use Frobenius on the remaining
power and apply Lucas. Here the bracket requires
all set bits of \(j\) in \(a\). This handles
negative numerators and arbitrary consecutive
sections. Use \((q,j)=(B,B-2L)\) followed by
\((B,B-L)\), then take the constant term. The
integer quotient in (3) contains the carry. The
identity acts on the combined sum of the exponents.
Applying the two sections independently to each
factor fails.

#### One supplied complement

For a block modulus \(A\mid P,\ D=P/A\), given
the combined complementary digit \(c\), let \(r,t'\)
be the two aggregate CRT residues of the block,
scaled by \(D^{-1}\bmod A\). Their centers are
\(-Ac/B,-Ac/B^2\bmod A\). Necessary radii are
\[
 \frac{A(2L+h_A)}{2B},\qquad
 \frac{A((L+h_A)B+2L+h_A)}{2B^2}
\]
by the two circular carries, with \(h_A=\omega(A)\).
If \(B/A>2L+h_A+2\), nearest integers suffice.
Test \(G(Dr)+F(Dt')=e\bmod A\), then reconstruct
and check the exact mask. The integer upper digit
after centering the low one is in
\([1-L/2,L/2]\). At any balanced split
\(M/3\le A,D\le M\), at most
\[
 (1+\lfloor D/A+D(h_D+1)/B\rfloor)^2<2^{14}
\]
complements have the same pair of nearest keys.
Indeed their two aggregate residues are distinct
pairs on a \(1/D\) mesh and must lie in the
corresponding arcs enlarged by the rounding errors.
There are more than \(D/12\) tuples. Caching
nearest keys alone still visits over \(2^{166096382}\)
keys. The complementary input is a genuine cost.

Conversely freeze all but a small block of an
actual successful tuple. Split the prime order
greedily into three blocks of log size at most
111,000,000. At a true point \(0<|16t+3|<2M\),
so the primes not dividing this coordinate have
product at least \(P/(2M)\). One block has over
1,970,000 such primes. Its accepted horizontal
residue with the complement fixed is unique by
spacing. Each of these primes has two vertical
roots. They give distinct high digits since their
fractional separation is at least \(1/A\) while
\((h_A+1)/B\) is smaller. This particular low
section thus has over \(2^{1970000}\) terms,
although the simultaneous two-coordinate lookup
above uses only a single pair.

### The actual tagged middle series

Let \(j\) designate a retained slot again. After
the first run in (3), write an exponent as \(q'/P\).
Reducing its numerator modulo \(P\) gives
\[
 \begin{aligned}
 P\sum_p(r_p+B s_p)/p &\equiv -B^2t\bmod P,\\
                       q'&\equiv-Bt\bmod P .               \tag{4}
 \end{aligned}
\]
Thus the fractional part remembers precisely the
vertical CRT coordinate. We count the terms *after*
adding the entire row in any single degree-23 tag
field. The following estimates use no GRH.

**Primitive vertical coordinates.** Take the
\(l=M/4\) integers in \([-M/8,M/8)\).
At each \(i\) count all compatible \(t\bmod P\)
with \((t,P)=1\). At prime \(p\) the local mask
of a vertical norm value is its number of roots
minus the contribution of \(t=0\). Its mean is
\(1-1/p\), and its nonconstant normalized Fourier
coefficients have magnitude at most
\(p^{-1/2}+p^{-1}\) by completing a quadratic sum.
For a fixed unit label, the complete horizontal
mean of the count is at least
\[
 \prod_{p\mid P}(1-3/p)\ge V^{-5}>12^{-5},
 \qquad V=P/\varphi(P).
\]
Indeed at most two points were removed per prime.

The [centered interval variance argument](prime_norm_window_endpoints.md)
gives mean square at most \(l6^h\) about the label's
own complete count times \(l/P\). At denominator
\(u\mid P\) the centered horizontal interval has
quadratic Fourier energy at most \(u2^{\omega(u)}l\).
The local variance factor after summing denominators
is at most \(1+2(1+1/\sqrt5)^2<6\).
At fixed slope the maximum point mass of a label
modulo \(P\) is below \(2^{-k-400-48397900}\).
Use \(P>WK\), the distinct starts in the arithmetic
progression and the wheel density bound. At deviation
\(l/2^{19}\) the risk over all slots is below
\(2^{-15000000}\). Thus each unit slot supplies
more than \(M/2^{21}\) primitive pairs here.

**Rounding exceptions.** At \(s=26\) all these
pairs pass the low interval and every accepted
horizontal coordinate satisfies \(|i|<.300M\).
For \(s=17,18\) every possible passing \(i\) lies
in \([-16M,16M)\). The [rounding moment proof](prime_norm_window_crt.md)
on these consecutive integers alone gives fewer
than \(32M\,2^{-140}\) exceptional indices with
horizontal error above \(.11L\), for either grid.
At the others the same interior and exterior claims
hold. Weight the exceptions by all their partners.

At fixed \(i\) the expected number of partners is
below 64. To see this, let \(R=P/(P,W)\) and freeze
the start and slope. Outside the wheel expand the
local counts \(1+\chi_p((N_j-4(6i+1)^2)/3)\)
over \(u\mid R\). Each nonconstant term on the
anchor interval is an affine translate and constant
multiple of a primitive quadratic character modulo
\(u\), with sum bounded by \(\sqrt u(1+\ln u)\)
by Gauss sums and interval completion. The total
error in the mean is at most
\[
 (1+\ln R)\sqrt R\,\prod_{p\mid R}(1+p^{-1/2})/K
                    <2^{-24000000}
\]
since the deleted primes cost under 46 wheel bits
and the product costs under 46,000 bits.
The uniform unit labels on wheel primes from 11
cost at most \(\prod p/(p-1)<8\) in expectation.
The two fixed primes cost at most four together.
Consequently the total exceptional records over
the two grids and all positions are below
\(M/2^{25}\) except with probability below
\(2^{-79}\), by Markov. This proof uses every
possible label before the auxiliary unit screen.

**Combining slots.** For ordinary accepted records,
equal \(t\) forces the same \(i\) in a single slot.
The energy \(G(i)\) is below \(.136M^2<P\)
and distinct on the integers. Across slots \(j,j'\)
a common \(t\) forces the integer identity
\[
 (i-i')(3(i+i')+1)=2(e_j-e_{j'}).
\]
The possible energy difference plus the entire
row span is smaller than \(P\). A signed divisor
determines both indices. For an integer below
\(2^{2k}\) the small primes below 4096 contribute
at most \(4096\cdot29\) bits to the divisor count,
and the rest contribute at most \(2k/12\) bits
by \(a+1\le2^a\). Each horizontal coordinate
has at most \(2^h\) partners. Across even all
ordered pairs of slots, fewer than \(2^{41000000}\)
such records can be lost. Charge exceptions twice,
once for a missed record and once for potentially
canceling a good one.

If any unit slot is retained, the tagged series thus
has **over \(M/2^{22}\) primitive fractional classes**
except with probability below \(2^{-78}\).
A lone survivor has nonzero tag in each component.
For \(X=1+z,\ Y=X^{1/P}\), the monomials
\(1,Y,\ldots,Y^{P-1}\) form a basis over the
rational function field in \(X\). Adjoin all
constant roots of unity. A nonzero primitive
class has trivial stabilizer under \(Y\mapsto\xi Y\)
with \(\xi^P=1\). Thus the actual tagged middle
series has degree exactly \(P\), also before
extending constants.

Flatten that basis by \(t\bmod A,t\bmod D\),
where the product \(A\) first reaches \(M\)
in any order and \(D=P/A\). Then \(A<2^{28}M\),
\(D>.266 M/2^{28}\). At fixed \(t\bmod A\)
each slot admits at most \(2^{\omega(A)}\)
horizontal residues, at most \(1+32M/A\)
integer lifts each, and at most \(2^{\omega(D)}\)
partners in the other factor. Thus maximum row
and column loads are at most \(2^{h+23+6}\)
and \(2^{h+23+36}\). Count occupied columns and
cover them by a basis of rows. Over the rational
function field the rank exceeds
\[
       2^{b-22-2(h+23)-6-36}\ge2^{140776292}.
\]
This prices separation of this particular exact
middle series. After reduction modulo \(z^B\)
distinct rational exponents can coincide. The
replay observed that loss in 116 completed runs.

### What survives in finite precision

**Either basis at a hit.** Let \(H(Z)\) of degree
below \(B\) be an actual middle polynomial, and
\(A(z)=H(1+z)\). If \([z^{B-L}]A=1\), then
\[
                     \operatorname{wt}(H)\operatorname{wt}(A)\ge B/L .
\]
Regard each exponent bit as a separate multilinear
variable. Translation by one in all variables is
exactly the binomial transform by Lucas. Set the
lowest \(s\) variables to one on the \(H\) side
and zero on the \(A\) side. Neither weight increases,
and the top coefficient is one on both reduced sides.

For \(r\) remaining variables write
\(F=F_0+x_r F_1,\ G=F(1+x)=G_0+x_rG_1\).
The two suffixes \(F_1,G_1\) are translates with
top coefficient one. Exactly one of \(F_0,G_0\)
has top coefficient one, since \(G_0\) is the
translate of \(F_0+F_1\). If it is \(F_0\),
its translate has weight at most \(\operatorname{wt}(G)\).
Induction applied to \(F_0\) and \(F_1\) gives the
bound \(2^r\). Exchange the two sides in the other
case. Thus explicitly maintaining both bases requires
at least \(2^{83048201}\) terms on one side.
For (1) the same bound uses \(H_0/Q\) in place
of \(B/L\) after the first \(\log_2 H_0\) digits.

**A prescribed prefix of primes.** Fix the prime
order independently of the draw. Stop at \(R\)
first reaching \(M2^{20000000}\), put \(A=R/M\),
\(D=P/R\) and \(h_R=\omega(R)\). Then
\(2^{20000000}\le A<2^{20000028}\) and
\(h_R<9000000\) since \(R\ge h_R!\).
Keep the original inverse cofactors in the prefix
and apply the same low mask. The aggregate prefix
coordinates are \(I,T\bmod R\) with
\(G(DI)+F(DT)=e\bmod R\). A label residue modulo
\(R\) has mass at most \(1680/R\): before the unit
restriction the anchored labels run through at most
\(WK\) consecutive progression positions, with
step \(2^{d+1}\) invertible and \(R<WK\).

For the interval \(|I|\le A/2\) of length \(l\ge A\)
the complete partner mean on a unit label is at
least \(1/12\). Its variance about the appropriate
complete mean times \(l\) is at most \(l3^{h_R}\)
by the earlier Fourier estimate without removing
zero partners. Falling below \(l/24\) costs at most
\(1680\cdot24^2\cdot3^{h_R}/l<2^{-5700000}\).
Horizontal error above \(L/2\) affects a fraction
below \(2^{-960}\) of this interval by its 600th
moment. Use the centered grid bound with variance
\(h_R/12\le750000\) and discrepancy
\(2^{16800}/l\) times \((h_R/L)^{600}\).
At every \(I\) the expected partner count is at
most 1680 by summing over \(T\) and its implied
label. By Markov the exceptional loss is below
\(l/96\) except on probability below \(2^{-940}\).

Any passing \(I\) has \(|I|\le36A\). Consider
a collision of high digits even modulo
\(B/2^u,\ u=116000000\). Multiplying the high
circular readings by \(2^u\) gives
\(|v|=|[2^u(T'-T)]_R|\le70A2^u\) in centered
notation. At nonzero \(v\), write
\(d'=2^{-u}v\bmod R\). The equation
\[
 Dd'(16DT+8Dd'+3)=G(DI)-G(DI')\bmod R
\]
has at most \(\gcd(v,R)\) choices of \(T\),
each fixing the label. Sum the gcd over the
range by divisors, costing at most
\(140A2^{u+h_R}\). Including both horizontal
indices and the mass bound costs below
\(1680(73A)^2 140A2^{u+h_R}/R<2^{-1096000}\).
At \(v=0,\ I\ne I'\), the nonzero product
\((I-I')(3D(I+I')+1)\) is a multiple of
\(R\) of magnitude below \(2^{11}R\) using
\(DA^2=(P/M^2)R\). A signed divisor of each
multiple fixes both indices. There are fewer
than \(2^{24+h_R}\) choices and at most
\(2^{h_R}\) partners each. This loss is below
\(l/96\). Thus the first complete low section
of this prefix retains over **\(2^{19999994}\)**
odd high bins except on a joint row event below
\(2^{-910}\). This concerns an intermediate
section of a specified order, before later factors.

#### All factors and one marked slot

The following finite bound avoids an assumption
about keeping a prime prefix. It prices all cyclic
translations of the middle polynomial on a given
marked slot. Write \(Q=2^{24000000},\ J_1=B/Q\).
The binary rank of all translates is
\(B-\operatorname{ord}_{Z=1}H(Z)\), capped below
by zero, since \(Z^B-1=(Z+1)^B\).
Rank at most \(Q\) would make \(H\) periodic with
period \(Q\). A set bit at the requested Hasse
coefficient requires at least one occupied high
word among the last \(L\) positions. Periodicity
would require **\(J_1\)** occupied words in its
residue modulo \(Q\).

Let \(U,V'\) be the summed rounding errors on
each axis, and set \(S=J_1t\bmod P\). For any
retained record with high residue \(r\bmod Q\),
\[
 |Bi/P+U|_B\le L,\qquad
 |QS/P+V'-r-L/2|_Q\le2
\]
where the absolute values denote circular distance.
For each fixed unit label use the uniform distribution
on its full conic, with means \(\mu_U,\mu_V\).
If both errors are within \(.122L\) of their means,
round each mean on a \(.001L\) mesh. All such
records lie in a circular rectangle of side lengths
\[
          m_1\le2.25 LP/B+2,\qquad n_1\le.25 LP/Q+2 .
\]
The interval centers follow from the displayed
inequalities with the rounded means. The complete
density is \(c/P^2\) with \(c/P<5.978\): improve
\(V<12\) by multiplying \((1-1/p)^2\) at the
five always present split primes \(7,13,19,31,37\).
The rectangular main term is below \(.91 J_1\)
including the endpoint allowance.

All the exceptions lie in a coarser rectangle
of widths \(32M,\ 100LP/Q\) up to integer rounding,
from \(h/2\) and the three grid sizes. Bound their
indicator by the two 80th powers of centered errors
divided by \((.122L)^{80}\). On the full conic
both means of these normalized powers are at most
\[
       2\cdot40!\left(\frac{h}{2(.122L)^2}\right)^{40}
                       <2^{-53}
\]
by integrating the independent bounded-summand
Hoeffding tail. Thus their combined main term is
under \(2^{-36}J_1\). We still need concentration
on every rectangle in that weighted computation.

**Subrectangles.** In a monomial of order at
most 80 fix the horizontal and transformed vertical
coordinates modulo the involved product \(q\),
with \(q<2^{2240}\). For compatible residues count
the remaining solutions modulo \(D=P/q\) on two
consecutive index intervals of sizes \(m',n'\).
The two quadratics have invertible affine steps
including the change \(S=J_1t\). For uniform labels
modulo \(D\) center at \(m'n' c_D(N)/D^2\), where
\(c_D(N)\) is the actual complete conic size modulo
\(D\). The variance is bounded by
\[
 2\left(C_x(1+\log P)^2+
              m'3^h(n'/D)^2\right),                         \tag{5}
\]
where \(C_x\) counts ordered equal horizontal
energies modulo \(D\) in the index interval.
Indeed at exact denominator \(u\mid D\) replace
the vertical quadratic sum by \(n'\) times its
complete mean. The error is at most
\(\sqrt u(1+\log u)\) by quadratic Gauss sums
and interval completion. Parseval in the label
and the horizontal energy \(D C_x\) over all
frequencies give the first term. What remains
is \(n'/D\) times the complete-partner problem,
whose centered variance is at most \(m'3^h\).
These estimates apply before restricting to units.

Here \(C_x\le2m'\). Equal energies modulo \(D\)
with the same horizontal residue modulo \(q\)
give equal energies modulo \(P\). Both horizontal
values lie in \([-16M,16M]\). Their nonzero
difference product \((i-i')(3(i+i')+1)\)
is \(2k'P\) with \(|k'|<2^{11}\). The signed
divisor count costs at most \(2^{26+h}\) pairs,
smaller than \(m'\). Use the full stated rectangles,
enlarging to their indicated widths before counting.
In particular \(m'>2^{166094000}\).
Also \(n'/D\le101L/Q\). Thus (5) is below
\(2^{166096480}\).

Because \(D>WK\), the mass loss in passing to
actual labels is at most \(840P/(WK)<2^{117698066}\).
At deviation \(2^{-50000}J_1\) the failure cost
per rectangle is below \(2^{-298000}\).
There are fewer than \(2^{6700}\) events, allowing
all \(n\) slots, three precisions, last \(L\)
positions, the two mean meshes (each under
\(2^{18}\)), \(h^{80}\) monomials and \(q^2\)
residue choices. On the joint good event replace
\(m'n'\) by \(m_1n_1/q^2\) or its coarse counterpart.
This alters the scaled count by less than one per
residue since \(c_D/D<12\) at a retained label.
Summing compatible residues now gives exactly the
area times \(c/P^2\) times the complete-conic mean
of the monomial. Centered local errors are bounded
by one. The total accumulated discrepancy from at
most \(2^{6400}\) terms per power is negligible
against the gap to \(J_1\).

Hence no such progression is full. Every marked
retained slot has cyclic translation rank above
**\(2^{24000000}\)** in the finite middle polynomial
outside a row event below \(2^{-290000}\).
This is a statement about translations of a fixed
slot. A direct computation of one tagged coefficient
need not construct these translates.

### Reproduction and calendar

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sections.py
~~~

The [replay](prime_norm_window_sections.py) uses
integer and rational comparisons throughout.

* On 30,927 tuple occurrences, all 1,536 binary
  sections and 192 final reads agreed. Dropping
  the low carry changed 165 middle polynomials,
  moving the shift changed 186 and multiplying
  isolated answers changed 71 final bits.
  The separate prime-researcher replay checked
  1,440 sections over 19,564 tuples, with 142
  of 144 completed runs changed by a missing carry.
* All 2,454 certified block lookups agreed.
  Outside the spacing condition 88 failed.
  Independent checks covered 3,313 shifts with
  396,078 direct pair tests. All 3,024 interior
  binary blocks and 1,008 rounded guards agreed.
  A shorter block gave 50 false matches.
  On six inverse windows 510 of 2,016 reflected
  clips changed. Independent tests included 8,670
  period blocks and 40,536 affine maps.
* The two aligned methods matched all 62 in-range
  panels with 62 sites. The first replay applied
  the identity beyond the omitted horizontal
  endpoint, now a control with two changes.
  Removing the vertical clip changed 24 counts.
  The shortened half-open interval had 100 sites
  on 105 panels. A deliberate quarter-fold failure
  assertion instead found zero failures, leading
  to (2). An additional check over 125 panels
  changed 72 counts at the eighth fold, with 105
  negative and 18 positive aliases. The tiny
  horizontal quarter test needed the cross term
  at \(H_0=32\) before the physical simplification.
  The two forced inert guards preserved 79 sites
  on 65 miniature panels and removed three actual
  aliases. The independently tested aligned
  formula had 29 sites on 30 panels and 498,348
  joint tuple checks.
* The rational test covered 1,376 unique exponents
  and 899 primitive records on 55 slots. All nine
  aggregate examples had full degree. The miniature
  setup at first applied the difference identity
  beyond its range and used a fixed radius from
  the physical ratio. The corrected bound uses
  the stated modulus and distinguishes 36 wraps
  from 646 ordinary overlaps. The binary occupancy
  matrices checked the rank inequality in nine
  cases. There were 48 primitive-mask variances,
  378 short characters and 87 subrectangle variances.
  The finite rank control contained 147 forced
  progressions. Independent tests included 164,381
  marked weight inequalities, 465 conic panels,
  1,315 truncations and 593 elimination checks.
* Thirteen timed attempts on one low-priority Apple
  M4 thread, including failed controls and replacing
  a slow direct nested loop by a vertical lookup,
  used 14.29 CPU seconds, 14.70 summed wall seconds
  and at most 97,271,808 bytes RSS. Parent CPU
  through this branch is **1,416.14 seconds**.
  Independent checks used about .715 CPU seconds
  separately. The contemporaneous [Gaussian
  experiments](prime_norm_window_gap.md) have their
  own accounting. No accelerator, cloud work or
  predictive holdout data.

**Price and probability.** The [short-slope
audit](prime_norm_window_masktrace.md) applies
conditional on any allowed CRT start, including
the guard choices. Under Dirichlet GRH there are
over \(2^{166096797}\) eligible prime anchors per
slot and slope. Use \(Z(4-Z)/4\) for the one
through three prime event, with the frozen-index
pair bound. From .5272340150 gross subtract ordinary
false marks, distance \(2^{-60}\), draw \(2^{-100}\),
.002002 execution and the applicable rounding loss
(zero in (1)). The conservative floor is **.52523198**
given timely acquisition. The exceptional events
in the support bounds affect the scope of those
bounds, not the accuracy of (1).

The base input costs below 132,600,757 expected
bytes and 6,259,017,065 bytes capped. One may
overwrite the assigned wheel residues after a
normal draw. The guard list is deterministic.
Budget all guard and conic setup, modular
reductions, sieving, failed candidates, products,
coefficient extraction, retries, decoding and
handoff. Reserve 75 days, three setup hours,
60 input seconds and four .001-second visits
per slot. Each deterministic primary proof and
independent replay takes up to 546,863,813 T4
squares at .0066899224 seconds and 761,534,821
linear steps at zero to .001 seconds. The
remaining 16,171,562–17,694,632 seconds do not
accommodate explicit lists at 320 GB/s, even at
one bit per surviving term. No physical speedup
is credited. The direct 50% estimates on one
M4 thread and a T4 remain [138,830–159,129
years](prime_near_stream_order.md) under independence
and [150,971–173,427 years](prime_near_affine_trials.md)
under assumed density and arbitrary clustering.

The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
checks apply. A claim needs a distinct qualifying
integer, deterministic proof with verifiable UTC
priority, unrestricted reproduction code, search
and proof hardware and timings, independent
verification and EFF-approved refereed publication.
No qualifying discovery.

### Next experiment

The two aligned conics agree on one integer
horizontal coordinate. Avoid materializing their
lists. At a fixed horizontal residue the number
of vertical choices is a product of small root
counts, but the shared interval and the folded
residue still couple the two signs. Try to sum
the two vertical indicator functions over the
entire horizontal interval by simultaneously
lifting their **difference**, preserving the
quadratic constraints on each side. Use the
inverse geometric windows only with their actual
boundary correction. Test whether an exact
operator can act on the single scalar without
materializing the middle translates. Price the
common setup separately from every changed label.
