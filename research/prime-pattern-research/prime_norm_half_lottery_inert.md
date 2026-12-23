# Recovering the central positions with inert-prime projections

## Protocol · 2026-12-20

Continue the [known-zero test](prime_norm_half_lottery_anchors.md).
Keep both original branches and signed inputs,
the common cutoff \(I=(434174+1/8)F-1\), the
two-packet laws and all proof and replay costs.
Compare to the shortest prior common prefix,
\(496770F,\ F=2^{332192781}\).

* For a dyadic product translate a single row to
  the last coefficients, then read only at the
  indices of the unsolved positions. Check the
  shifted and original Hasse bases, the ambiguity
  of omitting one selected index, and the 1,024-row
  version with a shared odd change of variable.
  Count all origins and include any exterior
  entries needed by the measurement.
* For a shorter cyclic product allow a modulus in
  ordinary degree units. Take a squarefree set of
  odd primes \(p=2\bmod3\), remove the constant
  component in each prime direction and recover
  the corresponding planes from the sites where
  both coordinates are multiples of \(p\). Try one
  additional product per prime after scaling by
  \(p^2\), with later primes compressing earlier
  corrections. Determine whether intersections
  require a separate product. Check both lower
  and upper aliases, the one-prime control with a
  modulus divisible by 25, and whether simply
  deleting all screened positions is valid.
* Price partial outputs and shared work. Record
  both the sum of the binary dimensions and the
  cost of producing and decoding them. Test
  whether any gain survives repeated projection,
  mixing prime and dyadic directions and selecting
  only the requested outputs. Require a reduction
  of the physical exponent or an affordable
  end-to-end design before crediting discovery.

### Controls before replay

Use seed 191. For dyadic extraction take slot
lengths 7, 15, 31, gaps 4, 8, 16, 32 and a
small packet with 4 or 8 rows. Test all 25
alignments for the zeros at five on short grids.
Check the counts with eleven on the full row
length across 3,025 alignments. For the common
products use the combined horizontal and vertical
signed unaries at integer cutoffs 96, 255, 511,
1024 and 2047. Try no removed direction, five,
eleven, both and where cheap also seventeen.
Test all cyclic coefficients, the exceptional
planes and their intersections by direct pair
enumeration. Compare every complete ordinary
coefficient to the seventh Euler power. Accumulate
errors on dropping the corrections, omitting an
edge or using the clipped product below its
alias-free threshold. Include synthetic inputs
for a linear rank check, real marks for the
integer check and one explicit ambiguity when
a retained measurement is removed.

Use integer enclosures for the physical costs.
A prime-researcher's initial estimates predict
378,346 units of \(F\) through eleven and 249,723
through the first 64 inert primes, before charging
projection work. Extend to the existing screen
through \(2^{22}+1\) if inexpensive. One low-priority
M4 thread, no GPU or cloud, no large prime labels
and no fitting. Reject any exact identity on one
disagreement.

### Refinements before measurement

Use the tensor basis excluding the zero label
residue in each retained prime axis. Test literal
multiplication in the quotient against a separately
projected ordinary product. For the first projection
use the smallest eligible modulus at or above
\(2I-E_{\min}+1\), rounding up to a multiple of the
selected primes with the complementary multiplier
coprime. For the correction at \(p_i\) use the
ordinary product after dividing both norm coordinates
by \(p_i\). Project on all later primes, then try
also \(p_i\) itself to depth three, recovering
backwards. Use small moduli with at least two
directions and an explicit \(5^4\) case. Compare
one level, eight levels and the cost of allowing
all smooth intersections. Test a universal bound
on layouts that keep every nontrivial component
in each direction, charging the full retained
dimension. Use inequalities requiring no large
precision floating-point computation.

### After the central-position checks

For a modulus chosen **after** the draw try
protecting unwanted aliases by constructing the
modulus itself. Keep every original position and
its probability law. Start at
\(q>(434174+1/8)F/5\), with four negative and five
positive aliases. Compare adaptive small-prime
choices with fixing \(q=1\) at the inert-prime
squares already in the screen. Price the surviving
aliases by first and second moments over the original
draw. Use only the two-dimensional affine law of
the actual starts. Require a net floor exceeding
.50 under the same conditional acquisition assumption,
with explicit losses for any excess guard count.
For an elementary control protect a small row
against aliases on both sides by CRT, retain the
two real clipped unaries and compare to the exact
ordinary coefficients. Test unguarded aliases
and a wrong square lift. Bound the smallest
common period possible for independently empty
aliases by the existing progression theorem.

### Guard comparison before running the controls

Add a deterministic construction with adaptive
small-prime residues. Use the 1,024-row survivor
count, including every unscreened composite. Cap
the count at 3,800,000 positions per packet.
Test \(q>(466940.25/3)F\) with four aliases,
using only five and eleven before assigning a
fresh large inert prime to each residual alias.
Project on the remaining inert directions. For
the nine-alias case allow all the small inert
primes as guards. Test an interval of 29-bit
or smaller guards above \(2^{25}\) with the same
progression theorem. Price the product once per
packet and the construction of the modulus,
including failed lifts, separately. Compute the
variance by characters of the squarefree screen
and account for the remaining loss at both
packet starts. Use the common squarefree product
bound before attempting finer optimizations.

### After the individual guard counts

The four-alias count per packet also pays for
two aliases across both packets. Try a single
period above \(233470.125F\) after both draws.
Use the same two small guards, prime budget and
ordinary corrections. On the two-period version
reuse the correction products once. Test the
combined guard and projection on short rows
using inert directions five, seventeen, twenty-three
and twenty-nine for the unwanted turns and eleven
for the projection. Use cutoffs 600, 1,200 and
2,400. Select compatible pairs by their guard
residues before looking at the marks. Compare
ordinary counts with both the product and its
missing-correction control.

### Explicit intersection check

In addition to the ordered single-prime corrections
test one table per distinct product of small prime
powers through scale 60, with one ordinary terminal
level. Use five and eleven at cutoffs 2,047 and
5,696 and check a nonempty joint correction.
Compare each entry with a direct fold, including
multiple paths to the same child. Verify the
constant projected in each direction by rank on
two small unrestricted polynomial spaces.

## Result

The most economical tested common construction
uses one period chosen after both draws, with
the screen and probability law of the [original
packets](prime_norm_half_lottery_runs.md). At each
surviving position the two possible off-target
degrees have no sites, by deliberately imposing
small congruences on the **period**. A second
operation discards the constant part of many
prime directions and retrieves it by smaller
products. With eight correction levels per prime,
the total retained binary dimension falls from
the earlier \(496770F\) to below **\(102603F\)**
for both packets together. A recursion including
mixed prime powers reduces the upper bound to
\(102224F\).

These figures count coefficients in dense binary
product spaces. They do not measure multiplication
time. In particular the largest product alone
still requires more than \(2^{332192797}\) binary
components in this representation. The cap on
surviving positions costs less than .00115922
of the two-packet discovery probability, conditional
on the same hypotheses and exact timely acquisition.

## The requested coefficients

Use \(F=2^{332192781}\), \(n=32767,\ R=1024\),
\(I=(434174+1/8)F-1\). A row has degree start
\(401408F\le E<401408F+F/8\). Its slot \(i\)
represents label \(96(E+iF)+31\). The combined
horizontal and vertical lists have exponents
\[
 a(u)=u(3u-1)/2,\quad g(t)=8t^2+3t,\qquad u,t\in\mathbb Z .
\]
Here \(u=2v+e\) combines the two horizontal
branches. In each list retain degrees through \(I\).
Let \(P(Y)\) be the product of their binary
generating polynomials. For every target \(S=E+iF\)
the desired coefficient \(c_S\) is the parity of
the entire signed count. In particular a prime
has one site by the [divisor identity](prime_norm_half_lottery_trace.md).
The complete polynomial has degree at most \(2I\).

### Free choice of Hasse indices

First suppose a dyadic period \(q=524288F\) as
in the [previous experiment](prime_norm_half_lottery_anchors.md).
Translate the cyclic product to put the final
slot at degree \(q-1\). In reverse order the
requested locations are \(q-1-jF,\ 0\le j<n\).
After substituting \(Y=1+Z\), the coefficient
at location \(j\) is precisely the XOR of slots
indexed by binary submasks of \(j\). This follows
from Lucas's rule because the low bits are all
one. Exterior coefficients do not enter. Omit
the measurements at certified zeros and solve
the remaining triangular system in increasing
order. The number of remaining slots is the
exact minimum for unrestricted binary data with
those anchors, by counting possible words.

The 25 alignments of valuation one at five
require 27,523–27,525 measurements. Adding eleven
gives 25,246–25,252 over 3,025 alignments. Without
the translation the upward closure of just the
high target indices has 114,688 members. The
translated basis may depend on the row. Furthermore
every selected measurement includes the final
degree with coefficient one, so the same
[triangular bilinear rank](prime_norm_half_lottery_anchors.md)
through that degree applies to arbitrary dense
unary inputs.

A simultaneous construction for a whole packet
uses the actual starts \(E_r=E_0+B\lambda r\)
where \(B=2^b\), \(\lambda\) odd, and \(E_0\)
here includes the drawn anchor. Apply the unit
substitution \(Y\mapsto Y^\beta\) with
\(\beta=-\lambda^{-1}\bmod q\), then translate
by \(q-1-\beta E_0\). The positions become
\[
                   q-1-Br+\beta Fi\bmod q .
\]
In the low \(F\) positions the addresses
\(F-1-Br\) range over an upward-closed ten-bit
cube since \(1024B\le F\). Keep every high block
on those low indices. Pascal inversion on this
cube and the high blocks recovers all slots using
\(1024\cdot524288=536870912\) selected bits,
64 MiB. This counts the reply, with the computation
of those bits still required.

## Removing the constant parts of inert directions

Use any integer period \(q\) divisible exactly
once by every member of a set of distinct primes
\(\mathcal P\) greater than three and two modulo
three. Put \(D=\prod_{p\in\mathcal P}p,\ q=Dm\).
The period can be chosen in ordinary degrees.
For the unrestricted alias-free case require
\[
                   q>2I-401408F .
\]
This covers the lower and upper aliases since
\(401408F\le S\le I\). For any lower bound \(L\)
take the first \(q\ge L\) of the specified form.
An alternative \(q=D(1+D\lceil(L-D)/D^2\rceil)\)
shows the excess is below \(D^2\).

### Binary quotient

For \(p\in\mathcal P\), each line of indices
separated by \(q/p\) has a unique member with
\(96S+31=0\bmod p\). Let \(E_p c\) repeat the
entry at that member throughout the line.
The maps commute by the Chinese remainder theorem
and are idempotent. Use
\[
        T=\prod_{p\in\mathcal P}(1+E_p).
\]
Its image consists of words zero on every
specified plane. Its kernel is the sum of the
spaces constant along any one direction. Indeed
\(1+T\) has every term divisible by some \(E_p\)
and \(T E_p=0\). Each constant space is the
cyclic ideal generated by
\((Y^q+1)/(Y^{q/p}+1)\). Their sum has generator
\[
          M(Y)=\Phi_D(Y^m),\qquad
          \deg M=q\prod_{p\in\mathcal P}(1-1/p).
\]
To see this first use variable \(X=Y^m\). The
common factors of the generators with period
\(D\) are exactly the primitive \(D\)-th roots,
since \(D\) is odd. Bézout identities survive
substitution, even when \(m\) is even. For the
empty set use \(M=Y^q+1\).

Compute \(P\bmod M\) and let \(V\) agree with
the full cyclic product on the union of the
planes and be zero elsewhere. Then
\[
                P\bmod(Y^q+1)=V+T((P\bmod M)+V).
                                                               \tag{1}
\]
In fact the left side plus \(V\) is fixed by \(T\).
At intersections fill the true value only once.
A scan can apply the projections in at most
\(|\mathcal P|\) passes over the full word.
For a single address expand its corner values
by zeroing any subset of its prime coordinates,
at most \(2^{|\mathcal P|}\) lookups before
correction retrieval. Conversion costs matter
even if only a small set of output bits is needed.

A simple control uses \(q=25s,\ 5\nmid s\).
Modulo \((Y^q+1)/(Y^s+1)\) each 25-entry line
is known up to one bit. Four members have exact
valuation one at five on **every** alias. Those
zeros give the missing bit. In contrast at
\(q=160\) the word with ones at \(0,32,64,96,128\)
and the all-zero word agree modulo \(\Phi_5(Y^{32})\)
and satisfy all valuation-one zeros at five.
One member has a label divisible by 25.
This ambiguity is for unrestricted words subject
to the stated zeros.

### Computing the exceptional planes

The identity
\[
       96(a(u)+g(t))+31=4(6u-1)^2+3(16t+3)^2
\]
forces both coordinates to vanish modulo an
inert \(p\) when the label does. Indeed \(-3\)
is a nonsquare at \(p=2\bmod3,\ p>3\). Dividing
both coordinates by \(p\) permits repetition.
For a product \(d\) of these primes with any
multiplicities let
\[
 \alpha_d=-4/96\bmod d^2,\quad
 \gamma_d=-27/96\bmod d^2,\quad o_d=\alpha_d+\gamma_d .
\]
Take the least nonnegative representatives of
the two residues. The sublists with \(d\mid6u-1\)
and \(d\mid16t+3\) have respective exponents
\((a-\alpha_d)/d^2,\ (g-\gamma_d)/d^2\).
Keep the original two clips. A coefficient at
new degree \(j\) has original degree \(o_d+d^2j\)
and normalized label
\[
                  96j+(96o_d+31)/d^2 .
\]
Thus the same projection works with this new
integer constant. For \(d>1\) use a period
strictly greater than \((2I-o_d)/d^2\), so all
correction products are ordinary, even when
the original product is folded.

On a discarded plane at prime \(p\), look up
the coefficient of the \(dp\)-product at
\((o_d+d^2j-o_{dp})/(dp)^2\), taking zero
for a noninteger or out-of-range address.
At the top level include **every** ordinary
lift through \(2I\) before taking parity. The
short guarded periods below can require up to
four or six lifts on the exceptional planes,
even when a requested slot is unique.

For a different prime \(p\nmid d\) it suffices
to read the ordinary \(p\)-product at the
corresponding original degree. Every pair at
that degree already obeys the \(d\)-conditions
by the norm identity. Consequently the following
order needs no mixed child products. Sort the
primes increasingly. At \(d=p_i^a\) project on
all later primes, and also on \(p_i\) until a
chosen depth \(H\). Prepare in decreasing prime
order and decreasing depth. Read later-prime
planes from their first-level products and the
same-prime plane from the next depth.

## Pricing the layouts

Write \(\rho=\prod_{p\in\mathcal P}(1-1/p)\).
In units of \(F\) the main product has dimension
\((q/F)\rho\). The ordered correction cost is
at most \(868348.25b_H\) up to rounding, with
the recurrence starting at zero in increasing
prime order
\[
 b_H\longleftarrow
 (1-1/p)b_H +\frac{1}{p(p+1)}
                  +\frac{1}{(p+1)p^{2H}} .
\]
The new contribution is
\((1-1/p)\sum_{a=1}^{H-1}p^{-2a}+p^{-2H}\).
The depth-one case adds \(1/p^2\).
There are \(H|\mathcal P|\) auxiliary products.

Alternatively use one child per distinct scale \(d\)
regardless of path, projecting on **all** primes
at each node. Through \(d\le2^{60}\) charge the
full infinite sum of their compressed widths.
Use ordinary terminal children for the first
larger scales, deduplicated. Their total extra
coefficient of \(868348.25\) is at most
\(\sum_{d>2^{60}}d^{-2}<2^{-60}\). The bound
for this version replaces \(b_H\) by
\[
             \rho\left(\prod_p(1-p^{-2})^{-1}-1\right)+2^{-60}
              =\prod_p\frac p{p+1}-\rho+2^{-60}.
\]
This version can require up to \(1+2^{60}(1+|\mathcal P|)\)
products. It lowers the dimension bound at the
expense of more distinct scales and lookups.

The full screen supplies 148,078 inert primes
and the sum of their binary lengths is 3,092,248.
Even the last product count times \(D^2+2\)
contributes much less than \(2^{-100}F\) in
rounding. The [code](prime_norm_half_lottery_inert.py)
rounds each nonnegative summand down on a
\(2^{-96}\) grid. The accumulated error of each
recurrence is at most \(3|\mathcal P|2^{-96}\)
since the multiplier is at most one. Use both
sides of this error bound for a difference of
two rounded numbers. All these allowances,
including the scale tail, are below .000001
in the following units.

| Inert primes | One level | Eight levels | All scales bound |
|---:|---:|---:|---:|
| 1 | 408,286.13 | 402,497.14 | 402,497.14 |
| 2 | 378,345.64 | 372,484.89 | 371,388.49 |
| 4 | 345,123.36 | 339,619.12 | 337,553.00 |
| 10 | 305,071.37 | 300,183.41 | 297,548.00 |
| 64 | 249,722.94 | 245,729.32 | 243,210.63 |
| 1,024 | 204,704.96 | 201,432.32 | 199,331.80 |
| 148,078 | 163,968.73 | 161,347.38 | 159,663.72 |

### Lower bounds and their scope

With no guard data, any collection of polynomial
residues with moduli of unit constant term
recovering coefficient \(E\) on unrestricted
polynomials through degree \(2I\) needs a least
common multiple of degree \(d>\max(E,2I-E)\).
Otherwise this monic common multiple times
\(Y^{E-d}\) when \(d\le E\), or times \(Y^E\)
when \(d\le2I-E\), witnesses ambiguity. The
special planes in (1) supply additional data.

Even allowing all inert prime directions in (1)
at an unguarded period \(q>2I-401408F\), the
main product requires more than **\(78024F\)**
retained components. Through \(2^{22}+1\)
use the full measured product .307330934...
rounded down at 96 bits. For \(j=22,\ldots,28\)
the primes in \((2^j,2^{j+1}]\) divide the
central binomial coefficient, so there are
at most \(2^{j+1}/j\). Their retention factor
is at least \(1-2/j\). Beyond \(2^{29}\) at
most \((\log_2 q)/29\) distinct factors divide
\(q\). The function
\(q(1-2^{-29})^{(\log_2 q)/29}\) increases,
so evaluate at the minimum period and use
\(1-332192800/(29\cdot2^{29})\) as a lower
fraction there. The product gives more than
\(78024.05F\), including the one-degree endpoint
adjustment. A sparse evaluator need not form
this entire quotient.

## Protecting unwanted turns after both draws

Generate both original independent packets, including
their true random slopes. Apply the existing sieve
through \(B_*=2^{22}+1\) before choosing a period.
Use the same rule for taking a mark from the first
nonempty screened packet. The new period is shared
arithmetic state. It imposes no restriction on the
original sampling law. Drop the attempt without
resampling if either packet exceeds 3,800,000
survivors. Charge the entire probability of this
event.

### Why the survivor cap is sufficient

Let \(W\) be the product of all screening primes
from five, \(\delta=\varphi(W)/W\), and \(P_0=2^{25}-1\).
In the [packet law](prime_norm_half_lottery_runs.md)
the anchor and slope words \(a,u\) are independent
of sizes \(K,J\), with \(J\ge2^{166096726}\).
Each label is affine in \(a+(\lambda_0+2P_0u)r\)
and slot \(i\), with coefficients on the anchor and
slot units modulo \(W\). Replace the words by
uniform residues modulo \(W\). Total variation
per packet is bounded by \(W/K+W/J\). Even replacing
\(W\) by \(W\prod_{p\in\mathcal P}p\) for the fixed
guard calculation below costs less than \(2^{-120}\)
over both draws. For example \(W<2^{2B_*+24}\)
by the [binomial bound](prime_norm_half_lottery_trace.md).

For one row the survivor count has mean \(n\delta\).
At a frequency of exact order \(d\mid W\) the
normalized Fourier coefficient of the unit mask
has magnitude \(\delta/\varphi(d)\), by multiplying
the one-prime averages. The sum of squared
geometric slot sums over the primitive frequencies
is at most the sum over all nonzero frequencies
\[
     r(d-r)\le\min(nd,d^2/4),\quad r=n\bmod d .
\]
This follows by orthogonality after removing
complete periods. Thus row variance is at most
\[
 \delta^2 n\prod_{p\mid W}(1+p/(p-1)^2)
   =\delta n\prod_{p\mid W}(1+1/(p(p-1)))
   <1.285\,\delta n .
\]
For two rows at distance \(v\), averaging over
\(u\) kills every order not dividing \(P_0v\).
The covariance in absolute value is bounded by
\[
         \frac{\delta^2}4\left(
    \prod_{\substack{p\mid P_0v\\p\mid W}}
      \left(1+\frac{p^2}{(p-1)^2}\right)-1\right).
\]
The parenthesis is below 109.842 on all distances
1 through 1,023. The replay uses
\(P_0=31\cdot601\cdot1801\), integer factor
sets and a fixed-point upper bound for \(\delta\).
Charging all \(R(R-1)\) ordered pairs at the
maximum gives packet mean below 3,706,075 and
variance below 5,113,250. Chebyshev and a union
bound over both draws give total loss below
**.00115922**, with the residue replacement.
This argument retains correlations between slots.

### Two possible aliases per survivor

Take \(q\) just above \(233470.125F\). For any
surviving target \(S\), both \(S-2q<0\) and
\(S+2q>2I\). It suffices to force the two labels
\[
                         96(S\pm q)+31
\]
to have valuation exactly one at an inert prime.
Every surviving \(96S+31\) is a unit at five
and eleven. Among unit residues of \(q\bmod p^2\)
there is a fraction \(1/p\) achieving valuation
one for each sign. Over the two primes the
expected unprotected fraction is \(8/11\).
Choose a pair of residues doing at least as well
as the average. A histogram of the survivor
labels modulo 3,025 suffices to evaluate all
\(20\cdot110\) choices. Allow even duplicate
requirements to be counted separately. This leaves
at most
\[
               G=\lceil4\cdot3800000\cdot8/11\rceil
                =11054546
\]
unprotected aliases across both packets.

Assign each a distinct inert prime
\(2^{25}<p<2^{29}\). The [two-endpoint bound](quadratic_line_radius_strip_grh.md)
under Dirichlet GRH gives more than
\[
 \frac{2^{29}-2^{25}}{2\cdot21}-(24000+6000)21
                    >11353725
\]
such primes. Here the common class is two modulo
three. The logarithms are below 21 and the two
square roots below 24,000 and 6,000. Use only
one congruence modulo \(p\) for the assigned
alias, solving \(96(S+jq)+31=0\bmod p\), \(j=\pm1\).
Reserve the remaining small inert primes, starting
at seventeen, for the projection by imposing
\(q=p\bmod p^2\) on each. The combined CRT
modulus \(L\) uses at most
\[
              2\cdot3092248+29G=326766330
\]
bits. In particular all moduli are pairwise
coprime after grouping the small prime squares.

Take the first CRT solution \(q_0\) above the
stated threshold. Among \(q=q_0+tL,\ 0\le t\le G\),
each large prime rules out at most one \(t\) at
which the assigned label vanishes modulo \(p^2\).
In fact \(p>G,\ p\Vert L,\ p\nmid96j\).
Mark that one value in a 1,381,819-byte mask
using the linear equation after division by \(p\).
At least one lift survives, with excess below
\(2^{-100}F\). This guarantees exact valuation
one **without** imposing a square modulus at every
large prime. All protected aliases have zero sites,
including on the two clipped lists. Screened-out
positions are discarded before reading the bitmap.
At a screened survivor the decoded coefficient
equals the true integer mark.

A simpler alternative takes separate periods just
above \(155646.75F\), assigning four turns
\(\pm1,\pm2\) per survivor. The same bound on \(G\)
now applies per period. The ordinary correction
products are independent of the chosen main period
and can be reused for both packets. In each version
the coefficient queries on the auxiliary planes
include all lifts, since those addresses need
not be among the protected survivors.

### Nine aliases as a control

At \(q>86834.825F\) the possible shifts are
\(-4,\ldots,-1,1,\ldots,5\). One version uses
all small inert primes as guards. Choose the unit
residue at five to remove at least one fifth of
the eight ordinary groups. The fifth positive
turn is always a unit there. At each later prime
choose a unit lift eliminating at least \(1/p\)
of the remaining pairs, by averaging. With the
same survivor cap, the number of fresh primes per
packet is bounded by
\[
 \left\lceil 3800000\cdot(8+5/4)
           \prod_{p\in\mathcal P}(1-1/p)\right\rceil
       \le10802683 .
\]
There are no prime projections left in this version.

For a second control fix all those small residues
at one. Cap the *remaining aliases* at 11,200,000
per packet. At an inert \(p\nmid j\) the allowed
mask for the original label modulo \(p^2\) omits
the zero class modulo \(p\) and the class
\(-96j\bmod p\), adding back the singleton
\(-96j\bmod p^2\). Its weight is \((p-1)^2\).
The Fourier magnitudes relative to the mean
are bounded at orders \(p,p^2\) by
\[
                 a_p=(2p-1)/(p-1)^2,\quad b_p=1/(p-1)^2.
\]
At all other screening primes use \(a_p=1/(p-1)\)
and \(b_p=0\). In particular the fifth turn uses
the latter case at five. Its mean gains a factor
\(5/4\) over each other turn.

For a given turn of mean density \(\eta\), the
preceding row variance argument gives
\(n\eta^2\prod_p(1+pa_p^2+p^2b_p^2)\). The cross-row
parenthesis now uses factors
\(1+p^2 a_p^2+1_{p^2\mid P_0v}p^4 b_p^2\) at
\(p\mid P_0v\), with prefactor \(\eta^2/4\).
Sum over the 1,023 distances with \(2(R-v)\)
ordered pairs. The total variance across nine
turns is at most nine times the sum of their
variance bounds by Cauchy–Schwarz. The resulting
packet mean is below 10,535,672 and the variance
below 1,141,217,302. Two-cap loss is below .005172.
This saves the search for good small-prime residues.
It still needs the large guard primes and their CRT.

### Cost across both packets

All dimensions below are in units of \(F\).
Use the conservative eight-level recursion for
the arithmetic comparison. With five and eleven
as guards the other inert directions have retention
.422580035. The full shared auxiliary dimension is
\(3942.705F\) rounded up at three places.

| Construction | Main products | Eight levels, total | Mixed scales bound, total |
|---|---:|---:|---:|
| Earlier [known-zero prefix](prime_norm_half_lottery_anchors.md) | 1 | 496,770 | 496,770 |
| All directions, original full range | 1 | 161,347.38 | 159,663.72 |
| Four aliases, separate periods | 2 | 135,489.12 | 135,110.24 |
| Nine aliases, separate periods | 2 | 173,669.65 | 173,669.65 |
| Two aliases, shared period | 1 | **102,602.52** | **102,223.63** |

The shared eight-level plan saves 79.346% of
the original prefix dimension. Even if the
second main product is evaluated only on a
first-packet miss, the shared plan saves expected
main dimension. Given that both caps pass, the
chance of any mark in the first packet is at most
\(Rn(p_++e)/(1-.00116)<.480\) by the [mark bounds](prime_norm_half_lottery_runs.md).
Thus separate products need more than 1.520 main
evaluations on average versus a shared main with
1.5 times the individual width, up to negligible
rounding. This comparison holds when the full
main products are acquired. Time to form the two
moduli and convert their outputs can differ.

### A limit on empty aliases

For an actual prime target with label \(N\), take
any positive integer period \(q\le2^{166096330}\)
even if chosen after seeing the target. Set
\(X=2^{332192800},\ m=96q\). Then \(N>X>m\)
and \(N\) is a unit modulo \(m\). Under Dirichlet
GRH the same [progression theorem](quadratic_line_radius_strip_grh.md)
gives more than \(2^{166096433}\) primes in
\((X/2,X]\) congruent to \(N\bmod m\). Indeed
\(m<2^{166096337},\ \log X<2^{28}\), and the
relative error is below
\(4m\log^2 X/\sqrt X<2^{-5}\). Each is a different
lower alias with exactly one site inside the
ordinary clips. They preclude making every unwanted
turn empty at such a short period. Their parities
can still interact. A scheme using signed combinations
of several different periods has further freedoms.

## Additional test after the guarded replay

The central projected coefficient refers to one
corner for every subset of the prime directions.
Try randomizing a third digit at every projected
prime before the final large-prime lift. For a
product \(d\) of distinct projected primes, all
potential original degrees in its corner are
\(S+hq/d\), with \(d^2\) dividing the label.
The interval for \(h\) has length below \(4d\).
Predict at most \(4/d\) eligible ordinary terms
in expectation per nonempty subset on the shared
period. Check the exact lift frequencies at
primes five, eleven and seventeen and all their
products, holding the target and first two prime
digits fixed. Check the extra CRT bits and the
expected total at the actual projection set.
Charge the work of locating the few successful
subsets separately.

### Only a few possible ordinary terms in expectation

Use the shared two-alias design. Independently
at each projected \(p\ge17\) draw a uniform
\(t_p\bmod p\), and strengthen the condition to
\[
                     q=p+p^2 t_p\bmod p^3.
\]
The preguards use only five and eleven, and all
individual guards are larger than the screen.
There is no conflict. The extra prime digits
take at most 3,092,241 bits, increasing the CRT
budget to 329,858,571 bits. Even after the
large-prime lift, the period exceeds
\(q_{\min}=233470.125F\) by less than \(2^{-100}F\).

Fix the actual packet, the choice of guards,
and a surviving address \(S\). Its label is a
unit at every projected prime. In the expansion
of \(TP\) at that address, take a nonempty set of
directions with product \(d\). The corner is
obtained by keeping the other residues fixed
and moving the label to zero modulo each prime
of \(d\). Its original degrees are precisely
\[
       S+hq/d,\qquad
       h=-N_S(96q/d)^{-1}\bmod d,\qquad N_S=96S+31 .
\]
Here the inverse is of \(96(q/d)\) and \(N_S\)
denotes the label at **degree** \(S\). A site
requires the same congruence modulo \(d^2\),
by the inert norm equation. This is a necessary
condition, so failure allows an exact skip.

The residue of \(q/d\) modulo \(d\) is fixed.
At each \(p\mid d\) its value modulo \(p^2\) is
\((1+p t_p)(d/p)^{-1}\). Thus the \(d\) lifts
modulo \(d^2\) are equiprobable by CRT. The
inverse map followed by multiplication by the
unit \(-N_S/96\) permutes these lifts into the
\(d\) lifts of the required \(h\). This conclusion
holds for every final choice of the large-prime
lift because that choice preserves the prime cubes.

All candidate \(h\)'s lie in the fixed interval
\[
          -Sd/q_{\min}\le h\le (2I-S)d/q_{\min},
\]
of length strictly below \(4d\). There are at
most four in the required class modulo \(d\).
Linearity of expectation over subsets now gives
the upper bound
\[
            4\left(\prod_{p\in\mathcal P}(1+1/p)-1\right)
                       <\mathbf{5.375}
\]
on possible ordinary **correction** terms per
screened query. There are \(2^{148076}-1\)
nonempty subsets in this expression. No independence
between their outcomes or across queries is needed.
This bound concerns the eligible terms in (1).
The search for their indices and the projected
main coefficient itself remain costly. In
particular the bound gives no permission to
omit an unchecked subset.

## Replay and decision

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_inert.py
~~~

The [replay](prime_norm_half_lottery_inert.py)
uses seed 191. Two prime-researchers independently
contributed the translated indices, tensor and
period identities, recursive correction costs,
survivor estimates, guard designs and small direct
controls.

* The triangular decoder and single-deletion
  ambiguities passed 300 masked rows. The packet
  substitution passed 2,120 slots. The 3,025
  two-prime alignments agreed with a separate
  count. Those checks allow arbitrary exterior
  entries.
* Ordinary signed products agreed with the seventh
  Euler power on 3,938 coefficients. Removing a
  horizontal endpoint changed 89 entries. Using
  a short unchecked period changed 17 core bits.
  The period divisible by 25 passed 4,450 cyclic
  positions.
* The ordered projection replay checked 190
  products and 65,753 cyclic coefficients against
  direct pairs. All 14,579 plane reads and 1,003
  intersections agreed. Setting the planes to
  zero changed 4,758 entries, including 376 in
  the core. The mixed-scale replay covered 18
  products, 9,578 coefficients, 174 intersections
  and two true marks at scale 55. Projection
  ranks at periods 55 and 110 were 40 and 80.
* The small CRT control handled all 32 starts
  including five true marks. Ten unguarded answers
  changed. Four of 14 failed lifts changed a mark.
  In the combined test 84 periods met the guard
  constraints at two or more positions. A separate
  direct enumeration confirmed all 736 requested
  answers including 306 marks. Omitting the plane
  correction changed 69. The cyclic comparison
  also checked the auxiliary coefficients over
  115,584 positions. The third-digit control
  covered 24,150 lifts and 533 eligible residue
  tests at all seven nonempty products of five,
  eleven and seventeen.
* Seven timed local runs, including one exploratory
  variance calculation, took **5.91 M4 CPU seconds**,
  6.45 summed wall seconds, peak RSS 89,866,240
  bytes. The last run used 1.07 CPU and 1.15 wall
  seconds. One low-priority thread, no GPU or
  cloud use. Separate small arithmetic controls
  were untimed. These are exact sparse-product
  checks. The counted marks are not a sample of
  prize-size prime rates.

## Discovery costs

Keep two independent draws with possible overlap,
1,024 by 32,767 distinct slots per draw, zero
prior exclusions, conditions at two and three and
the [screen through \(2^{22}+1\)](prime_norm_half_lottery_sharing.md).
Charge prime generation, reductions, 2,048 starts
per prime and every strike. Under Dirichlet GRH
each slope and slot has more than \(2^{221461753}\)
or \(2^{166096735}\) proof-eligible prime starts
before the cap. Charge both drawn packets up front.
The cap can be entirely correlated with discovery
since its unconditional probability is subtracted.

The [pilot budget](prime_norm_half_lottery_strands.md)
includes 110,730,897 or 83,048,388 input bytes,
10,800 setup seconds, four .001-second actions
per position, the reusable 4,194,176-byte bitmap,
selection, output and 75 reserve days. Each
deterministic proof and independent signed replay
uses 553,654,609 or 498,289,591 squares at .0066899224
T4 seconds and 996,578,221 or 830,483,167 linear
steps at 0–.001 seconds. Starting with .52667404
and .52470821 and charging .00115922 for the cap
leaves conservative conditional floors **.5255148**
and **.5235489**. The nine-alias fixed control
instead debits .005172.

These floors require all acquisition within
15,375,589–17,368,916 or 16,448,608–18,109,703
seconds respectively. Include the screen, both
packets, survivor histogram, enumeration and
assignment of up to 11,054,546 fresh guards,
prime-residue reductions, CRT construction,
the lift mask and scans, all unary generation,
modulus construction, product reductions,
multiplications, projection and retrieval, memory
traffic, retries and handoff. The optional random
prime digits also require their own draws and
CRT work within that allowance. For example,
generate each by rejection from the next binary
width, taking fewer than two trials on average.
The projection decoder may scan the wider full
words even though the product dimensions are
smaller. For the shared plan writing only one
binary bit per main component at 320 decimal
GB/s would itself take more than
\(2^{332192730}\) years. There is no measured
prime enrichment or annual implementation.
The [direct model](prime_near_precision.md) gives
**139,017–159,354 years for 50%** with one M4
thread and one T4 at pilot prices, independent
final survivors, proof and replay.

The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
checks apply. The $150,000 award requires a
distinct prime with at least 100 million digits,
earliest verifiable UTC proof, a deterministic
reproducible verification, public methods and
code, hardware and timing records, unrestricted
redistribution, independent checking and a
published citation after EFF-approved refereed
review. No qualifying discovery.

## Next decisive experiment

For a single requested address, find the eligible
nonempty subsets of the prime directions without
enumerating all subsets. A prime-researcher
observed that writing \(m=q/D,\ x=S+mz\) gives
the ordinary interval \(0\le S+mz\le2I\) and
the alternative at each projected prime
\[
             z=0\bmod p\quad\text{or}\quad
             z=-N_S(96m)^{-1}\bmod p^2 .
\]
The first option keeps that coordinate unchanged
and the second places the label at an eligible
square multiple. They are disjoint because the
target is a unit. Exclude the all-first choice.
The interval has length below \(4D\).
Test whether a small set of unresolved primes
can certify that all its extensions are empty.
Measure the expected number of visits, not just
the number of accepted leaves. Compare against
direct enumeration on small sets with independent
third digits and a control with the digits chosen
adversarially. Require an exact inclusion test for
every possible site. Price access to the projected
main coefficient separately.

### Immediate test of pruning by the processed congruences

A prime-researcher proposed bounding the number
of live classes after a prefix of the primes.
Try largest primes first. With prefix product
\(P\), selected product \(d\mid P\) and
\(U=D/P\), there is one residue modulo \(Pd\).
Use both the upper bound \(4U/d\) on its
probability of hitting the fixed interval and
the fact that every class hits while \(P^2<D\).
Test the full answers against exhaustive subsets
on the first 6, 9 and 12 available directions
starting at seventeen, with eight independent
third-digit draws and one fixed control at each
size. Count visited nodes, successful leaves and
the universally occupied initial levels. Use
integer checks for a physical upper bound with
exponent \(1/30\) and a lower bound for any
ordering of this particular search.

### Result of the prefix test

For an address fixed before the random prime
digits, use the fixed interval
\([-SD/q_{\min},(2I-S)D/q_{\min}]\).
At a prefix with prime product \(P\), full
modulus \(Pd\) and \(U=D/P\), the position
modulo \(P\) is fixed. Its lift to \(Pd\)
is uniform among \(d\) choices. There are at
most \(4U\) possible positions with that residue
in the fixed interval. The expected number of
live prefixes at this level is at most
\[
   \sum_{d\mid P}\min(1,4U/d)
          \le (4U)^\lambda\prod_{p\mid P}(1+p^{-\lambda}),
                      \qquad 0\le\lambda\le1 .
\]
For descending primes the successive ratios
\((1+p^{-\lambda})p^{-\lambda}\) increase, so
the maximum of the upper bound is at one of the
two endpoints.

Take \(\lambda=1/30\). The prime bit lengths
give \(2944165\le\log_2 D<3092241\).
The convex function \(\log_2(1+2^{-x/30})\)
on \([0,22]\) lies below the chord from 1 to
\(11/16\). At the right endpoint use
\(2^{-22/30}<.61\) and \(1.61^{16}<2^{11}\).
Thus the two endpoint exponents before the
factor \(4^\lambda\) are bounded by
\(3092241/30\) and
\(148076-5\cdot2944165/(16\cdot22)\).
Charge both children of each live prefix
and the root. The expected visits are below
\(2^{106275}\), versus \(2^{148077}-1\) nodes
in the full tree.

There is also a deterministic obstruction. The
actual interval has length above \(3D\) for every
allowed lift. As long as fewer than or equal to
66,912 primes have been processed, the modulus
\(Pd\le P^2<2^{44\cdot66912}<D\) is too small
for any class to miss. Thus **at least
\(2^{66912}\) nodes** are visited even with an
adaptive ordering by any method branching on
one prime at a time and pruning only by the
processed congruences and this interval.

The [replay](prime_norm_half_lottery_inert.py)
uses \(q_{\min}=4D^5,\ S=7D^5,\ 2I=15D^5-1\)
on reduced grids. It compares direct subset lifts
against a separate recursion in \(z\). With
6, 9 and 12 directions the eight random trials
visited 498, 1,826 and 6,828 nodes in total,
and reported 4, 9 and 8 eligible terms respectively.
The all-zero third digits visited 61, 223 and
857 nodes with zero eligible terms. All answers
and guaranteed initial levels agreed. The last
run took 1.21 CPU seconds, 1.29 wall seconds
and 90,128,384 bytes peak RSS. Across all eight
runs the total is **7.12 M4 CPU seconds** and
7.74 summed wall seconds. No change to either
discovery estimate.

### Next decisive experiment

Try a bounded-error computation avoiding the
corner tree altogether. The expected number of
terms in subsets of size \(j\) is at most four
times the \(j\)-th elementary symmetric function
of the prime reciprocals. Compute the full tail
for omitted levels and sharpen it by testing
whether their ordinary degrees have any signed
sites. Compare independent third-digit repetitions
with a single exact projection. Require the risk
budget to cover all queried slots and both packets,
including spurious marks, lost primes, clipping
and any dependence of a query on the random digits.
Charge each projected main product and any small
subsets still evaluated. A missed term is a
possible error, never a certified zero.
