# One binary Hasse coefficient for a row on the odd wheel

## Protocol · 2026-12-19

Keep exactly the starts and the adaptive tree of the
[404-request plan](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
Try expressing every node as one coefficient over
the binary field, using a single substitution for
both theta factors. A shifted row has finite support.
Test whether undoing the odd stride in the high bits
and freeing a window of at most 18 places in Lucas's
criterion can remove all odd characters. Compare
using only ordinary dyadic residue masks on the
unmodified signed row. Account for signed wrap,
holes at three, the dyadic norm class and the wheel.

Use the three [miniature shapes](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.md)
\((M,k,d,s)=(5,6,3,2),(7,6,3,2),(5,7,4,3)\).
For every legal start and every node including
zero parents, compare the translated series against
the direct ideal parity. Independently multiply by
the binary factors in the cyclic ring. Compute
translated coefficients by actual polynomial
expansion on the small examples, including negative
powers. Measure disagreements on omitting the odd
inverse, dropping the offset that centers the free
window, and halving the wrap modulus. Reject an
exact formula on a single counterexample. Check the
guard against wrap on the whole physical interval.
Measure the bit sizes and binary weights of the
production wheel and inverse, using only the small
prime list and no target-size powers. Bound the
remaining cost of dense or termwise evaluation before
assigning any savings to the search. One low-priority
process, no statistical training, GPU or cloud use.

## Refinement after the first translation check

The new formula passes the small cases. Test whether
the high multiplier can be replaced by a much shorter
one. Use the high word of \(n=(e-b)/2^\nu\) after
the low congruence. Allow any translated binary mask
fixing arbitrary bits, with at most 18 free, on an
odd multiple of this word. Require at least coverage
of every active signed target, allowing the holes at
three. Test the prediction that high rows force the
inverse up to sign, and check the minimum bit size
over the short list from the lowest allowed row.
For widths of at most \(4q\) in a contiguous cyclic
interval allow different multipliers in every query.
Try to certify that a multiplier below 47,660 bits
can cover at most one active slot. Use an integer
determinant certificate rather than a production scan.
Compare the certificate against exhaustive minima for
small odd wheels. Test the bit argument on all odd
multipliers on short artificial high words with
holes, plus counterfeit dilations on the production
bounds. Record any counterexample before changing
a hypothesis.

## Degree test before the final replay

Check whether the Hasse order in the proposed formula
is minimal for a linear reader on the entire padded
cycle, allowing affine dilations and combinations
of shifted moments. Compare to the weaker problem of
agreement only at positions satisfying the cone, wheel,
three and dyadic tests. For the latter try to force a
degree of at least half the period on some initial
request in 386 independent draws with probability
above .999, by testing the two allowed positions
separated by half the full period. Use a high interval
starting at \(55T'/64\) and directed local counts.
Test the padded claim by applying the kernel to a
Pascal basis on small complete cycles. Include the
one-slot endpoints and a shorter progression as
a negative control. No giant powers.

## Exact translated reader

Use the [whole-row law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
with \(K=166490646,\ q=2^s=65536,\ \ell=47693\) and
\(M\) the product of the 3,352 wheel primes. Set
\[
 L=2^K,\quad T'=M2^{K-\ell},\quad R'=T'/q,\quad
 \nu=K-\ell-s-2=166442935,\quad P=2^\nu,\quad
 J=MP=R'/4,\quad H=L/P=2^{47711}.
\]
The [reflected series](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md) gives the
finite Laurent polynomial
\(P_y(V)=[U^{y/2-1}]G(U,V)G(U^3,V^{-3})\)
over \(\mathbb F_2\). Its physical exponents
\(e=(x-1)/4\) satisfy \(|x|<\sqrt2 y\).
Take \(b=(x_0-1)/4\) and compute **only**
\(\tau=M^{-1}\bmod H\). This common inverse can
be used for every height and at every depth.

For \(0\le j\le s+2\) request all signed indices
\(i\equiv l\bmod 2^j\) at this node. Put
\[
 i_0=-2q+((2q+l)\bmod 2^j),\qquad
 B_j=4q/2^j,\qquad w_j=L-1-(B_j-1)2^jP.
\]
The entire answer is
\[
 \boxed{\displaystyle
 [z^{w_j}](1+z)^{w_j-\tau b-i_0P}\,
                 P_y((1+z)^\tau)\pmod {z^L}.}                  \tag{1}
\]
Here a Hasse coefficient of order \(k\) extracts
\([z^k]\) after translation to 1. Formula (1) needs
one such coefficient of the shifted, dilated row.
Negative exponents are valid because \(1+z\) is a
unit and \((1+z)^L=1\bmod z^L\).

For one term let \(a=\tau(e-b)-i_0P\bmod L\).
Lucas's parity criterion requires that all set bits
of \(w_j\) occur in \((w_j+a)\bmod L\). Equivalently
the latter is \(w_j\) plus a submask of its complement,
without overflow. Hence \(a=t2^jP,\ 0\le t<B_j\).
This first implies \(P\mid e-b\), and the inverse
only needs precision \(H\) on that sublattice.
Multiplication by \(M\) now gives
\[
             e-b+2qJ\equiv(i_0+2q+2^jt)J\pmod L .
\]
Both sides are in \([0,4qJ)=[0,T')\) as ordinary
integers. For the left side use \(|x|<\sqrt2 T'\),
\(0<x_0<R'\) and \(\sqrt2+1/q<2\). The right side
uses the padded slot range \([-2q,2q)\). Therefore
the indices agree exactly. Conversely every requested
index gives the stated submask. At the last lift
the empty set of free positions gives one slot.

A second implementation takes the constant term
modulo \(V^L-1\) of
\[
 V^{-\tau b-i_0P}P_y(V^\tau)
                   \prod_{a=j}^{s+1}(1+V^{-2^aP}).
\]
The last product enumerates the negatives of exactly
the same free submasks. A factor disappears on each
descent. The single Hasse coefficient in (1) also
absorbs these factors. Neither formula loops through
odd characters, local root signs or matched sections.

## How large must the requested order be?

On **arbitrary coefficient data on the padded cycle**
the smallest possible maximum order of a linear
combination of Hasse coefficients, even after separate
integer affine maps of the exponents, is exactly
\(w_j\). To see this, represent the linear functional
by the polynomial of its values on \(V^e,\ 0\le e<L\).
For \(h_k(e)=\binom e k\bmod2\), this polynomial is
\[
 V^k\prod_{a:k_a=0}(1+V^{2^a})
                  =V^k(1+V)^{L-1-k},
\]
where \(k_a\) denotes a bit among the \(K\) positions.
The orders of vanishing at 1 are distinct. Moreover
\(h_k(Ae+c)\) is a combination of \(h_i(e)\) with
\(i\le k\): expand
\((1+z)^c\sum_i h_i(e)((1+z)^A-1)^i\) through degree
\(k\). This works also for negative or even \(A\).
The target polynomial on the cycle is
\[
 V^{b+i_0J}\sum_{t=0}^{B_j-1}V^{2^jJt}
                   =V^{b+i_0J}(1+V^{2^jJ})^{B_j-1}.
\]
Its order at 1 is exactly \(2^jP(B_j-1)\) since
\(M\) is odd. Reduction modulo \(V^L-1=(1+V)^L\)
preserves the order. This proves optimality for
that linear model.

### Pointwise agreement on screened inputs only

There is a weaker, high-probability lower bound even
if a reader need agree only on legal inputs inside
the cone. At a root with \(y\ge55T'/64\), look for
an addressed \(x\) and an off-address \(x'=x+2L\)
both inside the cone. The possible interval for \(x\)
has length \(2\sqrt2 y-2L>3R'\), using
\(T'/L>.826\). One class of indices modulo three
avoids both holes. Both points meet the same dyadic
norm condition, and \(R'\nmid2L\).

The high interval has probability \(48/283\), and
the wheel residues conditional on it are uniform on
the allowed pairs. Both height intervals have length
a multiple of \(6M\), and the lift count per address
residue is constant. At each split prime the two
linear factors of the norm are nonzero and translating
by \(2L\) excludes one more value of each. At an
inert prime a second point of the plane is excluded.
Thus the conditional probability the new point also
passes is
\[
 \prod_{\rm split}\left(\frac{p-2}{p-1}\right)^2
 \prod_{\rm inert}\frac{p^2-2}{p^2-1}>.16896885 .
\]
The joint probability exceeds .02865902. Over the
386 independent potential root draws the chance none
has this witness is below .00001335. This is a
property of the complete drawn list, which can be
longer than the executed prefix. For a witnessed
root the two addresses differ by \(L/2\) in \(e\).
All affine Hasse moments of order below \(L/2\)
agree on them. Such a linear reader cannot implement
the pointwise mask. Agreement only on actual theta
coefficients can be easier. The bound gives no
operation lower bound for one isolated high order.

An interpolation upper explains the gap between
the two models. If the cone contains \(C<L\)
consecutive integer exponents before screening,
the smaller of two exponents separated by \(L/2\)
lies in a run of \(\max(0,C-L/2)\) places. Avoiding
both holes at three permits just one residue there.
Set \(T=\lceil\max(0,C-L/2)/3\rceil\). For an
arbitrary mask \(f\) on the legal positions, prescribe
\(g(e)=f(e)+f(e+L/2)\) on the paired positions.
Fill any gaps and interpolate on the containing
step-three progression using \(h_0,\ldots,h_{T-1}\).
The first \(T\) Pascal rows on \(0,\ldots,T-1\)
are triangular, and odd affine precomposition has
diagonal one by the expansion above. With no pairs
take \(g=0\). Since \(g\) is periodic modulo \(L/2\)
and \(h_{L/2}\) flips on each pair, \(f+h_{L/2}g\)
extends to a function modulo \(L/2\). Its degree is
below \(L/2\), and \(h_{L/2}h_i=h_{L/2+i}\) for
\(i<L/2\). Thus order \(L/2+T-1\) suffices in
this restricted model. Interpolating all these
degrees would still be prohibitive.

### Ordinary dyadic congruences

On **every** row, ordinary dyadic congruences of
\(x\) alone require at least one query per active
slot to implement the root mask pointwise. For each
addressed \(x\) in the cone passing the tests, move
toward zero by one of
\[
             j\cdot3(4q)\,2^{K-\ell-s}(M/241),
                      \qquad j=1,2,3.
\]
The largest move is \(36T'/241<\sqrt2 y\), so even
an overshoot stays in the cone. Only the split wheel
prime 241 changes, and the three distinct moves there
can hit at most two forbidden values. The new point
passes three and the dyadic norm, and is off the
addressed progression since \(241\nmid 12qj\).
Each pair agrees modulo \(2^{K-\ell+2}\). Distinct
target indices differ by less than \(4q\), so their
pair residues at that precision are distinct.
A coarser congruence cannot distinguish either member
of any pair. A finer one can distinguish at most one
pair. This argument concerns a representation of the
mask on arbitrary input data, including screened points
whose actual coefficient might be zero.

## Short multipliers and holes at three

After testing \(e=b\bmod P\), put
\(n=(e-b)/P\bmod H\). The addressed high words
are \(n=Mi\), with at most one class of \(i\bmod3\)
removed in the cone. All such words pass the wheel
and dyadic tests. Consider a mask on
\(An+c_0\bmod H\) fixing arbitrary individual bits
and leaving at most 18 free. Let \(A\) be odd. Require
only that **all active slots be covered**. False
positives may occur. This already forces a signed
multiplier of at least **47,706 bits**.

For either active progression of step three the
number of terms is at least
\[
 N_3=\left\lfloor\frac{2\sqrt2 q\,y}{3T'}\right\rfloor
             \ge10559.
\]
In a fixed bit position \(j\), counting from zero,
all images modulo \(2^{j+1}\) lie in one interval
of length \(2^j\). Consecutive differences within
that interval must be the same signed representative
\(c_j\) of \(3AM\). Consequently
\[
                (N_3-1)|c_j|\le2^j-1.
\]
Since \(c_j\) is odd, the bottom 14 bits are free.
Successive fixed bits \(j<k\) thus differ by at most
five. The bound makes
\(|c_j|+|c_k|<2^{j+1}\), and congruence forces them
equal. Denote the common integer by \(c\).

There are adjacent fixed bits \(j,j+1\) and also
two adjacent active indices. Their images modulo
\(2^{j+2}\) lie in one quarter, so the signed
difference \(d'\equiv AM\bmod 2^{j+2}\) has
\(|d'|<2^j\). Now \(3d'\equiv c\bmod 2^{j+2}\),
and \(|3d'|+|c|<2^{j+2}\). Thus \(c=3d'\)
as an integer. This step needs both surviving
classes at three.

Let \(m\) and \(a\) be the bottom and top runs of
free bits. At the first and last fixed bits we get
\[
 AM\equiv d'\pmod {H/2^a},\qquad
        3(N_3-1)|d'|\le2^m-1,\qquad m+a\le18 .
\]
The possibilities for \(|d'|\) at \(a=0,1,2,3\)
are respectively subsets of \(\{1,3,5,7\}\),
\(\{1,3\}\), \(\{1\}\), \(\{1\}\). Larger \(a\)
is impossible. The smallest absolute representative
of each resulting inverse multiple has 47,706 to
47,709 bits. In particular \(y\ge727T'/1024\)
gives \(N_3\ge43867\), forcing all 18 lowest bits
free and \(A=\pm\tau\bmod H\). This high interval
has exact weight \(99/283\) by the same lift count.
The probability all 386 potential starts miss it is
\((184/283)^{386}<2^{-239}\).
These are restrictions for one mask. A long
multiplier alone is inexpensive compared to a full
search.

### Multiple short intervals with different dilations

Consider any family of translated intervals, each
of length at most \(W\) on the \(H\)-cycle after
its own nonzero signed integer dilation \(A\).
If one contains the images of two different active
indices then
\[
 0<x=|A(i-i')|\le |A|\lfloor2\sqrt2 q\rfloor,\qquad
                   \|Mx\|_H<W,
\]
where the bars with subscript denote distance to
the nearest multiple. There is an exact two-vector
certificate for the minimum positive such \(x\)
ignoring the index gap. Start with \((0,-H),(1,M)\).
In a pair \((u,r),(v,t)\), while \(|t|\ge W\)
replace it by \((v,t),(u+kv,r+kt)\) with
\(k=\lfloor |r|/|t|\rfloor\). The absolute determinant
is \(H\), so these remain a basis of the solutions
\(Mx\equiv y\bmod H\). At termination
\(0\le u\le v,\ |r|\ge W>|t|,\ rt\le0\).
A combination with coefficients of opposite signs
using the first vector has second coordinate at
least \(W\) in magnitude. With like signs a positive
first coordinate using the second vector is at
least \(v\). A multiple of the first vector alone
cannot qualify. This proves minimality of \(v\).

For \(W=2^{18}\) the final absolute remainders are
734,285 and 23,837. The positive minimum has 47,692
bits, with top 32 bits equal to 2,999,045,917.
Dividing by the maximum gap and rounding up leaves
**47,674 bits**. Thus intervals with shorter nonzero
multipliers need at least as many gates as active
positions merely to cover them, even allowing
different dilations. At widths \(2^{32},2^{64},
2^{128},2^{1024}\) the corresponding necessary bit
lengths for a two-target interval are 47,659, 47,629,
47,564 and 46,669. This test allows arbitrary
translations and wrap. It does not apply to
arbitrary scattered unions inside a single gate.

## Checks, cost and remaining question

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelhasse.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmasks.py
~~~

The [series replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelhasse.py) used
polynomial multiplication by \(1+z\) to build
Pascal rows and reversed rows for the final dot
product. Its separate cyclic reader used rotations.
Both agreed with the direct ideal parity at all
118,960 nodes of the 2,960 trees, including 24,266
nonzero answers and 9,363 negative terms across
the distinct height calculations. Omitting the
inverse, omitting \(i_0P\), and halving the period
changed 42,567, 39,081 and 5,616 nodes respectively.
The padded degree matched all 375 Pascal-basis checks.
Removing the last position increased it in all 183
nonsingletons. Directed products round down in
units of \(2^{-96}\) and failure powers round up.
The production \(M\) and positive \(\tau\) have
binary weights 23,817 and 23,583. The least absolute
inverse has 47,706 bits and weight 24,129.

The [mask replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmasks.py) checked
5,100 minima by exhaustive search. In the first run
an internal assertion wrongly required strict increase
of the two first coordinates even when the first
Euclidean quotient is one. Allowing equality passed
all comparisons. On a ten-bit word with 30 consecutive
indices and a hole every third index, only steps
\(\pm1\) survived over all 1,572,864 combinations
of hole, odd step and translation with at most five
free bits. There were 704 successes. Keeping just
one residue class instead admitted 7,104 extra
successes with other steps. No prime labels are
fitted by either test.

The two series runs used .42 and .60 M4 CPU seconds,
the two mask attempts .04 and 1.15, together 2.29
wall seconds and 25,903,104 bytes peak RSS.
The prime-researcher supplied the inverse substitution
and checked the order and cone arguments separately.

The [total uncompressed product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
at height \(y=2^j m,\ (m,6)=1\) contains
\(2^{j-1}\sigma_1(m)\ge y/2>2^{K-4}\) ordered
terms before sign cancellation. Dense series
expansion or a loop over these terms would exceed
\(2^{K-54}\) seconds even at \(10^{15}\) terms per
second. A Hasse order does not by itself imply this
expense. The open problem is computing an isolated
high coefficient directly from the two sparse
quadratic factors.

The [404-call price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
allows 38,646–43,595 T4 seconds per request including
all starts, CRT, extraction, checks, recovery and
retries, with separate proof and replay charges.
The conditional discovery floor stays .5007047600
if all calls fit and the whole reader loss is at
most .002. No such runtime has been measured.
