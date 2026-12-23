# Can a small initial row feed the stationary transfer?

## Protocol · 2026-12-19

Use the nontrivial mod-nine character in the
[paired tree](quadratic_line_radius_strip_singular_grid_transfer.md).
Try to recover the stationary part from small
fully known heights by a fixed linear recurrence
in the height, allowing arbitrary cyclic convolution
in the dyadic coordinate. Test both signs together
and the unsigned sums. The prediction to falsify
is that 16 preceding **pairs** suffice even when
the recurrence needs to start only after the first
four pairs. Also test direct equality of the
Fourier row at a small height with one at the
same height plus a long dyadic period. Check for
reciprocity under inversion of the cyclic coordinate.

* Work through widths \(R=16,32\) and fresh 64.
  Take the first \(R/2+8\) pairs and the matching
  later rows at displacement \(2R\) in \(k\). Use
  a complete-state mod-nine recurrence and direct
  signed integer paths through \(k=14\). Compute
  finite Hankel matrices for the paired outputs
  and their exact invariant factors over the
  truncated binary power series ring. Treat seeds
  starting at \(k=1\) and \(k=9\) separately.
  Check the factor counts by expanding small
  multiplication matrices into binary rows and
  ordinary Gaussian elimination.
* Count the taps of the putative transfer on
  the small examples. Check the all-zero, direct
  equal-row and reciprocal predictions. Reject
  a claimed recurrence if its whole list of
  preceding columns cannot generate the next
  column. Distinguish the cost of acquiring
  seeds directly from the cost of applying a
  known stationary transfer. One low-priority
  thread, tiny local inputs, no full powers.

The first signed comparison at a single step
held the physical sign fixed and failed. Compare
the odd-bit XOR \(J\) itself, its swap and two
successive steps separately. At 64 the largest
finite rank so far was 13. Add a test at 128
using only the first 32 pairs, a 20-column
Hankel matrix and the same starts. Do not
generate the long-period rows at that precision.

For a second route allow a single source from
\(1\le k\le 64\) to be transformed by **any**
scalar unit convolution, an odd powering of
the cyclic argument and arbitrary invertible
binary mixing of the signed Fourier coordinates.
Test whether it can equal any stationary signed
target over \(R=64\), using all 16 representatives
at \(164\le k<180\). Use the unsigned projection
as a separate control. Compute a complete
equivalence test, not a fit to one output bit.

The unsigned comparisons suggested a stronger
one-step relation between neighboring heights.
Test a conjugate-linear map with one common
multiplier, then add the sign as a dual number.
Use \(k=R+5\) to determine the two proposed binary
series and test the next eleven adjacent pairs at
\(R=8,16,32,64\). Also check omission of the
derivative and sign correction together.

## One internal step instead of a pair

Put \(R=2^{s-3}\ge4,\ Y=1+z,\ z^R=0\). Use the
[tree](quadratic_line_radius_strip_singular_grid_tree.md)
at \(n=2k+1\), the [whole-label sign](quadratic_line_radius_strip_singular_grid_fiber.md)
\(J\), and \(\xi^2+\xi+1=0\) in the four-element
field. Take \(\epsilon^2=0\). Write
\[
 F_k=A_k+\epsilon B_k
   =\sum_{\text{paths}}\xi^{(w^2-1)/3+\lfloor k/2\rfloor}
          (1+\epsilon)^J Y^{\log_9(w^2)} .
\]
Thus \(A_k\) counts all paths and \(B_k\) counts
those with \(J=1\), each with the cubic and binary
weights. All representations of a position have
the same sign and weights. For \(k\ge R+1\) the
two trivial character sums vanish, so these words
recover all three parities in each signed cell.

Let \(\sigma\) conjugate the four-element field,
fix \(\epsilon\) and send \(Y\) to \((1+\epsilon)Y\).
This preserves \(Y^R=1\). There are two series
\(\mu,\nu\) in the four-element coefficient ring,
independent of \(k\), with \(\mu\) a unit and
\[
 \boxed{\displaystyle
       F_{k+1}=(\mu+\epsilon\nu)\sigma(F_k)
                                   \qquad(k\ge R+1).}
\]
In particular
\[
 A_{k+1}=\mu\overline{A_k},\qquad
 B_{k+1}=\nu\overline{A_k}
       +\mu(\overline{B_k}+Y\partial_Y\overline{A_k}).
\]
Bars here conjugate only the coefficients. The
unsigned multiplier for two steps is
\(\lambda=\mu\overline\mu\). This one-step rule
also crosses the two parities of \(k\). Its
coefficients still have to be acquired. The
binary nature of \(\mu,\nu\) observed below is
not needed for the proof.

### A single-step involution on the ternary states

At a node before the \(i\)-th sign, the active
coordinate is \(a\) for odd \(i\), \(b\) for even
\(i\). Call it \(P\), the inactive coordinate
\(3Q\), and put
\[
       r=c/P,\quad t=Q/P,\quad \phi=(P^2-1)/3\pmod3.
\]
The [paired formulation](quadratic_line_radius_strip_singular_grid_nineform.md)
starts at \((r,t,\phi)=(-1,-1,1)\).
With sign \(\delta\), the odd step sends
\((r,t)\) to \((\delta r-1,-\delta t)\) and
adds \(1-\delta r\) to the aligned phase
\(\phi+\lfloor i/2\rfloor\). The even step sends
them to \((-r,-r-\delta t)\) and adds one.
Either terminal adds \(-\delta t\).

The zero-sum space in \(t\) has the basis
\(\theta_{v,j}=\xi^{vr+jt}\), \(v\in\mathbb F_3\),
\(j=\pm1\). Thus the two backward steps at three are
\[
  O_\delta\theta_{v,j}=\xi^{1-v}
               \theta_{\delta(v-1),-\delta j},\qquad
  E_\delta\theta_{v,j}=\xi\theta_{-v-j,-\delta j}.
\]
The terminal is \(\theta_{0,-\delta}\). Define the
\(\sigma\)-semilinear map
\[
       D\theta_{v,j}=\xi^{-v^2}\theta_{-vj,j}.
\]
It squares to the identity and fixes the ternary
terminals. In \(DO_\delta=E_\delta D\) the two
phase exponents agree since
\(v-1-(v-1)^2=1-v^2\bmod3\). In
\(DE_\delta=O_\delta D\) they agree since
\(-1-(v+j)^2=1-v^2+vj\bmod3\).

### The binary weight and the sign

Use \(U=a/2,\ X=U/c,\ S=b/c\) and
\(H=c+\alpha U+\beta b\) from the
[projective calculation](quadratic_line_radius_strip_singular_grid_nineform.md).
Every internal scale exponent \(\log_9(H'^2/H^2)\)
has parity \(u=[\delta=-1]\). Moreover \(X=1\bmod4\),
\(S=3\bmod8,\ \alpha=6,\ \beta=2\bmod8\), so
\(H/c=5\bmod8\). At the terminal
\((b+2\delta U)/c=5,1\bmod8\) for the two choices.
Thus \(\log_9(w^2/H^2)\) also has parity \(u\).
Since \(\sigma\) introduces \((1+\epsilon)^u\)
on these monomials, \(D\) exchanges the odd step
including its sign weight with the even step
without that weight, and similarly for the terminals.

Let \(O,E\) now sum these full transitions over
the two signs, and \(V\) denote the odd terminal
sum. The semilinear operator \(M=OD\) satisfies
\(M^2=OE\). With \(\Phi\) the linear evaluation at
the root, including \(\xi^{\phi_0}Y^{\log_9(H_0^2)}\),
we have \(F_k=\Phi M^{k-1}V\).

For clarity one can prove the ordinary line here
without making \(D\) preserve a weighted lattice.
At fixed \(R\) use **all finite projective states**
modulo \(4R\) with the stated residues, and free
coefficients in the finite local ring with maximal
ideal \((z,\epsilon)\). Modulo the ideal the dyadic
weights disappear. The contraction of the projective
states makes each fixed sufficiently long word
independent of its initial projective state.
Thus a high power of \(OE\) maps into functions
constant on that coordinate. There its reduction
sends \(\theta_{v,j}\) to zero for \(v+j+1=0\)
and otherwise to
\[
           \xi^{2+v+j}\!\sum_{a,b=\pm1}\theta_{a,b}.
\]
The displayed sum is fixed. The eventual image
therefore has dimension one after reduction.
Over the finite local ring a high power splits
the module into its stable image and the kernel
of that power, since the map is then bijective on
the image. The stable summand is free of rank one
by reduction and Nakayama's lemma. It is \(M\)-stable
because \(M\) commutes with its square.

On that line \(M\) acts by a unit times \(\sigma\).
The root evaluation is a unit on a generator:
the constant unsigned term is nonzero by the
[alternating mod-nine supports](quadratic_line_radius_strip_singular_grid_threeorbit.md).
Changing to this evaluation coordinate absorbs
its scale into \(\mu+\epsilon\nu\). This proves
the formula eventually. The [sharp paired period](quadratic_line_radius_strip_singular_grid_nineform.md)
gives \(F_{k+R}=F_k\) for \(k\ge R+1\), so shift
both sides by sufficiently many periods to obtain
the stated range.

## Finite checks and the missing early source

Each hexadecimal bit \(i\) denotes \(z^i\).
In each row one component with a nonzero constant
at the first index determines the proposed binary
multipliers. Both components then give the check.

| \(R\) | \(\mu\) | \(\nu\) |
| ---: | --- | --- |
| 8 | 0x51 | 0xa3 |
| 16 | 0x5451 | 0x95a3 |
| 32 | 0x41545451 | 0xa35695a3 |
| 64 | 0x5445045141545451 | 0x69550a5ca35695a3 |

All 44 subsequent adjacent pairs matched. Omitting
both sign corrections failed on all 48 pairs.
The two-step unsigned scalar agreed separately
on the \(J\) channels in 163 comparisons at widths
16 through 64. Holding the physical \(\chi\)
fixed swaps the two \(J\) channels on that step
and failed in all 163 cases, including the first
unsuccessful run. Taking two such steps always
worked. The two-step multiplier had 3, 3 and
11 nonzero \(Y\)-terms. The proposed inversion
symmetry at widths 16 and 32 failed at width
64, first at degree 32 in \(z\).

### Can a known complete small row supply the ordinary amplitude?

First, the sum over the three colors of a raw
seed at \(k_0<R\) has exact order \(k_0\) at
\(z=0\) by the [tree boundary](quadratic_line_radius_strip_singular_grid_tree.md).
Indeed changing \((w^2-1)/8\) to \(\log_9(w^2)\)
permutes the residue cells compatibly at each
dyadic level. More precisely, the bit at level
\(i\) of this change equals the old bit at that
level plus a function of lower bits. In the
binomial basis a mask of index \(j\) has top
index \(j\) with coefficient one: the largest
replaced bit has been removed and the lower
bits together cost less than it. This preserves
the first odd binomial moment. Any unit
convolution, odd substitution \(Y\mapsto Y^d\)
and color permutation preserve that order. The
ordinary target has identically zero color sum.

Now discard this trivial character information.
Over \(S=\mathbb F_2[z]/z^{64}\) consider the four
planes of \((A_k,B_k)\) in the basis \(1,\xi\).
Allow a common arbitrary unit of \(S\), odd powering
of \(Y\) and any invertible binary mixing of the
planes. This includes translations, reversals,
ternary sign changes and arbitrary scalar
convolutions with odd coefficient sum. For one
seed **none of \(1\le k_0\le64\)** can generate a
stationary target this way. For the two unsigned
planes alone the only possible seeds were 58 and 64.

To verify, take the binary span of the plane
polynomials. Two lists of the same length are
related by an invertible change of coordinates
exactly when their spans agree: take bases of
the two kernels and lift the same basis of the
image. Normalize the seed span by dividing by
one unit in it. For each target, try the 32 odd
substitutions and divide the resulting span by
each of its units. This is exhaustive since
substitution is invertible, and a scalar multiple
mapping the seed space to the target must carry
the chosen unit to one of the target units.
Every row has a unit by the unsubdivided formula.
The 16 representatives \(164\le k<180\) suffice
by the [paired transfer](quadratic_line_radius_strip_singular_grid_transfer.md)
at 64: its scalar is one after eight pairs by
the leading order eight, and \(J\) is unchanged.
The run produced 512 different signed normalized
spaces and 64 unsigned ones. The signed exclusion
holds at every higher precision on reduction to
64, since a full high-precision identity would
give one there. A matrix of distinct convolutions
on the different channels or extraction of only
one cell is a separate question.

### How far back would a convolution recurrence need to reach?

Group consecutive odd and even \(k\) into records
containing either four unsigned or eight signed
binary polynomials. For each starting pair \(b\),
form a matrix with entry in row \((i,c)\), column
\(j\) equal to component \(c\) at pair \(b+i+j\).
At width \(R\) a monic common recurrence of order
\(d\) over \(\mathbb F_2[z]/z^R\) would make the
first \(d\) columns generate every later one.
The number of nonzero Smith factors is a lower
bound on \(d\). In fact the image is a direct
sum of ideals \((z^{v_i})\), each nonzero summand
requiring one generator after quotienting the
image by its multiple by \(z\).

| Width | Unsigned from 1 | Signed from 1 | Unsigned from 9 | Signed from 9 |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 6 | 6 | 3 | 5 |
| 32 | 8 | 9 | 6 | 6 |
| 64 | 12 | 13 | 9 | 10 |
| 128 | 17 | 19 | 14 | 15 |

The width-128 test rejects 16 pairs from the
start. It leaves 16 pairs from \(k=9\) unresolved.
These lower bounds persist at higher precision
because every such recurrence reduces to the tested
ring. The calculation pivots on the minimum
valuation, removes its unit, and uses exact row
and column elimination. For 16 and 32 the binary
expansion independently had rank \(\sum_i(R-v_i)\)
in all eight cases. At 128 the signed valuations
from the start were
\[
 0,0,3,5,7,10,16,23,29,37,44,53,58,72,81,92,106,119,127 .
\]
This concerns a recurrence reaching the early
rows. The ordinary recurrence after the transient
can be much shorter. Literal tree enumeration of
19 starting pairs through \(k=38\) would already
visit \(2^{39}-2\) paths. The residue replay groups
paths and does not incur that literal cost.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_auxiliary.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_auxiliary.py)
uses the projective residue routine and checks
32,766 small integer paths. The final M4 run
took 1.43 CPU and 1.45 wall seconds, 39,600,128
bytes peak RSS. The initial failed sign check,
two recurrence studies and three one-step probes
used .06, .55, 2.77, .08, .17 and .17 CPU seconds.
Total 5.23 CPU and 5.35 summed wall seconds.
The one-step arithmetic uses the same direct
row generator as the paired study. An independent
implementation of that extension remains open.
No target powers, accelerator, cloud or training.

This yields an identity across adjacent heights
without a priced recovery of one high cell. The
[paired target](quadratic_line_radius_strip_singular_grid_transfer.md)
still has over \(2^{332200681}\) coarse positions
on its earlier side. Its later proof and replay
need a projected 173.65–222.97 T4-days, leaving
67.03–116.35 days after 75 reserve days for
generation, sieve, recovery, additional tests and
retries. No measured enrichment changes the
[direct comparison](quadratic_line_deep.md)
of 252,934–253,125 T4-years at half odds. A
further test would need to evaluate a single
coefficient of \(\mu\) or \(\nu\) at high precision
or cancel them between known source identities.
