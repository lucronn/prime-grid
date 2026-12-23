# Reading only the requested coefficients of a norm product

## Protocol · 2026-12-20

Use the [fixed repeated TF25 windows](prime_norm_window_batch.md).
Test a direct read of the product, allowing
arbitrary errors outside the requested positions.
The [previous result](prime_norm_window_polyhedra.md)
concerns a subset of true sites on one axis.
Here even spurious exponents, wrong output bits
and choosing a prime accidentally count in favor
of the method. Keep one proposal for the
deterministic proof and independent replay.

* At a fixed full input, find the exact rank and
  kernel of the map from one free factor to all
  requested coefficients when the other theta
  factor is exact. Compare replacing both inputs.
  Test the suggested even-error identity, section
  elimination and explicit aliases. Determine
  whether a sparse solution constructed by
  inversion uses the answers themselves.
* Before drawing inputs allow arbitrary fixed
  shifted products of bounded geometric series
  or reciprocal binomials, with steps having odd
  parts dividing the wheel. Optionally keep an
  entire exact theta factor in each term. Price
  up to \(2^{67}\) terms per address and 32
  steps per term including repetitions. Also
  allow the full low word in the address by
  monotone dyadic isometries including affine
  shifts. Explore piecewise monotone extensions.
  Use first set bit in a fixed order across
  all 15 windows. Take success to mean the
  chosen physical label is prime. Give every
  tight upper bound before the proof debit.
* First try two 25-bit windows starting at
  128 and 83,042,000. Use the predicted short
  period on each constant side of a threshold.
  Restrict the theta coordinate by the minimum
  dyadic valuation before charging thresholds.
  For spread through 27,890,000 aim to express
  the complete output except on a small set
  as the XOR of two strings each missing one
  window. Try a light-child charge at the first
  difference and the [hidden window sieve](prime_norm_hidden_window.md).
  Target a success ceiling below .02.
* Extend to four directions. Test a joint
  additive grid of all 15 inputs to avoid
  conditioning the prime pairs on the other
  bits. For functions missing a grid coordinate
  bound the number of distinct first proposals
  by their rank. Include repetitions of the
  same successful position using prime pairs.
  Compare fixed spacing to jittering the step
  of each direction by a common small random
  positive multiplier. Charge every singular
  factor, boundary and nonconstant term.
  Seek an unconditional ceiling below .50 at
  spread 69,420,000. Compare a fifth direction
  and the result when the entire bitmap has to
  agree. Check the high-period cutoff when the
  minimum valuation exceeds the wheel depth.
* Replay projected ranks, kernels and section
  elimination on finite signed boxes. Require
  failures for misaligned addresses and a
  wrong cyclic identification. Compare direct
  bounded sums with numerator expansion and
  period reduction including repeated and mixed
  factors, negative offsets, all signs, empty
  products, singular residues and polynomial
  changes of variable. Check all grid directions
  and first-hit ranks at small sizes. Include
  a wide-spread counterexample to the heuristic
  extension, an order that depends on both
  hidden variables, repeated leading positions
  and singular shift differences. Use exact
  rational arithmetic for the physical bounds
  or outward enclosures. Tiny offline checks
  only, one low-priority thread, no prime labels
  at physical size, no accelerator or cloud.

### Additional tests after the first replay

The four-direction estimate passed with
randomized steps. Test consequences for expected
bitmap errors on binary cubes and for entire
bitmap agreement using a permuted independent
row set. Test the separate four-factor projection
suggested by a prime-researcher. With both
factors replaced there is no theta coordinate
to sum over. Permit arbitrary separation of the
step valuations and up to \(2^{134}\) expanded
terms per address. Take one common grid and
use a separate empty gap for each term when
computing a mixed difference. Include bounded
products folded modulo any multiple of \(Q\).
Compare a shorter list of odd parts and a
deliberately incorrect last gap. Replay the
threshold argument with piecewise monotone
maps and check actual first proposals against
a rank bound on small complete grids. Use the
original protocol for resources.

### Sparse proposal outputs

A second prime-researcher suggested using
randomized binary cubes instead of the full
rank test if the output contains few marks on
average. Freeze a successful corner. Each
nonempty mask of shifts gives a possible
companion with the same marked address.
Reverse the translation, sum over the remaining
random multiplier and compare to a factorial
moment bound on candidate labels. Test the
one-mark and higher-cap cases, allowing any
ranking among the marked slots. Include a fifth
direction when all odd parts share a large enough
wheel divisor. Check cyclic wraps, mean versus
pointwise caps and the need to charge dense
outputs with misleading earlier marks.

## Result

The requested coefficients alone admit a
short exact encoding for every input. The
obvious interpolation requires the answer.
With the formula chosen before sampling,
even an approximate bitmap from the classes
below has probability less than **.487887**
of putting a prime first. This upper includes
accidental successes, arbitrary errors elsewhere
and free evaluation. It uses a sieve, without
GRH or independence between prime indicators.

If the output averages at most ten set bits
in total, the probability of including **any**
prime is below **.001486** in the four-direction
test. With twelve directions the same approach
still excludes half odds for a wider class of
formulas. The conditions on step valuations,
the allowed input dependence and the decision
rule matter.

### Search law and terminology

Keep the [signed rectangle](prime_norm_window_blocks.md)
with \(k=166096420,\ m=k-18=166096402\),
\(b=k+378=m+396,\ B=2^b\). Put
\[
 h\in[110944625,111817598],\quad
 \Omega=W'<2^{55151334},\quad L=2^h\Omega,\quad
 Q=LB,\quad P=2^{22},\quad J=15P.
\]
Use the fixed repeated TF25 wheel, zero prior
exclusions and no additional sieve. For independent
uniform \(0\le a_i<B\) the positions have
\[
 T_{ij}=A_*+L a_i+Qj,\qquad N_{ij}=32T_{ij}+31,
 \quad 0\le j<P,\quad 0\le i<15.
\]
The \(N_{ij}\) are wheel units in the interval
\((2^{2k-33},2^{2k-32})\). With
\(G(r)=2r^2+r,\ F(t)=24t^2+9t\) let
\(U,V\) be the sums of \(Z^{G(r)},Z^{F(t)}\)
over centered consecutive intervals of lengths
\(2^m,2^{m-1}\), right endpoints excluded.
All coefficients are read modulo two.
The true mark is \([Z^{T_{ij}}]UV\).
Each prime has exactly one contributing pair.
A false mark requires \(pf^2,\ f>2^{25}\).

## Exact interpolation and its cost

Freeze an entire word, suppress its row index,
and keep \(V\) exact. For visible coefficients
of an arbitrary polynomial \(U'\), the \(j\)-th
output is the parity on
\[
       \{T_j-F(t): F(t)\le T_j\}.
\]
These sets are disjoint. Equality between two
addresses forces \(F(t)=F(t')\bmod 2^{\nu_2 Q}\).
The difference quotient is odd and the domain
is shorter than this modulus. Hence \(t=t'\)
and then \(j=j'\). Each set contains \(T_j\)
itself by \(t=0\). Through degree \(T_{P-1}\)
the linear map has rank \(P\), with nullity
\(1+T_{P-1}-P\). The kernel has free invisible
coordinates and even subsets of each visible
set. The same argument holds exchanging axes.

Any desired bitmap \(c\) has the minimum-support
representative \(\sum_{j:c_j=1}Z^{T_j}\).
If both factors are free, taking the second
equal to one also works. Thus there is no
list-size obstruction at one fixed input with
arbitrary invisible errors. The coefficients
used in this construction are precisely the
bits being sought. An index into the kernel
can change their locations, with the cost of
finding it still to be paid.

A prime-researcher gave an input-independent
kernel identity. At all odd targets one can
add \(V H(Z^2)\) to \(U\), since \(V^2=V(Z^2)\).
All physical targets are odd by the power of
two in \(N+1\). More generally add \(V^{D-1}H\)
with \(D\) a power of two dividing \(Q\) and
\(H\) missing the target residue modulo \(D\).
This describes the entire formal kernel for
preserving one full section because \(V(0)=1\).
Write \(E(W),O(W)\) for even and odd sections,
with the exponents divided down. Eliminating
every even coefficient of \(U\) leaves
\[
 U'= Z\left(\frac{O(UV)}{E(V)}\right)(Z^2).
\]
Indeed choose \(H=E(U)/E(V)\) in the odd-target
identity. The numerator still contains the
unknown product section. A direct dense division
through the requested degree would have to visit
more than \(2^{2k-40}\) coefficients.

## Direct formulas under test

For each output fix a list of up to \(2^{67}\)
terms before sampling. Each is a coefficient
of the product of a monomial, optionally one
whole \(U\) or \(V\), and at most 32 factors
\[
        (1+Z^p)^{-1}\quad\text{or}\quad
        \sum_{j=0}^{l-1} Z^{jp},\qquad
        p=2^u v,\quad v\mid\Omega .
\]
Allow arbitrary integral origins, orientations,
lengths and multiplicities. Orient steps positively
with a monomial adjustment. Reciprocal products
are Laurent series bounded below. An empty
product can use length one and step one.
The bit is the XOR of the terms. The lists may
differ completely between positions. The size
allowance per position exceeds what one explicit
pass at 320 GB/s could read in a year across
all positions at one bit per term.

In addition to evaluation at \(T_{ij}\), allow
each term its own addressing function
\[
                     z(a_i)=z_0+\Omega 2^{h'}\phi(a_i),
             \quad h'\ge h.                                  \tag{1}
\]
Here the integer function \(\phi\) preserves
dyadic valuations of all differences and has
at most \(2^{32}\) monotone pieces on the input
interval. This includes nonconstant integral
affine functions of \(a_i\) times \(L\) after
absorbing powers of two, and \(a_i+2a_i^2\).
Constant reads are free. All parameters and the
order for the first set bit are fixed independently
of the 15 words, possibly using independent
coins. The definition permits using the whole
word in (1). Arbitrary formulas synthesized
from each sampled word, arbitrary nonlinear
postprocessing of the bits and repeated proof
attempts are beyond the first-proposal result.
The sparse-output result allows any choice among
the marks.

The **spread** of a term is \(\beta-\alpha\)
for its largest and smallest step valuations
\(\beta,\alpha\) after orientation. Different
terms can have very different scales.

## How a term misses a direction

The coefficient of the reciprocal product
at nonnegative indices is periodic with period
\(D=\Omega 2^{\beta+5}\). The denominator divides
\(1+Z^D\), since each \(1+Z^v\) divides
\(1+Z^\Omega\) and \(\sum 2^u\le2^{\beta+5}\).
The quotient has degree less than \(D\).
A bounded step contributes an endpoint binomial.
There are at most \(2^{32}\) resulting translates,
each with a threshold at the origin of its
one-sided periodic sequence. Every coefficient
before translation requires a multiple of
\(2^\alpha\).

Consider a positive input shift divisible by
\(2^s\), of length below \(2^{s+c}\), with
\(\beta+5\le h'+s\). Both the one-sided period
and the required residue are preserved. Changes
require either a monotonicity break or crossing
a threshold. Count possible starting words
in the ordinary interval, charging wraps
separately.

For one endpoint and fixed theta coordinate
\(t\), the threshold condition is that \(z(a)\)
passes a constant plus \(f(t)\), \(f=F\) or \(G\).
At most
\(2^{(m-\min(\alpha,h'))_+}\) such coordinates
satisfy the necessary low congruence, by the
odd difference quotient. This also bounds the
case of no theta. For each coordinate, the
start must belong to a single residue class
modulo \(2^{(\alpha-h')_+}\), since \(\phi\)
is an isometry and the low value is fixed.
On a monotone piece the potential starts occupy
an interval of length at most the shift.
The shift is divisible by this residue modulus,
so there is no rounding loss. This last saving
is needed when \(s>h'\).

Combining the endpoint and piece counts with
the transitions between pieces gives fraction
at most
\[
       2^{65+s+c}\max(2^{-b},2^{-396-\alpha}).                 \tag{2}
\]
For \(h'\le m\), the two congruence factors
combine to \(2^{m-\alpha}\), allowing the
separate piece-boundary term. For \(h'>m\)
and \(\alpha>m\) use at most one coordinate.
The bound also covers replacing a fixed block
of bits by zero. In that case every crossing
is within the block's maximum extent of its
boundary, and the extent bound \(2^{s+c}\)
is divisible by the residue modulus.

If \(\alpha\ge\max(m,h')+192\), the term
is supported on a fraction at most \(2^{-192}\)
even without a shift. The monomial offset and
\(f(t)\) must be congruent to the address
modulo \(2^{\max(m,h')+192}\). There are at
most \(2^{(m-h')_+}\) possible \(t\)'s and
each takes a fraction \(2^{-(m-h')_+-192}\)
of the words. The required input depth is
below \(b\). All bounded endpoints have the
same residue here.

### Two omitted blocks and a prefix tree

For spread at most 27,890,000 use
\(s=128,83042000\), each with \(c=25\).
Put each nonrare term at the first direction
with \(\beta+5\le h'+s\). One exists since
\(m+192+27890000+5-h\le83042000\).
For the second direction \(\alpha\ge83054749\).
The two exponents in (2) are at most
\(-178,-13055\). Except for probability below
\(2^{-84}\) over all \(J2^{67}\) terms, zeroing
the assigned block gives the same output.
Thus per window the approximate string is the
XOR of two strings each missing one 25-bit block.

Fix all other bits and put all \(2\cdot2^{25}\)
possible strings into one binary prefix tree
in scan order, with multiplicities. Each first
difference branches at a node where at least
one endpoint takes the smaller child, resolving
ties consistently. An endpoint encounters at
most 26 such branches since its node size at
least halves. Hence the proposed address belongs
to one of two lists of size at most 26, each
chosen while missing a full block. This argument
also permits a row order depending on the common
context. An order determined separately by both
hidden blocks would break the charge.

For clarity, apply the [gap-list sieve](prime_norm_hidden_window.md)
with \(H=2^{25}\) completions, \(P=2^{22}\)
positions, \(Z=2^{83048000}\) and
\(\gamma=30.865/(83048000\cdot .69314718)\).
If \(Y_j\) counts prime completions at position
\(j\), then for \(2\le l\le32\)
\[
 E\sum_j\binom{Y_j}l\le
 M_l=P l\binom Hl(1+2^{-700})l!\gamma^l.
\]
At fixed relative gaps the smallest completion
gives distinct ordinary words. Extend to all
\(B\) such words and use the additive sieve
since the nonzero completion gaps have no
prime outside the wheel. The normalization
\(H\binom{H-1}{l-1}=l\binom Hl\) accounts for
the interior block. Here \(Z^2/B\le2^{-700}\).
For a list of size \(g\) the union bound with
the integer convex tangent at \(t\ge l-1\) gives
\[
 \Pr(\text{a prime in the list})\le
 \frac{g t+(M_l-g\binom tl)/\binom t{l-1}}{H}.                 \tag{3}
\]
For \(g=26,l=15,t=314\) this is below .000244028.
Sum over two sides and 15 rows including the
exception to get **.007321**. There is no need
to know which other rows were blank.

### Four simultaneous directions

For spread at most **69,420,000** choose
\[
          s_i=128+i\lceil m/4\rceil,\quad 0\le i<4.
\]
The depths are 128, 41,524,229, 83,048,330
and 124,572,431. Assign the first legal direction
as above. The last one suffices since
\(m+192+69420000+5-h\le124571974\).
The successive lower bounds on \(\alpha\)
are 0, 41,524,749, 83,048,850 and 124,572,951.
At \(c=68\) the exponents in (2) are at most
\(-135,-783,-783,-783\).

For \(2\le q\le 8\), take independent
\(R_i\) uniform on \(1,\ldots,2^{64}\).
Translate **all 15 words together**, using
the same choice of \(R_i\) and vertex
\[
          \Delta(x)=\sum_i x_i R_i 2^{s_i},
          \qquad 0\le x_i<q .
\]
Addition modulo \(B\) preserves the joint law
at each vertex. Charge all wraps by
\(15\max\Delta/B\), here less than \(2^{-1000}\).
There are no coincidences since successive scales
differ by much more than 68 bits. Each vertex
can compare with its displacement having the
assigned coordinate zero. Union over terms,
positions and vertices costs less than
\(2^{67+26+12-135}=2^{-30}\). Except on this
event and wraps, each term on the grid is
independent of its assigned coordinate or is
zero. The same property holds for each term's
whole grid, even though different terms may
miss different coordinates.

## From mixed differences to a prime ceiling

The space of sums of functions each missing a
coordinate of a \(q^r\) grid has dimension
\(D=q^r-(q-1)^r\) over the binary field.
Use in each variable the constant and point
indicators of nonzero values. Exactly the
products missing a variable are available.
Equivalently all mixed differences against
vertex zero vanish. The vertices with at least
one zero coordinate are an information set,
as the mixed difference determines every
remaining value.

Form the binary matrix of \(N=q^r\) vertices
against all \(J\) predictions. Its rank is at
most \(D\). Rows with distinct first set bits
are independent by their leading positions.
If \(S\) vertices succeed, repetitions of the
same successful position cost at least
\(S-D\) pairs of vertices having a prime in
common at that position. Even a dense prediction
with unboundedly many later false flags must
satisfy this inequality. This step uses one
common scan order.

### Sieve cost of repetitions

For a fixed nonzero vertex gap \(w\) and a
fixed position, the [shifted-pair sieve](prime_norm_prefix_message.md)
bounds simultaneous primality, on nonwrapping
origins, by
\[
 (1+2^{-700})\,2\gamma^2
        \prod_{p\mid w,\ p>2^{25}}(1-1/p)^{-1}.
\]
Extend the origin interval to \(B\) points when
upper bounding the count. Differences in the
two labels are \(32L w\). The restriction to
large primes and the normalization by \(B\)
are valid even when the endpoints were trimmed.
The sieve uses distinct forbidden residues
except at the extra prime divisors of the gap.

At \(Y=2^{25}\), bound the log of the product by
\(X=\sum_{p\mid w,\ p>Y}1/(p-2)\).
For \(|w|<2^b\), \(X\le b/(25(Y-2))<.2\).
Fix all multipliers except one where the
vertices differ. The coefficient of that
multiplier is invertible modulo every \(p>Y\),
so the chance of divisibility is at most
\(1/p+2^{-64}\). Extending the sums to integers,
\[
           E X \le 2(1/Y+(1+b)2^{-64}).
\]
Use \(e^X\le1+X/(1-.2)\). The mean product
is below 1.000001. This use of random multipliers
is in the analysis only. The tested reader is
fixed. Use
\(\eta=(1+2^{-700})2\gamma^2\cdot1.000001
<5.749814\cdot10^{-13}\).
For the first grid the crude fixed-spacing
bound \(1/(1-125000000/(25(Y-2)))\) alone
gives .500856, too large for this decision.

### First proposal, whole output and Hamming distance

With a conservative joint exception \(2^{-24}\),
linearity of expectation and the uniform vertex
marginals give
\[
 \Pr(\text{prime first})\le
   \rho+\frac{N-1}{2}J\eta+2^{-24},\qquad
       \rho=1-(1-1/q)^r .                                    \tag{4}
\]
For \(r=4,q=8\) the terms are .41381836 and
less than .074068 plus the exception, yielding
**.48788611** rounded up. At five directions
the same calculation minimized over \(2\le q\le15\)
gives .728825. This is a limit of this rank
estimate, not a positive forecast.

Two conditional comparisons use the [fixed-window
prime lower and false mark debit](prime_norm_window_batch.md),
\(u=.2811038975/2^{21}\), \(e_0=8.4\cdot10^{-9}/2^{21}\)
under Dirichlet GRH.

* At \(q=2\) each predicted column has even
  parity on the cube. A single prime in the
  column requires an error unless there is a
  false mark or the grid failed. The pointwise
  lower bound for exactly one prime among \(Z'\)
  primes is \(Z'-Z'(Z'-1)\). Charge the false
  marks by a union bound. For one column the
  failure probability is below \(2^{-60}\)
  by the same per-term calculation. Expected
  Hamming errors over the \(J\) positions on a
  single draw exceed
  \(J(u-15\eta-e_0-2^{-60})>8.43257\).
  Predicting zero everywhere has expected error
  at most \(J(.28110394/2^{21}+e_0)<8.43313\).
* At \(q=7\), suppose \(z\) vertices are
  correctly blank. Their evaluations have rank
  at least \(\rho z\) in the grid space since a
  uniformly coordinate-permuted information set
  contains that many of them in expectation.
  Thus other correct nonblank rows with distinct
  first positions number at most \(D-\rho z\).
  Add repetitions, correctly blank vertices and
  a debit for any composite mark at a vertex.
  The true blank probability is below .495473
  by the earlier fourth moment before the
  .002002 execution charge. Hence whole-bitmap
  agreement is at most
  \(\rho+(1-\rho).495473+(N-1)J\eta/2+Je_0+2^{-24}
   <.771079\).

## Replacing both factors, with arbitrary step spread

There is a separate way to get the four-direction
conclusion when the theta coordinate is absent.
Use the **ordinary** address \(T_{ij}\), at most
four steps per product and at most \(2^{134}\)
expanded terms per position. This includes
multiplying two \(2^{67}\)-term descriptions
with at most two steps each. Both input lists
can have arbitrary spurious exponents. Finite
products may be evaluated modulo \(Z^C-1\) for
any multiple \(C\) of \(Q\).

Use cuts
\[
 (s_0,s_1,s_2,s_3,s_4)=
 (256,55151915,110303574,165455233,165455558).
\]
The first three increments are
\(55151334+256+2+67\), the last is \(256+2+67\).
Use grid shifts at exponents \(s_i+2\), \(i<4\),
with the same multipliers as in (4). To verify
the mixed difference at an interior vertex,
multiply a term by
\[
             \prod_{i<4}(1+Z^{L x_i R_i 2^{s_i+2}})
\]
and evaluate at the top translated address.
This is precisely the XOR of the subcube
corners. Work on bounded polynomials before
folding, and on oriented Laurent series for
reciprocal products.

If all steps have valuation at least \(h+s_0\),
only one raw word residue modulo \(2^{256}\)
can occur, since every shift preserves it.
Otherwise take the first empty gap
\([h+s_i,h+s_{i+1})\). One exists because
at most three steps remain. Use its multiplier
to remove all lower denominator factors as in
the [scalar proof](prime_norm_window_polyhedra.md).
The remaining numerator has degree below
\(L2^{s_i+2+67}\), prior to endpoint binomials.
Higher factors move by multiples of
\(2^{h+s_{i+1}}\). Within any one translate
the required low \(h\) bits leave at most
\(\Omega2^{s_i+2+67}\) raw word residues modulo
\(2^{s_{i+1}}\). The odd multiplier is a unit
modulo that power. This costs fraction at most
\(2^{-256}\) in any of the first three gaps.

At the **last** gap there are no higher steps
because one step was below the start and every
previous gap received a step. The numerator
is confined to one ordinary interval. On the
physical progression of step \(L\) that leaves
at most \(2^{s_i+2+67}\) words, even on the
cycle since \(LB\mid C\). Thus no wheel-width
charge is needed at the final increment.
All earlier periods divide \(Q\).
Pay for at most \(2^4\) endpoint translates
and \(2^3\) unused multiplier translates.
Union over terms, positions and at most \(8^4\)
contrasts costs below
\(2^{134+26+12+7-256}=2^{-77}\).
The largest whole translation is below
\(2^{165455304}\) in word units. Wraps are
negligible and the wider \(b\)-bit pair estimate
above applies. Thus (4), the Hamming bound
and the whole-bitmap bound apply here too.

For five steps suppose **within each term**
all odd parts share a divisor \(R\) with
\(\Omega/R\le2^{41523000}\). When there are
high steps, their translations preserve the
residue modulo \(R\), and the numerator sits
on a progression of step \(R\). The first four
gap charges use \(\Omega/R\) in place of
\(\Omega\). With the fifth gap again free of
this charge and denominator allowance three
bits, the cuts are
\[
 (256,41523582,83046908,124570234,166093560,166093886).
\]
The exception exponent is below
\(134+26+15+9-256=-72\). Use the sparse test
below since (4) alone is insufficient.
Merely having one odd part is weaker. With
steps \(2^h,2^{h+t}\) and origin \(A_*\),
the section at \(A_*+La\) equals one XOR bit
\(t\) of \(\Omega a\). At \(\Omega=5,t=4\)
the shift by two changes 10 out of 16 values.

## Sparse proposal lists

This version allows picking **any** marked
address using arbitrary information. Suppose
the expected number of marked positions across
the 15 windows is at most \(g\). The test only
asks whether there is a prime among them.
For each direction use a binary choice and
draw the positive multiplier uniformly through
\(H=2^{25}\) instead of \(2^{64}\). The derivative
proofs still hold. On a good cube a mark at
the base has at least one companion at the
same address among the \(2^r-1\) translated
vertices. No prime requirement is imposed on
the companion.

Fix one nonempty displacement mask. Freeze all
but one of its multipliers. Under simultaneous
translation modulo \(B\), the companion words
are uniform and independent of the remaining
multiplier. Reverse the shift from those words,
dropping the event of wraps already charged.
For every companion position \(j\), let \(Y_j\)
count multipliers making the **original** label
prime. As the multiplier varies these are
\(H\) shifted labels, with step \(32L\) times
a power of two. Extend the integer formulas
past endpoints when necessary. All labels
remain above the sieve level because even the
whole word span is less than \(2^{2k-78}\)
in label units, compared with the origin above
\(2^{2k-33}\).

For each fixed \(l\)-tuple there are \(l\)
distinct forbidden classes above the wheel,
and the companion word is uniform on the
full \(B\) points. There is no hidden-block
gap-list loss. Thus use (3) with
\[
       M_l=J\binom Hl(1+2^{-700})l!\gamma^l.
\]
The tangent's coefficient on list size is
positive and constant. Consequently a bound
on **mean** list size suffices after averaging,
even if all marks are concentrated on unusual
inputs. Sum (3) over masks and add a joint
exception below \(2^{-50}\) in the following
cases. For ten expected marks the per-mask
bound is .00009903947 rounded up at \(l=17,t=332\).
Four directions give **.00148560**, five
**.00307023**, and twelve **.40556663**.

For one retained theta and \(4\le r\le16\),
use \(s_i=128+i\lceil m/r\rceil\), and spread
at most \(110944625-\lceil m/r\rceil-700\).
Every nonrare term has a legal direction.
After the first direction the lower bound on
\(\alpha\) exceeds its own \(s_i\) by at least
600. In (2) use \(c=25\), giving worst exponent
\(-178\), and union over at most \(2^{16}\)
vertices and \(J2^{67}\) terms. This leaves
more than 60 bits of slack. The widest shift
is well under \(B/2^{1000}\). The four-direction
calculation also works at its original, slightly
larger spread.

| Expected marks at most | Directions | Upper on any prime among marks |
|---:|---:|---:|
| 1 | 15 | .367274 |
| 10 | 12 | .405567 |
| 16 | 11 | .315743 |
| 64 | 9 | .289462 |

For example, at 12 directions the allowed
spread is **97,102,558**. This covers a family
of adaptive full-word address calculations,
including inputs chosen to modify the interior
coefficients of the norm product. Sampling
from a new formula family after seeing the
words would need its own analysis.

## A remaining wide product

For the two steps \(1,D=2^s\), an exact
theta factor and a cutoff \(T\), the coefficient
is the parity of
\[
       \sum_{f(t)\le T} \left(1+\left\lfloor
                                    (T-f(t))/D\right\rfloor\right).
\]
Clip the signed axis by integer square roots
to obtain one interval. In any \(l\) consecutive
members with \(D\mid l\), the residues of
\(T-f(t)\) run through each value \(l/D\)
times. Thus that part contributes exactly
\[
                   l+\frac{lT-\sum f(t)-l(D-1)/2}{D}.
\]
The quadratic sum is elementary. Only the last
incomplete block of fewer than \(D\) terms
remains. On the small panels a low shift and
a multiple of \(2D\) had a nonzero mixed
difference 38 times. The clip can change the
answer even though the infinite periodic
sequence has the proposed higher period.
At \(s\) of order a hundred million this
remainder can be the full interval. A method
for these clipped sums could also be used to
test the even-section kernel above against
actual product restrictions. The next
experiment should treat the clipped sums and
the cost of choosing the correct coefficients
together.

## Price, uncertainty and replay

The original [independent-window calculation](prime_norm_window_batch.md)
has more than \(2^{k+355}\) proof-eligible
prime anchors per position under Dirichlet GRH.
Its .50252594 floor requires exact timely
bitmaps and includes .002002 execution loss,
the cofactor tail and distance test. Another
.002 loss leaves .50052594. The upper bounds
on first proposals above apply before any
of those debits. There is no projected gain
to multiply into the direct search.

For explicit lists charge actual sampling,
construction, any coefficient solves, XORs
and address scan. Interpolation that already
knows the answers cannot be credited as an
evaluator. An unshared pair of lists has one
coefficient read for every pair at every
address. Even giving these reads away does not
rescue the tested first-proposal rules.
The [schedule](prime_cube_compact.md) uses
311,431,497 packed input bytes, one reusable
524,288-byte bitmap, three setup hours, 75
reserve days, 20 seconds per word and two per
handoff plus four .001-second actions per position.
Each of the deterministic proof and independent
signed replay uses at most 553,440,983 squares
at .0066899224 T4 seconds and 774,689,161
linear steps at zero to .001 seconds. That
leaves 15,838,878–17,388,257 seconds in a year.
These are extrapolated prices. The direct
50% calendar on one M4 thread and one T4 is
[138,830–159,129 years](prime_near_stream_order.md)
at independence and [150,971–173,427](prime_near_affine_trials.md)
under global density with clustering. The
December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
require an actual distinct qualifying prime,
earliest verifiable UTC proof time, deterministic
reproducible proof, unrestricted public methods
and code, hardware, time and independent
verification details and published work in
an EFF-approved refereed journal. No qualifying
discovery.

Run the [replay](prime_norm_window_projection.py)
with the [offline one-thread command](prime_near_stream_order.md)
and no arguments. Two independent prime-researcher
analyses supplied the kernel and complete blocks,
the grid and jitter checks, the final-gap
saving and the reversed companion argument.
They also checked where the estimates fail.

* All 72 projection panels, 9,792 interpolations
  and 216 section perturbations passed. Changing
  parity failed on 72 panels. There were 46
  losses from folding distinct addresses together.
* Direct bounded expansion matched 251,682
  quotient coefficients. All 23,040 transitions
  passed, including 1,342 changes and 424
  tightened congruence counts. Ignoring the
  threshold produced 2,218 failures. The 5,460
  piecewise tests included 1,939 multiple
  crossings.
* All nine grid ranks and 108 linear images
  passed, with 101 nonempty blank sets and
  39,469 repeated successful pairs across the
  random binary controls. A constant all-ones
  bitmap with a separate order per vertex can
  choose every vertex distinctly despite rank
  one. The trie charged all 24,519 unequal pairs.
* The folded test covered 160 projected products,
  61 mixed cases, 40 last gaps and 1,876 interval
  hits. Using a later empty gap incorrectly
  lost the high translate at 32. All 567 sampled
  gaps, 672 companion cubes, 150 reverse sums,
  4,810 wraps and 38 variable-size tangents
  passed. There were 2,051 complete-block and
  2,063 partial-block cases in the wide test.
* Three low-priority parent M4 runs used
  2.34 CPU seconds, 2.42 summed wall seconds,
  peak RSS 38,764,544 bytes. Agent calculations
  are separate. No target labels, GPU or cloud.
