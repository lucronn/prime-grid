# Combining parity intervals in different orders

## Protocol · 2026-12-19

The [signed real test](prime_norm_merge_support.md)
uses exact integer counts. Can cancellation modulo
two avoid both that test and the positive-support run
bound? Compare a signed sum with a pure XOR of interval
indicators, allowing arbitrary padding and a mixture of
quadratic reference permutations, including linear ones.

Use the forced affinity on high coordinate fibers.
At \(q=2^e\) take \(K=2^{\lceil e/2\rceil}\).
Advancing a parameter by \(K\) is a translation by
\(K\) times an odd unit in the output. In each fiber,
one small translation per order should make a mixed
finite difference of an XOR of few intervals sparse.
Compare with the opposite prediction from an isolated
prime at one corner of the resulting cube. Allow
Dirichlet multiples to prevent real wrap and use the
interval Brun–Titchmarsh bound on the other corners.
Charge composite odd marks, both real edges and the
six-read law. Allow even strides by using the actual
cycle length. Test two, ten, sixteen and seventeen
orders. Charge the total number of intervals and
allow a new choice of orders at every cohort.

Before arithmetic, use all \(q=2^e,\ 5\le e\le10\).
Check maps \(t+4t^2,\ 3t+12t^2+7,\ 5t+32t^2+1\)
and the identity, with strides 1, 3, 4, 8 and \(q/2\).
Count every orientation and wrap on deterministic
samples of 64 intervals per map and scale, including
a full cycle and a singleton. Use a fixed seed 20261219.
Construct two-, three- and four-order mixtures with
random padding and a constant baseline. Check the
mixed differences by direct corners and by successive
array translations. Test ordinary and even strides,
one translation per low fiber, and an order contributing
only short cycles. Require a counterexample after
omitting a direction or using its wrong linear part.
On the actual reduced norm panels compare with FLINT
labels and count the cubes with a singleton prime
and with interference from extra odd marks. No
extrapolation of the small prime fractions. Check all
physical exponents and probabilities by rational
inequalities. Reject a capacity if the resulting
upper is below half odds even with free computation.

### Common translation before replay

Also allow many reference and stride pairs by choosing
a **single** small high translation that is simultaneously
small in all their parameter orders. Partition the
torus of their inverse slopes and the identity coordinate
into dyadic boxes, and use a difference of two multiples
in the same box. Use \(2^{100}\) random multiples of
that difference after a 160-bit approximation per
coordinate and the Mertens product through \(2^{27}\).
Check the largest number of orders covered at 95,662,144
unit intervals. Treat unrestricted strides in cycles
shorter than a high fiber by charging their whole support.
This is an existence argument. Charge no imagined fast
algorithm for finding the simultaneous approximation.

On reduced powers through \(2^{12}\) check the box
construction including signed remainders, the phase in
each order and the actual displacement of interval
boundaries. Use dimensions one through four whenever
the number of boxes is below the high period. Verify
the scalar progression bounds on both signs of every
small step. For the multi-direction experiment use
\(b=192\cdot2^d\) random bits at \(d=2,10,16,17\)
and an extra 128 bits in the approximation. Use a
second comparison at a single order with \(b=1024\)
and 2,048 bits of approximation.

### Deterministic extension after the first replay

Instead of a random shift, force each competing
corner to an inert-prime obstruction. First use one
common short displacement and any multiplier through
\(2^{36}\) to force an empty position. Check the
necessary number of intervals for 95,662,144 units and
unrestricted Boolean decoding of their membership bits.

For XOR in \(d\) groups of orders, choose one distinct
prime \(p_z\) per nonempty subset **size** \(1\le z\le d\).
All \(p_z\) must be inert and coprime to every displacement.
Use CRT to make each of the \(d\) weighted displacements
contribute \((p_z-Z_j)/z\bmod p_z^2\) in label units.
Every nonzero corner then vanishes. Check the multiplicity
of the map from starts to any specified corner before
charging the interval endpoints. Test \(d=2,10,17,192\),
allowing several orders in each group. Use the same
prime interval as the support proof and charge every
lost boundary.

On toy modulus products with primes 5, 11, 17 use
all starting residues for \(d=1,2\) and deterministic
samples at \(d=3\). Take linear steps 1, 3, 7 in high
units and a dyadic high unit multiplying \(24^2\).
Check all nonempty subsets, every forced valuation,
the exact local preimage count, the number of actual
integer collisions, and the need for the square modulus.
In a separate two-order full toy fiber test every
interior start, the two nonlinear orders and all shifted
corners of an actual norm parity array. Check the full
number of charged endpoint crossings, including those
with multiple preimages. Require the constant and
discarded-edge terms to be explicit.

## Orders on one high fiber

Use a [minimum-spacing cohort](prime_norm_fan_mixed.md)
with \(n>q/2\), as in the [support proof](prime_norm_merge_support.md).
Here the symbols \(K,Q\) mean the two parts of the index
modulus:
\[
 e=111070929,\qquad q=2^e,\qquad K=2^{55535465},\quad
 Q=2^h=2^{55535464},\qquad q=KQ .
\]
Write \(j=c+Kx\) with a fixed \(c\bmod K\) and
\(0\le x<Q\). A full table must give the right answer
at every \(0\le j<n\). Allow arbitrary values above
that range. An order consists of a quadratic permutation
\(g(t)=at^2+bt+c_0\bmod q\), \(a\) even and \(b\) odd,
and one fixed stride \(2^s u\), \(u\) odd. An interval
piece is a consecutive segment of a cycle of that stride
in the input \(t\), carried by \(g\) to label indices.
Allow a different start, cycle and length for every
piece, including wraps. Several pieces can use one order.
Repeated turns just add copies of a whole cycle.

Since \(q\mid K^2\), on the unique parameter fiber
\(t=t_0+Ky\) above \(c\),
\[
                g(t)=g(t_0)+K(b+2at_0)y\bmod q .
\]
For \(s\le\log_2 K\), a cycle either misses the fiber or
meets it once every \(K/2^s\) steps. Its interval
restricts to a single cyclic interval in the high
coordinate with order step \((b+2at_0)u\bmod Q\).
Thus a label translation by \(K\delta\) advances this
interval's parameter by \(\alpha\delta\bmod Q\),
where \(\alpha=((b+2at_0)u)^{-1}\bmod Q\) depends on
the order and the fiber only. If \(s>\log_2 K\),
the entire piece has fewer than \(Q\) elements in
the full table. We charge those separately.

The arguments use only that the high coordinate is
affine on each fiber. In fact one can give the orders
different high slopes in every fiber. All choices of
the representation and of the auxiliary displacements
can use the full cohort. The proof uses the same
choices for all starting indices within a given fiber.

## One translation for an arbitrary decoder

Suppose membership in \(M\) interval pieces in at most
\(r\) orders determines the answer by a fixed function.
Allow the function to vary with the low fiber. It may
be nonlinear, or may use exact signed weights. Require
that a label with no points receives zero.

Choose integers \(v>0,\ a_*=36+v\) with
\((r+1)a_*<h\). Pigeonhole the first
\(2^{(r+1)a_*}+1\) multiples of the vector consisting
of one and all inverse slopes modulo \(Q\), in boxes
of side \(Q/2^{a_*}\). Their positive difference
\(\delta\) is at most \(Q/2^{a_*}\) and nonzero,
and each centered parameter shift has magnitude at
most \(Q/2^{a_*}\). Use a prime
\(2^{34}<p<2^{35}\), \(p=2\bmod3,\ p\nmid F\delta\),
as in the [inert-prime argument](prime_norm_merge_support.md).
Along \(j+K\delta t,\ 1\le t\le2p\), at least one
label has valuation one at \(p\). It has no points.
Exclude at most the top \(q2^{-v}\) positions at
the upper edge to keep every shift in the cohort.

For an interval in this fiber all possible displacements
have the same sign and size at most \(Q2^{-v}\) in
its own order. Only the two one-sided endpoint strips
can change membership, costing at most \(2Q2^{-v}\)
starts. This bounds the union over **all** multipliers,
including a different one for every start. For short
cycles charge at most \((2^{36}+1)Q\) positions over
the full table by the union of translated supports.
This is below \(2q2^{-v}\) in the ranges used. An
unchanged membership vector gives the same value at
the forced empty label. The nonzero support therefore
satisfies
\[
                       |\mathcal S|\le(2M+1)q2^{-v}.        \tag{1}
\]
For \(M=95662144,\ v=54\) this includes 617,059 orders.
The probability bound over six accepted reads and
\(l=2^{21}-1\) slots is below .267277. For \(v=176\)
it includes 261,958 orders and contradicts the
\(n\,2^{-146}\) support lower bound in every cohort
if the answer must be nonzero at every occupied index.

## Several translations with all other corners empty

For an additive decoder a different construction handles
more orders. Work in any abelian group, including exact
integers or XOR. Allow a constant and any sum of weighted
interval indicators. A term independent of the high
coordinate can be included for free. The desired vector
must vanish at every unrepresented label. For the discovery
comparison it must be nonzero at primes, as the exact
count and its parity are.

Split the orders into \(d\) groups of at most \(m\)
orders each, \(1\le d\le192\). Choose positive parameters
\(u,w\) and put
\[
 b=70d,\qquad v=b+d+70+u,\qquad
               mv+b+w\le h,\qquad d+70+u\le\log_2 K.      \tag{2}
\]
In each group \(i\) pigeonhole just its inverse slopes,
using the \(2^{mv}+1\) multiples starting at zero, with
box side \(Q/2^v\). Their positive difference gives
\[
 1\le\delta_i\le 2^{mv}\le Q/2^{b+w},\qquad
             |\alpha\delta_i|_Q\le Q/2^v
                   \quad\text{in every order of group }i.
\]
An empty group can use one. This bound permits different
choices in each low fiber.

### One prime per subset size

Take \(d\) distinct inert primes \(p_z\) in
\((2^{34},2^{35})\), indexed by \(1\le z\le d\),
all prime to every \(\delta_i\). They exist even for the
worst list of 192 displacements. Indeed the [explicit
lower bound](prime_norm_merge_support.md) for the
Chebyshev sum is
\[
  2^{33}-3\cdot2^{34}/160 > 192(h+35)\log2 .
\]
The product of the displacements can consume at most
\(dh\log2\) of this mass. No prime in the interval
divides \(FK\). Put \(P=\prod_z p_z^2<2^b\).

At a starting \(j\) with label \(Z_j=Z_0+F^2j\),
use CRT to choose \(1\le t_i\le P\) so that
\[
       F^2K\delta_i t_i=(p_z-Z_j)/z\bmod p_z^2
                    \quad\text{for every }z .             \tag{3}
\]
Every denominator is a unit. For each subset \(S\)
of the groups define its corner by
\[
                j_S=j+K\sum_{i\in S}\delta_i t_i .
\]
Discard at most the top \(dq2^{-w}\) indices. The
remaining corners stay in the cohort since
\(\delta_i t_i\le Q2^{-w}\). For every nonempty
\(S\), putting \(z=|S|\) in (3) gives
\[
                 Z_{j_S}=p_z\bmod p_z^2 .
\]
All nonempty corners have zero representations, using
only \(d\) primes for \(2^d-1\) conditions.

### Paying for the dependence on the starting index

The map \(j\mapsto j_S\) need not be injective. At
the prime assigned to any size \(r\) the actual label
satisfies
\[
           Z_{j_S}=(1-|S|/r)Z_j+(|S|/r)p_r\bmod p_r^2.
\]
Its slope is a unit except when \(r=|S|\).
Given an output it leaves at most \(p_{|S|}^2<2^{70}\)
possibilities for \(Z_j\bmod P\). Each fixes all
\(t_i\) by (3), hence at most one actual starting
index by subtraction. The empty corner has multiplicity
one. All output indices preserve the original low
fiber, so the multiplicity bound also holds globally.

Take the alternating sum of the answers over corners,
with sign \((-1)^{|S|}\). Only the starting answer
survives. For an interval of group \(i\), pair \(S\)
omitting \(i\) with \(S\cup\{i\}\). The displacement
in its high parameter is \(t_i\) times the fixed
centered shift. Its sign is fixed for the fiber and
its magnitude is at most \(Q2^{b-v}\). Each pair can
therefore change membership only from the two endpoint
strips of total length at most \(2Q2^{b-v}\).
There are \(2^{d-1}\) pairs and at most \(2^{70}\)
preimages per first corner. This charges at most
\(Q2^{-u}\) starts per interval in the fiber.
For a short cycle charge all \(2^d\) corners by
multiplicity and its whole size, at most \(2^{d+70}Q\)
starts over the full table, below or equal to
\(q2^{-u}\) by (2). Thus
\[
                \boxed{|\mathcal S|\le q(d2^{-w}+M2^{-u})}. \tag{4}
\]
The weights can be arbitrary. A cancellation between
orders or a large coefficient costs no extra assumption.
This argument counts intervals, independent of whether
their individual supports lie inside the occupied set.

### Consequences for the search

On the [original law](prime_norm_budget.md) the accepted
target given a cohort is uniform on \(n>q/2\) positions.
For the event of a prime in a cohort admitting such a
complete table, multiply the right side of (4) by
\(12l/q\). This holds even if use of a table is decided
after seeing the target, since the existence of a full
table with this capacity is a property of the cohort.
There is no GRH assumption in (1) or (4). Neither proof
charges the construction of the auxiliary displacements
as a feasible algorithm. They are witnesses in an upper
bound.

| Groups | Orders at \(u=53,w=64\) | Orders at \(u=176,w=160\) | Excluded exponent for one order per group |
| ---: | ---: | ---: | ---: |
| 2 | 419,134 | 286,262 | 55,535,022 |
| 10 | 666,680 | 580,900 | 55,533,894 |
| 17 | 709,835 | 649,740 | 55,532,907 |
| 192 | 774,912 | 768,000 | 55,508,232 |

The first numerical column at \(M=95662144\) gives
a six-read probability below .267277. The second
contradicts the lower bound on occupied positions
for an exact count at that capacity. In the last column
choose \(m=1,\ w=64,\ u=h-2b-d-70-64\). With at most
\(2^{u-26}\) intervals the six-read upper is below
.375. The listed exponent is \(u-26\). These numbers
bound complete-table methods using the given orders.
A one-index method or implicit joint evaluation can
have a different cost.

### Refinement before replaying the CRT map

Retain part of the original residue at each forced
corner. Replace the constant \(p_z\) in (3) by
\(p_z\phi_z(Z_j)\), with \(\phi_z(x)\) the residue
modulo \(p_z\) except that zero is sent to one.
Check all local residues at 5, 11 and 17, and repeat
the entire two-order fiber. Require that at a subset
of size \(z\) the preimage cap improves to \(2p_z\),
that all other components remain bijective and that
the full endpoint charge still holds. Keep \(d=192\),
\(v=13755\), 4,036 orders per group and \(M=95662144\).
Take \(w=128\) and \(u=87\), and test whether the
result falls below \(2^{-35}\).

### Retaining the residue works

At a corner of size \(s\), the component at \(p=p_z\)
now has output
\[
       (1-s/z)Z_j+(s/z)p\phi_z(Z_j)\bmod p^2 .
\]
For \(s\ne z\) the output modulo \(p\) fixes the
input modulo \(p\), since \(1-s/z\) is a unit.
This fixes the second summand and the full input
then follows modulo \(p^2\). For \(s=z\) every
image is divisible by \(p\) exactly once and
has at most \(2p\) preimages, as only residues
zero and one collide under \(\phi_z\). Thus
each corner has fewer than \(2^{36}\) possible
starts. The CRT modulus still uses \(b=70d\) bits.
Replace the separate 70 in (2) and in the
short-cycle charge by 36. Formula (4) follows
with \(v=b+d+36+u\).

The [replay](prime_norm_merge_corners.py) checked
1,305 local residues. In the two-order example all
3,260 interior indices agreed, including all 444
parity hits. The largest numbers of integer preimages
of the four corners changed from \(1,25,9,44\)
to \(1,10,4,9\). Both versions had 1,855 intervals
and 3,848 changed edges. In the separate CRT
panel the initial construction forced all 12,684
nonempty corners. Using just the first power lost
the valuation-one guarantee in 1,994 cases. The
8,266 duplicate integer images on the exhaustive
panels show why charging preimages matters.

At \(d=192,\ m=4036,\ v=13755,\ w=128,\ u=87\),
the group size passes \(mv+70d+w\le h\).
Allowing **774,912 orders** with **95,662,144
pieces** in all, the six-read probability of a prime
in a cohort with this complete additive representation
is at most
\[
 12l\left(192\,2^{-128}+95662144\,2^{-87}\right)
       <1.556\cdot10^{-11}<2^{-35}.
\]
The piece count is an illustrative comparison with
the [tree query cap](prime_norm_budget.md). A tree
request need not correspond to one interval. These
are bounds for complete representations, even with
free preprocessing and free access to every piece.

### Earlier random shifts as a check

The [first replay](prime_norm_merge_xor.py) also
prices the weaker random construction. For one order
per group choose the difference of two multiples in
the same one of \(2^a\) parameter boxes, among
multiples zero through \(2^a\) of the forward slope.
The resulting parameter move is at most \(2^a\)
and the signed label move in high units is at most
\(Q2^{-a}\). Multiply independently in each group
by a uniform integer from 1 through \(2^b\).
Trim both edges by \(dq2^{b-a}\) each and charge
\(2^{d-1}\) pairs of endpoint strips per interval,
with width at most \(2^{a+b}\) in high units.
A short cycle can instead pay for every corner.

Given an interior prime start and all but one active
multiplier, the remaining labels form an ordinary
progression. Its step has totient ratio below 34.
Use the Mertens upper product through \(2^{27}\)
and allow \(h/27\) additional prime factors above
that threshold from the signed high displacement.
The step is smaller than each physical label.
A nonunit residue therefore gives no prime. The
[interval Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
on \(2^b\) consecutive terms otherwise bounds a
prime at this corner by \(68/(b\log 2)\). Thus at
least a fraction
\(\alpha=1-68(2^d-1)/(b\log2)\) have no other prime.

A composite odd mark has form \(p t^2\) with
\(t>2^{21}\) coprime to 210 by the
[norm count](prime_norm_budget.md) and wheel.
Write \(K_0=2^{166096820}\). For a fixed
\(t\le2^{128}\) the prime quotient runs on step
\(m\) over at most \(K_0/t^2+1\) consecutive
positions. Extend to the ceiling of \(K_0/t^2\).
Brun–Titchmarsh gives at most
\(58(K_0/t^2+1)/115000000\) choices. Summing
\(t^{-2}\) costs at most \(48/2^{42}+48/(210\cdot2^{21})\)
by blocks of 210. The remaining larger squares
cost at most \(K_0\,2^{-128}+2^k\) choices by
direct counting, \(k=166096420\). After multiplying
by \(l/(.803K_0)\) this gives fewer than
\(\epsilon=1.5\cdot10^{-7}\) expected extras per
accepted read. For fixed multipliers a corner is
a translation on each fiber, so each extra has at
most one interior preimage per corner. This uses
the original law averaged over cohorts.

Consequently the six-read upper for the random
argument is
\[
 \frac{6l(4d\,2^{b-a}+M2^{d+1+a+b-h})
                 +6(2^d-1)\epsilon}{\alpha}.
\]
The tested exponents of \(M\) giving results below
one half were 55,532,365, 55,533,771, 55,142,083,
30,369,469 and 5,203,643 at respectively
\(d=1,2,10,16,17\). The common random shift with
100 multiplier bits and 159 approximation bits
(one fewer than the initial plan, using the
strict common-box inequality) also
gave a .440402 upper for 349,278 orders at the
illustrative cap. The deterministic calculation
avoids this loss to extra marks and does not need
a prime-density assumption.


