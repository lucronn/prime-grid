# Compressing the address and height together on the original wheel

## Protocol · 2026-12-19

After the first spacing census, replace the
common multiplier on the discarded bits by a
separate CRT shift for each label. Try to eliminate
over 3,200 low bits **in total** from the two
matching exponents in the [whole-row request](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
Permit simultaneous perturbations of height and
address and apply both residue field maps at
each split wheel prime where \(-3\) is a nonsquare.
Require exact equivalence before any cancellation
at each node. No extra candidate rows, altered
prime density or hypotheses about distribution
of unmatched endpoints. Prove an upper on the
number of bits that this form of local obstruction
can ever remove.

Use constant-weight labels on the two components
of every eligible prime above 512. Protect a
one-prime discrepancy by two checksums encoded
on the remaining primes above 17. Check counts,
a deterministic construction without a table
of all labels, the two component equations and
the worst product required to distinguish padded
indices. Exercise low, high, interior and adjacent
labels using combinatorial ranking and independent
residue checks. Include the same-prime double
swap, the effect of deleting the checksums and
both signs of a small directed difference.

Check the full compressed equality on physical
miniatures where all terms can be enumerated.
Use a smaller wheel containing split primes
\(17,23\) and \(q=2\). Seek a single discarded bit
with short shifts by exhaustive search on a fixed
small rectangle. Check each selected row's entire
tree against integer coefficients before reduction.
Try wrong signs and unprotected maps. If a whole
shell is too large for enumeration, use exact
height joins indexed by the other factor and
verify every reported match individually. Measure
the bits, operations and preprocessing needed to
evaluate the new input maps. Charge the cost of
locating the contributing heights before treating
compression as a time saving. No production
expansion, cloud work or large prime tests.

## Refinement after testing the matching rule

The count supports 3,235 deleted bits via exact
constant-weight unranking. Try an alternative
height-only version where the input can be read
one digit at a time. Use blocks of data bits and
append a constant-weight checksum of the weight
and the sum of occupied positions modulo block
length. Require two distinct protective primes
for each directed mismatch. Test groups of 1,
8, 32, 128 and 1,592 input bits allocated to
one sign at a time. Price both the number of
distinct syndrome states and binary coefficient
sections, including intermediate levels and both
input factors. Seek more than 3,000 dropped bits
with fewer than one billion branch transitions
per factor.

On short series with both positive and negative
height and address indices compare a direct map
to the staged recurrence, merging equal records
over the binary field. Include several block
sizes, residual high digits, an intentionally
incorrect carry shift and omission of block-end
corrections. Check the rank on all tag monomials
of a short example. Prove or reject the idea that
the compressed coefficient can be obtained from
a small number of fixed coefficient sections
followed by separate monomial offsets. Price the
input cost left inside each section.

## An exact joint compression of 3,235 bits

Put \(Y=y/2-1,\ b=(x_0-1)/4,\ J=R'/4=MP\)
as in the [404-call schedule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
An ordered pair of input terms has two pairs of
coordinates to match:
\[
        (n,e),\qquad (Y-3m,\ b+3f).
\]
The first coordinates must be equal, the second
must have difference \(iJ\), with \(i\) in the
requested signed class. Truncate at \(0\le n\le Y\)
and \(0\le 3m\le Y\) before any changes. Those
cuts preserve every actual contribution. We keep
all multiplicities throughout this argument.

Choose arbitrary \(B_h,B_x\) powers of two with
\(B_h B_x=2^{3235}\), including either one equal
to one. A label is the pair
\(r=(l\bmod B_h,z\bmod B_x)\) of a term \((l,z)\).
For every label choose integer shifts \(T_r,S_r\)
which reduce to its two residues. In **both** lists
replace each pair by
\[
 \boxed{\displaystyle
        \left((l-T_r)/B_h,\ (z-S_r)/B_x\right).}                \tag{1}
\]
Compare the new heights for equality and the new
addresses at the original slot class with stride
\(J/B_x\). The construction below preserves every
match and produces no additional matches. All
the same maps serve the root and its descendants.
They depend on the sampled row. In particular the
unadjusted right height and address include \(Y,b\).

For different labels \(r,s\) an apparent match
would give an original integer pair at
\[
       y'=y+2(T_r-T_s),\qquad
       x'=x_0+iR'+4(S_r-S_s).                                  \tag{2}
\]
Its [square identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsections.md)
holds without any wheel assumption on \(x',y'\).
For \(p=17,23\bmod24\), choose \(\rho^2=2\bmod p^2\).
The two real components at \(p\) have the property
\[
      p\mid x'\pm\rho y'\quad\Longrightarrow\quad
      p^2\mid x'\pm\rho y' .                                    \tag{3}
\]
Indeed \(u^2+3v^2=0\bmod p\) forces both coordinates
zero modulo \(p\), since \(-3\) is a nonsquare.
Also \(2(1\pm\rho)\) is a unit. This implication
is valid even if the shifted height is divisible
by three.

### The two component equations

Assign a bit \(w_{p,\pm}(r)\) to each used wheel
component. In addition to the two low congruences
in (1), impose
\[
 4S_r\pm 2\rho T_r \equiv
             (-x_0-2qR'\mp\rho y)w_{p,\pm}(r)\pmod{p^2}.
                                                                    \tag{4}
\]
The simultaneous solution for given right sides
\(d_+,d_-\) is \((d_++d_-)/8\) for the address and
\((d_+-d_-)/(4\rho)\) for the height. All divisions
are by units. CRT then gives the shifts. The
nonzero coefficients multiplying the bits are
units at \(p\) by the original wheel test.

For a directed discrepancy \(w_{p,\pm}(r)=1\),
\(w_{p,\pm}(s)=0\), substitution into (2) gives
\(x'\pm\rho y'=(i-2q)R'\bmod p^2\). As \(p\parallel R'\),
(3) requires \(i=2q\bmod p\). It suffices that
the **distinct** primes with a positive discrepancy
have product above \(4q\) for every ordered \(r\ne s\).
Then no padded index survives.

The prime squares used below have product of bit
length 47,284. Nonnegative CRT representatives
have at most 50,519 bits in either coordinate.
At the actual scale these corrections are smaller
than \(R'/1024\) even after multiplication by four.
The positive raw radii imply \(|x'|<\sqrt2 y'\),
so (2) implies \(-2q\le i<2q\), also for cyclic
matching. For example
\(|i|R'<\sqrt2(T'+R'/1024)+R'+R'/1024<2T'\).
There is no alias from an index outside the padded
range. Equal labels cancel both shifts and give
exactly the original match. This proves (1) once
the directed discrepancy property is established.

### Labels and checksums

There are 1,621 eligible primes above 512. Assign
their two signs the positions \(0,\ldots,3241\)
in increasing prime order, positive sign first.
Encode the labels as distinct 1,621-subsets of
these positions in lexicographic word order.
This is possible because
\[
           \left\lfloor\log_2\binom{3242}{1621}\right\rfloor
                         =3235 .
\]
One does not tabulate all these words. Starting
with the binomial count, the fraction of words
having a zero next is the number of zeros remaining
divided by the remaining length. Updating the count
and rank takes at most 3,242 multiply/divide steps
by small integers per label.

Two different words have at least one positive
difference and as many negative ones. If positive
differences occur at two distinct large primes
the product already exceeds \(4q=262144\).
Otherwise there are only one or two positive
differences, since each prime has two components.
Over the prime field of order 4,099 take two
checksums, the sum of the selected indices and
the sum of their squares. At least one differs:
a single exchange changes the first, and for
a double exchange the two sums would determine
the same unordered pair by their elementary
symmetric functions. The swapped sets are disjoint.

Use the 23 eligible primes strictly between 17
and 512. Store each checksum on its own sign
as an 11-subset of these 23 positions, with
index sum zero modulo 23. There are
\(\binom{23}{11}/23=58786\) choices, by cyclic
translation. Two unequal such words have at least
two positive differences since one exchange
would change the index sum. Thus in the one-large-
prime case, at least two distinct smaller primes
supplement it. The product exceeds
\(512\cdot23\cdot41>4q\). Both orders of comparison
are protected. The unused prime 17 can be ignored.
These shifts are prescribed by visible input data
and apply before summing the theta terms.

## A limitation of this local certificate

Suppose a set of labels with arbitrary shifts uses
at least two distinct primes among the 1,645
available for each directed mismatch. At a
protecting component the difference of the two
shift coordinates \(4S\pm2\rho T\bmod p\) must
equal \(-x_0\mp\rho y\bmod p\). This necessary
condition applies to the preceding certificate,
even without imposing the same exceptional
index. In this class at most **3,287 whole bits**
can be removed.

Delete any one prime. For a remaining component
\(j=(p,\pm)\) put
\(z_{rj}=\zeta_p^{4S_r\pm2\rho T_r}\) and
\(c_j=\zeta_p^{-x_0\mp\rho y}\) for a primitive
complex \(p\)-th root. The matrix
\(z_{rj}-c_j z_{sj}\) has rank at most two.
The entrywise product over \(n=3288\) components
is diagonal with all diagonal entries nonzero,
since \(c_j\ne1\) and some discrepancy survives
deletion on every ordered distinct pair. Expanding
the product into rank-one terms gives a label
count at most \(2^n\).

Equality is impossible. Divide each row by the
product of its \(z_{rj}\). With
\(V_{r,U}=\prod_{j\in U}z_{rj}\),
\(d_U=\prod_{j\in U}(-c_j)\) and
\(C=\prod_j(1-c_j)\), the identity is
\[
                  \overline V\operatorname{diag}(d_U)V^t=C I.
\]
At equality \(V\) is square and invertible, so
\(V^t\overline V=C\operatorname{diag}(d_U)^{-1}\).
Every diagonal entry on the left is the label
count. Comparing the empty set to a singleton
would force some \(c_j=-1\), impossible for odd
order. This proves the bit bound. It does not
constrain other tests on the pair, or a certificate
using just one prime on some mismatches.

## A shared recurrence for the height-only map

For a second construction use \(B_x=1,\ B_h=2^b\)
and the two signs independently on the large
primes. Divide the input bits into blocks of \(k\).
For each block transmit the \(k\) bits directly.
Append a word encoding the weight \(c\) and the
sum of their selected positions modulo \(k\).
Use \(n\) extra positions of one sign, where
\(n\) is odd and
\(\binom n{(n-1)/2}/n\ge k(k+1)\). Choose the
first \(k(k+1)\) words of this constant weight
with position sum zero modulo \(n\). These words
exist by cyclic translation since their weight
is coprime to \(n\). If either statistic changes,
the guard words have at least two positive
differences. If both are equal then unequal data
words have at least two positive differences,
since one exchange would change the second
statistic. Each block uses a single sign and
distinct large primes, so any differing block
suffices. Primes can be reused for the opposite
sign in a different block.

By linearity of (4), precompute shifts separately
for each data bit and each guard bit. For data
bit \(t\) take \(T_t=2^t+2^b a_t\) and address
shift \(S_t\). For guards omit the \(2^t\).
The total shift is the sum over chosen bits. The
added size from summing at most 3,242 representatives
is under 12 bits, harmless for the padded index
proof. With \(\Lambda_\epsilon\) the operation
retaining \(U\)-exponents \(l=2j+\epsilon\) and
replacing them by \(j\), apply the two transitions
\[
     F\longmapsto
     U^{-\epsilon 2^{b-t-1}a_t}V^{-\epsilon S_t}
                                \Lambda_\epsilon F
\]
to the current Laurent series. Accumulate in
states indexed by the weight and sum residue
of the current block. At its boundary, apply
the selected guards' combined monomial with
the same remaining power of two in the height,
then merge and reset. All shifts at earlier
stages are multiples of the still unprocessed
binary period. Thus the low bits are read in
the original order, and after all sections the
height is \(\lfloor l/2^b\rfloor-\sum a_t\)
including the guards. This proves the recurrence
also for negative Laurent coordinates.

For a prefix of \(j\) bits and weight \(c\),
the unreduced index sums fill a consecutive
interval of length \(1+c(j-c)\), by moving the
ones one step at a time. The number of states
at that level is
\(\sum_{c=0}^j\min(k,1+c(j-c))\). Count two
section and shift transitions per state before
the last level, plus one combined correction
per final state. The following are whole-series
operations for **one** factor.

| Data per block | Guards | Blocks | Removed bits | Peak states | Transitions and final corrections |
|---:|---:|---:|---:|---:|---:|
| 1 | 5 | 540 | 540 | 2 | 2,160 |
| 8 | 13 | 154 | 1,232 | 58 | 52,668 |
| 32 | 17 | 66 | 2,112 | 994 | 1,841,136 |
| 128 | 21 | 20 | 2,560 | 16,258 | 39,848,040 |
| 380 | 25 | 8 | 3,040 | 144,022 | 430,253,456 |
| 512 | 27 | 6 | 3,072 | 261,634 | 792,945,204 |
| 1,592 | 29 | 2 | 3,184 | 2,532,874 | 8,024,037,516 |

This count presumes all guard corrections are
available. They can be generated by unranking
the constant-sum subsets with a recurrence on
remaining length, weight and sum modulo \(n\),
then adding their precomputed monomials. The
\(k=512\) row alone entails up to 1,585,890,408
whole-series transitions for both factors at
a root before coefficient extraction. Reusing
them on descendants requires retaining a suitable
representation.

The compact recurrence need not give a small sum
of individual masked scalar filters. In the
height-only case optionally prescribe
\(S_r=r\bmod 2^b\) as an additional CRT condition,
which is free of conflicts with the odd moduli.
This can also be done on the data and guard
basis. Then the images of \(U^r,\ 0\le r<2^b\)
are distinct monomials by their address residues.
The corresponding linear map has rank \(2^b\)
on these inputs. A decomposition on these inputs
into fixed output monomials with scalar linear
weights needs at least that many terms. The
recurrence instead composes shifts and sections.

## Checks and consequences

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcode.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelroute.py
~~~

The [code replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcode.py) checked
six label ranks independently by reflected
combinatorial ranking, plus a double exchange for
which the first checksum agrees. All 56 directed
comparisons passed the prime product requirement.
The 19,728 local solves covered both bits at
each prime and three synthetic wheel-unit inputs.

For an integer replay use \(M=17\cdot23,\ k=6,
q=2,\ d=5\). One prime already exceeds the full
eight-slot range. For a one-bit label use its
two signs with opposite directions. The shifts
for label zero are zero. For label one use
\(S=-\rho y/4,\ T=-(x_0+2qR')/(2\rho)\bmod p^2\);
choose the parity of the coordinate being compressed
to be odd, taking centered representatives. The
replay checked the resulting height and address
bounds. Eight starts at four heights yielded 15
integer hits. For each prime and each choice of
compressed coordinate the integer multiplicities
agreed at every leaf, hence all 480 tree nodes.
Negating just the height shift changed 18 of the
32 trees. Plain deletion without the CRT protection
changed 24.

The [section replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelroute.py) used
small blocks with additive synthetic shifts,
including signed Laurent indices. It checked
65,590 directed discrepancies and matched all
2,624 terms of the direct input tests. An incorrect
remaining power of two and omitted checksum
corrections each changed all ten comparisons.
The separate short tag tests had combined rank
656. The two programs used 1.99 and .20 M4 CPU
seconds, 2.30 summed wall and 31,326,208 bytes
peak RSS. Prime-researchers independently checked
the simultaneous equations and rank bound and
derived the block recurrence.

There is a dimension reduction in the formal
coefficient problem. Explicitly generating the
original inputs still visits exponentially many
terms, and a whole-series transition has no
measured constant cost. The [404-call price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
must include both input changes, any guard tables,
all coefficient sections, multiplication and the
last address test. No speed factor or additional
discovery probability is credited.
