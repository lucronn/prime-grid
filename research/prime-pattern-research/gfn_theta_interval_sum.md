# Ordinary parity over a raw interval of shift-48 bases

## Protocol before the checks · December 21, 2026

Combine one [ordinary circle bit](gfn_theta_sparse_gate.md#a-screen-charged-only-on-parity-positives)
per D into a single coefficient. The same odd and even square
series can serve the whole raw interval. Test a dyadic cyclic
fold of this particular product, since high cancellation at
one would reduce its span. Compare to the [quadratic
interval law](prime_norm_cyclic_order.md#exact-valuation-of-a-clipped-unary)
and [dyadic isometries](prime_norm_block_descent.md#exactly-which-separable-masks-reduce-twice).

* Write \(J(D)=(D^{2^e}-1)/2^{e+2}\) with \(D\) odd.
  Predict the order at one of the sum of \(z^{J(D)}\)
  for consecutive \(D=D_0+6i\) by a formula using only
  both endpoints. On all odd starts through 65 and
  lengths 1 through 32, use e equal to one and two,
  reserving three and 22 for transfer. Compare with an
  independent truncated Pascal expansion. Count errors
  on discarding the center. Require the dependence on e
  to disappear after normalization.
* Next use a geometric trace over a binary extension of
  degree b, with nonzero amplitude and base of order
  larger than the sample length, with distinct minimal
  polynomials for the base and its inverse. For one arm
  of length at least \(6b\) predict order below \(q/2\)
  at the least dyadic \(q\ge8b\). For both arms together
  in natural order, starting with either step four or
  two, predict order below \(q/2\) at the least dyadic
  \(q\ge64b\), for at least \(16b\) sites and base order
  also above \(2q\). Test both forms at b equal to 12,
  e equal to 2 and 22, with short and long lengths on
  both sides of wraps, including odd sizes. Read all
  b linear projections as a vector. Require rank b at
  the claimed precision, and verify the folded reflection
  against independent modular powers. Include a failure
  for insufficient order and a failure of equal geometric
  weights without the field projection. No label fitting.
* Check the exact cyclic product of odd squares, even
  squares and the negative index mask on miniature raw
  intervals with exponents two and four. Keep the upper
  endpoint even when it is a power of two. Compare against
  direct integer-square counts at every real index.
  Verify both the predicted order and the guarded answer
  at residue zero. Require an incorrect answer on a
  shorter, fully cancelled cycle. Reject any asserted
  identity on a discrepancy. Price the literal cyclic
  span at the physical height and give zero speed credit
  unless all setup, extraction, proof and replay fit.
  Use one low-priority thread and no physical labels.

### Physical mask check before the second run

The small fields passed. At the exact raw endpoints check
the normalized unweighted order for the **union** and the
rank profile of the first 1,024 Hasse coefficients for the
interleaved projection at the residue of x modulo
\(x^{32}+x^{22}+x^2+x+1\). Require a full-order group
test, all 32 independent projections seen by coefficient
1,023, the unweighted order strictly above the separate
arm orders of 16, and matching aggregate weight at order
zero by direct exponentiation. Compare geometric blocking
with a direct finite sum on a shorter endpoint clip. Check
the 1,024-slot result against the reduction of 2,048 slots.
This only uses small modular powers and the candidate mask.

### Adversarial check at the actual index before the last run

An almost full translation rank alone leaves room for a
shortcut at residue zero. Seek a deterministic ordinary
zero in each of the 4,096 normalized J classes. In class j
take \(D=2468413345+12(j+4096k)\) for \(0\le k<1024\),
skipping multiples of five. Stop at the first exact
first-power divisor \(p=167772161\) per class, using
separate powers modulo p and its square. Require trial
division to prove p prime, every D to be in the raw
interval, all normalized addresses distinct, and the
cofactor nonsquare by reduction modulo five. Reject the
claim if even one class is missing. Analyze whether
a fixed short dyadic cycle could reproduce all random
weighted answers in the presence of a true hit. Do not
use any hypothetical physical prime as measured evidence.

## One coefficient for the whole interval

Put \(e=22,\ h=100663296,\ X_D=2^hD^{2^{e-1}}\),
\(N_D=X_D^2+1\), and \(X=\max_D X_D\). Between the
[raw endpoints](gfn_clipped.py) \(77137917\cdot32\)
and \(90999999\cdot32\), the integers coprime to six are
the interleaving of two progressions starting at
2,468,413,345 and 2,468,413,349. Each has 73,931,104
members. Allow any binary weights \(w_D\). In the dyadic
cyclic ring of length \(R>2X^2\) let
\[
 P=\left(\sum_{1\le b<X,\ b\ {\rm odd}}z^{b^2}\right)
   \left(\sum_{2\le a\le X,\ a\ {\rm even}}z^{a^2}\right)
   \sum_D w_D z^{-N_D}.
\]
Then \([z^0]P=\sum_D w_D O_D\) exactly, since every
difference has absolute value below R. This uses the
actual unshifted square indices for the whole interval.
A positive hit can be located by bisecting an odd sum.
The search still needs an efficient first scalar read.

Write v for order at \(z=1\), first on Laurent polynomials.
With \(V=v(\sum_D w_D z^{J(D)})\),
\[
 v(P)=3\cdot 2^{h+2}-40+2^{2h+e+2}V,\qquad h\ge5.
\]
In a ring of dyadic length R cap the answer at R.
The mask identity follows by Frobenius and inversion.
The first square sum has order \(8(2^{h-1}-1)\), using
\((2j+1)^2=1+8j(j+1)/2\) and the triangular prefix
law. For the squares \(1,\ldots,m\) of consecutive
positive roots with \(\nu_2(m)=t\), their order is zero
for t zero, one for t one by the odd first derivative,
then \(4,16\) for t two and three. In fact the odd-root
part has order \(8(2^{t-1}-1)\) for \(t\ge1\), and the
even-root part has four times the preceding order.
For \(t\ge2\) these differ, with the odd-root part
smaller from t four onwards. Taking \(m=X/2\) and
multiplying that order by four proves the formula.

## Unweighted endpoints and trace weights

For any \(e\ge1\), the map \(u=(D^2-1)/8\mapsto J(D)\)
is a dyadic isometry, by factoring the difference of
successive squares of two numbers one modulo eight.
Explicitly the map is
\(((1+8u)^{2^{e-1}}-1)/2^{e+2}\). It preserves the first
nonzero Hasse coefficient of any binary subset. Each output
bit equals the corresponding input bit plus a function of
lower bits. Lucas' theorem writes the Hasse term at index i
as the product of bits at the one positions of i. Changing
coordinates preserves it up to terms of smaller index.
On \(D=D_0+6j\) the initial u changes by
\((9j^2+3D_0j)/2\). Hence the earlier quadratic interval
law gives for \(0\le j<n\) with all weights one
\[
 V=\frac{\operatorname{low}(n)
       +\operatorname{low}(D_0+3n-3)}{2}-1,\qquad
 \operatorname{low}(a)=2^{\nu_2(a)} .
\]
This is 16 for each physical arm separately. Their union
has **V equal to 48** by the small fold below.

For trace weights take \(\alpha\ne0\),
\(w_i=\operatorname{Tr}(\alpha\beta^i)\) in
\(\mathbb F_{2^b}\), with \(\beta\) of degree b and
distinct minimal polynomial from its inverse. Index i
starts at zero and counts the positions in natural order.
Let m be the number of positions. Assume the order of
\(\beta\) exceeds m. For any dyadic q the normalized
addresses of \(D_0+6j\) and \(D_0+6k\) agree modulo
\(q/2\) exactly when
\[
       k=j\quad\text{or}\quad k=-D_0/3-j\bmod q .
\]
Indeed \(2(u_j-u_k)=3(j-k)(D_0+3(j+k))\), and the
last two factors have opposite parity. The reflection
has no fixed point and the q phases give \(q/2\)
address pairs. Thus \(V\ge q/2\) would require the
weight sums in reflected phases to agree everywhere.

**One arm.** For \(m\ge6b,\ q\ge8b\) one has
\(V<q/2\). Fold by j modulo q. In each of the two
consecutive ranges on either side of \(m\bmod q\) the
weight sum at j equals
\(\operatorname{Tr}(A\beta^j)\), with A given by
\(\alpha\) times a geometric sum of ratio \(\beta^q\).
This is nonzero as a field amplitude whenever the range
receives at least one copy. Reflection gives at most
four ranges on the circle after including the cuts at
zero and its reflected boundary. If \(m\ge q\) some
range has at least \(2b\) consecutive phases, with
nonzero forward amplitude. For \(m<q\) the active
interval of length m has at most two interior reflected
cuts and therefore also contains such a range.

On this range agreement would give \(2b\) consecutive
zeros of \(\operatorname{Tr}(A\beta^j+B\beta^{-j})\).
The \(2b\) distinct conjugate bases give an invertible
Vandermonde matrix. They force \(A=B=0\), a contradiction.
Use linear intervals with a boundary at zero throughout
to avoid an uncharged change of phase at wraparound.

**Interleaved arms.** For \(m\ge16b,\ q\ge64b\) and
order of \(\beta\) also above \(2q\), again \(V<q/2\).
The second start is \(D_0+\delta\) with \(\delta=2,4\).
It maps into the same phases with offset
\(\kappa=\delta/6\bmod q\) after cancelling two.
Its shorter circular distance to zero is at most
\((q+2)/3\), since \(3\kappa\equiv1,2\bmod q\).
Each arm visits the phases in order starting from its
own offset. Its amplitude depends on the number of visits
and its starting phase. More explicitly, put
\(C_a=\sum_{i=0}^{a-1}\beta^{2qi}\), and let r and s
be the first and second visit counts at phase j. The
forward amplitude multiplying \(\beta^{2j}\) is
\[
  \alpha\left(C_r+
    \beta^{1-2\kappa+2q[j<\kappa]}C_s\right).
\]
There are at most four phase cuts, namely the two
starts and two ends. With the reflected cuts this
gives at most eight ranges. An occupied phase with one
arm absent has nonzero amplitude. The same holds
when the two counts agree and are positive, since
the offset exponent is odd with absolute value below
\(2q\), and every nonempty geometric sum here is nonzero.

If each arm has at least q entries, equalize their
lengths by first removing the possible extra entry of
the first arm. The phase counts then differ only on
the symmetric difference of two circular arcs of the
same length displaced by \(\kappa\). This contains at
most \(2(q+2)/3\) phases. Restoring one entry adds
at most one more difference. Thus at least
\((q-7)/3\) phases have nonzero amplitude. If the
shorter arm has length below q, each arm visits each
phase at most once. The union size is at least
\(\min(m,\lfloor q/3\rfloor-1)\) since the two starts
are at least \((q-2)/3\) apart in either direction.
In each case there are more than \(8(2b-1)\) phases of
nonzero amplitude. A run of length \(2b\) now contradicts
the same Vandermonde argument for \(\beta^2\), which
has the same conjugate orbit as \(\beta\).

For \(b=32\) and \(m\ge512\) the result gives \(V<1024\)
even for the combined progression. Order above
\(\max(m,65537)\) suffices for all the field conditions.
A proper subfield has at most \(2^{16}\) elements.
An inverse on the same full orbit would be the conjugate
at step 16, forcing order dividing \(2^{16}+1\).

## A discrepancy at the requested coordinate

For the raw interval, a fixed short fold fails as a
general substitute even when only the coefficient at
zero matters. The [checker](gfn_theta_interval_sum.py)
found **4,096 forced ordinary zeros**, one per class
of \(J(D)\bmod4096\). The candidates lie between
2,468,415,661 and 2,492,756,137. Trial division proves
\(p=167772161\) prime. The two modular powers verify
\(p\mid N_D,\ p^2\nmid N_D\) at each witness. Since
five does not divide D, \(N_D/p\equiv2\bmod5\), a
nonsquare. The divisor count of the cofactor is even
and \(\tau(N_D)=2\tau(N_D/p)\), giving ordinary zero.
These are exact composite controls outside the screened
survivor list. No claim on its unknown labels is needed.

In any common dyadic cycle through
\(2^{2h+e+2+12}=2^{201326628}\), candidates in one
such class have identical folded addresses. If even
one true prime is present, its ordinary one cannot
coexist with the forced zero at the same address in
any single table of these folded coefficients. Fix the
fold, upper square cutoffs and table before choosing
the weights. The discrepancy vector is nonempty, so
as a polynomial in the interleaved position it has at
most 147,862,207 roots. At a uniform field point in
\(\mathbb F_{2^{32}}\) followed by three independent
uniform linear projections, at least one requested
aggregate answer is wrong with probability at least
\[
 \left(1-\frac{147862207}{2^{32}}\right)(1-2^{-3})
 =0.84487650377559\ldots .
\]
This uses the full field law, independently of the
high-order condition for the separate span bound. It
concerns fixed shared cyclic lookups. It gives no
lower bound for a reader that corrects aliases, changes
its cutoffs with the query or evaluates a single scalar
by a different identity. A wrong projected bit need
not imply a failed discovery after adaptive decoding.

## Checks and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_theta_interval_sum.py
~~~

* All 4,224 unweighted orders matched. Omitting the
  center failed 357 of 1,056 tests at each exponent.
  All 144 small-field tests had full rank twelve.
  Replacing the base by one of order 35 over a clip
  of \(35q\) entries gave zero rank, even though
  the two minimal polynomials remain distinct and of
  degree twelve. Equal weights on \(2q\) sites also
  gave zero rank. The 169 guarded products matched
  direct counts, with 84 positive answers and 68
  positives lost on shorter fully cancelled cycles.
* In the physical interval the two arm powers add
  with exponents \(2j,2j+1\) in the field. Each phase
  sum costs a geometric progression of ratio
  \(\beta^{2q}\), shared by all phases. The two
  precisions agreed and a 4,571-pair subinterval
  agreed with direct expansion. The checker proves
  the residue of x has order \(2^{32}-1\) by testing
  all five prime divisors of the group size. This
  also proves the quotient a field, since every
  nonzero residue is a unit. For this fixed base the
  first 32 Hasse rows at the raw endpoints are
  independent. Every nonzero projection thus has
  \(V\le31\). The exact witness scan needed 161,505
  primary probes and reached at most \(k=495\).
* The three Apple M4 runs used .23, .28 and .37
  CPU seconds, .24, .29 and .39 elapsed seconds,
  peak 19,415,040 bytes. No GPU, cloud, label fitting
  or target-size primality work. A separate proof review
  checked the normalization, phase reflection, cut counts,
  and first-power witness implication. The alternate
  [signed-coordinate reader](gfn_theta_tensor_order.md#exact-order-in-polynomial-work)
  reproduced the order 48 for unit weights.

With \(R=2^{333192840}\) the guarded cyclic span is
\(R-v(P)\), since all shifts generate the ideal of
\((1+z)^{v(P)}\). Even the general bound \(V<1024\)
leaves more than \(R-2^{201326626}\) binary positions.
A literal table exceeds the [annual allowance](gfn_theta_sparse_gate.md#tail-and-physical-allowance)
with setup, one deterministic proof, retries and
independent replay by many orders of magnitude. No
campaign speedup is credited, 0% saved and 1.0000×.
The projected conventional 50% cost remains
[112,729.032848 T4-years](gfn_wave_prefix_law.md)
under its own assumptions. A decisive next test is an
alias correction for the shared scalar using actual
square cutoffs, with its price charged across every
needed turn of the folded product.
