# How much precomputed algebraic data can predict rotated signs?

## Protocol · December 21, 2026

A full [affine rank on one prime](gfn_lift_rotations.md)
allows a nonlinear restriction. For the pure root x of order
\(F=An\), enlarge the [comparison-prime model](gfn_lift_rank.md)
to all signs of \(1-x^u\) together. Grant any finite list
of labelled Frobenius actions of fixed polynomials over
\(\mathbb Q(\zeta_A)\), each of degree at most D, plus the
earlier abelian information and odd side data. Give the rule
the literal three orientation, allowing adaptive queries
and nonlinear postprocessing. Test a sharp threshold for
all joint information these data can give. The algebraic
experiment fixes A, n and D before varying the rational
prime. Coefficients using the sought prime's short integer
base can carry extra information.

* Predict that \(k=\min(n,2^{\lfloor\log_2 D\rfloor-1})\),
\(D\ge2\), is the exact width of the recoverable folds on
all \(A/4\) odd residue classes up to inversion. Prove
the upper bound using the permutation action on pairs
rather than the natural degree of a Sylow subgroup.
Check all joint acts of the k-step difference by direct
binary rank and test inversion, doubling and cardinality.
* For \(1\le t\le d,\ R=x^n\) and every b modulo A,
take the signs on \(1-R^b x^t\). Test the prediction that
the first d yielding a relation beyond formal doubling,
for \(k\ge2\), is \(\max(1,n/(Ak))\). Require the raw
minimum there to be \(\min(A,n/k)\), with a proof and a
direct rotation check. For k=1 control against the existing
threshold \(\lceil n/(A+1)\rceil\). Check every dyadic
A from 4 to 64, n from A to 512 and k from one to n.
For the submenus at powers of two t, compare conditional
ranks with the count of operator indices above k.
* Use \(A=8,n=4\) for a small joint coverage check.
Take the first 4,096 primes with \(p=33\bmod64,\)
\(p=2\bmod3,\ p=2\bmod5,\ p=1\bmod7\) and
\(3^{(p-1)/7}\ne1\), staying below \(2^{30}\). Require
all 256 leaf words and all 16 completions within each
of the 16 two-position fold classes. Compare every sign
to the folded leaf prediction with inversion constants
through exponent 31. Count failures when omitting those
constants. No tuning or prime-rate inference.
* Apply the degree bound to a hypothetical 1% primary
step saving and to a fixed library of degrees through
\(2^{32}\). Require separate estimates for the long
power, the sign operations and information extraction.
Use one low-priority CPU thread. No accelerator work
or target-sized test.

### All degrees after onset

An independent review suggests a stronger minimum. After
onset and for \(k\ge2\), put \(C=n/k\) and W equal to
the largest power of two through d. Test
\(\max(1,C/W)\) raw queries at **every** degree, with
a compressed and direct construction at every change.
For \(A=4,8,16\), n from A to 32 dyadic, exhaust all
nonempty subsets when \(Ad\le18\) and \(d\le n/2\).
Compare after excluding formal cancellation. Count
the subsets and minima, including the impossible prefixes.
Use the previous dyadic minimum for zero formal-leaf
sums that can occur later in the menu. Reject on any
disagreement.

## Which information is available at a given degree?

Let \(A\ge4\) and n be powers of two, \(F=An\), and
\(K=\mathbb Q(\zeta_A)\subset K_F=\mathbb Q(\zeta_F)\).
Use degree-one comparison primes p with
\(p\equiv1+F\bmod 2F\), three a nonsquare, oriented by
\(\zeta_F\mapsto x=3^{(p-1)/F}\) and \(R=x^n\).
Keep the [fixed-data conventions](gfn_lift_rank.md#how-much-galois-information-predicts-one-sign)
including compatible abelian observations over K, roots
of unity and odd side projections. Grant all the specified
actions with root labels at compatible places. All
extensions and the finite library of polynomials are fixed
before p varies. Condition only on attainable observations
of positive density, away from ramification.

Use \(1\le e<A/2\) odd. For each such e write the word
\[
 f_e(i)=[\chi_p(1-x^{e+A i})=-1],\qquad i\bmod n.
\]
The \(An/4\) positions represent every odd exponent up to
inversion. At these primes \(\chi_p(x)=-1\), so inverting
an odd power flips its bit. Even exponents fold by repeated
differences of squares. The isolated sign at \(-1\) as
the root is \(\chi_p(2)=+1\) for \(8\mid F\). The
degenerate F=4 has a fixed answer from the congruence too.
Thus every binomial observation is affine in these words.

For degree budget \(D\ge2\) put
\[
 k=\min(n,2^{\lfloor\log_2 D\rfloor-1}).
\]
Grant the k-position folds, namely the parities on each
class of i modulo k, for every e. Even after all the other
data are given, **every completion of these folds has
equal conditional density**. Moreover all folds can actually
be supplied by a library of degree at most D in this model.
Thus the most informative such library leaves
\((A/4)(n-k)\) jointly free bits. A particular incomplete
library might reveal less.

**Lower bound on the information still missing.** Take
the [iterated commutator proof](gfn_lift_rank.md#proof-by-iterated-commutators)
with every odd exponent up to inversion simultaneously.
This is valid by [joint independence of the odd leaf classes](prime_norm_window_wheel_binomialsign.md#independent-prime-signs).
The square roots adjoined to \(K_F\) have independent
sign flips. Adding the full radical of three keeps them
independent by valuation at three. The automorphism
\(\zeta_F\mapsto\zeta_F^{1+A}\) permutes each sheet e
by an n-cycle \(\sigma\), since
\(v_2((1+A)^j-1)=v_2(A)+v_2(j)\) for positive j.
Its k-th power has orbits exactly the i classes modulo k.
The k-fold commutators include the image of
\((1+\sigma)^k=1+\sigma^k\) on every sheet. This image
is precisely all changes having even parity separately
on each such orbit, by summing differences around a cycle.

Suppose \(k<n\). Each fixed polynomial has degree below
\(4k\). A Sylow two-subgroup of its symmetric group has
nilpotency class at most k. Indeed split the degree into
its binary blocks and take a product of Sylow groups on
the blocks, which has the required order by the valuation
of the factorial. A block of size \(2m\le2k\) contributes
the group of independent swaps in m pairs followed by a
Sylow two-subgroup on the m pairs. Its order has the full
two-part of \((2m)!\). This group acts faithfully by
affine maps on m binary coordinates, hence linearly in
dimension \(m+1\) using one extra homogeneous coordinate.
A finite two-group in this representation is conjugate
to an upper unitriangular group or subgroup. Repeatedly
take a fixed vector and pass to the quotient. Commutators
then give class at most m. Singleton blocks contribute
nothing. The bound holds for subgroups and the compositum
of the fixed splitting fields, including arbitrary abelian
data over K.

Consequently the displayed commutators fix the intersection
of the sign extension with all those data. The odd radical
extensions over the field containing the odd roots of
unity have odd degree and still admit every such flip
fixing them. As in the single-word argument, the resulting
translations are central over \(K_F\). They preserve the
three orientation and pair the compatible Frobenius sets
of equal density by Chebotarev. This proves the asserted
freedom. For \(k=n\) there is no missing bit.

**Attainment.** For every representative e take
\[
                         (1-X^2)^k-\zeta_A^e .
\]
This has degree \(2k\le D\). Its roots are the labelled
square-root pairs of \(1-\zeta_F^{(e+Ai)n/k}\) for i
modulo k. Frobenius fixes or exchanges each pair. That
bit is exactly the fold by the product over the \(n/k\)
preimages. This proves sharpness for labelled actions.
Reading just the factor degrees would discard information.

## Nonlinear and adaptive rules

A menu of signs is an affine map of the words. Once the
folds are given, its exact support is an affine space
and the distribution is uniform there. A proposed Boolean
constraint valid for every comparison prime can reject
only outside that space. Any missing response is witnessed
by a parity relation with the given folds. The same
statement holds for a path in a decision tree. Fix the
queries and answers along that path, then solve the
resulting affine equations. If consistent, the path
occurs on a positive-density set of comparison primes.
This argument uses one fixed finite set of possible
external polynomial observations, even when queried
adaptively.

For example let n be at least A, use all rotations at
powers \(1,2,\ldots,2^J\) of two, and stop with
\(m=n/2^J\ge A\). In the notation of the
[operator calculation](gfn_lift_rotations.md#exact-rank-and-a-short-test-for-every-parity),
the exact number of free response bits is
\[
                          \#\{r\in I:r>k\}.
\]
Use the sheet e=1, with indices i in arithmetic progression
as above. The allowed word changes are exactly
\(Y^k V,\ Y=1+T\), since k is dyadic. A scalar observation
at the literal origin by an operator P vanishes on all
changes exactly when \(P Y^k=0\). Every nonzero cyclic
operator has a nonzero output at the origin for some
input, by translation. Thus the generators \(Y^{n-r}\)
with \(r>k\) give independent linear functionals. This is
a statement about the support over comparison primes.
The affine rank on one actual prime has another formula.

## Earliest extra relation and minimum number of queries

Let n be at least A. Take \(1\le t\le d\le n/2\) with
all b modulo A and read the signs of \(1-x^t R^b\).
Remove formal identities by splitting every even t with
even b into its two children as in the
[cyclotomic argument](gfn_rotated_signs.md#threshold-for-arbitrary-products-of-binomial-signs).
Write \(C=n/k\). For \(k\ge2\) the exact first degree is
\[
                    d_*=\max(1,C/A).
\]
At any \(d\ge d_*\) the minimum number of raw queries in
an extra relation is
\[
          \boxed{\quad \max(1,C/W),\qquad
                         W=2^{\lfloor\log_2 d\rfloor} .\quad}
\]
For \(k=1\) the first degree remains \(\lceil n/(A+1)\rceil\)
with the complete abelian fold information.

To see the threshold, view each sign as a subset of odd
leaves modulo F up to inversion, together with a known
constant. An observation of exponent \(u=t+bn\) has
\(2^{v_2(t)}\) leaves. The given folds have disjoint
supports of C leaves each. Their nodes have exponents
\(a'C\) with \(a'\) odd modulo Ak up to inversion.
Suppose \(d<C/A\). Every observed node is strictly
below a fold node in the full tree. Each fold node has
a leaf missed by **all** observed nodes. For this,
descend from \(a'C\) using indices
\[
              (a'C+F z_h)/2^h,\qquad z_h\bmod 2^h
\]
with consistent lift bits, through \(h=\log_2 C\).
An available descendant must have distance at most d
from zero modulo n. For \(1\le h\le\log_2 A\), this
would require \(2^h d\ge C\) since \(a'+Akz_h\) is
odd and k even. At later h choose bit
\(h-\log_2 A-1\) of the lift integer. This changes the
current index by \(n/2\) and all earlier indices by
multiples of n. One choice has distance at least
\(n/4>d\). Complete the unused bits arbitrarily.
The missed leaf cannot be covered by any selected sign.
No nonzero sum of whole folds can then be produced.
A zero sum beyond the formal identities is also
impossible by the earlier threshold, as \((A+1)d<n\).

For the construction, if \(W\ge C\) take \(t=C\).
Otherwise use \(r=C/W\le A\) rotations at \(t=W\),
with b running through multiples of \(A/r\). Their
product is \(1-x^C\), a given fold. Every nonzero sum
of folds needs at least C leaves, while each observation
covers at most W. For a product with zero leaf support,
the old dyadic lower bound applies as follows. If
\(W<C\) then \(2W\le C\le n/2\). Enlarge the allowed
degree to \(2W\). When \(2W<n/A\) there is no such
extra product by the [dyadic cutoff theorem](gfn_rotated_signs.md#exact-minimum-paid-signs-for-a-dyadic-cutoff).
Otherwise it needs at least \(n/(2W)\ge C/W\)
queries even in that larger menu. This includes products
whose known sign is negative. The argument for the
minimum also covers adaptive rules by the path result.

## Measurements and projection

The [binary replay](gfn_lift_degree.py) checked 279,324
leaf differences across 220 panels. All 1,003 degree
prefixes through onset and all 895 dyadic menus matched
the rank formulas. Summed first deficiency was 1,254.
All 630 compressed products matched their fold vectors.
Exhausting 2,218,635 nonempty subsets in 85 small menus
gave the predicted minimum every time, including six
impossible cases.

The comparison progression was \(6497\bmod6720\) through
128,869,217 with the specified nontrivial seventh symbol.
Every label passed the [bounded deterministic test](structure.py).
The 4,096 primes occupied all 256 words with 7 to 28
occurrences each. All 16 fold classes had exactly 16
distinct completions. Direct Euler and Jacobi values
agreed on 126,976 signs and the leaf reconstruction
matched every one. Omitting the inverse-orientation
constant changed 65,536 answers. This checks a finite
instance of the support theorem. The actual GFN bases
have a further integer constraint.

At the [physical price](gfn_lift_rotations.md#work-needed-for-a-material-saving),
grant a library up to \(D=2^{32}\), so \(k=2^{31}\).
On a pure root reached at the start of the plain suffix
\(n=2^{sL-24}\). The earliest relation has maximum
exponent at least \(n/(Ak)\). Starting at exponent one,
products and quotients of stored monomials can at most
double the diameter of the exponent set at each step,
including exponent zero. Hence at most \(47+31=78\)
primary squares can be removed relative to the ordinary
Euler exponent, granting free access to the pure root,
free data extraction and certain rejection. At onset the
uncompressed construction needs \(2^{24}\) signs,
allowing 30.312 ns each. The compressed construction
spends 24 further squarings, leaving .35208 seconds for
all extra work per primary at universal rejection.
Computing any witness conversion, evaluating the external
polynomials, fetching labelled actions and resuming the
proof consume that allowance. No availability or speed
of those observations is assumed.

At the nominal and .99 job counts this gives .025179 and
.025433 T4-years of primary squares at best, .00002238%
or about 1.000000224× in either case with the other charges
held fixed. The 1% sensitivity requires degree at least
\(2^{3485819}\) nominal or \(2^{3485195}\) at .99 in
this model. Degree is an algebraic threshold, with no
runtime lower bound for succinct polynomials. Rules using
the exact small integer B, different functions of the
numerical residues or a selective heuristic across actual
candidate inputs remain open. No runtime credit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_lift_degree.py
~~~

One pass used 1.59 M4 CPU seconds, 2.13 elapsed and
44,990,464 bytes peak RSS. No accelerator use.
