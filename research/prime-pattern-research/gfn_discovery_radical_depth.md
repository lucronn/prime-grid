# How much of an Euler endpoint can successive root calculations supply?

## Plan before the finite comparison panels · December 21, 2026

The [mixed endpoint argument](gfn_abelian_endpoints.md)
allows any abelian observations over the base cyclotomic
field. Add a different resource. At each stage reveal the
labelled Frobenius actions of any finite family of splitting
fields of degree-bounded polynomials over all earlier data.
Allow nonabelian fields, arbitrarily many polynomials at a
stage, adaptive selection and free auxiliary calculations.
Ask if this can supply a large missing part of the exponent for
three and its quadratic companion. Retain the restriction that
the predicted relations apply on a whole class of comparison
primes. Test both exact predictions and generic rejecting
rational paths. A fixed witness computation specific to the
input integer need not be subject to this requirement.

* Predict a sharp remaining side length
  \(T=(d/g)/\gcd(d/g,\prod_j\operatorname{lcm}(1,\ldots,D_j))\)
  for each of the two endpoint coordinates. Here
  \(g=\gcd(2L,d)\), \(d\mid N-1\), and \(D_j\) bounds
  individual degrees in stage j. Prove a lower bound and
  give achieving polynomials, including composite d and
  prime powers spread over several stages.
* Check all cycle orders of permutations through degree
  eight. On small cyclic groups compare the formula against
  direct removal of every allowed power at a stage. Include
  cases in which multiplying the largest degrees alone,
  or ignoring the distinction between parallel and sequential
  calculations, gives the wrong result.
* For small comparison primes take \(A=8,\ d=Ah\), first
  \(h=16,40,50\) with degree lists (2,2), (5), (5)
  respectively, then \(h=80,100,25\) with (2,5), (5),
  (5,5). Some marginal moduli occur in the prior study.
  For each check all primitive orientations compatible with
  the additional specified symbol of order d/T for both
  witnesses. Require all \(T^2\) joint labelled endpoints
  by \(k=65536\) for \(p=1+kd\). Preserve any missing cells.
  These are finite support controls. No ranker, holdout,
  heuristic exclusions or extrapolation of prime frequencies.
* Initial physical-axis exploration at \(D=2^{40}\) gave
  at most 447 net binary levels saved on one layer with
  \(2^{40}\) free endpoint equality tests. Cross-check the
  maximum by a second enumeration, estimate the number of
  stages necessary even for an optimistic one-year private
  budget, and distinguish generic decision depth from time
  actually paid for a composite. Use one offline, priority-19
  M4 thread. No GPU, target powers, new sieve or external data.

### Extension before testing endpoint dictionaries

The six panels attained every predicted cell. Give the
rational procedure arbitrarily many endpoints at once,
including products of powers of both base witnesses with
different divisors of \(N-1\), at the binary depth of
the largest formal sum of absolute exponents on one supplied
monomial. Predict that the same bound holds for nonnegative
powers and at most two more binary levels for signed powers.
Check the reduction to the common divisor on every matching
field from the six panels, all divisors of d, and all signed
coefficient pairs of one-norm one or two. Independently check
the degree accounting with a finite grid example in which
two signed exponents give a relation invisible to a
one-sided degree bound.

### Signed refinement before a new grid and division replay

An exploratory calculation over the field of 17 elements passed
2,504 monomial differences and 640 seeded sparse polynomials.
Keep the ordinary degree-three multiplier as a control. Predict
that Laurent support of radius D in the one-norm gives at most
\(2DT\) zeros on a product of two nonzero sets of size T.
This would cost only one extra binary level for signed powers.

Use the fresh field of 193 elements and its two distinct
multiplicative cosets of size 96. Write x and y for the two
coordinates rescaled to the subgroup. Test the products of
\(x^a-x^{-a}\) and \(y^b-y^{-b}\), omitting zero exponents,
for \(a,b\in\{0,1,2,3,4,6,8\}\) with \(0<a+b\le8\).
Require exact inclusion-exclusion counts, sharpness on every
one-variable example and failure of the one-sided bound.
For A and B the two differences at exponent one, depart from
the generic path on A=B, then on A/B=2. Form the reciprocal
of A/B and test their product against one. Require both
exceptional equalities and both division poles to occur,
exact agreement with the common-denominator cover and missed
poles if the last product is cancelled prematurely. Reject
the refinement on any failure. Use the earlier resource limits.

## What a layer can supply

If a missing prime-power part has order 25, two sequential
degree-five stages can supply it. Arbitrarily many parallel
degree-five polynomials in a single stage can supply only
the part of order five. For order 35 a **single** stage of
degree seven suffices using two different polynomials.
This distinction persists for nonabelian splitting fields.

Let \(N=B^L+1,\ B=16xy,\ L=2^{23},\ A=2L\) on the
[working grid](gfn_shift_four.md#inventory-and-the-shared-calculation).
Fix \(d\mid N-1\) and \(K=\mathbb Q(\zeta_A)\). Take the
two witnesses \(W_1=3,\ W_2=\alpha=1+u+u^3\) where
\(u=\zeta_A^{A/8}\). Put \(g=\gcd(A,d)\) and \(t=d/g\).
Choose roots \(\gamma_i^d=W_i\). Give away all compatible
Frobenius information from any fixed finite abelian extension
\(E_0/K\) containing \(\mu_d\) and both \(\gamma_i^t\).
These extra elements may always be included since
\(\mu_g\subset K\). By the [two-witness valuation argument](gfn_abelian_endpoints.md#exact-two-witness-support),
the radical group over \(E_0\) is precisely
\((\mathbb Z/t)^2\), via the two phase ratios on \(\gamma_i\).
In brief, 3 and \(\alpha\) have the unimodular valuation matrix
\(((1,1),(1,0))\) at two primes above three, and any product
of their d-th roots in the abelian field must have both
exponents divisible by t by commuting radical descent.

At stage j, allow any finite library of polynomials of
individual degree at most \(D_j\) with coefficients in
\(E_{j-1}\). Let \(E_j\) be obtained by adjoining all
their roots, including roots of the conjugate polynomials
over K. This makes each field Galois over K. A finite
decision tree can include every library at its stage in
advance because all earlier answers can be granted. The
procedure sees labelled Frobenius actions at compatible
places throughout. The data are fixed before the comparison
prime varies and may depend on the originally proposed N.

Put
\[
 \lambda_j=\operatorname{lcm}(1,\ldots,D_j),\qquad
 P=\prod_j\lambda_j,\qquad H=\gcd(t,P),\qquad T=t/H.
\]
Every element of \(\operatorname{Gal}(E_j/E_{j-1})\)
acts on each root set as a permutation of at most \(D_j\)
letters. Raising to \(\lambda_j\) fixes each root. Extend
an arbitrary automorphism of the two radicals over \(E_0\)
to the full compositum and raise it successively to the
powers \(\lambda_j\). After j steps the element fixes
\(E_j\). The final group over the library therefore contains
every P-th multiple in \((\mathbb Z/t)^2\), a product of
two subgroups of order T. This argument needs no bound on
the number of polynomials at any stage.

For any fixed attainable final action fixing \(\mu_d\),
the two endpoints \(X=3^{(p-1)/d}\) and
\(Y=\alpha^{(p-1)/d}\) range over at least one full
Cartesian product of two cosets of \(\mu_T\) as the marked
comparison prime p varies. Namely multiply a lift of the
action by each of those translations, then apply Chebotarev
to the resulting conjugacy class over K. Degree-one primes
of K suffice and the place above each prime may be chosen
to give the specified representative. At all unramified
unit places each phase ratio reduces to the corresponding
endpoint. Exclude the finitely many exceptional places.
These are labelled roots in a fixed field, so equality of
exponents from unrelated finite fields needs an orientation.

**Attainment.** Define
\(H_j=\gcd(t,\prod_{i\le j}\lambda_i)\), starting at
\(H_0=1\). At stage j and for each witness put
\(\beta=\gamma_i^{t/H_{j-1}}\). For each maximal
prime-power factor e of \(m=H_j/H_{j-1}\), adjoin
the roots of \(Z^e-\beta\). Each e is at most \(D_j\)
by the prime valuation of \(\lambda_j\). The integers m/e
have gcd one. Combining the matching labelled roots with
Bézout coefficients yields \(\gamma_i^{t/H_j}\).
Equivalently, use the actual roots
\((\gamma_i^{t/H_j})^{m/e}\) from the supplied sets.
If \(m=1\), carry over the previous value. At the end
the group fixing this data has each phase in \(\mu_T\),
so the preceding lower bound is sharp. This expresses
what free Frobenius data can supply, without giving a
cheap way to obtain those actions on a candidate.

For a single arbitrary nontorsion ratio W of the two
bounded coefficient polynomials in the [height estimate](gfn_abelian_endpoints.md#a-height-bound-for-a-single-endpoint),
use \(t=[E_0(W^{1/d}):E_0]\). The same proof applies to
the cyclic group of order t and \(d/t\le407A\).
In this case \(W^{t/d}\in E_0\), as needed for attainment.

## Simultaneous endpoint dictionaries

Choose any divisors \(d_i\mid N-1\), take d to be their
lcm, and grant all the requested monomials
\[
 (3^{a_i}\alpha^{b_i})^{(p-1)/d_i}
      =X^{a_i d/d_i}Y^{b_i d/d_i},\qquad
 M=\max_i (|a_i|+|b_i|)d/d_i>0.
\]
The single-ratio case uses just powers of its one witness.
For nonnegative powers the total degree is at most M. As a
control for signed powers, the common denominator \(X^M Y^M\)
has degree \(2M\) and gives numerator degree at most \(3M\).
For example \(X-X^{-1}\) vanishes on both signs modulo
17, so the one-sided degree bound of one fails.

Suppose that after receiving the dictionary the procedure
makes J equality probes and h binary products, squares or
divisions on its generic rejecting path over the rational
function field. Linear combinations over the fixed data
are free. Follow identities as identities. A prime accepted
elsewhere must encounter an exceptional equality or pole.
With a common denominator for all registers, one product
or division at most doubles the previous degree bound,
[retaining the old denominator factors](gfn_abelian_endpoints.md#adaptive-equality-decisions).
Thus the exceptional inputs are covered by at most J+1
nonzero polynomials, one per nonidentity test and the final
denominator. Their degree is at most \(M2^h\) for nonnegative
powers or \(3M2^h\) by the signed control. Each covers at most
its degree times T points of the grid.

**Sharper signed bound.** Keep Laurent numerators and a common
Laurent denominator Q, initially one. All exponent pairs start
in \(|a|+|b|\le M\). Linear combinations preserve this support
bound. For multiplication of registers \(P_i/Q,P_j/Q\),
the new numerator is \(P_iP_j\), the denominator is \(Q^2\)
and every retained numerator is multiplied by Q. For division
use \(P_iQ\) over \(QP_j\), multiplying each retained numerator
by \(P_j\). The divisor is nonzero on the formal path. Keep
the uncancelled denominator to cover every earlier pole.
Exponents add in each product, so every numerator, denominator
and equality difference has one-norm radius at most \(D=M2^h\).

For a nonzero Laurent polynomial in that ball let s be the
largest absolute Y exponent. Choose one nonzero coefficient
at exponent s or \(-s\). As a Laurent polynomial in X its
exponent width is at most \(2(D-s)\), so it vanishes at most
that often among the T nonzero X values. At every other X
the Y polynomial has width at most \(2s\). Multiplying by
monomials to clear negative powers preserves every zero on
this grid. The total is at most \(2(D-s)T+2sT=2DT\).
The single-variable bound follows directly from width \(2D\).
On \(X\in\mu_T\) the example \(X^D-X^{-D}\) attains the
bound whenever \(2D\mid T\).

Any nonzero algebraic evaluation stays nonzero at all but
finitely many places. Acceptance on every compatible
comparison prime therefore requires
\[
              T\le(J+1)c M2^h,\qquad
 c=1\ \text{for nonnegative powers},\quad c=2\ \text{for signed powers}.
\]

Price dictionary production optimistically at only
\(\lfloor\log_2(M(N-1)/d)\rfloor\) levels. This is the
formal scalar depth proxy from binary products or quotients
of unit witness vectors by their one-norm. Grant unlimited
parallelism and reuse in producing those monomials.
Relative to \(\lfloor\log_2((N-1)/2)\rfloor\), adding
h further gates leaves a savings bound of
\[
 \left\lceil\log_2\frac{c(J+1)d}{2T}\right\rceil.
\]
The number of endpoints and M have dropped out.
In the two-witness case
\[
 \frac dT=gH\ \le\ A
 \prod_j\prod_{\ell\mid B,\ \ell\ {\rm prime}}
 \ell^{\lfloor\log_\ell D_j\rfloor}.
\]
For the single bounded ratio multiply the right side by 407.
The comparison counts formal depth on this prescribed
path. A method processing points on a different variety,
changing primitive operations or requiring only a subset of
the comparison primes needs its own argument.

## Physical depth and cost

Fix \(J=2^{40}\). For the one-layer comparison maximize the
product of weights over all raw x,y pairs through the
3.6-millionth 40-bit survivor's endpoint
\(xy=56032534376\). Include repeated, composite and
unavailable presentations. Sort by decreasing axis weight,
use the product of the two separate weights as an upper
bound and price the actual union once. The dyadic weight
enters once for the factor 16. All entries are upper bounds
on binary levels saved for nonnegative dictionaries. Add at
most one level for signed ones. At width 40 this gives **448
and 457** levels, improving on 449 and 458 from the ordinary
degree control.

| \(\log_2 D_1\) | One maximizing x,y | Three and companion | One dense ratio |
|---:|---:|---:|---:|
| 1 | 247387, 226495 | 65 | 73 |
| 4 | 245245, 220220 | 80 | 88 |
| 8 | 247091, 226765 | 122 | 130 |
| 16 | 239785, 224257 | 206 | 215 |
| 32 | 242165, 222053 | 366 | 374 |
| 40 | 239785, 224257 | **447** | **456** |

At \(D_1=2^{40}\) the maximizing weight exceeds \(D_1^9\),
so only supports with at least nine odd primes can win.
A separate loop directly computes their prime powers by
repeated division. It finds five raw presentations with
nine distinct odd primes through the endpoint and none
larger, reproducing the maximum. Across 1,562,424 /
1,578,221 scheduled primaries, even pricing 447 levels
as free at .00648008869930816857 seconds per level gives
only **52.381 / 52.911 T4-days** of sensitivity. Allowing
448 levels for signed powers gives **52.498 / 53.029 days**.
This compares ideal binary depths. Actual operation counts,
time per operation, retry and proof scheduling are separate.

For many stages suppose each \(D_j\le2^{40}\). If an odd
prime \(\ell\mid B\) has \(v=v_\ell(B)\) and
\(\lfloor\log_\ell 2^{40}\rfloor\le4v\), then
\(v\log_2\ell>40v/(4v+1)\ge8\). After r stages the
exponent of this prime in gH is at most \(4vr\).
Consequently \((N-1)/(gH)\) has more than
\(8(L-4r)\) bits of log-size for \(r<L/4\).
For the bounded ratio, \(d/t\) is a divisor of A times
an integer at most 407 by the same radical descent, so
the retained log-size can decrease by at most nine.
Avoiding this odd-prime test requires both axis keys to
satisfy \(\ell^{4v_\ell({\rm key})+1}\le2^{40}\)
at every odd factor. There are only 760 and 724 such keys.
Use their full product 550,240 as an upper bound, even
though the endpoint reduces it to 533,916 presentations.

Take r=2,096,950, so \(L-4r=808\). The integer lower bound
on dictionary plus continuation depth for nonnegative powers is
\[
 \left\lfloor\log_2(M(N-1)/d)\right\rfloor+h
 >8(L-4r)-1-\log_2(2^{40}+1),
\]
hence at least 6,423 levels on every other row. Use 6,414
for a dense ratio. Set an optimistic private price by
granting all auxiliary data, preparation, screening, extra
operations, retries, proof and independent verification
free. Use the [size-16 group half-odds thresholds](gfn_discovery_rank_groups.md#necessary-primary-counts)
1,476,520 / 1,491,971, charging the extra polynomial
observations **only after** the slate has been chosen
and allowing no feedback into the ranking. This imports
the conditional exact-floor law and its inventory and
selection restrictions on 3,129,803 measured survivors
at 46 bits. At the borrowed per-level price the sum of
the private generic budgets alone is **1.221679 /
1.242057 T4-years** rounded down, or **1.219967 /
1.240317** for a dense ratio. Signed powers lower the two
depth floors to 6,422 and 6,413. The corresponding private
budgets are **1.221489 / 1.241864** and **1.219777 /
1.240123** T4-years, rounded down.

The group counts concern gross mathematical hits on capped
lists. The last calculation requires budgeting the generic
path independently on each charged job. It gives no bound
on an actual composite that leaves that path cheaply, or
on expected stopping after a hit. An efficient direct
small-order test on the known integer, an identity exploiting
\(N=B^L+1\) itself, or a branch specialized to an exceptional
reduction can escape the comparison-prime requirement.
Comparison fields neither establish the target's primality
nor give empirical odds that it is prime.

## Finite checks and reproduction

Run the [driver](gfn_discovery_radical_depth.py) with
the following offline command.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_discovery_radical_depth.py
~~~

The code verified 46,233 permutation orders and 16,384
cyclic group and two-stage combinations. For the six
panels require that the order d/T symbols of three and
\(\alpha\) coincide and are primitive. Use all orientations
z of order d with \(z^T=X^T=Y^T\), and
\(u=X^{d/8}=z^{d/8}\). Label each endpoint by its
exponent modulo d relative to z. Every exponent pair
with both coordinates \(1\bmod d/T\) occurred by the
listed k. Repeated orientations of one p and overlaps
across panels preclude an independence claim.

| d/8 | Degrees | T | Last k | Prime positions | Matching fields | Orientations | Distinct pairs |
|---:|---|---:|---:|---:|---:|---:|---:|
| 16 | 2, 2 | 4 | 1,514 | 271 | 6 | 24 | 16 |
| 40 | 5 | 2 | 3,107 | 611 | 2 | 4 | 4 |
| 50 | 5 | 5 | 6,430 | 1,161 | 11 | 55 | 25 |
| 80 | 2, 5 | 2 | 20,506 | 3,343 | 2 | 4 | 4 |
| 100 | 5 | 5 | 21,779 | 3,519 | 7 | 35 | 25 |
| 25 | 5, 5 | 1 | 1,010 | 227 | 1 | 1 | 1 |

All 4,932 signed dictionary comparisons agreed with direct
exponentiation. On the new 96 by 96 grid all 32 products
had \(2(a+b)T-4ab\) zeros. The 12 one-variable instances
attained the signed bound. Of the 9,216 paths, 190 left on
the first equality and 32 on the second. Each division had
188 first poles and 8,618 paths reached the final identity.
At the second division the two quotient registers have
numerators \(A^2,B^2\) over \(AB\). The product has denominator
\((AB)^2\), which together with \(A-B,A-2B\) captured every
exceptional input exactly as a union. Cancelling the product
to one before checking the poles missed 376 inputs.

An independent full prime sieve and enumeration of generators
in \(X\mu_T\) reproduced all six panels and 4,932 products.
A smallest-prime sieve reproduced both axis digests, the
five large supports with three ties for the maximum, the
two original one-layer bounds and the private prices.
These independent checks and the small signed pilot took
.76 M4 CPU / .83 elapsed seconds together, peak 62,783,488
bytes. Two runs of the extended driver took 1.38 CPU /
1.42 elapsed seconds together, peak 26,968,064 bytes.

The original M4 run used .68 CPU seconds and .71 elapsed,
peak 26,656,768 bytes. The initial driver and
three pilots used 1.11 CPU / 1.23 elapsed seconds in total.
The second maximum calculation shares both source axes.
No accelerator, cloud, training or primary search work.
Retain the [bounded-retry comparison](gfn_wave_grant_limit.md#result)
112,535.807783 / 113,653.136004 T4-years with full
screening, transport, recovery, deterministic proof,
independent replay and audit. No new time credit, 1×,
or qualifying discovery. A decisive extension would be
a target-specific rejecting identity with a cheap test
on the composite branches and a valid proof fallback.
