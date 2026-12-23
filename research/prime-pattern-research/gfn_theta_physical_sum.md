# Can the physical circles share angular coordinates?

## Protocol before testing, December 21, 2026

Use the [complete shift-44 rectangle](gfn_rectangle.md#census-and-proof)
at its physical power, with \(X=(2^{44}xy)^{2^{21}}\),
\(N=X^2+1\). Try to cancel ordinary representations across
cells by matching their unit directions after rational rotations
and reflections, allowing an arbitrary additional common angular
offset for each row and each column. This would give an axis
factorization before extracting the scalar. The [earlier
section bound](gfn_theta_rectangle_sum.md) used varying auxiliary
arguments. Here every index must be the physical one.

* Predict that products of any one, two or three distinct physical
  N are nonsquares. Also require this for the four N of every
  nondegenerate Cartesian two-by-two. Use a dyadic square-root
  restriction and explicit real intervals. Reject on any gap
  whose endpoints do not exclude all allowed residues. Deduce
  a lower bound on the number of separable angle tables required
  to cover the full board and the 32-bit survivors. Include
  conjugation and rational unit rotations chosen separately at
  every cell. Distinguish exact directional matching from a
  general coefficient evaluator.
* Check the bounds by integer inequalities using only endpoint
  sizes and the smallest possible axis ratios. Use all distinct
  one-, two- and three-element sets and every proper axis rectangle
  on the small boards with x in 11,13,17,19 and y in 3,5,7,9.
  Use \(X=(2^sxy)^k\) for \((s,k)=(16,2),(16,4)\), reserving
  \((16,8)\) for transfer. Check the exact square-root intervals
  and the product-square claim independently. Test a narrower
  rectangle where excluding only offset zero would be insufficient
  for the dyadic argument, a low-valuation example with shared
  directions, and the endpoint rotation which avoids the proposed
  restriction. Check the near-boundary controls even if the
  physical inequalities have slack. No primality labels, training,
  GPU or cloud. Charge zero speed credit unless the complete
  ordinary sum and proof costs actually improve.

### Stronger prediction before the first run

Retain one more dyadic digit block in the square-root expansion.
Predict the four-product obstruction for **any** four distinct
cells. It suffices for a putative square to have a prescribed
integer root. Factor its residual into four linear forms and a
product of three area differences. Use the valuation of any two
linear forms to force one to be exactly zero. Check both
factorizations, the root interval, the valuation bound and
independence by direct integer square roots for every quartet
on all three scaled boards. Also require the algebraic identities
on repeated, additive and multiplicative tuples, including a
square on repeated inputs. Tests apply to rational square classes
of N, distinct from square classes of the factors of \(xy\).

## Square products at the exact physical arguments

**No product of one, two, three or four distinct N on this board
is a square.** This holds for all 7,650,756 inputs, including
all 6,664,809 still unresolved after [the 32-bit
screen](gfn_theta_rectangle_square.md). It applies also to
arbitrary subsets selected by the search. In particular the
four cells need not be the corners of a rectangle.

Write \(k=2^{21}\), \(h=44k\), \(H=2^{2h}\), \(D=xy\),
\(u=D^k\), \(X=2^h u\), \(N=1+X^2\).
The endpoints \(2^{35}<D<2^{36}\) imply
\(2^\ell<X<2^b\) for \(\ell=79k,\ b=80k\).
For r distinct entries set
\[
 P=\prod_i X_i,\qquad R=\sqrt{\prod_i N_i}-P .
\]
For \(2\le r\le4\),
\[
 0<R\le\frac{P}{2}\left(\prod_i(1+X_i^{-2})-1\right)
      <2^{rb-2\ell+r-1}.
\]
The upper bound follows by bounding each of the \(2^r-1\)
nonconstant terms by \(2^{-2\ell}\). At r equal to two the
strict inequality \(R>1\) follows from
\((X_1-X_2)^2>0\). Multiplying by further factors preserves
this strict lower bound. For a single entry, N lies strictly
between consecutive squares.

At r equal to two or three, \(R<H/4\) by the endpoint bounds.
An integer square root would be congruent to \(\pm1\bmod H/2\)
since its square is one modulo H. But P is divisible by H
and \(1<R<H/4\). This rules out both residues.

### A second dyadic block for four cells

At r equal to four let \(a,b',c,d\) denote the four u values.
In the algebra below use \(b'\) as the second coordinate,
distinct from the size bound b. Let \(e_j\) be the elementary
symmetric functions of the four **squares**, and \(A=ab'cd\).
Now \(P=H^2 A\). Put
\[
 C=1+He_1/2.
\]
Since \(4\mid e_1\), both \(C^2\) and the target product are
\(1+He_1\bmod H^2\). If the product is a square its positive
integer root is \(\pm C\bmod H^2/2\). Indeed one of the sum
and difference of two odd integers has valuation exactly one
when they are unequal up to sign. Both R and C lie strictly
between zero and \(H^2/4\), using \(C<2^{2b+2}\) and the
bound on R. The only possible integer root is therefore
**\(P+C\)**.

Expanding its square and cancelling common terms would give
\[
 e_1^2-4e_2+8A=4H(e_3-Ae_1).
\]
The two polynomials factor exactly as
\[
\begin{aligned}
 e_1^2-4e_2+8A &=
 (a+b'+c+d)(a+b'-c-d)(a-b'+c-d)(a-b'-c+d),\\
 e_3-Ae_1 &=(ab'-cd)(ac-b'd)(b'c-ad).
\end{aligned}
\]

For distinct odd \(D_i,D_j<2^{36}\), lifting the exponent gives
\[
 \nu_2(u_i-u_j)=
 \nu_2(D_i-D_j)+\nu_2(D_i+D_j)+21-1\le57 .
\]
One valuation on the right is one, the other at most 36.
Also \(\nu_2(u_i+u_j)=1\). Differences between any two of
the four linear factors are twice a sum or difference of two
coordinates. Thus at most one linear factor can have valuation
above 58. If all four were nonzero, their product would have
valuation strictly below
\[
 36k+2+3\cdot58=75,497,648<2h+2,
\]
by bounding the largest factor in absolute value. This
contradicts divisibility by \(4H\).

Hence one linear factor vanishes and so must one area
difference on the right. Sorting the distinct positive
coordinates as \(p<q<r<s\), the only possible equal sums
are \(p+s=q+r\), and the only possible equal products
are \(ps=qr\). Together these give the same unordered
pair as roots of one quadratic, a contradiction. This
also handles extremely close ratios, where retaining only
the leading archimedean term in a four-corner calculation
would give a poor separation bound.

## Consequences for a common directional sum

Write \(w_j=z_j/\sqrt{N_j}\) for any Gaussian representation
\(z_j\) of norm \(N_j\), including an endpoint. Allow
conjugation, coordinate exchanges, sign changes and all
rotations by rational unit complex numbers. For two distinct
cells \(w_i/w_j\) cannot be rational over \(\mathbb Q(i)\).
More strongly each unordered pair has a distinct relative
direction modulo rational unit rotations and reflection.
Indeed a coincidence would give a product of two or four
distinct positive N that is a square. Canceling a repeated
cell changes its exponent by an even integer. This leaves
the same square-class test for any orientation choices.

There are **29,267,029,860,390** such pair classes on the
board and **22,209,836,170,836** among the survivors. Taking
one direction per pair gives a linearly independent set over
\(\mathbb Q(i)\). In the multiquadratic extension generated
by the positive square roots, distinct square classes have
distinct sign characters and their square roots are linearly
independent. This persists upon adjoining i since the original
field is real. For example, the real part of an odd angular
harmonic of a pair ratio, whenever nonzero, is a rational
multiple of that same square root. An exact linear sum of
such real parts across different pairs can cancel only within
each pair.

In a separable angular table fix any unit complex numbers
\(\alpha_x,\beta_y\). At each covered cell allow a separate
choice of representation, a sign \(\epsilon_{xy}=\pm1\),
and a rational unit rotation \(\gamma_{xy}\). Require
\[
 w_{xy}^{\epsilon_{xy}}=\gamma_{xy}\alpha_x\beta_y .
\]
A complete two-by-two would cancel the row and column factors
in a cross ratio, contradicting the four-product result. Thus
if E cells on an n by n board are covered by one table,
\(\sum_x\binom{d_x}{2}\le\binom n2\) for row counts \(d_x\).
By Cauchy this implies \(E(E-n)\le n^2(n-1)\). At \(n=2766\)
the maximum allowed by this bound is 146,834. Even one
direction per covered cell requires at least **53 tables**
for the complete board or **46** for the survivors. This
bound concerns covers by angle matches. It does not bound
the number of arbitrary binary parity queries.

Two consequences delimit the obstruction.

* A common quadratic-character mask \((N_j/p)\) on varying
  auxiliary primes p is exactly four-wise independent **in
  limiting density**, even after fixing a reduced progression
  modulo a power of two. For each nonempty product of up to
  four distinct N, its odd squarefree part exceeds one.
  The corresponding quadratic character is nontrivial on
  the odd unit component and has zero mean by prime
  equidistribution in fixed reduced residue classes. The
  mixed sign moments determine the joint law. This gives
  no error estimate on usable small p and no independence
  statement for the actual primality labels.
* Dividing the direction by its **own** normalized endpoint
  \((1+iX)/\sqrt N\) removes this obstruction entirely.
  The quotient \(z/(1+iX)\) is rational over \(\mathbb Q(i)\)
  for every representation. Such a tilt depends jointly on
  both axes. In particular the common endpoint cancels in
  any even-sized query. The unresolved part of that query
  is the parity of its interior points. An involution there
  could still use these jointly normalized rational rotations.

## Integer controls and costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_theta_physical_sum.py
~~~

The [checker](gfn_theta_physical_sum.py) verified the four
physical width and valuation margins by integer arithmetic.
Each of the three scaled boards passed all 16 singleton,
120 pair, 560 triple and 1,820 quartet tests. This includes
the held-back \(k=8\) board. All 108 axis rectangles passed,
including 24 with \(0<P+C-\sqrt{\prod N_i}<2\). With
repetition, the tuple \(1,1,3,3\) gives an exact square.
At low valuation \(4^2+1=17,\ 268^2+1=17\cdot65^2\)
give matching square classes. Multiplying the endpoints
at \(X=2,12,32\) by \((3+4i)/5\) gives integral points
with the same rational rotation relative to their endpoints.

The Apple M4 run used .06 CPU seconds, .08 elapsed seconds,
peak RSS 16,678,912 bytes. No training, target labels, GPU
or cloud work. The argument awaits independent review.
Credit 0% saved, 1.0000× against the [matched rectangle
projection](gfn_rectangle.md#matched-cost-results) of
124,636.58 T4-years including screening, deterministic proof
and replay under its assumptions. The next test is whether
joint endpoint normalization permits enough shared integral
rotations among interior points to shorten an actual parity
calculation, including the cost of generating those rotations.
