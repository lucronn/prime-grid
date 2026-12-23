# Early Jacobi signs with every base rotation available

## Protocol · December 21, 2026

The [last-square sign calculation](prime_norm_window_wheel_binomialsign.md)
used the two scalar shifts ±1. In the [generalized Fermat
family](gfn_doubled_order.md) we have a free cyclic shift B of
order \(J=2^{24}\). Consider a prime-compatible checkpoint y
of order \(JK\), where \(K=2^k\), and write \(R=y^K\).
Grant the correct orientation of R as an odd power of B at a
prime, all signs of \(1-R^b\), and all rotations at zero cost.
Use signs of \(1-y^a R^b\) for \(1\le a\le D\) and every b
modulo J. Remove ordinary polynomial identities. Count new
relations forced by the dyadic cyclotomic square classes. Even
one such relation could provide an early compositeness test.

* For \(J=2^j,\ j\ge2,\ k\ge1\), test the sharp prediction
  \(D_*=\lceil K/(J+1)\rceil\). An earlier heuristic using
  only a single power of two in the anchor term gave a looser
  bound. Prove a lower bound allowing all products of signs.
  Construct equality and account for its sign count, monomial
  products, stored differences, and any actual saved squarings.
  Distinguish universal relations from extra arithmetic laws
  at a particular prime or the exact integer progression.
* Require exact agreement of bit-mask and independent rank
  checks below and at the threshold on small powers. Test
  j=2 through 7 and k=1 through 11, reducing the largest
  panels if necessary to limit memory. Require a separate
  check for j=2 through 6 and k=2 through 10. Test actual
  prime symbols and a counterexample with a deliberately
  incorrect orientation. A failed prediction triggers revision.
* On small GFN examples, compare the sign check with exact
  continuing powers and a direct endpoint comparison on the
  same inputs. Check every prime, including zeros and short
  order exceptions if any. Report the composite outcomes.
  Grant free Jacobi calls and free earlier endpoint setup at
  full size. Abandon this route if even the maximal uniform
  depth saving is below one projected T4-year at the current
  job counts. Use local low-priority computation only.

## Additional protocol before testing the actual chains

For a window \(D=K/2^r\), \(1\le r\le\min(j,k)\), also
test the prediction that **at least \(2^r\)** raw binomial signs
are necessary, even including the cheap signs suppressed by
the ordinary doubling simplification. Check by minimum-cost
binary tree recursion on small cases and exhaustive subsets on
the smallest layers. Stop r extra squarings early on the pure
square chain and use the product of all \(2^r\) rotations as
the upper control.

For the actual prime condition, the [base-three formula](gfn_early_sign.md)
assumed \(s=v_2(B)>2j\). Try reducing this to \(s\ge3\) for
all j by iterated local descent as in [the conjugate calculation](gfn_conjugate_spin.md).
At s=1,2 first replace B by its fourth or second power and
reduce j accordingly. Use \(j=5,6,7\) and
\(B=2^s d\) for \(s=1,2,3,4,8\), and odd positive d below
4,096 prime to three. Classify with FLINT's proven primality
routine, and cross-check the complete Euler decision on primes.
Use the first 96 trial survivors and up to twelve proved primes
in increasing d in each cell, excluding d with \(N\equiv0\)
modulo a prime up through 257 in the trial panel. Deduplicate
before evaluating. Count these selected controls for correctness
only. Test r from one through the usable orientation depth,
including the maximal product and an incorrect reversed
orientation. Use sign zero as a failure only when impossible
at a prime. Verify the direct comparison separately against
the power obtained by ordinary squaring.

For the threshold test with a nonzero extra anchor, take
\(k=2j+1\) at each usable j. Test the exact relation and the
wrong orientation on the same controls. Check that the prime
condition has enough factors of two in every exponent. Keep
the natural-prefix screening statistics separate from the
added positive controls. This test is exploratory for rejection
rates. A single missed prime rejects a proposed condition.

## Threshold for arbitrary products of binomial signs

Write \(M=JK\). Work in the union of the dyadic cyclotomic
fields. A root of unity of 2-power order is a square there.
The unit classes here mean nonzero elements modulo squares.
For this argument set \(y=\zeta_M\) and \(R=y^K\).
For \(1\le e<M/2\) the class of \(1-y^e\) is unchanged
by folding its index up to inversion. The omitted index
\(M/2\) gives 2, a square. Each even e splits into its two
children \(e/2,M/2-e/2\). These nodes form a tree rooted
at \(M/4\). By the [odd leaf argument](prime_norm_window_wheel_binomialsign.md)
the odd leaves are independent. Thus a node represents
exactly its descendant leaves over the two-element field.
The pure classes \(1-R^b\) have a basis consisting of
\(b\) odd, \(0<b<J/2\). Their supports have K leaves
each and are disjoint.

Before imposing \(X=y\), reduce each mixed binomial
\(1-X^aR^b\) with a and b both even by factoring the
difference of squares. The remaining mixed polynomials are
independent modulo constant multiples and squares in the
rational function field. Indeed choose a largest a in a
putative relation and write \(a=2^v u\) with u odd.
Choose a root of the polynomial with odd order component
of exact order u. Its dyadic order is \(J2^v\) if v is
positive, since then b is odd. It is at most J if v is
zero. For another reduced polynomial to vanish there it
must have the same v and its odd part must be divisible
by u. Maximality forces the same a, then the same b.
This root occurs with multiplicity one.

**First extra relation.** The least D with an additional
square-class relation after specialization is
\[
 D_*=\left\lceil K/(J+1)\right\rceil .
\]
Suppose \((J+1)D<K\). Mixed nodes have unique indices
up to folding since \(D<K/2\). Each remaining even node
has an unfolded representative \(e=a+bK\) with b odd,
allowing a zero for the pure basis. We find a leaf below
it avoiding all other available strict descendants.
At depth \(d\ge1\) the unfolded indices can be written
\((e+Mh_d)/2^d\) with \(h_d\bmod2^d\) consistent as d
increases. For \(d\le j\), an available descendant would
require
\[
 2^d(\pm a')-a=K(b+Jh_d-2^d b')
\]
for some \(0\le a'\le D\). The right side is an odd
multiple of K. The left has magnitude at most
\((J+1)D<K\). At each deeper d, choose bit \(d-j-1\)
of the lift h. It was invisible modulo K at all earlier
depths and now toggles the residue by \(K/2\). One choice
has distance at least \(K/4>D\) from zero modulo K.
Continue to a leaf. In a nonempty relation pick any
selected node without a selected ancestor. This leaf
cannot cancel. A selected odd node is itself such a leaf.

For \(K\ge J\) put \(D=D_*,\ a=K-JD\), so \(0\le a\le D\).
Then
\[
 \prod_{b=0}^{J-1}(1-y^D R^b)=1-y^{JD}=1-R/y^a.
\]
When a is positive the last expression has the class of
\(1-y^a R^{-1}\). When a is zero it is pure. The product
contains reduced terms at odd b that survive the polynomial
simplification. If \(K<J\), use \(D=1\) and the K rotations
spaced by \(J/K\). The product is \(1-R\).

## Exact minimum paid signs for a dyadic cutoff

At \(D=K/2^r,\ 1\le r\le\min(j,k)\), the minimum number
of raw mixed signs in an extra relation is **\(2^r\)**.
At half width a single mixed sign has nonempty support
of size at most \(K/2\). All nonempty sums of the free
basis have at least K leaves. Two signs suffice.

For \(r\ge2\), let \(P_v\) be the cumulative parity of
selected raw nodes along the path from the root through v.
An actual relation has \(P_v=0\) on every leaf. Its node
indicator is the sum, over all internal v with \(P_v=1\),
of the triples consisting of v and its two children.
Call a node available if its distance modulo K from zero
is at most D. Siblings have equal availability. If every
available v with \(P_v=1\) has available children, induction
from the root puts all nonzero parities at available nodes.
All such triples are ordinary differences of squares within
the window or pure identities. Indeed a retained even node
with b odd has children at distance at least \((K-D)/2>D\).

An extra relation therefore has a crossing at an available
v with b odd, \(P_v=1\) and unavailable children. At every
depth \(1\le d<r\), the preceding odd multiple argument
applies since \((2^d+1)D<K\) and \(d\le j\). All those
descendants carry parity one. A leaf there is impossible.
Each of the \(2^r\) disjoint subtrees at depth r must contain
a selected node to clear its incoming parity. No proper
descendant can be pure since v has 2-adic valuation at most
k, decreasing at every step. This proves the lower bound.
Equality follows from
\[
 \prod_{b=0}^{2^r-1}(1-y^{K/2^r}R^{bJ/2^r})=1-R .
\]
For \(j<r\le k\) there is no extra relation at this cutoff.

## Prime orientation and operational checks

Let \(N=C^{J/2}+1\) be prime with \(3\nmid C\),
\(s=v_2(C)\ge3,\ j\ge3\). The [base-three formula](gfn_early_sign.md)
extends to this depth. In the dyadic completion containing
\(\zeta=\zeta_J\), put
\[
 \alpha_t=\exp(2^{-t}\log(1-(C\zeta)^{2^t})),\qquad
 \chi(u)=(3,u)_J.
\]
For \(0\le t\le j-2\) let \(u=\exp(\tfrac12\log\alpha_t)\).
Its increment has depth \(s2^t-t-1\ge t+2\).
The [precision lemma](gfn_conjugate_spin.md) at level
\(2^{t+1}\) applies because 3 is a unit. Compatibility gives
\(\chi(u)\in\mu_{2^{j-t-1}}\). The automorphism
\(\sigma\zeta=\zeta^{1+2^{j-t-1}}\) fixes this value and
negates \(\zeta^{2^t}\). Thus
\(\chi(\alpha_t)=\chi(u\sigma u)=\chi(\alpha_{t+1})\).
At \(t=j-1\) the increment depth \(s2^{j-1}-(j-1)\)
is at least \(j+1\), so the symbol is trivial. The tame
terms above three give the same orientation as before,
\[
 Z=3^{(N-1)/J}=R=(-\epsilon C^{-1})^{(3^{J/4}-1)/J}
 \pmod N,\qquad \epsilon=\pm1,\quad \epsilon\equiv C\bmod3.
\]
The exponent is odd. For an original B with valuation one
or two the trial takes \(C=B^4\) or \(B^2\) respectively
and divides the original J by four or two. Otherwise it
uses \(C=B\). All subsequent orders use this adjusted J.
An independent derivation checked the descent for \(s\ge3\).

Even for composites the predicted R is an odd power of C.
It has order J at every prime divisor. The [binomial
Jacobi calculation](gfn_cyclotomic_power.md) gives
\((1-R\mid N)=1\). For each \(r=1,\ldots,j\) use the
actual checkpoint \(Y_r=3^{(N-1)/(J2^r)}\). The product
of the \(2^r\) Jacobi signs in the equality construction
is precisely \((1-Z\mid N)\) on every input, including
zeros. This follows from the cyclic product identity,
since the rotations stay distinct at every prime divisor.
Reversing all the rotations just permutes this product.

For an orientation-sensitive check take \(K=2J^2\),
\(D=2J-1,\ a=J,\ y=3^{(N-1)/(JK)}\). Compare the J-term
product at \(y^D\) to \((1-y^a R^{-1}\mid N)\), requiring
both sides nonzero. At a prime y has order JK since
\(y^K=R\), and both \(-1\) and y are squares. Thus the
identity at the threshold gives equal nonzero signs. The
negative control replaces \(R^{-1}\) by R. The smallest
valuation of the exponent of 3 in y was six. A surviving
candidate still requires the full primality proof.

## Measured results

The [rank and cost driver](gfn_rotated_signs.py) passed 66
panels and 1,766 consecutive degree prefixes with 19,239
columns and summed first nullity 353. On the independent
45-panel subset, direct odd residue progressions and
recursive splitting agreed on 870 prefixes, 7,815 columns,
rank 7,723 and nullity 92. The tree minimum agreed on
60 panels plus 32 half-width checks. Exhaustive enumeration
agreed on 394,000 subsets across ten small panels.

The [chain replay](gfn_rotated_sign_trial.py) used FLINT
proven primality on the selected examples and independently
verified all 180 distinct primes by full predecessor order
witnesses. The 1,440 natural triples and 114 extra positive
triples reduced to 1,533 distinct (N,J) pairs, covering
1,521 integers. A repeated N can have a different effective
J. The trial compared 8,331 rotation products using 172,294
terms against the continued powers and checked another
87,680 rotated terms against direct anchored powers.

| Inputs | Count | Simple pass | Anchor pass | Both pass | Reversed anchor pass | Exact endpoint pass |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Natural prime pairs | 67 | 67 | 67 | 67 | 34 | 67 |
| Added prime pairs | 114 | 114 | 114 | 114 | 55 | 114 |
| Composite pairs | 1,352 | 630 | 571 | 278 | 563 | 0 |
| Natural prime integers, first occurrence | 66 | 66 | 66 | 66 | 33 | 66 |
| Composite integers, first occurrence | 1,341 | 627 | 563 | 275 | 558 | 0 |

The simple product gave 652 negative and 70 zero symbols
on composite pairs. The anchor gave 573 unequal nonzero
signs and 208 left zeros. Each zero exposed a proper common
divisor. The two tests rejected 1,074 composite pairs, or
1,066 of 1,341 distinct composite integers using first
occurrences. Reversing the anchor incorrectly rejected 92
of 181 prime pairs. Independent direct powers reproduced
the pair counts, including the intersection. The 79.49%
rejection among distinct composites describes these small
controls only. All full Euler decisions agreed with FLINT.

## Full-width cost bound and decision

Starting from exponents 0 and 1, each monomial product or
division can at most double the diameter of the stored
exponents. A difference of two rotated powers uses at most
this diameter after removing the known monomial factor.
After g such operations \(D\le2^g\), so
\(2^g\ge\lceil K/(J+1)\rceil\) forces \(g\ge k-j\).
This bound includes arbitrary products of these signs in
the dyadic square-class model. It leaves open extra laws
specific to primes in the integer family and signs of
polynomials with more terms.

At \(j=24\) the oriented endpoint saves at most 23 squares
relative to Euler, and these tests can save at most 24
more. At 6.315582325 ms each the 47 steps cost .2968324 s
per full job. Saving the last 24 extra steps via raw signs
requires 16,777,216 evaluations, leaving 9.03451 ns each
before any other cost. A way of batching the signs would
still face the depth bound under this model.

Grant setup, all rotations and every sign for free. Even
crediting 47 steps to every initial job and every retry
with its 5% premium gives the following ceilings under
[adverse phase pricing](gfn_phase_transfer.md). All other
screen, proof, verification, delivery and supply assumptions
are inherited. A retry can cover only part of a job.

| Shift | Density | Reference T4-years | Maximum saved T4-years | Maximum saved percent |
| --- | ---: | ---: | ---: | ---: |
| 1 | Nominal | 116,043.525 | .04804049 | .000041399% |
| 1 | 99% | 117,197.557 | .04852621 | .000041405% |
| 4 | Nominal | 115,812.414 | .04804165 | .000041482% |
| 4 | 99% | 116,966.977 | .04852897 | .000041489% |

Retire this binomial mechanism. Credited savings are zero,
speedup 1.0000×. A separate question is whether three-term
polynomial signs provide independent relations when K grows
far beyond J. Test the rank of the rotated quadratics
\(1+R^b y+R^c y^2\) modulo known identities and binomials
at split prime controls, with the same fixed J at successive
earlier checkpoints. Require an actual early relation and
a credible total cost bound before scaling.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rotated_signs.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_rotated_sign_trial.py
~~~

On one low-priority M4 thread the rank and price replay
used 1.11 CPU / 1.24 wall seconds, peak RSS 80,658,432
bytes. The chain checks used 2.21 CPU / 2.23 wall seconds,
peak RSS 102,252,544 bytes. Independent small runs used
.20 CPU seconds for rank and 2.76, .80 and .98 seconds
for control selection, deduplication and anchor checks.
No GPU work or full-size verdict in these experiments.
