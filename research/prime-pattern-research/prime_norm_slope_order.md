# Consecutive-anchor recurrences for a geometric read

## Protocol · 2026-12-20

Use the [shared-slope wheel](prime_norm_shared_phase.md)
with zero prior exclusions. Ask whether a short homogeneous
forward linear recurrence in the consecutive anchor index
can compute a row word with slope-dependent coefficients.
Allow arbitrary fields, sparse masks and arbitrary slope
preprocessing. Count the fraction of possible slopes, with
an explicit exceptional-set bound for a fixed support
and one for a varying support. Require the identity on
the whole finite interval, without cyclic extension.
Test a lower bound above \(2^k\) at all but a
\(2^{-k}\) fraction of slopes. A recurrence lower bound
alone earns no speed or discovery credit.

* First try an inert-prime progression of step \(p\)
  rather than \(p^2\). Require 2r consecutive values
  of an order-r progression to extend the exceptional
  residue pattern by a root-of-unity twist. Check
  generalized eigenvalues and the field characteristic.
  Test the short-run variant with only r positions
  as a negative control. Check the endpoint arithmetic
  and inert supply with directed numerical bounds.
* Combine slopes inside windows by polynomial elimination.
  Try all-nonzero masks and independently varying sparse
  masks. In the sparse case check tightness of the
  crossing argument on \(2\le n\le10\) and failure with
  repeated slopes, zero rows or shift-dependent weights.
  On a binary toy exhaust all nonempty supports at
  two and three positions with slopes through three.
  Compare coordinate extraction over the polynomial
  ring with rank after deleting each column. Verify the
  actual extraction on finite nonperiodic tapes with
  the stated endpoint loss. Check small 4–6 position
  supports separately. No training or physical sieving.
* Challenge transfer to answers required only on blank
  and singleton rows. Independently replay the two
  prime-researcher counterexamples. Use positive counts
  and trial prime checks at the 18 small label addresses,
  and an impulse on a periodic input at length 65,536.
  Separate the exact recurrence test and any possible
  new arithmetic obstruction on the promise domain.
  No extrapolation from toy rates.

## An exact word for each anchor

Fix the [physical parameters](prime_norm_shared_phase.md)
and assume Dirichlet GRH. Write \(k=166096420\),
\(B=k+400,\ K=2^B,\ J=2^{k+368}\).
Use \(n\le2^d\), with \(d=21\) or 22 denoting
the width exponent here. Write \(P(N)\) for ordinary
positive norm parity and set
\[
 f_i(x)=P(A_0+m(i\Delta_0+x)),\qquad
 F_b(a)=\sum_{0\le i<n}w_{b,i} f_i(a+i b).
\]
Take any one field. The weights can vary arbitrarily
with slope, but for each \(b\) they are scalars,
independent of \(a\), with at least one nonzero.
A recurrence of order \(r\) means annihilation by
a nonzero polynomial of degree \(r\) in the forward
shift, at all addresses with the entire window inside
\(0\le a<K\). This permits a vanishing constant term.

Except on less than **\(2^{-k-279}\)** of slopes,
the order is at least **\(2^{166096763}\)** for
\(d=22\). At \(d=21\) the exponent rises by one
and the exceptional bound improves to \(2^{-k-283}\).
With a common support the exponents on the fractions
improve to \(-k-300\) and \(-k-303\), respectively.
This includes the geometric weights with phase selected
separately at each slope. The degree-21 recurrence in
*slot* units of the earlier experiment is compatible
with very high order in *anchor* units.

### A scalar lemma with one open residue

Let \(s\) be a positive integer. Suppose a sequence
of length \(T\) has at least \(2^s\) nonzero terms,
and for each of \(s\) different primes \(p\) away
from the field characteristic, one progression of
step \(p\) vanishes except possibly at one residue
of its progression index modulo \(p\). If
\(T\ge(2p+1)2^s\) for each prime, its order is at
least \(2^s\).

Indeed, suppose \(r<2^s\) and extend a recurrence by
its companion matrix. Skip the first \(r\) terms
to eliminate nilpotent states. There is a nonzero
witness later. On any chosen progression start at
its first term in this tail, and call the subsequence
\(g(t)\), with exceptional residue \(t_0\). Take a
primitive \(p\)-th root \(\zeta\) over an algebraic
closure. At least \(2r\) consecutive terms satisfy
\[
                  g(t)=\zeta^{t-t_0}g(t).
\]
The difference has order at most \(2r\), by taking
a direct sum of the powered state transition and
its scalar twist. Thus the identity continues.

Work with the contributing nonzero roots of the
original recurrence. For each such \(\lambda\), if
another has the same \(p\)-th power their ratio has
order \(p\). Otherwise the block for \(\lambda\)
still contributes to \(g\). Indeed the primary
projection is a polynomial in the powered transition,
and on that block the transition is a polynomial
in its own \(p\)-th power by truncated series
inversion at \(\lambda\), since \(p\lambda^{p-1}\ne0\).
Vanishing of that block on the progression would
force vanishing on the original tail by invertibility.
This is the [primary projection argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearvertical.md).
The twisted identity then produces another contributing
root \(\lambda'\) with
\((\lambda')^p=\zeta\lambda^p\), hence ratio of
order \(p^2\).

In a nonempty coset of the product of the groups
of \(p^2\)-th roots of unity, each occupied coordinate
line contains at least two roots. The groups have
coprime orders. Slice by one coordinate and induct
on the remaining ones to obtain at least \(2^s\)
distinct roots, contradicting the order.

For every fixed slot and slope, take \(s=k+366\).
By the [two-endpoint bound at modulus three](prime_row_guard.md)
the count of inert primes \(p=2\bmod3\) in
\((2^{25},2^{33})\) exceeds
\[
 \frac{2^{33}-2^{25}}{2\cdot33\cdot .69315}
 -.69315(33\sqrt{2^{33}}+25\sqrt{2^{25}})
 >184812899 .
\]
This suffices after discarding the characteristic.
The label has step \(m\), invertible at these primes.
Divisibility by \(p\) forces both coordinates in
\(4x^2+3y^2=N\) to be divisible by \(p\), by the
quadratic character of \(-3\). Only the \(p^2\)
lift can have nonzero parity. The
[prime supply](prime_norm_prefix.md) exceeds
\(2^{k+377}\) marks per slot at every slope and
the length condition holds. This proves the scalar
bound on every reference tape.

### Isolation by shifts and minors

Partition slopes into consecutive windows of length
\(H=2^{s-2d}\), exactly dividing \(J\). Use the
left endpoint \(b_*\) as reference. Write \(X\)
for the forward shift here. At \(h=b-b_*\) the
polynomial row on the reference tapes is
\[
                     (w_{b,i}X^{ih})_{i<n}.
\]
Call a slope easy if the order of its answer is
less than \(2^{s-1-d}\).

If the row span of the easy slopes over the rational
function field contains no coordinate vector, its
kernel contains a vector with all coordinates
nonzero. Each coordinate hyperplane cuts a proper
subspace of that kernel, and the field is infinite.
Clear denominators to get polynomials \(R_i\ne0\).
For every row at least two of the degrees
\(\deg R_i+ih\) in its support tie for largest.
A pair can tie at just one \(h\), so there are at
most \(\binom n2\) slopes. With a common support of
size \(l\) the maximum of the same \(l\) affine
functions has at most \(l-1\) breakpoints. This
also covers a single nonzero entry.

Otherwise take a basis of at most \(n\) easy rows
and invert a nonsingular pivot minor. The isolated
coordinate must be a pivot, as projection onto
pivot columns is injective on the span. The
adjugate combination giving the determinant times
that coordinate on the pivots therefore isolates it
on all columns. The determinant and every cofactor
have degree at most \(D=(H-1)\binom n2<2^{s-1}\)
by summing the possible column contributions.
The cofactor degrees need not be bounded by the
actual determinant degree.

Let \(Q\) be the product of the selected row
annihilators, of degree less than \(2^{s-1}\).
Use \(D'=(H-1)(\binom n2+n-1)<2^s\).
On the prefix \(0\le a<K-D'-\deg Q\) the adjugate
calculation gives \(Q(X)\det(X) f_i(a+i b_*)=0\).
The extra column allowance in \(D'\) covers a
cofactor multiplied by a repeated column before
it cancels. Every tape term is now inside the
physical interval. To handle cancellation of
leading determinant terms, apply the scalar lemma
directly on the shortened tape of length \(K-D'\).
This removes fewer than \(2^s\) prime witnesses
and still leaves the
required length because \(2p+1\le2^{34}-1\).
The annihilator has degree less than \(2^s\), a
contradiction. Dividing the resulting per-window
caps by \(H\) gives the stated fractions.

The varying-mask count is sharp for this span
argument. Set \(c=3n^2,\ d_i=c(n-1)^2+(n-1)^3-ci^2-i^3\)
and \(R_i=X^{d_i}\). For every pair \(i<j\), use
weights \(1,-1\) just on that pair at
\(h=c(i+j)+i^2+ij+j^2\). The two degrees tie.
Division by \(c\) recovers \(i+j\), then the
remainder gives \(ij\). All crossings are distinct
and below \(7n^3\). These rows have a full-support
kernel. This is sharpness of the algebraic count
only.

### Two scope controls

On \(N_i=313759+3360(a+i(1267+b))\) with
\(0\le a<8,\ i=0,1,\ b=0,2\), direct positive
counts on the first tape are \(0,0,0,2,0,2,0,1\).
On the second tape at base indices zero through nine
they are \(0,1,2,1,2,1,2,1,2,1\). Trial division
confirmed every positive parity here is prime.
With distinct nonzero tags \(w_0,w_1\), return
\(w_1(a\bmod 2)\). Both slopes give four blanks,
three singletons and a double at seven. The return
has order two and is right on all required inputs.
The first tape has order eight, larger than the
sum of the two orders plus determinant degree two.
This refutes applying the exact elimination identity
directly to the promise.

For arbitrarily large multiples of 128 take four
period-64 tapes, with supports in four consecutive
residues starting at 16, 0, 32 and 48 respectively.
At slopes zero through three they never overlap.
Add a single impulse in the first tape at the
midpoint, making one double on each slope. Dropping
it is a period-64 answer preserving every blank
and singleton. The true tape has high order since
subtracting the periodic part leaves a lone impulse
with order at least half the length. The error
fraction tends to zero. This example is synthetic.

### Replay

The [local checks](prime_norm_slope_order.py) passed
199,144 progression tests, with 29,386 continuations
and 2,537 failures of the short control. In 4,368
panels there were 11,457 exact extractions, all broken
by dropping a contributing cofactor, and 104 panels
with no coordinate. All 165 constructed crossings
passed. The small prime and 65,536-position impulse
controls reproduced. A prime-researcher independently
tested 400,596 extractions in three extension fields
including small norm and periodic tapes. Another
tested binary progressions through order five. Both
audited the algebra.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_slope_order.py
~~~

One low-priority M4 run took .40 CPU and .42 wall
seconds, peak RSS 33,505,280 bytes. Only small
check labels were used. No production search, GPU
or cloud. The [two-read deadlines](prime_norm_shared_phase.md)
still apply to any other method.
